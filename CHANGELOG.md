# Changelog

English | [中文](CHANGELOG.zh.md) (both versions have the same content - keep them in sync when editing)

## Unreleased (planned v0.2.0)

Fixes from a whole-genome test on a SLURM cluster: a 3.7 Gb seagrass genome with 71% repeats, short reads only.

### Result errors fixed

- **CDS phase of 5'-incomplete models:** the refinement and the final renaming recomputed every transcript's CDS
  phases from 0, which shifted the reading frame of EVM models with an incomplete 5' end (493 proteins with internal
  stops in the test). The start phase is now kept. The report and log warn about transcripts with internal stops.
- **Empty LINE / RepeatModeler libraries:** the Dfam root partition alone lacks the family consensus sequences that
  RepeatModeler's classification needs inside EDTA, which then continued with empty LINE and RepeatModeler libraries
  without an error. The download script now fetches the consensus component files (step `dfam_components`), the FamDB
  check requires consensus sequences, and EDTA's raw libraries are checked (`01_Repeat/stats/edta_raw_library.tsv`,
  warning in the report).
- **No RNA-seq:** BRAKER4's `*_rnaseq` support columns (filled from protein hints in EP mode) are no longer taken as
  RNA evidence.

### Results checked better

- **Contamination:** the report warns when OMArk classifies more than `qc.contamination_warn` (2%) of the final
  proteins as contamination and lists suspected sequences (length, GC, gene density; report only).
- **Short reads only:** refinement rules R3 / R4 replace an EVM model only when the EviAnn CDS is at least
  `refine.sr_replace_min_cds_fraction` (0.9) of it and the EVM model has no full-length protein support
  (`refine.sr_replace_protein_guard`). The report breaks the BUSCO change of the refinement down by rule.
- **Strandness:** inferred for every short-read sample from splice-site motifs; the report warns when it disagrees
  with the sample table.

### Resources and clusters

- Every step reads threads / memory / runtime from `resources` in `config.yaml` (built-in defaults for 17 more steps,
  `resources.default` for the rest); retries get `resources.retry_factor` (1.5) times more memory and time.
- Resource table by genome size in the deployment guide; RepeatMasker default 64G.
- GeMoMa's JVM heap is `gemoma.jvm_fraction` (0.7) of its memory (was memory - 2 GB, leaving mmseqs no room).
- The report takes peak memory and out-of-memory attempts from SLURM `sacct` (job IDs recorded by every step) and no
  longer suggests lower memory from benchmark values, which underestimate.
- StringTie and GeMoMa (mmseqs2) check the AVX2 CPU flag; old nodes are excluded per step (`set-resources`).
- Start-up check for the BRAKER4 submodule; logs of earlier attempts kept as `.attempt<N>`;
  `scripts/watch_snakemake.sh` warns when the main process seems stuck.

### Fixes from a second cluster test (*Carex*, 333 Mb, short reads only)

- A genome FASTA with lines longer than 1 Mb (one line per chromosome) is rewritten with wrapped lines; BUSCO genome
  mode failed on it with a Java out-of-memory error.
- The logs of failed attempts are now really kept (`.attempt<N>`): Snakemake deletes them before the next attempt
  starts, so they are saved when the attempt fails.
- `resources.default` also sets the memory when a SLURM profile is used (the profile's `mem_mb: 8000` was used
  instead), and text values such as `runtime: "20h"` in the profile's `set-resources` are no longer ignored.
- Default memory raised: merge_bam 32G; fastp, sr_junctions and interproscan_merge 16G.
- `scripts/watch_snakemake.sh` warns only after three checks in a row and counts only this workflow's step jobs.
- The report warns when the BUSCO completeness of EVM or the final annotation is at least 1 point below that of
  EviAnn, BRAKER4 or GeMoMa. Known limitation: EVM drops exons of which 40% or more is covered by repeats, so real
  genes are lost when the TE library contains gene fragments.
- Deployment guide: how to use local BUSCO datasets when the BUSCO server is not reachable.

### Updating an existing analysis

- Many rules changed, so Snakemake would re-run most steps because their code changed. To re-run only what the fixes
  require: `--rerun-triggers mtime input --forcerun refine` (refinement, final result, functional annotation and
  report; GeMoMa, EDTA, BRAKER4 etc. are kept).
- If `01_Repeat/stats/edta_raw_library.tsv` (or the report) shows empty LINE / RepeatModeler libraries: add the Dfam
  component files (`scripts/download_databases.sh`, step `dfam_components`) and re-run EDTA (`--forcerun edta`;
  days for a large genome).

## v0.1.0 (2026-11-20)

First release.

### Workflow

- **Inputs:** a genome assembly; RNA-seq as short reads and/or long reads (PacBio Iso-Seq / HiFi, ONT cDNA / dRNA) or
  none at all (`rna.allow_none: true`); genomes and annotations of homologous species; OrthoDB proteins.
- **00_Data:** input checks (sequence names, homolog annotations cleaned to protein-coding genes), assembly quality
  (contiguity, BUSCO genome mode, LAI, telomeres; optional Merqury and FCS-GX), read QC.
- **01_Repeat:** EDTA TE library and annotation, RepeatMasker soft-masking, repeat statistics.
- **02_RNA:** HISAT2 / minimap2 alignment, StringTie assemblies, EviAnn annotation with one input line per sample
  (optional `tissue` / `sample_group` column to combine replicates), coding genes and lncRNAs.
- **03_Ab_initio:** BRAKER4 (git submodule, nested Snakemake, Apptainer containers), mode chosen from the data:
  dual / ETP / IsoSeq / EP.
- **04_Homology:** GeMoMa per homologous species (combined with GAF) and miniprot protein alignments.
- **05_EVM:** EVidenceModeler integration (weight tuning available, off by default), refinement against EviAnn
  (rules R1-R6: UTRs, isoforms, added / replaced / split / fused genes, RNA support from long or short reads), TE and
  length filter (short genes with RNA evidence kept), chromosome-based gene names, export of the main result (one
  transcript per gene) and of all isoforms.
- **06_Function:** InterProScan (chunked, merged into one TSV / GFF3) and eggNOG-mapper; GO, KEGG, COG statistics.
- **QC of every annotation source:** BUSCO, OMArk, AGAT; optional comparison with a reference annotation.
- **07_Report:** self-contained HTML report in English and Chinese with tables and figures for every step, a
  comparison of all annotation sources (BUSCO and OMArk figures), software versions, and the runtime and resources of
  every job with suggestions for the `resources` settings.
- Every step writes its command to a script (`<step>/scripts/`), logs, software versions and benchmark files.
- BUSCO datasets missing from the download directory are downloaded automatically; tools that resume from their own
  intermediate files (EDTA, EviAnn, EVidenceModeler) only resume when command and inputs are unchanged.
- Runs locally or on SLURM (profiles in `profiles/`, worked example in `docs/example_slurm.md`); start-up checks for
  the SLURM `cores` setting and the `default-resources` values.

### Requirements

- Snakemake 8.18.2 with snakemake-executor-plugin-slurm 2.6.0 (the versions BRAKER4 is tested with), `setuptools<81`.
- BRAKER4 submodule at commit 6a5ee16; Apptainer (or Singularity 3.x).
- conda environments are built from `workflow/envs/*.yaml` (7 by default).
- Nodes whose CPU supports AVX2 (required by the bioconda StringTie build).
- Databases: see `scripts/download_databases.sh` and `docs/deployment_guide.md`.

### Tested

- *Moringa oleifera* chromosome 13 (13.2 Mb) on a workstation, from scratch, with each kind of RNA data: short and
  long reads, short reads only, long reads only, and no RNA-seq.
- *Moringa oleifera* whole genome (236 Mb) on a SLURM cluster: 20,394 protein-coding genes, 772 lncRNAs, BUSCO
  98.3% (eudicotyledons_odb12), 92.5% of genes with functional annotation.

### Known limitations

- The resume check of EDTA / EviAnn / EVidenceModeler also changes when only the number of threads changes, so the
  tool then starts again from the beginning.
- `gemoma.ere_long_reads` (long reads as GeMoMa RNA evidence) is experimental and off by default.
- ONT-only data are given to EviAnn as `bam_isoseq` (provisional); ONT reads are not passed to BRAKER4.
- EviAnn reports lncRNAs only when they are found in at least 2 RNA samples.
- The runtime and resources section does not count the processes inside the BRAKER4 containers; use SLURM's `sacct`.
