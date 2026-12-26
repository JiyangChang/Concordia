# Concordia: eukaryotic genome structural and functional annotation workflow (Snakemake)

English | [中文](README.zh.md) · Current version: **v0.1.0** ([changelog](CHANGELOG.md))

Concordia (Latin for "agreement") combines RNA, ab initio and homology evidence into a consensus annotation. Given a target genome, RNA-seq (short reads and/or PacBio / ONT long reads) and the genomes and annotations of
several homologous species, the workflow runs the following steps and ends with an illustrated statistics report:
- assembly quality assessment
- repeat annotation and soft-masking
- RNA alignment
- three gene prediction routes (EviAnn / BRAKER4 / GeMoMa)
- EVM integration
- refinement against EviAnn
- filtering
- functional annotation

- Deployment guide: `docs/deployment_guide.md` (Chinese version `docs/deployment_guide.zh.md`)
- Example for a SLURM cluster: `docs/example_slurm.md` (Chinese version `docs/example_slurm.zh.md`)
- The Chinese and English documents (README, deployment guide, SLURM example, configuration template, profiles) have the same
  content; when editing, update both versions.

## Overview

| Directory | Content | Main tools |
|---|---|---|
| `00_Data` | Input collection (optionally a BRAKER4 protein subset by OrthoDB level, `orthodb_subset`; unchanged inputs are symbolic links, not copies: genome, single homolog protein / CDS files, the protein database when only OrthoDB is used); sequences renamed when a name exceeds 13 characters; homolog annotations reduced to protein-coding genes; assembly QC (contiguity, BUSCO, telomeres, LAI (after EDTA), optional Merqury / FCS-GX); raw RNA data QC | seqkit, BUSCO, tidk, fastp, NanoPlot |
| `01_Repeat` | TE library and soft-masking; TE composition, Kimura landscape, LTR insertion times | EDTA, RepeatMasker |
| `02_RNA` | Short- and long-read alignment, merged BAMs, StringTie assembly, long-read intron chains, strandness of each short-read sample inferred and checked against the sample table; EviAnn annotation (RNA data only; SwissProt for CDS decisions, homolog proteins if not configured) | HISAT2, minimap2, samtools, StringTie2, EviAnn |
| `03_Ab_initio` | BRAKER4 (nested Snakemake): short reads and/or PacBio long reads with proteins; mode chosen from the data (dual / ETP / IsoSeq / EP, see below); ONT reads are not passed to BRAKER4 | BRAKER4 |
| `04_Homology` | Homology projection and protein alignment: GeMoMa and miniprot per homologous species (each with BUSCO / OMArk), then merged (GeMoMa GAF; miniprot concatenated) for EVM | GeMoMa, miniprot |
| `05_EVM` | EVM integration → refinement (R1–R6) → TE / length filter → chromosome-based names (e.g. `Mol01G000010`) → original sequence names restored → export; BUSCO / OMArk / AGAT of every source | EVidenceModeler 2.1 (Rust version optional), AGAT, TEsorter |
| `06_Function` | Domains, GO, KEGG, COG (complete InterProScan result `interproscan/<prefix>.interproscan.{tsv,gff3}`, eggNOG `eggnog/`, combined table `merged/`) | InterProScan, eggNOG-mapper |
| `07_Report` | `annotation_report_en.html` (English) and `annotation_report_zh.html` (Chinese): tables and figures for every step, same content | Python |

**Workflow diagrams:**
- `docs/workflow_main.png` / `.svg`: main workflow (with RNA-seq) grouped by the 00–07 directories, without QC and statistics steps; an arrow means "reads the output of", and every direct dependency is drawn.
- `docs/workflow_main_norna.png` / `.svg`: main workflow in no-RNA mode (`rna.allow_none: true`).
- `docs/workflow_rulegraph.png` / `.svg`: all steps (103 with the example configuration; QC and statistics steps in light grey).
- Regenerate after changing rules: `bash scripts/make_workflow_diagrams.sh` (needs snakemake and graphviz; uses the example configuration `tests/config.test.yaml`, no databases needed).

**The command of every step is first written to a script:** `<directory>/scripts/<number>_<rule>[.<wildcards>].sh`, which
is then executed; logs go to `<directory>/logs/`, software versions to `<directory>/logs/versions/`, run time, CPU time and peak
memory (Snakemake benchmark) to `<directory>/logs/benchmarks/`; the last section of the report compares them with the
requested resources and suggests adjustments. To debug a step,
activate the environment named in the script header and run the script with `bash`.

## Quick start

Results are written to Snakemake's working directory (`-d`), not to the workflow code directory. Keep one copy of the
code and one directory per species / analysis.

```bash
# 1. Get the workflow code (BRAKER4 is a git submodule pinned to commit 6a5ee16; --recursive fetches it too)
git clone --recursive <this workflow's repository> concordia      # already cloned without BRAKER4: git submodule update --init
A=$PWD/concordia                                  # workflow code directory, used below
#   (optional) git clone https://github.com/hyphaltip/EVidenceModeler_rust $A/external/EVidenceModeler_rust

# 2. Create the analysis directory with the configuration and sample tables
mkdir my_species && cd my_species
cp $A/config/config.example.yaml config.yaml       # Chinese comments: config.example.zh.yaml (same parameters)
cp $A/config/rna_short.example.tsv rna_short.tsv
cp $A/config/rna_long.example.tsv  rna_long.tsv
cp $A/config/homologs.example.tsv  homologs.tsv
#    edit config.yaml: genome, sample tables (the template already points to rna_short.tsv, rna_long.tsv, homologs.tsv),
#    qc.busco_lineages, qc.omark_db, function.interproscan_dir, function.eggnog_data_dir; relative paths are relative to this directory

# 3. Run (-d . writes the results to results/ in this directory)
SM="snakemake -s $A/workflow/Snakefile -d . --configfile config.yaml"
$SM --profile $A/profiles/local -n                 # dry-run
$SM --profile $A/profiles/local                    # single machine; conda environments from workflow/envs (~/annotation_conda_envs)
$SM --profile $A/profiles/slurm                    # SLURM; all steps in docs/example_slurm.md

# Run only a part
$SM --profile $A/profiles/local data_qc            # 00_Data assessment
$SM --profile $A/profiles/local --until evm        # up to EVM
```

Software list and versions: `workflow/envs/README.md`; the versions of all environments are pinned.

### Contents of the analysis directory

Relative paths in the configuration, `results/` and `.snakemake/` (Snakemake's own records) all stay in the analysis
directory; the workflow code directory is only read:

```
my_species/
├── config.yaml
├── rna_short.tsv  rna_long.tsv  homologs.tsv
├── .snakemake/          Snakemake's run records (needed for resuming)
└── results/             00_Data ... 07_Report
```

## Choices made from the data

| Data | BRAKER4 | EviAnn input (one line per sample) | EVM transcript evidence | GeMoMa RNA evidence | RNA support in refinement |
|---|---|---|---|---|---|
| short + PacBio (+ONT) | dual | short: bam; long: bam_isoseq | long-read StringTie | short-read BAM | long-read intron chains |
| short + ONT | ETP (ONT not used) | short: bam; ONT: bam_isoseq (provisional) | long-read StringTie | short-read BAM | long-read intron chains |
| short reads only | ETP | bam | short-read StringTie | short-read BAM | short reads: junction reads (B) + StringTie intron chain (A) + single exon (C) |
| PacBio only | IsoSeq | bam_isoseq | long-read StringTie | none (long reads optional) | long-read intron chains |
| ONT only | EP | bam_isoseq (provisional) | long-read StringTie | none (long reads optional) | long-read intron chains |
| no RNA (needs `rna.allow_none: true`) | EP | not run | none | none | none: refinement only checks R5 evidence; the filter uses protein evidence instead of RNA; no UTRs / alternative isoforms / lncRNAs |

EviAnn gets the alignment of every sample on a line of its own (not the merged BAMs): it assembles each sample
separately and keeps a lncRNA only when it is found in at least 2 samples (TPM >= 0.5), coding transcripts when
found in at least 1/10 of the samples (unless TPM >= 100); with a single RNA sample in total no lncRNA is reported.
With many replicates of few tissues, fill the optional `tissue` column (or `sample_group`) of the sample tables:
samples of one tissue are merged and given to EviAnn as one sample, short and long reads of one tissue together
(`bam_mix`). Only EviAnn's input is affected.

The logic is in `workflow/lib/common.py`, tested in `tests/test_common.py`.

## Key rules

**EVM weight tuning (`05_EVM/tune`, configuration `evm.tune`, off by default)**
- Off by default: in tests the best weights scored only 0.001-0.003 F above the configured ones, for about 11
  CPU hours; enable with `evm.tune.enabled: true`.
- Grid search over candidate weights of the evidence sources on one sequence (the longest by default): 16
  combinations by default plus the configured baseline.
- Each result is scored with the raw evidence: P = fraction of multi-exon models whose intron chain is fully
  supported by long reads / short reads (same criteria as refinement) / miniprot (any), R = fraction of evidence
  loci covered, F = 2PR/(P+R).
- By default the weights with the highest F are used for the genome-wide EVM run.

**Refinement (`05_EVM/refine`, `workflow/scripts/refine.py`)**
- EVM and EviAnn models are compared by their CDS intron chains.
- Long-read support counts "full-length reads": Iso-Seq HQ transcripts are weighted by the `counts` column of
  `rna_long.tsv` (isoseq cluster's `cluster_report.csv` or isoseq collapse's `flnc_count.txt`) or by
  `full_length_coverage` in the header; raw reads (CCS/FLNC, ONT) count 1 (`refine.lr_weight_by_coverage`). Long reads
  may be FASTA or FASTQ. HQ transcripts with neither a count table nor the header tag are underestimated; the report
  warns about it, and `refine.min_lr_support` can then be set to 1.
- Rules: R1 imports UTRs and isoforms; R2 adds missing genes; R3 replaces a conflicting model with the one supported
  by long reads; R4 handles splits and fusions; R5 checks the evidence of EVM-only genes; R6 lncRNAs are output
  separately. With short reads only, R3 / R4 replace an EVM model only when the EviAnn CDS is long enough and the EVM
  model has no full-length protein support (`refine.sr_replace_*`); the report breaks the BUSCO change of the
  refinement down by rule.
- The decision for every locus is written to `refine_decisions.tsv`. Loci that need manual review are listed
  separately in the report.

**Naming (`05_EVM/final`, `workflow/scripts/rename_genes.py`, configuration `naming`)**
- Coding genes `<prefix><chromosome>G<number>`, e.g. `Mol01G000010`; lncRNAs use `L`, e.g. `Mol01L000010`.
- Numbered by position within each chromosome, step 10.
- The chromosome number is taken from the original sequence name (Chr1 / chr01 / Chromosome_3 / 1); unmatched
  scaffolds share `00`; codes can be set by hand, e.g. `ChrM: Mt`.
- Transcripts are `gene.1`, `.2` (`.1` = longest CDS).
- The main result `<prefix>.gff3` (and cds/pep/cdna) keeps one transcript per gene (longest CDS; on ties the longest
  transcript); all isoforms are kept in `<prefix>.all_isoforms.*`. Statistics and assessments of the final result
  are based on the main result.
- 5′/3′ UTR features are added; the old -> new ID table is `id_map.tsv`.

**Filtering (`05_EVM/final`)**
- A gene is removed only if its CDS overlaps TEs by more than `max_te_overlap` (default 0.5) **and** it has no RNA
  evidence.
- RNA evidence, any of: StringTie, from EviAnn, BRAKER4 gene_support.
- Models with a CDS shorter than `min_cds_aa` are removed separately, except those with RNA evidence (without
  RNA-seq: protein evidence), which are kept and marked `short_cds=yes` (`refine.keep_short_supported`, on by default).
- TEsorter hits are only recorded, never a removal criterion.
- The decision for every gene is written to `filter_decisions.tsv`.

## Tests

```bash
python -m pytest tests                                                     # unit tests
snakemake -s workflow/Snakefile --configfile tests/config.test.yaml -n     # dry-run on mock data
```

## License

Concordia's code is released under the [MIT License](LICENSE) (Copyright (c) 2026 Jiyang Chang).

### Third-party software and databases

Concordia only calls the following software on the command line; it neither contains nor distributes their code.
They are installed by conda or from their own containers / packages and are covered by their own licenses. Using the
workflow means using them too; please cite them in publications. Pay particular attention to the items marked **⚠**
for commercial use.

| Software | License (from the bioconda package metadata) |
|---|---|
| BRAKER4 (submodule, `external/BRAKER4`) | MIT |
| **⚠ GeneMark** (GeneMark-ETP / ES, inside the BRAKER4 containers) | free for academic use; **commercial use needs a separate license from the authors** |
| AUGUSTUS, ProtHint, TSEBRA, compleasm and others (inside the BRAKER4 containers) | their own open-source licenses, see the BRAKER4 documentation |
| EDTA 2.3.0, LTR_retriever, TIR-Learner, TEsorter | GPL-3.0 |
| RepeatMasker 4.2.4, RepeatModeler 2.0.9 | Open Software License 2.1 |
| EviAnn 2.0.7 | GPL-3.0 |
| HISAT2 2.2.3 | GPL-3.0 |
| minimap2, samtools, StringTie, miniprot, gffread, seqkit, fastp, NanoPlot, tidk, BUSCO | MIT |
| gffcompare | Artistic License 2.0 |
| GeMoMa 1.9 | GPL-3.0 |
| EVidenceModeler 2.1.0 | BSD-3-Clause |
| AGAT 1.7.0 | GPL-3.0 |
| OMArk, OMAmer | LGPL-3.0 |
| **⚠ eggNOG-mapper 2.1.12** | AGPL-3.0 (extra source-sharing obligations when offered as a network service) |
| diamond, MultiQC | GPL-3.0 |
| InterProScan | Apache-2.0; some member databases / tools (e.g. SignalP, TMHMM, Phobius) need separate licenses and are not in the default distribution |
| NCBI FCS-GX | public domain (NCBI) |
| Snakemake | MIT |

Databases: UniProt-SwissProt is CC BY 4.0, Dfam is CC0; **⚠ the KEGG REST API is for academic use only**
(`function.kegg_pathway_names`); for OrthoDB, OMA, eggNOG, the BUSCO datasets, InterPro, GO and others follow the terms
of use on their websites. The table reflects the versions installed in 2026-11 and is for information only; the
official statements of each software / database take precedence.
