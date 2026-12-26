"""Helper scripts in workflow/scripts/ (run as subprocesses, like the workflow does)."""
import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "workflow", "scripts")


def run(name, *args):
    return subprocess.run([sys.executable, os.path.join(SCRIPTS, name), *map(str, args)],
                          capture_output=True, text=True)


def rename(tmp_path, fasta_text, **kw):
    fa = tmp_path / "g.fa"
    fa.write_text(fasta_text)
    out = [tmp_path / "o.fa", tmp_path / "map.tsv", tmp_path / "rep.tsv"]
    args = ["--fasta", fa, "--out-fasta", out[0], "--out-map", out[1], "--out-report", out[2]]
    for k, v in kw.items():
        args += ["--" + k.replace("_", "-"), v]
    r = run("rename_seqids.py", *args)
    return r, out


def test_rename_only_when_too_long(tmp_path):
    r, (fa, mp, rep) = rename(tmp_path, ">chr1\nACGT\n>chr2 desc\nAC\n")
    assert r.returncode == 0, r.stderr
    assert "renamed\tno" in rep.read_text()
    assert fa.read_text().startswith(">chr1\n")
    r, (fa, mp, rep) = rename(tmp_path, ">chr1\nACGT\n>scaffold_0000000001\nAC\n")
    assert "renamed\tyes" in rep.read_text()
    assert [l.split("\t")[0] for l in mp.read_text().splitlines()[1:]] == ["seq0001", "seq0002"]  # all renamed


def test_rename_link_unchanged(tmp_path):
    fa_in = tmp_path / "g.fa"
    # unchanged input -> symbolic link to the input, map still written
    r = run("rename_seqids.py", "--fasta", fa_in, "--out-fasta", tmp_path / "o.fa", "--out-map", tmp_path / "m.tsv",
            "--out-report", tmp_path / "r.tsv", "--link-unchanged") if fa_in.write_text(">chr1\nACGT\n") else None
    assert r.returncode == 0, r.stderr
    assert os.path.islink(tmp_path / "o.fa") and os.path.realpath(tmp_path / "o.fa") == str(fa_in.resolve())
    assert "symbolic link" in (tmp_path / "r.tsv").read_text()
    # renamed or filtered -> written file (an existing link is replaced, the input is not touched)
    fa_in.write_text(">scaffold_0000000001\nACGT\n")
    r = run("rename_seqids.py", "--fasta", fa_in, "--out-fasta", tmp_path / "o.fa", "--out-map", tmp_path / "m.tsv",
            "--out-report", tmp_path / "r.tsv", "--link-unchanged")
    assert r.returncode == 0, r.stderr
    assert not os.path.islink(tmp_path / "o.fa") and (tmp_path / "o.fa").read_text().startswith(">seq0001")
    assert fa_in.read_text().startswith(">scaffold_0000000001")


def test_rename_invalid_chars(tmp_path):
    r, (_, _, rep) = rename(tmp_path, ">chr1.1\nACGT\n")
    assert "renamed\tyes" in rep.read_text()
    r, _ = rename(tmp_path, ">chr1.1\nACGT\n", on_invalid_chars="false")
    assert r.returncode != 0 and "invalid characters" in r.stderr


def test_rename_all_filtered_is_error(tmp_path):
    r, _ = rename(tmp_path, ">chr1\nACGT\n", min_len=1000)
    assert r.returncode != 0 and "no sequences left" in r.stderr


def test_restore_roundtrip(tmp_path):
    mp = tmp_path / "map.tsv"
    mp.write_text("new_id\toriginal_id\nseq0001\tscaffold_0000000001\n")
    gff = tmp_path / "a.gff3"
    gff.write_text("##gff-version 3\n##sequence-region seq0001 1 100\nseq0001\tx\tgene\t1\t10\t.\t+\t.\tID=g1\n")
    out = tmp_path / "b.gff3"
    assert run("restore_seqids.py", "--gff", gff, "--map", mp, "--out", out).returncode == 0
    t = out.read_text()
    assert "scaffold_0000000001\tx\tgene" in t and "##sequence-region scaffold_0000000001 1 100" in t


GEMOMA_LIKE = """##gff-version 3
c1\tGeMoMa\tgene\t100\t400\t.\t+\t.\tID=g1
c1\tGeMoMa\tmRNA\t100\t400\t.\t+\t.\tID=t1;Parent=g1
c1\tGeMoMa\tCDS\t100\t200\t.\t+\t0\tParent=t1
c1\tGeMoMa\tCDS\t300\t400\t.\t+\t1\tParent=t1
c1\tx\tgene\t500\t900\t.\t+\t.\tID=nc1
c1\tx\tlnc_RNA\t500\t900\t.\t+\t.\tID=nct1;Parent=nc1
c1\tx\texon\t500\t900\t.\t+\t.\tParent=nct1
"""


def test_genepred_derives_exons_and_prefixes_ids(tmp_path):
    gff = tmp_path / "g.gff3"; gff.write_text(GEMOMA_LIKE)
    out = tmp_path / "o.gff3"
    r = run("evm_prepare.py", "genepred", "--gff", gff, "--source", "GeMoMa", "--out", out)
    assert r.returncode == 0, r.stderr
    rows = [l.split("\t") for l in out.read_text().splitlines()]
    assert [x[2] for x in rows] == ["gene", "mRNA", "exon", "exon", "CDS", "CDS"]  # non-coding dropped
    assert all(x[1] == "GeMoMa" for x in rows)
    assert rows[0][8] == "ID=GeMoMa.g1" and rows[2][8].endswith("Parent=GeMoMa.t1")


def test_split_coding(tmp_path):
    gff = tmp_path / "g.gff3"; gff.write_text(GEMOMA_LIKE)
    c, n = tmp_path / "c.gff3", tmp_path / "n.gff3"
    assert run("split_coding.py", "--gff", gff, "--coding", c, "--noncoding", n).returncode == 0
    assert "ID=g1" in c.read_text() and "nc1" not in c.read_text()
    assert "ID=nc1" in n.read_text()


def test_transcripts_target_coords_minus_strand(tmp_path):
    gtf = tmp_path / "s.gtf"
    gtf.write_text('c1\tStringTie\ttranscript\t100\t400\t.\t-\t.\ttranscript_id "T1"; gene_id "G1";\n'
                   'c1\tStringTie\texon\t100\t199\t.\t-\t.\ttranscript_id "T1"; gene_id "G1";\n'
                   'c1\tStringTie\texon\t301\t400\t.\t-\t.\ttranscript_id "T1"; gene_id "G1";\n')
    out = tmp_path / "t.gff3"
    assert run("evm_prepare.py", "transcripts", "--gtf", gtf, "--source", "LR_stringtie", "--out", out).returncode == 0
    rows = [l.split("\t") for l in out.read_text().splitlines()]
    # minus strand: the 3'-most genomic exon is transcript position 1
    assert rows[0][3] == "301" and rows[0][8].endswith("Target=T1 1 100 +")
    assert rows[1][3] == "100" and rows[1][8].endswith("Target=T1 101 200 +")


def test_miniprot_conversion(tmp_path):
    g = tmp_path / "m.gff3"
    g.write_text("c1\tminiprot\tmRNA\t100\t400\t50\t+\t.\tID=MP1;Target=P1 1 60\n"
                 "c1\tminiprot\tCDS\t100\t190\t50\t+\t0\tParent=MP1;Target=P1 1 30\n")
    out = tmp_path / "p.gff3"
    assert run("evm_prepare.py", "miniprot", "--gff", g, "--out", out).returncode == 0
    row = out.read_text().split("\t")
    assert row[2] == "nucleotide_to_protein_match" and "ID=miniprot.MP1;Target=P1 1 30" in row[8]


def test_qc_summary_parses_busco(tmp_path):
    d = tmp_path / "qc"
    (d / "busco" / "lin").mkdir(parents=True)
    (d / "busco" / "lin" / "short_summary.txt").write_text("\tC:95.1%[S:90.0%,D:5.1%],F:1.0%,M:3.9%,n:1614\n")
    out = tmp_path / "s.tsv"
    assert run("qc_summary.py", "--out", out, "--lineages", "lin", "--", f"final={d}").returncode == 0
    row = out.read_text().splitlines()[1].split("\t")
    assert row[:8] == ["final", "lin", "95.1", "90.0", "5.1", "1.0", "3.9", "1614"]


def test_split_coding_eviann_pseudogenes(tmp_path):
    gff = tmp_path / "e.gff3"
    gff.write_text(GEMOMA_LIKE +
                   "c1\tEviAnn\tgene\t9000\t9900\t.\t+\t.\tID=ps1;gene_biotype=processed_pseudogene;pseudo=true\n"
                   "c1\tEviAnn\tmRNA\t9000\t9900\t.\t+\t.\tID=ps1.t;Parent=ps1\n"
                   "c1\tEviAnn\tCDS\t9000\t9299\t.\t+\t0\tParent=ps1.t\n")
    c, n, p = tmp_path / "c.gff3", tmp_path / "n.gff3", tmp_path / "p.gff3"
    r = run("split_coding.py", "--gff", gff, "--coding", c, "--noncoding", n, "--pseudogenes", p)
    assert r.returncode == 0, r.stderr
    assert "ps1" not in c.read_text() and "ID=ps1" in p.read_text() and "pseudogenes: 1" in r.stdout


def test_miniprot_stats(tmp_path):
    faa = tmp_path / "p.faa"
    faa.write_text(">P1\nMA\n>P2\nMC\n>P3\nMD\n>P4\nME\n")
    gff = tmp_path / "mp.gff3"
    gff.write_text("##gff-version 3\n"
                   "c1\tminiprot\tmRNA\t1\t90\t9\t+\t.\tID=ath_MP1;Identity=0.95;Target=P1 1 30\n"
                   "c1\tminiprot\tCDS\t1\t90\t9\t+\t0\tParent=ath_MP1;Target=P1 1 30\n"
                   "c1\tminiprot\tmRNA\t300\t390\t9\t+\t.\tID=ath_MP2;Identity=0.5;Frameshift=1;Target=P1 1 30\n"
                   "c1\tminiprot\tmRNA\t500\t590\t9\t-\t.\tID=ath_MP3;Identity=0.7;Target=P2 1 30\n")
    out = tmp_path / "s.tsv"
    r = run("miniprot_stats.py", "--species", f"ath={faa},{gff}", "--out", out)
    assert r.returncode == 0, r.stderr
    row = out.read_text().splitlines()[1].split("\t")
    assert row == ["ath", "4", "2", "50.0", "3", "0.717", "1", "1"]


def test_orthodb_subset(tmp_path):
    import gzip
    fa = tmp_path / "odb.fa.gz"
    with gzip.open(fa, "wt") as fh:
        fh.write(">10_0:1\tx\nMA\nMA\n>20_0:1\nMC\n>30_0:1\nMD\n>10_0:2\nME\n")
    lv = tmp_path / "levels.tab"
    lv.write_text("33090\tViridiplantae\t100\t10\t3\n3699\tBrassicales\t50\t5\t1\n41938\tMalvales\t20\t2\t1\n")
    l2s = tmp_path / "l2s.tab"
    l2s.write_text("2759\t10_0\t1\t{2759,33090,3699,10}\n2759\t20_0\t1\t{2759,33090,41938,20}\n"
                   "2759\t30_0\t1\t{2759,33090,30}\n")
    out, rep = tmp_path / "s.faa", tmp_path / "r.tsv"
    r = run("orthodb_subset.py", "--fasta", fa, "--levels", lv, "--level2species", l2s,
            "--select", "brassicales", "41938", "--out", out, "--report", rep)
    assert r.returncode == 0, r.stderr
    assert out.read_text() == ">10_0:1\tx\nMA\nMA\n>20_0:1\nMC\n>10_0:2\nME\n"   # multi-line records kept whole
    assert "proteins_in_subset\t3" in rep.read_text() and "species_in_subset\t2" in rep.read_text()
    r = run("orthodb_subset.py", "--fasta", fa, "--levels", lv, "--level2species", l2s, "--select", "Poales",
            "--out", out)
    assert r.returncode != 0 and "not found" in r.stderr
    r = run("orthodb_subset.py", "--fasta", fa, "--levels", lv, "--level2species", l2s, "--list")
    assert "3699\tBrassicales\t1\t2" not in r.stdout          # levels with < 2 species are not listed
    assert "33090\tViridiplantae\t3\t4" in r.stdout


def test_select_longest(tmp_path):
    g = tmp_path / "all.gff3"
    g.write_text("##gff-version 3\n"
                 "c1\tx\tgene\t1\t1000\t.\t+\t.\tID=g1\n"
                 "c1\tx\tmRNA\t100\t900\t.\t+\t.\tID=g1.1;Parent=g1\n"
                 "c1\tx\texon\t100\t900\t.\t+\t.\tParent=g1.1\n"
                 "c1\tx\tCDS\t200\t400\t.\t+\t0\tParent=g1.1\n"
                 "c1\tx\tmRNA\t1\t1000\t.\t+\t.\tID=g1.2;Parent=g1\n"     # same CDS, longer transcript
                 "c1\tx\texon\t1\t1000\t.\t+\t.\tParent=g1.2\n"
                 "c1\tx\tCDS\t200\t400\t.\t+\t0\tParent=g1.2\n"
                 "c1\tx\tmRNA\t150\t950\t.\t+\t.\tID=g1.3;Parent=g1\n"   # shorter CDS
                 "c1\tx\texon\t150\t950\t.\t+\t.\tParent=g1.3,g1.2\n"
                 "c1\tx\tCDS\t300\t400\t.\t+\t0\tParent=g1.3\n"
                 "c1\tx\tgene\t2000\t3000\t.\t-\t.\tID=g2\n"
                 "c1\tx\tmRNA\t2100\t2900\t.\t-\t.\tID=g2.1;Parent=g2\n"
                 "c1\tx\tCDS\t2200\t2800\t.\t-\t0\tParent=g2.1\n")
    out, rep = tmp_path / "l.gff3", tmp_path / "r.tsv"
    r = run("select_longest.py", "--gff", g, "--out", out, "--report", rep)
    assert r.returncode == 0, r.stderr
    rows = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    assert [x[8] for x in rows if x[2] == "mRNA"] == ["ID=g1.2;Parent=g1", "ID=g2.1;Parent=g2"]
    assert [x for x in rows if x[8] == "ID=g1"][0][3:5] == ["1", "1000"]          # gene = kept transcript
    assert not any("g1.1" in x[8] or "g1.3" in x[8] for x in rows)
    assert ["150", "950", "Parent=g1.2"] in [[x[3], x[4], x[8]] for x in rows]      # shared exon: parent trimmed
    assert "transcripts_kept\t2" in rep.read_text() and "genes_with_several_isoforms\t1" in rep.read_text()


def test_internal_stops_marked_and_cleaned(tmp_path):
    pep = tmp_path / "p.fa"
    pep.write_text(">t1\nMAK.\n>t2\nMA.K*\n>t3\n*\n")
    out = tmp_path / "c.fa"
    r = run("clean_pep.py", pep, out)
    assert r.returncode == 0 and out.read_text() == ">t1\nMAK\n>t2\nMAXK\n" and "1 protein" in r.stderr
    gff = tmp_path / "a.gff3"
    gff.write_text("##gff-version 3\nc1\tx\tgene\t1\t9\t.\t+\t.\tID=g2\n"
                   "c1\tx\tmRNA\t1\t9\t.\t+\t.\tID=t2;Parent=g2\nc1\tx\tCDS\t1\t9\t.\t+\t0\tParent=t2\n"
                   "c1\tx\tgene\t20\t29\t.\t+\t.\tID=g1\nc1\tx\tmRNA\t20\t29\t.\t+\t.\tID=t1;Parent=g1\n")
    rep = tmp_path / "s.tsv"
    r = run("mark_internal_stops.py", "--gff", gff, "--pep", pep, "--report", rep)
    assert r.returncode == 0, r.stderr
    rows = [l.split("\t") for l in gff.read_text().splitlines() if not l.startswith("#")]
    marked = [x[8] for x in rows if "internal_stop=yes" in x[8]]
    assert marked == ["ID=g2;internal_stop=yes", "ID=t2;Parent=g2;internal_stop=yes"]
    assert rep.read_text().splitlines()[1].startswith("t2\t")


def test_merge_function_any_excludes_name_fields(tmp_path):
    gff = tmp_path / "a.gff3"
    gff.write_text("".join(f"c1\tx\tgene\t{i}\t{i + 9}\t.\t+\t.\tID=g{i}\nc1\tx\tmRNA\t{i}\t{i + 9}\t.\t+\t.\tID=t{i};Parent=g{i}\n"
                           for i in (1, 2, 3)))
    cols = ["query", "seed_ortholog", "evalue", "score", "eggNOG_OGs", "max_annot_lvl", "COG_category", "Description",
            "Preferred_name", "GOs", "EC", "KEGG_ko", "KEGG_Pathway"]
    rows = [["t1", "x", "0", "1", "-", "-", "S", "Some protein", "ABC1", "-", "-", "-", "-"],   # COG -> any
            ["t2", "x", "0", "1", "-", "-", "-", "Only a description", "-", "-", "-", "-", "-"]]  # name only
    egg = tmp_path / "e.annotations"
    egg.write_text("## eggNOG\n#" + "\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    o = {k: tmp_path / f"{k}.out" for k in ("gff", "tsv", "go", "kegg", "stats")}
    r = run("merge_function.py", "--gff", gff, "--eggnog", egg, "--out-gff", o["gff"], "--out-tsv", o["tsv"],
            "--out-go", o["go"], "--out-kegg", o["kegg"], "--out-stats", o["stats"])
    assert r.returncode == 0, r.stderr
    st = {l.split("\t")[0]: l.split("\t")[1] for l in o["stats"].read_text().splitlines()[1:]}
    assert st["any"] == "1" and st["Description"] == "2" and st["Preferred_name"] == "1"
    assert "product=Only a description" in o["gff"].read_text()          # still written to the GFF3


def test_braker4_inputs_share_busco_downloads(tmp_path):
    tpl = tmp_path / "config.ini.example"
    tpl.write_text("[paths]\nsamples_file = samples.csv\n\n[PARAMS]\nskip_busco = 0\n")
    base = ["--sample", "AB", "--genome", "g.fa", "--masked", "m.fa", "--proteins", "p.fa",
            "--busco-lineage", "brassicales_odb12", "--template", tpl,
            "--out-csv", tmp_path / "s.csv", "--out-ini", tmp_path / "c.ini"]
    r = run("make_braker4_inputs.py", *base, "--busco-download-path", tmp_path / "db" / "busco_downloads")
    assert r.returncode == 0, r.stderr
    ini = (tmp_path / "c.ini").read_text()
    assert f"busco_download_path = {tmp_path / 'db' / 'busco_downloads'}" in ini
    assert f"compleasm_download_path = {tmp_path / 'db' / 'busco_downloads' / 'lineages'}" in ini
    assert f"samples_file = {tmp_path / 's.csv'}" in ini and "skip_busco = 1" in ini
    r = run("make_braker4_inputs.py", *base)                      # without the option: BRAKER4's default path
    assert r.returncode == 0 and "busco_download_path" not in (tmp_path / "c.ini").read_text()


IPS_GFF = """##gff-version 3
##feature-ontology http://song.cvs.sourceforge.net/viewvc/song/ontology/sofa.obo?revision=1.269
##interproscan-version 5.78-109.0
##sequence-region {p} 1 100
{p}\t.\tpolypeptide\t1\t100\t.\t+\t.\tmd5=x;ID={p}
{p}\tPfam\tprotein_match\t5\t60\t1e-10\t+\t.\tName=PF00001;Target={p} 5 60
##FASTA
>{p}
MKV
LLA
"""


def test_merge_interproscan(tmp_path):
    t1, t2, t3 = tmp_path / "c1.tsv", tmp_path / "c2.tsv", tmp_path / "c3.tsv"
    g1, g2, g3 = tmp_path / "c1.gff3", tmp_path / "c2.gff3", tmp_path / "c3.gff3"
    t1.write_text("p1\tmd5\t100\tPfam\tPF00001\n")
    t2.write_text("p2\tmd5\t90\tPfam\tPF00002")            # no final newline
    t3.write_text("")                                      # empty chunk (no proteins)
    g1.write_text(IPS_GFF.format(p="p1"))
    g2.write_text(IPS_GFF.format(p="p2"))
    g3.write_text("")
    ot, og = tmp_path / "all.tsv", tmp_path / "all.gff3"
    r = run("merge_interproscan.py", "--tsv", t1, t2, t3, "--gff", g1, g2, g3, "--out-tsv", ot, "--out-gff", og)
    assert r.returncode == 0, r.stderr
    assert ot.read_text() == "p1\tmd5\t100\tPfam\tPF00001\np2\tmd5\t90\tPfam\tPF00002\n"
    lines = og.read_text().splitlines()
    assert lines[0] == "##gff-version 3"
    assert sum(l.startswith("##gff-version") for l in lines) == 1
    assert sum(l.startswith("##interproscan-version") for l in lines) == 1
    assert lines.count("##FASTA") == 1
    fasta = lines[lines.index("##FASTA") + 1:]
    assert fasta == [">p1", "MKV", "LLA", ">p2", "MKV", "LLA"]
    body = lines[:lines.index("##FASTA")]
    assert [l for l in body if l.startswith("##sequence-region")] == ["##sequence-region p1 1 100", "##sequence-region p2 1 100"]
    assert sum(not l.startswith("#") for l in body) == 4
    # all chunks empty: valid empty GFF3
    r = run("merge_interproscan.py", "--tsv", t3, "--gff", g3, "--out-tsv", ot, "--out-gff", og)
    assert r.returncode == 0, r.stderr
    assert ot.read_text() == "" and og.read_text() == "##gff-version 3\n"


def test_edta_raw_check(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "genome.fa.mod.LTR.raw.fa").write_text(">a\nACGT\n>b\nAC\n")
    (raw / "genome.fa.mod.LINE.raw.fa").write_text("")
    (raw / "genome.fa.mod.RM2.fa").write_text(">r\nAAAA\n")
    out = tmp_path / "o.tsv"
    r = run("edta_raw_check.py", "--raw-dir", raw, "--out", out)
    assert r.returncode == 0, r.stderr
    rows = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(out)}
    assert rows["LTR"][2:] == ["2", "6", "ok"] and rows["LINE"][4] == "empty_WARNING"
    assert rows["SINE"][4] == "missing" and rows["RepeatModeler"][4] == "ok"     # SINE may be empty: no warning
    assert "LINE" in r.stderr and "RepeatModeler" not in r.stderr


def test_contamination_summary(tmp_path):
    gff = ""
    for seq, n in (("chr1", 4), ("bact1", 4)):
        for i in range(1, n + 1):
            g = f"{seq}g{i}"
            gff += (f"{seq}\tx\tgene\t{i * 100}\t{i * 100 + 50}\t.\t+\t.\tID={g}\n"
                    f"{seq}\tx\tmRNA\t{i * 100}\t{i * 100 + 50}\t.\t+\t.\tID={g}.1;Parent={g}\n")
    (tmp_path / "f.gff3").write_text(gff)
    (tmp_path / "g.fa").write_text(">chr1 plant\n" + "AT" * 500 + "\n>bact1\n" + "GCGCA" * 200 + "\n>empty\nACGT\n")
    (tmp_path / "p.ump").write_text(">Consistent_Full\nchr1g1.1\nchr1g2.1\n>Contamination_Full\nbact1g1.1\nbact1g2.1\n"
                                    "bact1g3.1\n>Contamination_Partial\nchr1g4.1\n>Unknown\nbact1g4.1\n")
    out = tmp_path / "o.tsv"
    r = run("contamination_summary.py", "--ump", tmp_path / "p.ump", "--gff", tmp_path / "f.gff3",
            "--genome", tmp_path / "g.fa", "--out", out)
    assert r.returncode == 0, r.stderr
    rows = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(out) if not l.startswith("#")}
    assert rows["bact1"][2:] == ["80.0", "4", "3", "75.0", "4000.0", "yes"]      # GC 80%, 3 of 4 contaminants
    assert rows["chr1"][4:6] == ["1", "25.0"] and rows["chr1"][-1] == "no"
    assert "empty" not in rows                                                   # no genes: not listed
    assert open(out).read().splitlines()[2].startswith("bact1")                  # suspected first


def test_busco_refine_change(tmp_path):
    hdr = "# BUSCO\n# Busco id\tStatus\tSequence\n"
    (tmp_path / "e.tsv").write_text(hdr + "b1\tComplete\tevm.model.1\nb2\tComplete\tevm.model.2\nb3\tMissing\n"
                                          "b4\tDuplicated\tevm.model.4\nb4\tDuplicated\tevm.model.5\n")
    (tmp_path / "r.tsv").write_text(hdr + "b1\tFragmented\tEviAnn.v1.t1\nb2\tComplete\tevm.model.2\n"
                                          "b3\tComplete\tEviAnn.v3.t1\nb4\tComplete\tevm.model.4\n")
    (tmp_path / "e.gff3").write_text("".join(f"c\tEVM\tmRNA\t1\t9\t.\t+\t.\tID=evm.model.{i};Parent=evm.TU.{i}\n"
                                             for i in (1, 2, 4, 5)))
    (tmp_path / "r.gff3").write_text("c\tx\tmRNA\t1\t9\t.\t+\t.\tID=EviAnn.v1.t1;Parent=EviAnn.v1\n"
                                     "c\tx\tmRNA\t1\t9\t.\t+\t.\tID=EviAnn.v3.t1;Parent=EviAnn.v3\n"
                                     "c\tx\tmRNA\t1\t9\t.\t+\t.\tID=evm.model.2;Parent=evm.TU.2\n")
    (tmp_path / "d.tsv").write_text("# x\nlocus\tseqid\tstart\tend\tstrand\tevm_genes\teviann_genes\trule\taction\n"
                                    "L1\tc\t1\t9\t+\tevm.TU.1\tv1\tR3\treplace_with_eviann\n"
                                    "L2\tc\t1\t9\t+\tevm.TU.2\tv2\tR1\tmerge_utr+2_isoforms\n"
                                    "L3\tc\t1\t9\t+\t-\tv3\tR2\tadd_eviann\n")
    out = tmp_path / "o.tsv"
    r = run("busco_refine_change.py", "--pair", f"lin={tmp_path / 'e.tsv'},{tmp_path / 'r.tsv'}",
            "--evm-gff", tmp_path / "e.gff3", "--refine-gff", tmp_path / "r.gff3", "--decisions", tmp_path / "d.tsv",
            "--out", out)
    assert r.returncode == 0, r.stderr
    rows = [l.rstrip("\n").split("\t") for l in open(out)][1:]
    assert rows == [["lin", "lost", "R3", "replace_with_eviann", "1"], ["lin", "gained", "R2", "add_eviann", "1"]]


@pytest.mark.skipif(not __import__("shutil").which("samtools"), reason="needs samtools")
def test_infer_strandness(tmp_path):
    # chr1: intron 101-200 with GT..AG (+ strand transcript); chr2: intron 101-200 with CT..AC (- strand transcript)
    s1 = "A" * 100 + "GT" + "C" * 96 + "AG" + "A" * 100
    s2 = "A" * 100 + "CT" + "C" * 96 + "AC" + "A" * 100
    (tmp_path / "g.fa").write_text(f">chr1\n{s1}\n>chr2\n{s2}\n")
    hdr = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:300\n@SQ\tSN:chr2\tLN:300\n"

    def sam(sense_frac, n=400):
        rows = []
        for k in range(n):
            chrom = "chr1" if k % 2 else "chr2"
            tx_plus = chrom == "chr1"
            sense = k < sense_frac * n
            r1_plus = tx_plus if sense else not tx_plus
            if k % 4 < 2:      # read 1
                flag = 64 + 1 + (0 if r1_plus else 16)
            else:              # read 2 aligned on the opposite strand of read 1
                flag = 128 + 1 + (16 if r1_plus else 0)
            rows.append(f"r{k}\t{flag}\t{chrom}\t91\t60\t10M100N10M\t*\t0\t0\t{'A' * 20}\t{'I' * 20}")
        return hdr + "\n".join(rows) + "\n"

    for frac, want in ((1.0, "FR"), (0.0, "RF"), (0.5, "unstranded")):
        (tmp_path / "a.sam").write_text(sam(frac))
        subprocess.run(["samtools", "view", "-b", "-o", str(tmp_path / "a.bam"), str(tmp_path / "a.sam")], check=True)
        out = tmp_path / "o.tsv"
        r = run("infer_strandness.py", "--bam", tmp_path / "a.bam", "--genome", tmp_path / "g.fa", "--sample", "s",
                "--declared", "RF", "--out", out)
        assert r.returncode == 0, r.stderr
        f = open(out).read().splitlines()[1].split("\t")
        assert f[3] == want and f[5] == ("yes" if want == "RF" else "no"), (frac, f)
