"""CDS phases: the start phase of 5'-incomplete models is kept (I-15: refine and rename recomputed every
transcript from phase 0, which shifted the reading frame of 5'-incomplete EVM models)."""
import os
import subprocess
import sys

from gff_models import cds_phases, start_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "workflow", "scripts")


def test_cds_phases_by_hand():
    # plus strand, start phase 2, segment lengths 10, 7, 9:
    # seg1 skips 2 -> 8 coding bases -> next codon needs 1 more base: phase 1; seg2: 7 - 1 = 6 -> phase 0
    cds = [(101, 110), (201, 207), (301, 309)]
    assert [cds_phases(cds, "+", 2)[c] for c in cds] == [2, 1, 0]
    assert [cds_phases(cds, "+", 0)[c] for c in cds] == [0, 2, 1]
    # minus strand: transcription starts at the last segment (lengths 9, 7, 10): 9 - 2 = 7 -> phase 2; 7 - 2 = 5 -> 1
    assert [cds_phases(cds, "-", 2)[c] for c in reversed(cds)] == [2, 2, 1]
    f = lambda s, e, p: ["c1", "x", "CDS", str(s), str(e), ".", "-", str(p), "."]
    assert start_phase([f(101, 110, 0), f(301, 309, 2)], "-") == 2          # 5' end = highest coordinate
    assert start_phase([f(101, 110, 1), f(301, 309, 0)], "+") == 1
    assert start_phase([f(101, 110, ".")], "+") == 0


def model(gid, strand, cds, p0, src="EVM"):
    ph = cds_phases(cds, strand, p0)
    rows = [f"c1\t{src}\tgene\t{cds[0][0]}\t{cds[-1][1]}\t.\t{strand}\t.\tID={gid}",
            f"c1\t{src}\tmRNA\t{cds[0][0]}\t{cds[-1][1]}\t.\t{strand}\t.\tID={gid}.t1;Parent={gid}"]
    rows += [f"c1\t{src}\texon\t{s}\t{e}\t.\t{strand}\t.\tParent={gid}.t1" for s, e in cds]
    rows += [f"c1\t{src}\tCDS\t{s}\t{e}\t.\t{strand}\t{ph[(s, e)]}\tParent={gid}.t1" for s, e in cds]
    return "\n".join(rows) + "\n", [ph[c] for c in cds]


def cds_phase_out(path):
    return [int(l.split("\t")[7]) for l in open(path) if "\tCDS\t" in l]


def test_rename_keeps_start_phase(tmp_path):
    gff, want = model("g1", "-", [(1001, 1100), (1201, 1290), (1401, 1450)], 2)
    (tmp_path / "c.gff3").write_text(gff)
    (tmp_path / "l.gff3").write_text("")
    (tmp_path / "m.tsv").write_text("new_id\toriginal_id\nc1\tChr1\n")
    r = subprocess.run([sys.executable, os.path.join(SCRIPTS, "rename_genes.py"), "--coding", str(tmp_path / "c.gff3"),
                        "--lncrna", str(tmp_path / "l.gff3"), "--seqid-map", str(tmp_path / "m.tsv"),
                        "--prefix", "Mol", "--out-coding", str(tmp_path / "o.gff3"),
                        "--out-lncrna", str(tmp_path / "ol.gff3"), "--out-map", str(tmp_path / "ids.tsv")],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert cds_phase_out(tmp_path / "o.gff3") == want and want[-1] == 2      # 5' CDS (minus strand) keeps phase 2


def test_refine_keeps_start_phase(tmp_path):
    gff, want = model("e1", "+", [(1001, 1100), (1201, 1290), (1401, 1450)], 1)
    (tmp_path / "evm.gff3").write_text(gff)
    (tmp_path / "evi.gff3").write_text("")
    (tmp_path / "g.fa").write_text(">c1\n" + "C" * 3000 + "\n")
    for n in ("st.gtf", "mp.gff3", "te.gff3"):
        (tmp_path / n).write_text("")
    (tmp_path / "lr.tsv").write_text("seqid\tstart\tend\tintrons\n")
    p = lambda n: str(tmp_path / n)
    r = subprocess.run([sys.executable, os.path.join(SCRIPTS, "refine.py"), "--evm", p("evm.gff3"),
                        "--eviann", p("evi.gff3"), "--genome", p("g.fa"), "--stringtie", p("st.gtf"),
                        "--proteins", p("mp.gff3"), "--te-gff", p("te.gff3"), "--lr-chains", p("lr.tsv"),
                        "--out", p("out.gff3"), "--decisions", p("dec.tsv")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert cds_phase_out(tmp_path / "out.gff3") == want == [1, 0, 0]        # EVM-only gene (R5): frame kept
