#!/usr/bin/env python3
"""Sequences and bases of EDTA's raw libraries per method (genome.fa.mod.EDTA.raw/*.raw.fa, RM2.fa), with a
warning for LINE / RepeatModeler (RM2) when they are empty: that usually means the Dfam FamDB lacks the consensus
component files (RepeatClassifier then fails without stopping EDTA). SINE can legitimately be empty.

  edta_raw_check.py --raw-dir <EDTA>/genome.fa.mod.EDTA.raw --out edta_raw_library.tsv
"""
import argparse
import os
import sys

PARTS = [("LTR", "genome.fa.mod.LTR.raw.fa"), ("SINE", "genome.fa.mod.SINE.raw.fa"),
         ("LINE", "genome.fa.mod.LINE.raw.fa"), ("TIR", "genome.fa.mod.TIR.intact.raw.fa"),
         ("Helitron", "genome.fa.mod.Helitron.intact.raw.fa"), ("RepeatModeler", "genome.fa.mod.RM2.fa")]
MUST = {"LINE", "RepeatModeler"}


def fasta_size(path):
    n = bp = 0
    if os.path.exists(path):
        for line in open(path):
            if line.startswith(">"):
                n += 1
            else:
                bp += len(line.strip())
    return n, bp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    empty = []
    with open(a.out, "w") as out:
        out.write("method\tfile\tsequences\tbp\tstatus\n")
        for name, f in PARTS:
            p = os.path.join(a.raw_dir, f)
            n, bp = fasta_size(p)
            status = "missing" if not os.path.exists(p) else ("empty" if n == 0 else "ok")
            if status != "ok" and name in MUST:
                empty.append(name)
                status += "_WARNING"
            out.write(f"{name}\t{f}\t{n}\t{bp}\t{status}\n")
    if empty:
        print(f"WARNING: EDTA raw library empty for {', '.join(empty)}: check that repeat.dfam_dir holds the Dfam "
              "consensus component files (dfam40.curated.consensus.0.h5, dfam40.uncurated.consensus.0.h5)", file=sys.stderr)


if __name__ == "__main__":
    main()
