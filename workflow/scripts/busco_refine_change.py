#!/usr/bin/env python3
"""BUSCO change from EVM to refine, broken down by the refinement rule of the locus that caused it.

  busco_refine_change.py --pair <lineage>=<EVM full_table.tsv>,<refine full_table.tsv> [...] \
      --evm-gff EVM.gff3 --refine-gff refined.gff3 --decisions refine_decisions.tsv --out change.tsv

lost   = complete (single or duplicated) in EVM, fragmented / missing after refine: attributed to the locus of the EVM
         gene that carried it;
gained = complete after refine, not in EVM: attributed to the locus of the refined gene that carries it.
"""
import argparse
import csv
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fastaio import parse_attrs  # noqa: E402

COMPLETE = {"Complete", "Duplicated"}


def tx_to_gene(gff):
    m = {}
    for line in open(gff):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 9 and c[2] in ("mRNA", "transcript"):
            at = parse_attrs(c[8])
            m[at.get("ID")] = at.get("Parent", "").split(",")[0]
    return m


def busco_table(path):
    """busco ID -> (status, [sequence IDs])"""
    t = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        st, seq = f[1], (f[2] if len(f) > 2 else "")
        s0, seqs = t.get(f[0], (st, []))
        t[f[0]] = (s0 if s0 in COMPLETE else st, seqs + ([seq] if seq else []))
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair", action="append", required=True, help="lineage=evm_full_table,refine_full_table")
    ap.add_argument("--evm-gff", required=True)
    ap.add_argument("--refine-gff", required=True)
    ap.add_argument("--decisions", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    evm_tx, ref_tx = tx_to_gene(a.evm_gff), tx_to_gene(a.refine_gff)
    locus_of = {}                                 # gene ID (EVM or EviAnn.<id>) -> (rule, action)
    rows = csv.DictReader((l for l in open(a.decisions) if not l.startswith("#")), delimiter="\t")
    for r in rows:
        key = (r["rule"], r["action"].split("+")[0] if r["action"].startswith("merge_utr") else r["action"])
        for g in r["evm_genes"].split(","):
            if g != "-":
                locus_of[g] = key
        for g in r["eviann_genes"].split(","):
            if g != "-":
                locus_of["EviAnn." + g] = key
    with open(a.out, "w") as out:
        out.write("lineage\tchange\trule\taction\tbuscos\n")
        for pair in a.pair:
            lin, files = pair.split("=", 1)
            evm_f, ref_f = files.split(",")
            if not (os.path.exists(evm_f) and os.path.exists(ref_f)):
                continue
            ev, rf = busco_table(evm_f), busco_table(ref_f)
            cnt = Counter()
            for bid, (st, seqs) in ev.items():
                if st in COMPLETE and rf.get(bid, ("Missing", []))[0] not in COMPLETE:
                    key = next((locus_of[evm_tx.get(s, s)] for s in seqs if evm_tx.get(s, s) in locus_of), ("?", "?"))
                    cnt[("lost",) + key] += 1
            for bid, (st, seqs) in rf.items():
                if st in COMPLETE and ev.get(bid, ("Missing", []))[0] not in COMPLETE:
                    key = next((locus_of[ref_tx.get(s, s)] for s in seqs if ref_tx.get(s, s) in locus_of), ("?", "?"))
                    cnt[("gained",) + key] += 1
            for (change, rule, action), n in sorted(cnt.items(), key=lambda t: (t[0][0] != "lost", -t[1])):
                out.write(f"{lin}\t{change}\t{rule}\t{action}\t{n}\n")


if __name__ == "__main__":
    main()
