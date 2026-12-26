#!/usr/bin/env python3
"""Where OMArk's likely contaminants sit: genes of the final annotation per sequence (length, GC, gene density,
contaminant genes), so that contaminating scaffolds (e.g. bacterial ones in an assembly) stand out.

  contamination_summary.py --ump result/proteins.ump --gff final.gff3 --genome genome.fa --out by_sequence.tsv

proteins.ump lists the proteins of each OMArk class; those under >Contamination* are counted per gene (a protein ID is
the gene's transcript, <gene>.<n>). A sequence is flagged suspected when it carries >= --min-genes genes of which
>= --min-fraction are contaminants. Report only: nothing is removed.
"""
import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fastaio import parse_attrs, read_fasta  # noqa: E402


def contaminant_ids(ump):
    ids, inside = set(), False
    for line in open(ump):
        line = line.strip()
        if line.startswith(">"):
            inside = line[1:].lower().startswith("contamination")
        elif line and inside:
            ids.add(line.split()[0])
    return ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ump", required=True)
    ap.add_argument("--gff", required=True, help="final annotation (sequence names as in --genome)")
    ap.add_argument("--genome", required=True)
    ap.add_argument("--min-genes", type=int, default=3)
    ap.add_argument("--min-fraction", type=float, default=0.5)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    bad = contaminant_ids(a.ump)
    gene_seq, tx_gene = {}, {}
    for line in open(a.gff):
        c = line.rstrip("\n").split("\t")
        if len(c) < 9 or line.startswith("#"):
            continue
        at = parse_attrs(c[8])
        if c[2] == "gene":
            gene_seq[at.get("ID")] = c[0]
        elif c[2] in ("mRNA", "transcript"):
            tx_gene[at.get("ID")] = at.get("Parent", "").split(",")[0]
    genes = defaultdict(set)
    contam = defaultdict(set)
    for g, s in gene_seq.items():
        genes[s].add(g)
    for pid in bad:
        g = tx_gene.get(pid, pid.rsplit(".", 1)[0])
        if g in gene_seq:
            contam[gene_seq[g]].add(g)
    rows = []
    for name, seq in read_fasta(a.genome):
        sid = name.split()[0]
        if sid not in genes:
            continue
        s = seq.upper()
        L = len(s)
        acgt = sum(s.count(b) for b in "ACGT")
        gc = 100 * (s.count("G") + s.count("C")) / acgt if acgt else 0.0
        n, k = len(genes[sid]), len(contam[sid])
        sus = n >= a.min_genes and k / n >= a.min_fraction
        rows.append((sid, L, gc, n, k, 1e6 * n / L if L else 0.0, sus))
    rows.sort(key=lambda r: (-r[6], -r[4], -r[3]))
    with open(a.out, "w") as out:
        out.write(f"# contaminant genes (OMArk Contamination*): {sum(r[4] for r in rows)} of {sum(r[3] for r in rows)}; "
                  f"suspected = >= {a.min_genes} genes, >= {a.min_fraction:g} of them contaminants\n")
        out.write("sequence\tlength_bp\tGC_%\tgenes\tcontaminant_genes\tcontaminant_%\tgenes_per_Mb\tsuspected\n")
        for sid, L, gc, n, k, dens, sus in rows:
            out.write(f"{sid}\t{L}\t{gc:.1f}\t{n}\t{k}\t{100 * k / n:.1f}\t{dens:.1f}\t{'yes' if sus else 'no'}\n")
    sus = [r for r in rows if r[6]]
    print(f"{len(bad)} contaminant proteins; {len(sus)} suspected sequences "
          f"({sum(r[1] for r in sus) / 1e6:.1f} Mb, {sum(r[3] for r in sus)} genes)")


if __name__ == "__main__":
    main()
