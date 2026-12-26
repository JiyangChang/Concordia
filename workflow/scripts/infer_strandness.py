#!/usr/bin/env python3
"""Infer the library strandness of a short-read RNA-seq sample from its spliced alignments, without an annotation.

  infer_strandness.py --bam sample.bam --genome genome.fa --sample S --declared RF --out S.strandness.tsv

The transcript strand of a spliced read comes from the splice-site motif of its intron in the genome (GT..AG, GC..AG,
AT..AC on the + strand; their reverse complements on the - strand), independent of how the reads were aligned (with
--rna-strandness, HISAT2's XS tag only repeats the declared strandness). The direction of read 1 (read 2 flipped) is
compared with it: read 1 on the transcript strand -> FR, opposite -> RF, about half -> unstranded.
Uses the first --max-reads primary spliced alignments; needs samtools.
"""
import argparse
import re
import subprocess
from collections import Counter

PLUS = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
MINUS = {("CT", "AC"), ("CT", "GC"), ("GT", "AT")}


def introns(pos, cigar):
    out, p = [], pos
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op == "N":
            out.append((p, p + n - 1))
        if op in "MDN=X":
            p += n
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--declared", default="unstranded")
    ap.add_argument("--max-reads", type=int, default=200000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    reads = []                                   # (seqid, intron, read1 strand)
    p = subprocess.Popen(["samtools", "view", "-F", "0x904", a.bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 6)
        if "N" not in f[5]:
            continue
        flag = int(f[1])
        rev = bool(flag & 16) != bool(flag & 128)  # read 2: its strand is the opposite of read 1's
        ints = introns(int(f[3]), f[5])
        if ints:
            reads.append((f[2], ints[0], "-" if rev else "+"))
        if len(reads) >= a.max_reads:
            break
    p.stdout.close()
    p.terminate()
    p.wait()

    uniq = sorted({(s, i) for s, i, _ in reads})
    motif = {}
    if uniq:
        regions = []
        for s, (b, e) in uniq:
            regions += [f"{s}:{b}-{b + 1}", f"{s}:{e - 1}-{e}"]
        r = subprocess.run(["samtools", "faidx", a.genome, "-r", "/dev/stdin"], input="\n".join(regions) + "\n",
                           capture_output=True, text=True, check=True)
        seqs = [l.strip().upper() for l in r.stdout.splitlines() if not l.startswith(">")]
        for k, key in enumerate(uniq):
            d, ac = seqs[2 * k], seqs[2 * k + 1]
            motif[key] = "+" if (d, ac) in PLUS else "-" if (d, ac) in MINUS else None
    c = Counter()
    for s, i, st in reads:
        m = motif.get((s, i))
        if m:
            c["sense" if st == m else "antisense"] += 1
    n = c["sense"] + c["antisense"]
    frac = c["sense"] / n if n else float("nan")
    if n < 100:
        inferred = "unclear (too few spliced reads)"
    elif frac >= 0.8:
        inferred = "FR"
    elif frac <= 0.2:
        inferred = "RF"
    elif 0.4 <= frac <= 0.6:
        inferred = "unstranded"
    else:
        inferred = "unclear"
    agree = ("yes" if inferred == a.declared else "no") if inferred in ("FR", "RF", "unstranded") else "-"
    with open(a.out, "w") as out:
        out.write("sample\tspliced_reads\tread1_sense_%\tinferred\tdeclared\tagrees\n")
        out.write(f"{a.sample}\t{n}\t{100 * frac:.1f}\t{inferred}\t{a.declared}\t{agree}\n")
    print(f"{a.sample}: read 1 on the transcript strand in {100 * frac:.1f}% of {n} spliced reads -> {inferred} "
          f"(declared {a.declared})")


if __name__ == "__main__":
    main()
