#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Extract the sequences whose normalized class is SINE from the RLB merged library, grouped by source.

Usage: extract_sine.py <merged.fa> <out.fa> <out.tsv>

Headers look like:
  >EDTA_Unverified_TE_00007706#SINE/tRNA-V
  >Repbase_DANA#SINE/tRNA
  >Dfam_DF000002622#SINE/tRNA-V-RTE @Danio_rerio  [S:] ...
The two public-library sources carry no diagnostic tag; Dfam headers additionally carry a
whitespace-separated annotation tail after the label.
"""
import sys

SOURCES = ("Repbase", "Dfam", "HiTE", "EDTA", "RM2")
TAGS = ("Confirmed", "Corrected", "Recovered", "Exempted", "Unverified")


def parse_header(line):
    ident = line[1:].split()[0]
    name, _, label = ident.partition("#")
    cls, _, sup = label.partition("/")
    src = "NA"
    for s in SOURCES:
        if name.startswith(s + "_"):
            src = s
            break
    rest = name[len(src) + 1:] if src != "NA" else name
    tag = "NA"
    for t in TAGS:
        if rest.startswith(t + "_"):
            tag = t
            break
    return ident, src, tag, cls, (sup or "Unknown")


def read_fasta(path):
    ident = None
    buf = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if ident is not None:
                    yield ident, "".join(buf)
                ident = line.rstrip("\n")
                buf = []
            else:
                buf.append(line.strip())
    if ident is not None:
        yield ident, "".join(buf)


def main():
    merged, out_fa, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
    kept = []
    total = 0
    with open(out_fa, "w") as fa:
        for header, seq in read_fasta(merged):
            total += 1
            ident, src, tag, cls, sup = parse_header(header)
            if cls != "SINE":
                continue
            fa.write(">%s\n%s\n" % (ident, seq))
            kept.append((ident, src, tag, cls, sup, len(seq)))

    with open(out_tsv, "w") as tsv:
        tsv.write("seq_id\tsource\tdiag_tag\tclass\tsuperfamily\tlength\n")
        for row in sorted(kept, key=lambda r: (r[1], -r[5])):
            tsv.write("\t".join(str(x) for x in row) + "\n")

    by_src = {}
    for _, src, _, _, _, ln in kept:
        a, b = by_src.get(src, (0, 0))
        by_src[src] = (a + 1, b + ln)
    print("OK: %d entries in the merged library, %d SINE entries extracted" % (total, len(kept)))
    for src in SOURCES:
        if src in by_src:
            n, bp = by_src[src]
            print("  %-8s n=%-4d bp=%d" % (src, n, bp))


if __name__ == "__main__":
    main()
