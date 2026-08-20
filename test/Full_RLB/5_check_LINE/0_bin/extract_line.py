#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Extract the sequences whose normalized class is LINE from the RLB merged library, grouped by source.

Usage: extract_line.py <merged.fa> <out.fa> <out.tsv>

Headers look like:
  >EDTA_Unverified_TE_00001234#LINE/L1
  >Repbase_L1-1_DR#LINE/L1
  >Dfam_DF000000123#LINE/L2 @Danio_rerio  [S:] ...
The two public libraries carry no diagnostic tag; a Dfam header carries a
space-separated annotation tail after the label.

★ The only difference from extract_sine.py is TARGET_CLASS. The test is a
  case-sensitive whole-string equality, so PLE (Penelope) and Retroposon -- both of
  which are classes in their own right under this taxonomy -- are never pulled in
  (measured PLE: 48 entries in the zebrafish merged library / 5 in maize / 1 in rice;
  Retroposon: 26 in rice / 5 in zebrafish / 3 in Arabidopsis).
  This is the same convention as the SINE version: keep only entries whose class is
  strictly equal to the target value.
"""
import sys

TARGET_CLASS = "LINE"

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
            if cls != TARGET_CLASS:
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
    print("OK: %d entries in the merged library, %s extracted: %d" % (total, TARGET_CLASS, len(kept)))
    for src in SOURCES:
        if src in by_src:
            n, bp = by_src[src]
            print("  %-8s n=%-4d bp=%d" % (src, n, bp))


if __name__ == "__main__":
    main()
