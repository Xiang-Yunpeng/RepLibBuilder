#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Test whether HiTE's SINE mislabelling is concentrated in the TIR module.

Usage: hite_module_test.py <hite_by_module.tsv> <out.txt>

2x2 table: (entry produced by the TIR module / by the Non_LTR module) x (falls in C_mislabeled or not),
two-sided Fisher exact test. Only data from evaluable species are used.
* The sample size is small (11 entries for TIR in total), so the p value should be read only as an
order of magnitude and cannot count as an independent replication.
"""
import sys
from collections import defaultdict

from scipy.stats import fisher_exact


def main():
    src, out = sys.argv[1], sys.argv[2]
    rows = []
    with open(src) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(head, line.rstrip("\n").split("\t"))))

    per_sp = defaultdict(lambda: defaultdict(int))
    tot = defaultdict(int)
    for r in rows:
        grp = "TIR" if r["module"] == "TIR" else "Non_LTR"
        c = int(r["n_C_mislabeled"])
        n = int(r["n"])
        per_sp[r["species"]][grp + "_C"] += c
        per_sp[r["species"]][grp + "_n"] += n
        tot[grp + "_C"] += c
        tot[grp + "_n"] += n

    lines = []
    lines.append("HiTE SINE entries split by the module that produced them, to see whether C_mislabeled is concentrated in TIR")
    lines.append("")
    lines.append("%-14s %-24s %s" % ("Species", "TIR module C/n", "Non_LTR module C/n"))
    for sp in sorted(per_sp):
        d = per_sp[sp]
        lines.append("%-14s %-24s %d/%d" % (
            sp, "%d/%d" % (d["TIR_C"], d["TIR_n"]), d["Non_LTR_C"], d["Non_LTR_n"]))
    lines.append("%-14s %-24s %d/%d" % (
        "Total", "%d/%d" % (tot["TIR_C"], tot["TIR_n"]), tot["Non_LTR_C"], tot["Non_LTR_n"]))

    table = [[tot["TIR_C"], tot["TIR_n"] - tot["TIR_C"]],
             [tot["Non_LTR_C"], tot["Non_LTR_n"] - tot["Non_LTR_C"]]]
    odds, p = fisher_exact(table)
    lines.append("")
    lines.append("2x2 table [[TIR C, TIR non-C], [Non_LTR C, Non_LTR non-C]] = %s" % table)
    lines.append("Fisher exact test (two-sided) p = %.3e" % p)
    lines.append("* Across the three species TIR amounts to only %d entries, a small sample; the p value only shows "
                 "that the pattern does not look random, and is not enough to count as an independent replication." % tot["TIR_n"])

    text = "\n".join(lines) + "\n"
    with open(out, "w") as fh:
        fh.write(text)
    print(text, end="")


if __name__ == "__main__":
    main()
