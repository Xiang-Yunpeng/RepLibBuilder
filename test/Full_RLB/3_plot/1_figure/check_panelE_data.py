#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Data self-check for panel (E): are the points drawn on the figure and the counts written on
the figure the same batch of numbers?

Usage: check_panelE_data.py <0_data directory>

Five checks:
  1. The six-bucket counts tallied entry by entry from p9 == the counts in p10 (the numbers in the
     legend come from p10, the points come from p9)
  2. For p9 rows with has_gold_hit=NO, y_gold_cov must be NA (it must not be 0)
  3. For has_gold_hit=NO rows, x_self_frac must be 0 throughout (showing that they are doubly
     false points and must not enter the scatter region)
  4. For has_gold_hit=YES rows, y must be a number in 0-1
  5. The buckets are self-consistent with the two 0.50 cutoffs: bucket A must fall in the upper
     right, bucket E in the lower right
Return code 0 = passed.
"""
import os
import sys
from collections import defaultdict

from plot_style import DENOVO_ORDER, BUCKET_ORDER, read_tsv
from plot_panels import PANEL_SPECIES, CUT


def main():
    datadir = sys.argv[1]
    p9 = [r for r in read_tsv(os.path.join(datadir, "p9_scatter2d_sine.tsv"))
          if r["species"] == PANEL_SPECIES and r["source"] in DENOVO_ORDER]
    p10 = [r for r in read_tsv(os.path.join(datadir, "p10_buckets6_sine.tsv"))
           if r["species"] == PANEL_SPECIES and r["source"] in DENOVO_ORDER]

    bad = 0

    c9 = defaultdict(int)
    for r in p9:
        c9[(r["source"], r["bucket"])] += 1
    c10 = {(r["source"], r["bucket"]): int(r["n"]) for r in p10}
    diff = [k for k in c10 if c9[k] != c10[k]]
    bad += len(diff)
    print("1. p9 counts vs p10 counts: %d groups, %d inconsistent %s"
          % (len(c10), len(diff), diff if diff else ""))

    no = [r for r in p9 if r["has_gold_hit"] == "NO"]
    n_bad = sum(1 for r in no if r["y_gold_cov"] != "NA")
    bad += n_bad
    print("2. y must be NA on NO rows: %d rows, %d violations" % (len(no), n_bad))

    n_bad = sum(1 for r in no if float(r["x_self_frac"]) != 0.0)
    bad += n_bad
    print("3. x must be 0 on NO rows: %d rows, %d violations" % (len(no), n_bad))

    yes = [r for r in p9 if r["has_gold_hit"] == "YES"]
    n_bad = sum(1 for r in yes if not 0.0 <= float(r["y_gold_cov"]) <= 1.0)
    bad += n_bad
    print("4. y within 0-1 on YES rows: %d rows, %d violations" % (len(yes), n_bad))

    n_bad = 0
    for r in yes:
        x, y = float(r["x_self_frac"]), float(r["y_gold_cov"])
        if r["bucket"] == "A_true_SINE" and not (x >= CUT and y >= CUT):
            n_bad += 1
        if r["bucket"] == "E_truncated" and not (x >= CUT and y < CUT):
            n_bad += 1
    bad += n_bad
    print("5. bucket A in the upper right / bucket E in the lower right: %d violations" % n_bad)

    tot = defaultdict(int)
    for k, v in c10.items():
        tot[k[1]] += v
    print("Six-bucket totals (the numbers in the legend): %s"
          % "  ".join("%s %d" % (k, tot[k]) for k in BUCKET_ORDER))
    print("%d points in the scatter region / %d points in the off-axis strip / %d in total"
          % (len(yes), len(no), len(p9)))
    print("Conclusion: %s" % ("OK all checks passed" if bad == 0
                              else "ERROR: %d inconsistencies" % bad))
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
