#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Plotting data for the LINE 2D scatter plot and the six-bucket counts (writes TSVs
only, draws nothing).

Usage:
    python3 make_scatter2d.py [outdir]

Default outdir = the directory this script lives in. Upstream is read-only; nothing
under 5_check_LINE is modified. This script **recomputes no criterion**, it only pulls
columns, renames them and counts. The criteria (LINE_FRAC_CUT=0.50, GOLD_COV_CUT=0.50,
the six-bucket ordering) are all defined in 5_check_LINE/0_bin/classify_line.py, and what
is copied here is the bucket_gold column that script already wrote into coverage.tsv.

Inputs (five species):
    5_check_LINE/<dir>/2_classify/coverage.tsv

Outputs:
    q6_scatter2d.tsv   per-entry data for the 2D scatter, three de novo tools only
        species / source / seq_id / qlen / x_self_frac / y_gold_cov
        / has_gold_hit / bucket
        x_self_frac = line_frac from coverage.tsv  (how much of this sequence is LINE)
        y_gold_cov  = max_gold_cov from coverage.tsv (the largest share of any single true
                      LINE that it covers)
        bucket      = bucket_gold from coverage.tsv

    q7_buckets6.tsv    long table of six-bucket counts, all five sources kept (filter at
                       plotting time)
        species / source / bucket / n / frac
        denominator of frac = the total number of sequences for that (species, source)

Note: for rows with n_gold_line_hits == 0, the max_gold_cov in coverage.tsv is a
**default 0.0, not a real value** (such an entry hit no gold-standard LINE at all). This
script writes y_gold_cov as NA for those rows and sets has_gold_hit=NO, so they are not
plotted as points sitting at "y = 0". They have to be handled as a separate category.
"""
import os
import sys
from collections import Counter

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"
LINE = BASE + "/5_check_LINE"

SPECIES = [
    ("Arabidopsis", "1_Arabidopsis"),
    ("Rice", "2_Rice"),
    ("Zebrafish", "3_Zebrafish"),
    ("Corn", "4_Corn"),
    ("Fruitfly", "5_Fruitfly"),
]

# The evaluation figure shows the three de novo tools only (decided by the user; the
# curated public libraries are not plotted)
DENOVO = ["HiTE", "EDTA", "RM2"]
# q7 keeps every source: they are needed in their reference role (denominators / length
# reference band)
ALL_SOURCES = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]
# Bucket order follows buckets_gold in classify_line.py
BUCKETS6 = ["A_true_LINE", "E_truncated", "B1_chimeric", "B2_overextended",
            "C_mislabeled", "D_unresolved"]


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append(dict(zip(head, f)))
    return rows


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(outdir, exist_ok=True)

    scatter = []
    counts = []
    n_nohit = 0

    for sp, d in SPECIES:
        cov = read_tsv(os.path.join(LINE, d, "2_classify", "coverage.tsv"))

        for r in cov:
            if r["source"] not in DENOVO:
                continue
            has_hit = int(r["n_gold_line_hits"]) > 0
            if not has_hit:
                n_nohit += 1
            scatter.append([
                sp,
                r["source"],
                r["seq_id"],
                r["qlen"],
                r["line_frac"],
                r["max_gold_cov"] if has_hit else "NA",
                "YES" if has_hit else "NO",
                r["bucket_gold"],
            ])

        per = {s: Counter() for s in ALL_SOURCES}
        tot = Counter()
        for r in cov:
            per[r["source"]][r["bucket_gold"]] += 1
            tot[r["source"]] += 1
        for s in ALL_SOURCES:
            for b in BUCKETS6:
                n = per[s][b]
                frac = n / tot[s] if tot[s] else 0.0
                counts.append([sp, s, b, str(n), "%.4f" % frac])

    p6 = os.path.join(outdir, "q6_scatter2d.tsv")
    with open(p6, "w") as fh:
        fh.write("species\tsource\tseq_id\tqlen\tx_self_frac\ty_gold_cov"
                 "\thas_gold_hit\tbucket\n")
        for row in scatter:
            fh.write("\t".join(row) + "\n")
    print("OK: q6_scatter2d.tsv  %d rows (of which has_gold_hit=NO %d rows, y written as NA)"
          % (len(scatter), n_nohit))

    p7 = os.path.join(outdir, "q7_buckets6.tsv")
    with open(p7, "w") as fh:
        fh.write("species\tsource\tbucket\tn\tfrac\n")
        for row in counts:
            fh.write("\t".join(row) + "\n")
    print("OK: q7_buckets6.tsv   %d rows (%d species x %d sources x %d buckets)"
          % (len(counts), len(SPECIES), len(ALL_SOURCES), len(BUCKETS6)))


if __name__ == "__main__":
    main()
