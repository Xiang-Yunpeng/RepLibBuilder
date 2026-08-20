#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Plotting data for the SINE 2-D scatter plot + the six-bucket counts (emits TSV only, draws nothing).

Usage:
    python3 make_scatter2d_sine.py [outdir]

outdir defaults to the directory containing this script. Upstream is read-only; no file under
4_SINE_multispecies is modified.
This script **recomputes no criterion whatsoever**; it only selects columns, renames them and
counts. All the criteria (SINE_FRAC_CUT=0.50, GOLD_COV_CUT=0.50, the order of the six buckets)
are set by 2_check_SINE/2_classify/classify_sine.py (the five-species 0_bin/classify_sine.py is a
symlink to it), and what is copied here is the bucket_gold column that script has already written
into coverage.tsv.

Inputs (five species):
    4_SINE_multispecies/<dir>/2_classify/coverage.tsv

Outputs (the column structure is exactly the same as q6/q7 in 6_plot_LINE/0_data, with line
      simply replaced by sine, so that both figures can share one and the same plotting code):
    p9_scatter2d_sine.tsv   per-entry data for the 2-D scatter, restricted to the three de novo tools
        species / source / seq_id / qlen / x_self_frac / y_gold_cov
        / has_gold_hit / bucket
        x_self_frac = sine_frac from coverage.tsv     (how much of this sequence is SINE)
        y_gold_cov  = max_gold_cov from coverage.tsv  (at most how much of some true SINE it covers)
        bucket      = bucket_gold from coverage.tsv

    p10_buckets6_sine.tsv   six-bucket count long table, all five sources kept (filter as needed when plotting)
        species / source / bucket / n / frac
        the denominator of frac = the total number of sequences for that (species, source)

Note 1: on rows with n_gold_sine_hits == 0, the max_gold_cov in coverage.tsv is a **default 0.0,
not a true value** (such a sequence hits no gold-standard SINE at all). This script writes
y_gold_cov as NA on those rows and sets has_gold_hit=NO, so that they are not taken for points
with "y = 0" and drawn into the scatter. They must be kept as a category of their own.

Note 2: only three species reach the table on the SINE side, unlike the five on the LINE side.
The gold-standard libraries of maize and fruit fly contain 0 entries with class SINE, so the guard
in classify_sine.py aborts (exit code 1, no coverage.tsv produced); this script therefore skips
them and reports so on stdout -- that is "non-evaluable", not "a count of zero", and must never be
filled in as all-zero rows.

Note 3: in the SINE query sets of Arabidopsis and rice, both EDTA and RM2 have 0 entries (neither
tool produced any sequence labelled SINE in those two species). To keep p10's row structure
identical to q7 on the LINE side (a row for every species x five sources x six buckets), those
(species, source) combinations still emit six zero-valued rows, but their frac values sum to 0
rather than 1. Filter on whether the sum of n for that (species, source) is 0 before plotting.
"""
import os
import sys
from collections import Counter

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"
SINE = BASE + "/4_SINE_multispecies"

SPECIES = [
    ("Arabidopsis", "1_Arabidopsis"),
    ("Rice", "2_Rice"),
    ("Zebrafish", "3_Zebrafish"),
    ("Corn", "4_Corn"),
    ("Fruitfly", "5_Fruitfly"),
]

# The evaluation figure plots only the three de novo tools (decided by the user; the curated
# public libraries are not plotted)
DENOVO = ["HiTE", "EDTA", "RM2"]
# p10 keeps every source: they are needed in their reference role (denominators / length reference band)
ALL_SOURCES = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]
# The order of the six buckets follows buckets_gold in classify_sine.py
BUCKETS6 = ["A_true_SINE", "E_truncated", "B1_chimeric", "B2_overextended",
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
    skipped = []
    empty = []

    for sp, d in SPECIES:
        path = os.path.join(SINE, d, "2_classify", "coverage.tsv")
        if not os.path.exists(path):
            skipped.append(sp)
            continue
        cov = read_tsv(path)

        for r in cov:
            if r["source"] not in DENOVO:
                continue
            has_hit = int(r["n_gold_sine_hits"]) > 0
            if not has_hit:
                n_nohit += 1
            scatter.append([
                sp,
                r["source"],
                r["seq_id"],
                r["qlen"],
                r["sine_frac"],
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
            if tot[s] == 0:
                empty.append("%s/%s" % (sp, s))
            for b in BUCKETS6:
                n = per[s][b]
                frac = n / tot[s] if tot[s] else 0.0
                counts.append([sp, s, b, str(n), "%.4f" % frac])

    p9 = os.path.join(outdir, "p9_scatter2d_sine.tsv")
    with open(p9, "w") as fh:
        fh.write("species\tsource\tseq_id\tqlen\tx_self_frac\ty_gold_cov"
                 "\thas_gold_hit\tbucket\n")
        for row in scatter:
            fh.write("\t".join(row) + "\n")
    print("OK: p9_scatter2d_sine.tsv  %d rows (of which %d have has_gold_hit=NO, with y written as NA)"
          % (len(scatter), n_nohit))

    p10 = os.path.join(outdir, "p10_buckets6_sine.tsv")
    with open(p10, "w") as fh:
        fh.write("species\tsource\tbucket\tn\tfrac\n")
        for row in counts:
            fh.write("\t".join(row) + "\n")
    n_sp = len(SPECIES) - len(skipped)
    print("OK: p10_buckets6_sine.tsv  %d rows (%d species x %d sources x %d buckets)"
          % (len(counts), n_sp, len(ALL_SOURCES), len(BUCKETS6)))

    if skipped:
        print("NOTE: skipped %d species (no 2_classify/coverage.tsv; 0 gold-standard SINE entries, "
              "aborted by the guard, hence non-evaluable): %s" % (len(skipped), ", ".join(skipped)))
    if empty:
        print("NOTE: the following (species, source) combinations have a SINE query set of 0 entries; "
              "p10 emits six zero-valued rows for them and their frac values sum to 0: %s"
              % ", ".join(empty))


if __name__ == "__main__":
    main()
