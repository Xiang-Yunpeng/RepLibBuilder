#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verification of the three SI ablation figures S7 / S8 / S10: pull the height
of every bar (every segment) out of the figures and compare them one by one
against numbers re-read independently from the source TSVs, requiring diff = 0.

"Independently" means: this script re-parses the source files with csv itself
(it does not call the read functions of the plotting modules), and the bucket
assignment rules for S10's pairs.tsv are re-implemented here as well.

It also prints, for each figure, the number of species / bars per species /
which library each bar is / what metric is plotted, and lists the Perfect
counts for the five species x four variants of S7 verbatim (to confirm the new
redo_flynn set is being used).

To reproduce: python verify_si_figs.py
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_si_S7 as F7
import make_si_S8 as F8
import make_si_S10 as F10

import matplotlib.pyplot as plt

WORK = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
        "/test/Model_Organism/Work/2_eval")
SPECIES = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
           "Oryza_sativa", "Zea_mays"]
VARIANTS = ["repair_cluster", "repair_nocluster",
            "norepair_cluster", "norepair_nocluster"]
CATEGORIES = ["Perfect", "Good", "Present", "Not_found"]
METRICS = ["Sensitivity", "Precision", "F1"]
BUCKETS = ["L1_perfect", "L2_near_perfect", "L3b_super_unattempted",
           "L3a_super_mismatch", "L4_misclass", "L5a_unclassified"]
UNK = {"", "unknown", "unclassified", "unspecified", "na", "none"}
TOL = 1e-9

# source data paths (S7 must be the new redo_flynn set)
P_A = WORK + "/1_evalA/redo_flynn/2_score/%s/dimA_long.tsv"
P_B = WORK + "/2_evalB/1_data/%s/evalB_baselevel_summary.tsv"
P_C = WORK + "/3_evalC/2_classify/%s/80/%s.pairs.tsv"


def read_A(sp):
    d = {}
    with open(P_A % sp) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d.setdefault(r["library"], {})[r["category"]] = int(r["count"])
    return d


def read_B(sp):
    with open(P_B % sp) as fh:
        return {r["library"]: r for r in csv.DictReader(fh, delimiter="\t")}


def read_C(sp, variant):
    """Independent re-implementation of evalC's bucket counting: exclude
    L5b_gold_unjudgeable, and split the legacy coarse label L3_superfam into
    3b/3a depending on whether test_super/gold_super is Unknown."""
    counts = {b: 0 for b in BUCKETS}
    with open(P_C % (sp, variant)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            b = r["bucket"]
            if b == "L5b_gold_unjudgeable":
                continue
            if b == "L3_superfam":
                unk = (r["test_super"].strip().lower() in UNK
                       or r["gold_super"].strip().lower() in UNK)
                b = "L3b_super_unattempted" if unk else "L3a_super_mismatch"
            if b in counts:
                counts[b] += 1
    return counts


def heights(ax, n_series, n_bars):
    h = [p.get_height() for p in ax.patches]
    if len(h) != n_series * n_bars:
        raise SystemExit("ERROR: bar segment count %d != %d" % (len(h), n_series * n_bars))
    return [h[i * n_bars:(i + 1) * n_bars] for i in range(n_series)]


def compare(tag, got, exp, bad):
    for a, b in zip(got, exp):
        for x, y in zip(a, b):
            if abs(float(x) - float(y)) > TOL:
                bad.append("%s: figure %s vs source %s" % (tag, x, y))
    return bad


def check_S7(bad):
    fig = F7.draw(None)
    axs = [a for a in fig.axes]
    xt = [t.get_text() for t in axs[0].get_xticklabels()]
    print("\nS7  BM_RM2 ablation  metric = gold families counted by recovery tier")
    print("  %d species; %d bars per species (%s); %d stacked segments each (%s)"
          % (len(axs), len(xt), ", ".join(xt), len(CATEGORIES),
             ", ".join(CATEGORIES)))
    print("  total bar segments = %d" % sum(len(a.patches) for a in axs))
    perfect = []
    for ax, sp in zip(axs, SPECIES):
        d = read_A(sp)
        exp = [[d[l][c] for l in VARIANTS] for c in CATEGORIES]
        compare("S7/" + sp, heights(ax, len(CATEGORIES), len(VARIANTS)), exp, bad)
        perfect.append((sp, [d[l]["Perfect"] for l in VARIANTS]))
    plt.close(fig)
    print("  Perfect counts (full / rep / clu / raw), source = redo_flynn/2_score:")
    for sp, v in perfect:
        print("    %-26s %s" % (sp, " / ".join(str(x) for x in v)))
    return len(axs) * len(CATEGORIES) * len(VARIANTS)


def check_S8(bad):
    fig = F8.draw(None)
    axs = [a for a in fig.axes]
    xt = [t.get_text() for t in axs[0].get_xticklabels()]
    print("\nS8  BM_EDTA ablation  metric = base-level Sensitivity / Precision / F1")
    print("  %d species; %d groups per species (%s) x %d variants = %d bars"
          % (len(axs), len(xt), ", ".join(xt), len(VARIANTS),
             len(xt) * len(VARIANTS)))
    print("  total bars = %d" % sum(len(a.patches) for a in axs))
    for ax, sp in zip(axs, SPECIES):
        d = read_B(sp)
        exp = [[float(d[l][m]) for m in METRICS] for l in VARIANTS]
        compare("S8/" + sp, heights(ax, len(VARIANTS), len(METRICS)), exp, bad)
    plt.close(fig)
    return len(axs) * len(VARIANTS) * len(METRICS)


def check_S10(bad):
    fig = F10.draw(None)
    axs = [a for a in fig.axes]
    xt = [t.get_text() for t in axs[0].get_xticklabels()]
    print("\nS10 BM_RLB ablation  metric = matched gold families counted by classification outcome")
    print("  %d species; %d bars per species (%s); %d stacked segments each"
          % (len(axs), len(xt), ", ".join(xt), len(BUCKETS)))
    print("  total bar segments = %d" % sum(len(a.patches) for a in axs))
    for ax, sp in zip(axs, SPECIES):
        per = {v: read_C(sp, v) for v in VARIANTS}
        exp = [[per[v][b] for v in VARIANTS] for b in BUCKETS]
        compare("S10/" + sp, heights(ax, len(BUCKETS), len(VARIANTS)), exp, bad)
    plt.close(fig)
    return len(axs) * len(BUCKETS) * len(VARIANTS)


def main():
    bad = []
    n = check_S7(bad) + check_S8(bad) + check_S10(bad)
    print("\n%d bar-height values compared in total" % n)
    if bad:
        for b in bad:
            print("  MISMATCH! " + b)
        print("Result: %d mismatches" % len(bad))
        return 1
    print("Result: all passed (diff = 0)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
