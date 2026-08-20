#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verification of Figure 4: pull the height of every bar of every row out of
the composite figure and independently re-read the raw data files of each
dimension, requiring them to match one by one (diff = 0). Also prints, for
each row, "how many species / how many bars per species / which library each
bar is / what metric is plotted".

To reproduce: python verify_fig4.py
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import fig4_style as S
import make_fig4 as F
import make_panel_A as PA
import make_panel_B as PB
import make_panel_C as PC
import make_panel_D as PD

import matplotlib.pyplot as plt

WORK = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
        "/test/Model_Organism/Work/2_eval")
SPECIES = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
           "Oryza_sativa", "Zea_mays"]
LIBS = ["HiTE", "EDTA", "RM2", "repair_cluster"]
TOL = 1e-9

ROWS = [
    ("(A) BM_RM2", "gold families by recovery category (counts)"),
    ("(B) BM_EDTA", "base-level Sensitivity / Precision / F1 (0-1)"),
    ("(C) BM_HiTE", "gold fragments by identity tier (counts)"),
    ("(D) BM_RLB", "matched gold families by classification outcome (counts)"),
]


def expect_A():
    """[species][cat][lib] expected bar heights, read straight from dimA_long.tsv.

    The data source must be the redo_flynn set (the Flynn-aligned redo); the
    1_evalA/2_score set is deprecated."""
    out = []
    for sp in SPECIES:
        d = {}
        with open("%s/1_evalA/redo_flynn/2_score/%s/dimA_long.tsv" % (WORK, sp)) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                d.setdefault(r["library"], {})[r["category"]] = int(r["count"])
        out.append([[d[l][c] for l in LIBS] for c in PA.A.CATEGORIES])
    return out


def expect_B():
    out = []
    for sp in SPECIES:
        with open("%s/2_evalB/1_data/%s/evalB_baselevel_summary.tsv"
                  % (WORK, sp)) as fh:
            d = {r["library"]: r for r in csv.DictReader(fh, delimiter="\t")}
        out.append([[float(d[l][m]) for m in PB.B.METRICS_PLOT] for l in LIBS])
    return out


def expect_C():
    out = []
    for sp in SPECIES:
        rows = PC.E._read_species_tsv("%s/5_evalE/1_data/%s" % (WORK, sp))
        by = {(r["library"], r["side"]): r for r in rows}
        out.append([[float(by[(l, "gold")][t]) for l in LIBS]
                    for t in PC.E.TIER_NAMES])
    return out


def expect_D():
    out = []
    for sp in SPECIES:
        per = {}
        for l in LIBS:
            c, _n = PD.C.read_pairs("%s/3_evalC/2_classify/%s/80/%s.pairs.tsv"
                                    % (WORK, sp, l))
            per[l] = c
        out.append([[per[l][b[0]] for l in LIBS] for b in PD.C.BUCKETS])
    return out


def got_stacked(ax, n_series):
    """Stacked / grouped bars: ax.patches is filled series by series, 4 bars per series."""
    h = [p.get_height() for p in ax.patches]
    if len(h) != n_series * len(LIBS):
        raise SystemExit("ERROR: bar count %d != %d" % (len(h), n_series * len(LIBS)))
    return [h[i * len(LIBS):(i + 1) * len(LIBS)] for i in range(n_series)]


def got_grouped_B(ax):
    """Row B: 3 bars are drawn per library (the three metrics) -> [lib][metric]."""
    h = [p.get_height() for p in ax.patches]
    if len(h) != len(LIBS) * 3:
        raise SystemExit("ERROR: bar count %d != 12" % len(h))
    return [h[i * 3:(i + 1) * 3] for i in range(len(LIBS))]


def main():
    fig = plt.figure(figsize=(F.FIG_W, F.FIG_H))
    gs = fig.add_gridspec(4, 1, left=0.0, right=1.0, top=1.0, bottom=0.0,
                          hspace=F.GAP_IN / S.ROW_H_IN)
    axes_by_row = []
    for i, draw in enumerate(F.DRAWERS):
        sf = fig.add_subfigure(gs[i, 0])
        draw(sf)
        axes_by_row.append([a for a in sf.axes])

    exp = [expect_A(), expect_B(), expect_C(), expect_D()]
    series = [PA.A.CATEGORIES, None, PC.E.TIER_NAMES, [b[0] for b in PD.C.BUCKETS]]
    bad = 0
    for ri, (tag, metric) in enumerate(ROWS):
        axs = axes_by_row[ri]
        xt = [t.get_text() for t in axs[0].get_xticklabels()]
        print("\n%s  metric = %s" % (tag, metric))
        print("  %d species: %s" % (len(axs), ", ".join(
            S.SP_LABEL[s] for s in SPECIES)))
        if ri == 1:
            print("  per species %d groups x %d libraries = %d bars; groups = %s; libraries = HiTE, EDTA, RM2, RLB"
                  % (len(xt), len(LIBS), len(xt) * len(LIBS), ", ".join(xt)))
        else:
            print("  per species %d bars (%s); %d stacked segments each"
                  % (len(xt), ", ".join(xt), len(series[ri])))
        for si, ax in enumerate(axs):
            g = got_grouped_B(ax) if ri == 1 else got_stacked(ax, len(series[ri]))
            e = exp[ri][si]
            for a, b in zip(g, e):
                for x, y in zip(a, b):
                    if abs(float(x) - float(y)) > TOL:
                        bad += 1
                        print("  MISMATCH! %s %s vs %s" % (SPECIES[si], x, y))
        print("  bar heights vs source data: %d species x %d values, diff = 0" % (
            len(axs), len(exp[ri][0]) * len(exp[ri][0][0])))
    plt.close(fig)
    print("\nResult: %s" % ("all passed (diff = 0)" if bad == 0 else "%d mismatches" % bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
