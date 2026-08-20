#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SI Figure S10: the RLB 2x2 ablation for BM_RLB (dimension C) -- 5 species x
4 variants.

Row (D) of main-text Figure 4 shows the core comparison (HiTE/EDTA/RM2/RLB);
this figure replaces those with RLB's four 2x2 variants full / rep / clu / raw,
using the same composition / counts convention as row (D) (bar height = the
number of judgeable matched gold-standard families for that library, segments =
the 6 classification-outcome buckets).

Data source: 3_evalC/2_classify/<species>/80/<variant>.pairs.tsv (tier 80)
Reading reuses read_pairs / BUCKETS / VARIANT_SETS["ablation"] / text_color /
strict_guard from 3_evalC/evalC_composition_all_species.py;
the layout reuses 9_main_figure/fig4_style.py.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")

WORK = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
        "/test/Model_Organism/Work/2_eval")
EVALC = os.path.join(WORK, "3_evalC")
CLASSIFY_ROOT = os.path.join(EVALC, "2_classify")
MAIN = os.path.join(WORK, "9_main_figure")
TIER = "80"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "FigS10_BM_RLB_ablation.pdf")

LABEL_MIN_FRAC = 4.5           # same as make_panel_D.py: segments <4.5% cannot fit a 5 pt number

sys.path.insert(0, EVALC)
import evalC_composition_all_species as C    # noqa: E402
sys.path.insert(0, MAIN)
import fig4_style as S                       # noqa: E402

S.apply_rc()
import numpy as np                           # noqa: E402
import matplotlib.pyplot as plt              # noqa: E402


def draw(host=None):
    tools = list(C.VARIANT_SETS["ablation"]["tools"])
    display = C.VARIANT_SETS["ablation"]["display"]
    species = [sp for sp in C.SP_LABEL
               if os.path.isdir(os.path.join(CLASSIFY_ROOT, sp, TIER))]
    if len(species) != 5:
        raise SystemExit("ERROR: expected 5 species, got %d" % len(species))
    C.strict_guard(CLASSIFY_ROOT, TIER, species, tools,
                   "{t}.pairs.tsv", display, True)

    fig, axes = S.new_row(len(species), bottom=0.20, host=host)
    x = np.arange(len(tools))
    for ax, sp in zip(axes, species):
        vals = {b[0]: [] for b in C.BUCKETS}
        totals = []
        for t in tools:
            c, nj = C.read_pairs(os.path.join(CLASSIFY_ROOT, sp, TIER,
                                              "%s.pairs.tsv" % t))
            totals.append(nj)
            for b, _lab, _col in C.BUCKETS:
                vals[b].append(c[b])
        bottom = np.zeros(len(tools))
        for b, lab, col in C.BUCKETS:
            v = np.array(vals[b], float)
            ax.bar(x, v, bottom=bottom, color=col, width=0.74,
                   label=lab, edgecolor="none", zorder=3)
            tc = C.text_color(col)
            for xi, vi, bi, tot in zip(x, v, bottom, totals):
                if vi <= 0 or not tot:
                    continue
                if 100.0 * vi / tot >= LABEL_MIN_FRAC:
                    ax.text(xi, bi + vi / 2.0, "{:,}".format(int(round(vi))),
                            ha="center", va="center", fontsize=S.FS_INBAR,
                            color=tc, zorder=4)
            bottom += v
        ax.set_ylim(0, (bottom.max() * 1.10) if bottom.max() else 1.0)
        ax.set_xticks(x)
        ax.set_xticklabels([display.get(t, t) for t in tools])
        ax.yaxis.set_major_formatter(plt.FuncFormatter(S.intfmt))
        ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5, integer=True))
        S.tidy(ax)
        S.sp_title(ax, sp)

    axes[0].set_ylabel("Matched gold families\n(judgeable)",
                       fontsize=S.FS_YLABEL, labelpad=2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="lower center", ncol=3,
               bbox_to_anchor=(0.52, 0.004), fontsize=S.FS_LEGEND,
               columnspacing=1.3, handlelength=1.1, handleheight=1.1,
               handletextpad=0.5, frameon=False)
    S.row_tag(fig, "BM_RLB  (RLB ablation)")
    return fig


def main():
    S.save(draw(None), OUT)


if __name__ == "__main__":
    main()
