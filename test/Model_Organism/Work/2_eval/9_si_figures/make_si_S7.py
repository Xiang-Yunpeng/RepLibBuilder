#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SI Figure S7: the RLB 2x2 ablation for BM_RM2 (dimension A) -- a single row
of 5 species x 4 variants.

Row (A) of main-text Figure 4 shows the core comparison (HiTE/EDTA/RM2/RLB);
this figure replaces those with RLB's four 2x2 variants full / rep / clu / raw,
keeping the metric, colours and stacking order exactly the same as row (A).

Data source (★ must be the new redo_flynn set, NOT the old 1_evalA/2_score set):
    1_evalA/redo_flynn/2_score/<species>/dimA_long.tsv
Reading reuses collect() / CATEGORIES / COLORS / TXT_COLOR / DISPLAY /
LIB_ORDER from the source script
1_evalA/redo_flynn/plot_dimA_v1_ablation.py;
the layout reuses new_row / row_tag / tidy / save from
9_main_figure/fig4_style.py.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")

WORK = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
        "/test/Model_Organism/Work/2_eval")
REDO = os.path.join(WORK, "1_evalA", "redo_flynn")
MAIN = os.path.join(WORK, "9_main_figure")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "FigS7_BM_RM2_ablation.pdf")

LABEL_MIN_FRAC = 0.04          # same as make_panel_A.py: segments <4% cannot fit a 5 pt number

sys.path.insert(0, REDO)
import plot_dimA_v1_ablation as A          # noqa: E402
sys.path.insert(0, MAIN)
import fig4_style as S                     # noqa: E402

S.apply_rc()                               # must come after importing the source module (it pins DejaVu)
import matplotlib.pyplot as plt            # noqa: E402


def draw(host=None):
    panels = A.collect()
    if len(panels) != 5:
        raise SystemExit("ERROR: expected 5 species, got %d" % len(panels))

    fig, axes = S.new_row(len(panels), bottom=0.135, host=host)
    for ax, (sp, libs, data, n_gold) in zip(axes, panels):
        if libs != A.LIB_ORDER:
            raise SystemExit("ERROR: variants incomplete for %s: %s" % (sp, libs))
        x = list(range(len(libs)))
        bottoms = [0.0] * len(libs)
        for cat in A.CATEGORIES:
            h = [data[l][cat][0] for l in libs]
            ax.bar(x, h, bottom=bottoms, width=0.74, color=A.COLORS[cat],
                   edgecolor="none", label=cat, zorder=3)
            for i, (hh, bb) in enumerate(zip(h, bottoms)):
                if n_gold and hh / n_gold >= LABEL_MIN_FRAC:
                    ax.text(i, bb + hh / 2.0, "{:,}".format(int(hh)), ha="center",
                            va="center", fontsize=S.FS_INBAR,
                            color=A.TXT_COLOR[cat], zorder=4)
            bottoms = [b + v for b, v in zip(bottoms, h)]
        ax.set_xticks(x)
        ax.set_xticklabels([A.DISPLAY.get(l, l) for l in libs])
        ax.set_ylim(0, n_gold * 1.06)
        ax.yaxis.set_major_formatter(plt.FuncFormatter(S.intfmt))
        ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5, integer=True))
        S.tidy(ax)
        S.sp_title(ax, sp)

    axes[0].set_ylabel("Gold families (count)", fontsize=S.FS_YLABEL, labelpad=2)
    handles = [plt.Rectangle((0, 0), 1, 1, color=A.COLORS[c]) for c in A.CATEGORIES]
    fig.legend(handles, A.CATEGORIES, loc="lower center", ncol=4,
               bbox_to_anchor=(0.52, 0.004), fontsize=S.FS_LEGEND,
               columnspacing=1.6, handlelength=1.1, handleheight=1.1,
               handletextpad=0.5, frameon=False)
    S.row_tag(fig, "BM_RM2  (RLB ablation)")
    return fig


def main():
    S.save(draw(None), OUT)


if __name__ == "__main__":
    main()
