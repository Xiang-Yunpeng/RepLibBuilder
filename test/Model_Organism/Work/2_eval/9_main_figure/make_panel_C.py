#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4, row (C): BM_HiTE (dimension E), gold-standard side (recall), the
three de novo tools + RLB.

Source = 5_evalE/plot_moduleE_byside.py. The combined figure produced by that
module has four blocks: {gold-standard side, tested side} x {de novo+RLB core
row, 2x2 ablation row}; the main text takes only the "gold-standard side .
de novo+RLB core row" block, and the other three go to the SI
(5_evalE/9_si_figure/Fig_SI_BM_HiTE_remaining3.pdf).
Here we import that module and reuse its _draw_panel / _col_ymax / TIER_*
constants, drawing only the gold-side core row and switching the layout to
Figure 4's 170 mm single row with unified font sizes; x tick labels are set
horizontal (the source used 45 degrees) and the y axis uses k/M notation to
avoid the 1e6 offset text.
Data source: 5_evalE/1_data/<species>/evalE_recovery_tiers.tsv
"""
import os
import sys

EVALE = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
         "/test/Model_Organism/Work/2_eval/5_evalE")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "panels", "panel_C_BM_HiTE_gold_core.pdf")
SIDE = "gold"

sys.path.insert(0, EVALE)
import plot_moduleE_byside as E         # noqa: E402
sys.path.insert(0, HERE)
import fig4_style as S                  # noqa: E402

S.apply_rc()
import matplotlib.pyplot as plt         # noqa: E402
from matplotlib.patches import Patch    # noqa: E402


def draw(host=None):
    species_list = []
    for sp in E.SPECIES:
        rows = E._read_species_tsv(os.path.join(E.DATADIR, sp))
        if rows is None:
            raise SystemExit("ERROR: missing evalE_recovery_tiers.tsv for %s" % sp)
        species_list.append((sp, rows))

    ymax = E._col_ymax(species_list, SIDE)
    _rlabel, libs_order, display = E.ROW_CORE

    fig, axes = S.new_row(len(species_list), bottom=0.135, host=host)
    for ci, ((sp, rows), ax) in enumerate(zip(species_list, axes)):
        E._draw_panel(ax, rows, SIDE, libs_order, display, ymax[ci])
        for t in ax.texts:
            t.set_fontsize(S.FS_INBAR)
        ax.set_xticklabels([display.get(l, l) for l in libs_order],
                           rotation=0, ha="center")
        ax.yaxis.set_major_formatter(plt.FuncFormatter(S.kfmt))
        ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5))
        S.tidy(ax)
        S.sp_title(ax, sp)

    axes[0].set_ylabel("Gold fragments (count)", fontsize=S.FS_YLABEL, labelpad=2)
    handles = [Patch(facecolor=E.TIER_COLORS[t], label=E.TIER_LEGEND[t])
               for t in E.TIER_NAMES]
    fig.legend(handles=handles, loc="lower center", ncol=len(E.TIER_NAMES),
               bbox_to_anchor=(0.52, 0.004), fontsize=S.FS_LEGEND,
               columnspacing=1.3, handlelength=1.1, handleheight=1.1,
               handletextpad=0.5, frameon=False)
    S.row_tag(fig, "C")
    return fig


def main():
    S.save(draw(None), OUT)


if __name__ == "__main__":
    main()
