#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4, row (B): BM_EDTA (dimension B) base-level Sens/Prec/F1, the three
de novo tools + RLB.

Source = the plotting section of 2_evalB/evalB.py (final output
2_plotting/Fig_moduleB_core_allspecies.pdf, produced by run_evalB.sh with
--libs HiTE,EDTA,RM2,repair_cluster --display repair_cluster=RLB).
That output already contains only the core row; the ablation figure is a
separate Fig_moduleB_ablation_allspecies.
Here we import evalB and reuse its _bar_panel / _build_color_map /
METHOD_COLORS, swapping in only Figure 4's 170 mm single-row layout and font
sizes; the x tick labels are abbreviated to Sens./Prec./F1 (the full names
overlap at 170 mm width).
Data source: 2_evalB/1_data/<species>/evalB_baselevel_summary.tsv
"""
import csv
import os
import sys

EVALB = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
         "/test/Model_Organism/Work/2_eval/2_evalB")
DATADIR = os.path.join(EVALB, "1_data")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "panels", "panel_B_BM_EDTA_core.pdf")

SPECIES = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
           "Oryza_sativa", "Zea_mays"]
LIBS = ["HiTE", "EDTA", "RM2", "repair_cluster"]
DISPLAY = {"repair_cluster": "RLB"}

sys.path.insert(0, EVALB)
import evalB as B                       # noqa: E402
sys.path.insert(0, HERE)
import fig4_style as S                  # noqa: E402

S.apply_rc()
import numpy as np                      # noqa: E402
import matplotlib.pyplot as plt         # noqa: E402


def draw(host=None):
    B.METRIC_LABELS = ["Sens.", "Prec.", "F1"]
    species_list = []
    for sp in SPECIES:
        tsv = os.path.join(DATADIR, sp, "evalB_baselevel_summary.tsv")
        if not os.path.isfile(tsv):
            raise SystemExit("ERROR: missing %s" % tsv)
        with open(tsv) as fh:
            species_list.append((sp, list(csv.DictReader(fh, delimiter="\t"))))
    B._strict_check(species_list, LIBS, DISPLAY, strict=True)

    cm = B._build_color_map(LIBS, DISPLAY)
    fig, axes = S.new_row(len(species_list), bottom=0.135, host=host)
    for ax, (sp, rows) in zip(axes, species_list):
        B._bar_panel(ax, rows, LIBS, cm, np, show_ylabel=False, display=DISPLAY)
        for t in ax.texts:
            t.set_fontsize(4.6)
        S.tidy(ax)
        S.sp_title(ax, sp)

    axes[0].set_ylabel("Score", fontsize=S.FS_YLABEL, labelpad=2)
    handles = [plt.Rectangle((0, 0), 1, 1, color=cm[l]) for l in LIBS]
    fig.legend(handles, [DISPLAY.get(l, l) for l in LIBS], loc="lower center",
               ncol=4, bbox_to_anchor=(0.52, 0.004), fontsize=S.FS_LEGEND,
               columnspacing=1.6, handlelength=1.1, handleheight=1.1,
               handletextpad=0.5, frameon=False)
    S.row_tag(fig, "B")
    return fig


def main():
    S.save(draw(None), OUT)


if __name__ == "__main__":
    main()
