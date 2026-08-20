#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SI Figure S8: the RLB 2x2 ablation for BM_EDTA (dimension B) -- 5 species x
(3 metrics x 4 variants).

Row (B) of main-text Figure 4 shows the core comparison (HiTE/EDTA/RM2/RLB);
this figure replaces those with RLB's four 2x2 variants full / rep / clu / raw,
keeping the metrics (base-level Sensitivity/Precision/F1), the colours and the
layout identical to row (B).

The variant keys and their display names are carried over verbatim from
ABLA_LIBS / ABLA_DISPLAY in 2_evalB/run_evalB.sh.
Data source: 2_evalB/1_data/<species>/evalB_baselevel_summary.tsv
Reading and bar drawing reuse _bar_panel / _build_color_map / _strict_check
from 2_evalB/evalB.py; the layout reuses 9_main_figure/fig4_style.py.
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")

WORK = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
        "/test/Model_Organism/Work/2_eval")
EVALB = os.path.join(WORK, "2_evalB")
DATADIR = os.path.join(EVALB, "1_data")
MAIN = os.path.join(WORK, "9_main_figure")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "FigS8_BM_EDTA_ablation.pdf")

SPECIES = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
           "Oryza_sativa", "Zea_mays"]
LIBS = ["repair_cluster", "repair_nocluster",
        "norepair_cluster", "norepair_nocluster"]
DISPLAY = {"repair_cluster": "full", "repair_nocluster": "rep",
           "norepair_cluster": "clu", "norepair_nocluster": "raw"}

sys.path.insert(0, EVALB)
import evalB as B                       # noqa: E402
sys.path.insert(0, MAIN)
import fig4_style as S                  # noqa: E402

S.apply_rc()
import numpy as np                      # noqa: E402
import matplotlib.pyplot as plt         # noqa: E402


def read_species():
    species_list = []
    for sp in SPECIES:
        tsv = os.path.join(DATADIR, sp, "evalB_baselevel_summary.tsv")
        if not os.path.isfile(tsv):
            raise SystemExit("ERROR: missing %s" % tsv)
        with open(tsv) as fh:
            species_list.append((sp, list(csv.DictReader(fh, delimiter="\t"))))
    return species_list


def draw(host=None):
    B.METRIC_LABELS = ["Sens.", "Prec.", "F1"]      # the full names overlap at 170 mm width
    species_list = read_species()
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
    fig.legend(handles, [DISPLAY[l] for l in LIBS], loc="lower center",
               ncol=4, bbox_to_anchor=(0.52, 0.004), fontsize=S.FS_LEGEND,
               columnspacing=1.6, handlelength=1.1, handleheight=1.1,
               handletextpad=0.5, frameon=False)
    S.row_tag(fig, "BM_EDTA  (RLB ablation)")
    return fig


def main():
    S.save(draw(None), OUT)


if __name__ == "__main__":
    main()
