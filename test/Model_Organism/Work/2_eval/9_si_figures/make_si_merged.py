#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Supplementary Figure S7 (merged version): stacks the three former
single-row ablation figures into one three-panel figure.

(A) BM_RM2  = make_si_S7.draw    family-level recovery   (5 species x 4 variants, 4 stacked segments per bar)
(B) BM_EDTA = make_si_S8.draw    base-level annotation   (5 species x 3 metric groups x 4 variants)
(C) BM_RLB  = make_si_S10.draw   classification accuracy (5 species x 4 variants, 6 stacked segments per bar)

The assembly is exactly the same as the main text's 9_main_figure/make_fig4.py:
no PDF-level stitching (this machine has no fitz/pypdf/pikepdf); instead a
170 mm wide Figure is created, split into 3 SubFigures of equal height, and the
draw(host) of each of the three make_si_S* modules paints its own row into it.
Every row uses exactly the same gridspec parameters as when it is plotted
standalone (see fig4_style.new_row), so a row in the merged figure is
point-for-point identical to the original single-row FigS7/S8/S10 PDFs, and
font sizes are strictly consistent across the three rows. Vector throughout.

The only difference from the single-row versions: each row's own English title
line (BM_RM2 (RLB ablation) etc.) is suppressed and replaced by a top-left row
tag (A)/(B)/(C) plus the benchmark name, written the same way as the row tags
of main-text Figure 4. The three rows' legends mean different things (four-tier
stack / three-metric grouping / six-bucket stack), so they are not merged --
each row keeps its own.

To reproduce:
    source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh && conda activate base
    python make_si_merged.py     # -> FigS7_ablation_merged.pdf / .png (300 dpi)
    python verify_si_merged.py   # checks every bar height back against the source TSVs, requiring diff = 0
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = os.path.join(os.path.dirname(HERE), "9_main_figure")
sys.path.insert(0, HERE)
sys.path.insert(0, MAIN)

import make_si_S7 as R_A                   # noqa: E402
import make_si_S8 as R_B                   # noqa: E402
import make_si_S10 as R_C                  # noqa: E402
import fig4_style as S                     # noqa: E402

S.apply_rc()                               # must come after importing the source modules (they pin DejaVu)
import matplotlib.pyplot as plt            # noqa: E402

GAP_MM = 2.5                               # whitespace between rows, same as Figure 4
GAP_IN = GAP_MM / S.MM
FIG_W = S.ROW_W_IN                         # 170 mm
FIG_H = 3 * S.ROW_H_IN + 2 * GAP_IN        # = 6.4969 in = 165.02 mm
OUT = os.path.join(HERE, "FigS7_ablation_merged.pdf")

DRAWERS = [R_A.draw, R_B.draw, R_C.draw]
TAGS = ["A", "B", "C"]


def build(fig):
    """Draws the three rows into fig and returns the three SubFigures.
    verify_si_merged.py reuses this function."""
    gs = fig.add_gridspec(3, 1, left=0.0, right=1.0, top=1.0, bottom=0.0,
                          hspace=GAP_IN / S.ROW_H_IN)
    src_tag = S.row_tag
    S.row_tag = lambda f, t: None          # suppress each row's own English title line
    try:
        subs = [fig.add_subfigure(gs[i, 0]) for i in range(len(DRAWERS))]
        for sub, draw, tag in zip(subs, DRAWERS, TAGS):
            draw(sub)
            src_tag(sub, tag)              # replaced by (A)/(B)/(C) + benchmark name
    finally:
        S.row_tag = src_tag
    return subs


def main():
    if FIG_H * S.MM > 225.0:
        raise SystemExit("ERROR: total height %.2f mm exceeds 225 mm" % (FIG_H * S.MM))
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    build(fig)
    S.save(fig, OUT)                       # page size is exactly = figsize; a same-named PNG at 300 dpi
    print("size %.2f x %.2f mm" % (FIG_W * S.MM, FIG_H * S.MM))


if __name__ == "__main__":
    main()
