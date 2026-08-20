#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assembles main-text Figure 4 (benchmarking): four rows, top to bottom,
(A) BM_RM2 / (B) BM_EDTA / (C) BM_HiTE / (D) BM_RLB.

How it is assembled: not by stitching PDFs (this machine has no fitz/pypdf/
pikepdf). Instead a single 170 mm x 220.8 mm Figure is created, split into 4
SubFigures of equal height, and make_panel_{A,B,C,D}.py each draw their own
row into it via draw(host).
Every row uses exactly the same gridspec parameters as when it is plotted
standalone (see fig4_style.new_row), so a row inside the composite figure is
point-for-point identical to panels/panel_*.pdf, and font sizes are strictly
consistent across all four rows.

To reproduce: python make_fig4.py   (running python make_panel_A.py etc. to get
the standalone row PDFs also works; the two paths are independent)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import fig4_style as S
import make_panel_A as PA
import make_panel_B as PB
import make_panel_C as PC
import make_panel_D as PD

S.apply_rc()
import matplotlib.pyplot as plt

GAP_MM = 2.5                                   # whitespace between rows
GAP_IN = GAP_MM / S.MM
FIG_W = S.ROW_W_IN
FIG_H = 4 * S.ROW_H_IN + 3 * GAP_IN            # = 8.6952 in = 220.8 mm
OUT = os.path.join(HERE, "Fig4_benchmark.pdf")

DRAWERS = [PA.draw, PB.draw, PC.draw, PD.draw]


def main():
    if FIG_H * S.MM > 225.0:
        raise SystemExit("ERROR: total height %.2f mm exceeds 225 mm" % (FIG_H * S.MM))
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    gs = fig.add_gridspec(4, 1, left=0.0, right=1.0, top=1.0, bottom=0.0,
                          hspace=GAP_IN / S.ROW_H_IN)
    for i, draw in enumerate(DRAWERS):
        draw(fig.add_subfigure(gs[i, 0]))
    fig.savefig(OUT)
    plt.close(fig)
    print("OK wrote %s  (%.1f x %.1f mm)" % (OUT, FIG_W * S.MM, FIG_H * S.MM))


if __name__ == "__main__":
    main()
