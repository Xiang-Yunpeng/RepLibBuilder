#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assemble the three products from one and the same set of panel functions:
  Fig_zebrafish_combined  combined version, summary + SINE audit on one page (A-G)
  Fig_zebrafish_brief     summary only (A B C)
  Fig_zebrafish_SINE      SINE audit only (D E F G of the combined version)

Usage: plot_figures.py <0_data directory> <output directory>
"""
import os
import sys

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from plot_style import panel_letter
import plot_panels as P

# The width is locked to 170 mm = 6.693 inch. The height need not fill the 225 mm text block:
# once the figure was stripped down to figure elements and short numbers the layout tightened up,
# and filling the block would only leave it looking empty.
# ★ Do not use bbox_inches="tight": it inflates the canvas beyond the text block (measured at
# 195.8 mm wide). Fixed size + hand-set margins instead, so the delivered size IS figsize.
WIDTH = 6.693

# ★ The two footer notes that used to hang at the very bottom of the figure (why Dfam is omitted
#   for D. rerio, and why Z. mays and D. melanogaster are non-evaluable) have been moved wholesale
#   into the caption: the figure carries only figure elements and short numbers.
#   The empty slots in panel G still carry the short "omitted" / "no output" labels, so the reader
#   will not take them for omissions.


def save(fig, outdir, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(outdir, "%s.%s" % (name, ext)),
                    dpi=300, facecolor="white")
    plt.close(fig)
    w, h = fig.get_size_inches()
    print("OK: %-28s %.3f x %.3f inch = %.1f x %.1f mm"
          % (name, w, h, w * 25.4, h * 25.4))


def fig_combined(D, outdir):
    # The upper and lower blocks each get their own GridSpec: a single uniform hspace would leave a
    # large gap between C and D (the A/B row needs a legend underneath it while the C row has only
    # tick labels, so the requirements differ by a factor of two).
    fig = plt.figure(figsize=(WIDTH, 7.93))
    gs_top = GridSpec(2, 2, figure=fig, height_ratios=[1.00, 1.32],
                      hspace=0.62, wspace=0.46,
                      left=0.125, right=0.975, top=0.975, bottom=0.519)
    # ★ The hspace of gs_bot cannot be squeezed any further: in the right column the legend of (E)
    # is immediately followed by the legend of (G), and two legends that close together get read as
    # a single one (pitfall 4 in the README). 0.68 corresponds to a separation of about 4 mm, which
    # is the measured lower limit.
    gs_bot = GridSpec(2, 2, figure=fig, height_ratios=[1.15, 1.05],
                      hspace=0.68, wspace=0.46,
                      left=0.125, right=0.975, top=0.4675, bottom=0.0535)

    ax = fig.add_subplot(gs_top[0, 0]); P.panel_A(ax, D); panel_letter(ax, "A")
    ax = fig.add_subplot(gs_top[0, 1]); P.panel_B(ax, D); panel_letter(ax, "B")
    ax = fig.add_subplot(gs_top[1, :]); P.panel_C(ax, D); panel_letter(ax, "C", dx=-0.048)
    ax = fig.add_subplot(gs_bot[0, 0]); P.panel_D(ax, D); panel_letter(ax, "D")
    ax = fig.add_subplot(gs_bot[0, 1]); P.panel_E(ax, D); panel_letter(ax, "E")
    ax = fig.add_subplot(gs_bot[1, 0]); P.panel_F(ax, D); panel_letter(ax, "F", dx=-0.115)
    ax = fig.add_subplot(gs_bot[1, 1]); P.panel_G(ax, D); panel_letter(ax, "G")
    save(fig, outdir, "Fig_zebrafish_combined")


def fig_brief(D, outdir):
    # With the two blocks of text on the right of B removed, the layout tightens accordingly: there
    # used to be 11.4 mm of space between A/B and C, and 8.9 mm at the footer
    fig = plt.figure(figsize=(WIDTH, 3.75))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.35],
                  hspace=0.68, wspace=0.44,
                  left=0.125, right=0.975, top=0.947, bottom=0.0675)
    ax = fig.add_subplot(gs[0, 0]); P.panel_A(ax, D); panel_letter(ax, "A")
    ax = fig.add_subplot(gs[0, 1]); P.panel_B(ax, D); panel_letter(ax, "B")
    ax = fig.add_subplot(gs[1, :]); P.panel_C(ax, D); panel_letter(ax, "C", dx=-0.048)
    save(fig, outdir, "Fig_zebrafish_brief")


def fig_sine(D, outdir):
    # The layout tightens once the footer is removed and the legend keys are shortened; hspace
    # likewise cannot be squeezed further (the right column has two legends adjacent vertically)
    fig = plt.figure(figsize=(WIDTH, 4.32))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.10, 1.05],
                  hspace=0.64, wspace=0.46,
                  left=0.125, right=0.975, top=0.941, bottom=0.0953)
    ax = fig.add_subplot(gs[0, 0]); P.panel_D(ax, D); panel_letter(ax, "A")
    ax = fig.add_subplot(gs[0, 1]); P.panel_E(ax, D); panel_letter(ax, "B")
    ax = fig.add_subplot(gs[1, 0]); P.panel_F(ax, D); panel_letter(ax, "C")
    ax = fig.add_subplot(gs[1, 1]); P.panel_G(ax, D); panel_letter(ax, "D")
    save(fig, outdir, "Fig_zebrafish_SINE")


def main():
    datadir, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    D = P.load(datadir)
    fig_combined(D, outdir)
    fig_brief(D, outdir)
    fig_sine(D, outdir)


if __name__ == "__main__":
    main()
