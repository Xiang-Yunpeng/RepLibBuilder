#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Shared layout constants for the four rows of panels in Figure 4.

Text block width in the main text is 170 mm. Each of the four rows is emitted
as its own PDF whose page size is exactly = figsize (savefig is called without
bbox_inches="tight"), so that make_fig4.py can stack them 1:1, all four rows
end up with identical font sizes, and the columns align strictly (every row
shares the same set of subplots_adjust parameters).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MM = 25.4
ROW_W_IN = 170.0 / MM          # text block width 170 mm
ROW_H_IN = 2.10                # height per row; 4 rows + 3 gaps of 2.5 mm = 220.8 mm

LEFT = 0.075
RIGHT = 0.995
TOP = 0.868
WSPACE = 0.26

FS_ROWTAG = 9.0                # (A) BM_RM2
FS_SPTITLE = 6.0               # species name
FS_YLABEL = 6.0
FS_TICK = 5.5
FS_INBAR = 5.0                 # in-bar counts
FS_LEGEND = 5.5

SP_LABEL = {
    "Arabidopsis_thaliana": "A. thaliana",
    "Danio_rerio": "D. rerio",
    "Drosophila_melanogaster": "D. melanogaster",
    "Oryza_sativa": "O. sativa",
    "Zea_mays": "Z. mays",
}


def apply_rc():
    """Force the font to Liberation Sans everywhere (journal requirement, and
    pdffonts must not report DejaVu).
    Must be called *after* importing the per-dimension source modules -- those
    modules touch rcParams at module level."""
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.unicode_minus": False,
        "legend.frameon": False,
    })


def new_row(nsp, bottom, host=None):
    """host=None -> start a standalone ROW_W_IN x ROW_H_IN Figure (used for
    panels/*.pdf); host=SubFigure -> draw straight into row i of make_fig4.py.
    Both paths use the same gridspec parameters, so a standalone row PDF and
    the corresponding row of the composite figure are point-for-point
    identical."""
    if host is None:
        host = plt.figure(figsize=(ROW_W_IN, ROW_H_IN))
    gs = host.add_gridspec(1, nsp, left=LEFT, right=RIGHT, top=TOP,
                           bottom=bottom, wspace=WSPACE)
    return host, [host.add_subplot(gs[0, i]) for i in range(nsp)]


def row_tag(fig, text):
    fig.text(0.004, 0.992, text, ha="left", va="top",
             fontsize=FS_ROWTAG, fontweight="bold")


def sp_title(ax, species):
    ax.set_title(SP_LABEL.get(species, species.replace("_", " ")),
                 fontsize=FS_SPTITLE, style="italic", pad=2.2)


def tidy(ax):
    ax.grid(False)
    ax.tick_params(axis="x", length=0, labelsize=FS_TICK, pad=1.5)
    ax.tick_params(axis="y", length=2, width=0.5, labelsize=FS_TICK, pad=1.2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.6)
    ax.spines["bottom"].set_zorder(10)
    ax.margins(x=0.06)


def intfmt(v, pos=None):
    return "{:,}".format(int(round(float(v))))


def kfmt(v, pos=None):
    v = float(v)
    if abs(v) >= 1e6:
        return "%.1fM" % (v / 1e6)
    if abs(v) >= 1e3:
        return "%.0fk" % (v / 1e3)
    return "%g" % v


def save(fig, out):
    import os
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    fig.savefig(out)                                   # page size is exactly = figsize
    fig.savefig(out[:-4] + ".png", dpi=300)
    plt.close(fig)
    print("OK wrote %s" % out)
