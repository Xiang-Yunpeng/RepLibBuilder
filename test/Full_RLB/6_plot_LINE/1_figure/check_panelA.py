#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Reconciliation of panel (A). Usage: check_panelA.py <0_data directory>

Reads back what is actually drawn in the figure and compares it value by value against the
**upstream source files**, requiring zero differences.
The comparison side deliberately does not use q6/q8 under 0_data -- those two files are the
input of the plotting side, so checking against them would be checking a thing against
itself. Everything here is recomputed from the products of 5_check_LINE:

  the three de novo boxes -> the qlen column of <species>/2_classify/coverage.tsv
  the gold-standard box   -> the gold_len column of <species>/3_gold_side/gold_side.tsv
                       ★ for Arabidopsis the family-wise reduction (longest copy per family)
                         is **reimplemented independently** on the verification side rather
                         than copied from the is_rep column of q8 -- copying it would again be
                         checking a thing against itself.
                         The family name is pulled from the entry name AT<n>TE<n>_<family> by
                         regex, written out separately from make_gold_lengths.py; if the two
                         sides disagree, the reduction rule has been changed.

The quantile algorithm has the same origin as quantiles() in make_data.py (numpy's default
linear interpolation, i.e. R type 7).

★ The whisker convention has to be reproduced the way matplotlib's boxplot_stats does it; you
  cannot simply compare against P5/P95:
  with whis=(5, 95) matplotlib first computes the two percentiles loval/hival and then draws
  the whisker out to **the most extreme actual observation lying inside that interval**
  (max(x[x <= hival]) / min(x[x >= loval])), so a whisker end is almost always a real sequence
  length rather than an interpolated fraction.
  Comparing against P5/P95 directly would fail every single box -- and that would be a wrong
  convention on the verification side, not a wrong figure.

★ 2026-08-20: panel (A) changed from "three de novo boxes + a gold-standard median dashed
  line" to "the gold standard is a box too", so this script grew from 15 boxes to 20 and
  gained checks on the fill and hatching encoding (the Arabidopsis gold standard must be white
  with hatching, the other four species must be solid grey).

Return code 0 = everything passed. This script is read-only: it modifies no file and
re-renders no figure.
"""
import os
import re
import sys

import numpy as np
import matplotlib.colors as mcolors

import plot_figure as PF
from plot_style import SRC_COLOR
from style_line import XA_ORDER, XS_SPECIES, XS_GOLD_NA, XA_GOLD_COLOR, XA_COPY_TXT

LINE = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test"
        "/Full_RLB/5_check_LINE")
SPECIES_DIR = {
    "Arabidopsis": "1_Arabidopsis",
    "Rice": "2_Rice",
    "Zebrafish": "3_Zebrafish",
    "Corn": "4_Corn",
    "Fruitfly": "5_Fruitfly",
}
TOL = 1e-6
BAD = []


def ok(flag, msg):
    print("  %s  %s" % ("OK  " if flag else "FAIL", msg))
    if not flag:
        BAD.append(msg)


def read_col(path, key_col, key_val, want_col):
    """Pulls the want_col column of the rows with key_col == key_val out of a TSV and returns
    a list of ints."""
    out = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        wi = head.index(want_col)
        ki = head.index(key_col) if key_col is not None else None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != len(head):
                continue
            if ki is None or f[ki] == key_val:
                out.append(int(f[wi]))
    return out


AT_ID = re.compile(r"^AT\dTE\d+_(.+)$")
COPY_LEVEL = {"Arabidopsis"}


def gold_rep_values(sp):
    """Lengths of the **representative entries** of this species' gold standard, recomputed
    from gold_side.tsv.

    Consensus-library species have one entry per family, so every entry is a representative;
    for copy-level species (Arabidopsis) each family contributes its longest copy in the
    genome.
    """
    p = os.path.join(LINE, SPECIES_DIR[sp], "3_gold_side", "gold_side.tsv")
    rows = []
    with open(p) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        gi, li = head.index("gold_id"), head.index("gold_len")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append((f[gi], int(f[li])))
    if sp not in COPY_LEVEL:
        return np.array(sorted(n for _, n in rows), dtype=float)
    best = {}
    for gid, n in rows:
        m = AT_ID.match(gid.partition("#")[0])
        assert m, "entry name does not match AT<n>TE<n>_<family>: " + gid
        fam = m.group(1)
        if fam not in best or n > best[fam][0] or (n == best[fam][0] and gid < best[fam][1]):
            best[fam] = (n, gid)
    return np.array(sorted(n for n, _ in best.values()), dtype=float)


def source_values(sp, s):
    """Lengths for this (species, source), recomputed straight from 5_check_LINE."""
    if s == "gold":
        return gold_rep_values(sp)
    p = os.path.join(LINE, SPECIES_DIR[sp], "2_classify", "coverage.tsv")
    return np.array(sorted(read_col(p, "source", s, "qlen")), dtype=float)


def whisker_ends(v):
    """The real whisker ends for matplotlib's whis=(5, 95)."""
    loval, hival = np.percentile(v, [5, 95])
    return float(v[v >= loval].min()), float(v[v <= hival].max())


def main():
    datadir = sys.argv[1] if len(sys.argv) > 1 else "../0_data"
    fig, axes = PF.build(PF.load(datadir))
    ax = axes["A"]

    boxes = {}
    for pt in ax.patches:
        vv = pt.get_path().vertices
        # ★ A rectangle path is closed with 5 vertices, the first point being repeated, so
        #   taking the mean directly does not give the centre
        x = round((float(vv[:, 0].min()) + float(vv[:, 0].max())) / 2.0, 4)
        boxes[x] = pt

    lines_by_x = {}
    for ln in ax.lines:
        xd, yd = ln.get_xdata(), ln.get_ydata()
        if len(xd) != 2:
            continue
        lines_by_x.setdefault(round(float(np.mean(xd)), 4), []).append(float(np.mean(yd)))

    txt = {}
    for t in ax.texts:
        txt[(round(t.get_position()[0], 4), t.get_text())] = t

    print("[1] geometry and n of the 20 boxes, each traced back to 5_check_LINE")
    n_checked = 0
    for ci, sp in enumerate(XS_SPECIES):
        for j, s in enumerate(XA_ORDER):
            x = round(ci + (j - 1.5) * PF.XA_STEP, 4)
            v = source_values(sp, s)
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            w_lo, w_hi = whisker_ends(v)

            pt = boxes.get(x)
            ok(pt is not None, "%s/%s box present in the figure (x=%.4f)" % (sp, s, x))
            if pt is None:
                continue
            vy = pt.get_path().vertices[:, 1]
            ok(abs(float(vy.min()) - q1) < TOL and abs(float(vy.max()) - q3) < TOL,
               "%-11s/%-5s box = IQR  figure %.1f-%.1f / source %.1f-%.1f"
               % (sp, s, float(vy.min()), float(vy.max()), q1, q3))

            ys = lines_by_x.get(x, [])
            ok(any(abs(y - med) < TOL for y in ys),
               "%-11s/%-5s median line = %.1f" % (sp, s, med))
            ok(any(abs(y - w_lo) < TOL for y in ys) and
               any(abs(y - w_hi) < TOL for y in ys),
               "%-11s/%-5s whiskers = %.0f / %.0f bp" % (sp, s, w_lo, w_hi))
            ok((x, "%d" % len(v)) in txt,
               "%-11s/%-5s n below the box = %d" % (sp, s, len(v)))
            n_checked += 1
    ok(n_checked == len(XS_SPECIES) * len(XA_ORDER),
       "%d boxes verified in total (expected %d)" % (n_checked, len(XS_SPECIES) * len(XA_ORDER)))

    print("[2] fill colours and the visual encoding of copy-level annotation")
    for ci, sp in enumerate(XS_SPECIES):
        for j, s in enumerate(XA_ORDER):
            x = round(ci + (j - 1.5) * PF.XA_STEP, 4)
            pt = boxes.get(x)
            if pt is None:
                continue
            got = mcolors.to_hex(pt.get_facecolor()[:3]).lower()
            if s != "gold":
                want = SRC_COLOR[s].lower()
            elif sp in XS_GOLD_NA:
                want = "#ffffff"
            else:
                want = XA_GOLD_COLOR.lower()
            ok(got == want, "%-11s/%-5s fill %s" % (sp, s, got))
            if s == "gold":
                ok(bool(pt.get_hatch()) == (sp in XS_GOLD_NA),
                   "%-11s gold-standard box %s hatching"
                   % (sp, "with" if sp in XS_GOLD_NA else "without"))
    for ci, sp in enumerate(XS_SPECIES):
        x = round(ci - 1.5 * PF.XA_STEP, 4)
        has = any(k[1] == XA_COPY_TXT and abs(k[0] - x) < TOL for k in txt)
        ok(has == (sp in XS_GOLD_NA),
           "%-11s %s labelled %s"
           % (sp, "is" if sp in XS_GOLD_NA else "is not", XA_COPY_TXT))

    print("[3] layout invariants")
    ok(abs(PF.WIDTH * 25.4 - 170.0) < 0.1, "canvas is still 170 mm of text block width")
    ok(ax.get_yscale() == "log", "y axis is on a logarithmic scale")
    ok(len(ax.get_xticks()) == len(XS_SPECIES) * len(XA_ORDER),
       "%d x ticks = 5 species x 4 items" % len(ax.get_xticks()))
    lows = [whisker_ends(source_values(sp, s))[0]
            for sp in XS_SPECIES for s in XA_ORDER]
    ok(PF.XA_YLIM[0] < min(lows),
       "lower y limit %.0f lies below the lowest whisker end of all 20 boxes, %.0f bp "
       "(no whisker is cut off by the axis)"
       % (PF.XA_YLIM[0], min(lows)))
    ok(len(gold_rep_values("Arabidopsis")) == 12,
       "the Arabidopsis gold standard reduces to %d family representatives"
       % len(gold_rep_values("Arabidopsis")))

    print()
    if BAD:
        print("FAILED: %d items" % len(BAD))
        for m in BAD:
            print("  - " + m)
        return 1
    print("All checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
