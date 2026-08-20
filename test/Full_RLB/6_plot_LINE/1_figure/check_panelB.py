#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verification of panel (B) after its redesign.
Usage: check_panelB.py <png before> <png after> <0_data directory>

Two parts, neither of which modifies any file:
  1 pixel-by-pixel regression check -- only panel (B) may change, (A), (C) and (D) must not
    move by a single pixel
  2 reconciliation of graphical elements against the numbers -- the bar segments and the text
    are read back directly off the ax built by plot_figure.build() and compared item by item
    against q7 / q6. The verification side reproduces no layout parameter, so it cannot drift
    away from the plotting side.

★ The "png before" of part 1 must be a re-render of the old code in the **same python
  environment**. Font rasterisation (freetype/hinting) differs by a few thousand pixels from
  one environment to another, so using an old figure left behind by a different environment as
  the baseline mixes glyph jitter unrelated to this change into the diff and makes real
  problems undetectable. See README for usage.

★ On 2026-08-18 the panel went back from the scatter version to the six-bucket stacked bars,
  and part 2 was rewritten wholesale (the old version verified the identity "quadrant ==
  bucket", which is specific to the scatter; stacked bars have no quadrants). The verification
  of the scatter version was demoted along with the figure, see
  plot_panel_B_alt_scatter.py.

Return code 0 = everything passed.
"""
import sys

import numpy as np
from PIL import Image

import plot_figure as PF
from plot_style import CELL_SEP
from style_line import (DENOVO_ORDER, BUCKET_ORDER, BUCKET_COLOR_LINE,
                        BUCKET_LABEL_LINE, SC_SPECIES, SB_XMAX, seg_fits)

# Expected values (from 5_check_LINE, not recomputed here): the n of the three rows and the
# panel-wide totals of the six buckets
EXP_N = {"HiTE": 332, "EDTA": 265, "RM2": 271}
EXP_BUCKET = {"A_true_LINE": 365, "E_truncated": 404, "B2_overextended": 9,
              "B1_chimeric": 32, "C_mislabeled": 42, "D_unresolved": 16}
BAD = []


def ok(flag, msg):
    print("  %s  %s" % ("OK  " if flag else "FAIL", msg))
    if not flag:
        BAD.append(msg)


def blank_bands(ink, axis, lo, hi):
    """Finds the widest all-white band within [lo, hi) and returns the index of its centre."""
    empty = ink.sum(axis=axis) == 0
    best, run = (0, None), None
    for i in range(lo, hi):
        if empty[i]:
            run = i if run is None else run
        elif run is not None:
            if i - run > best[0]:
                best = (i - run, (run + i) // 2)
            run = None
    if run is not None and hi - run > best[0]:
        best = (hi - run, (run + hi) // 2)
    return best[1]


def part1(png_old, png_new):
    print("[1] pixel-by-pixel regression check")
    a = np.array(Image.open(png_old).convert("RGB")).astype(int)
    b = np.array(Image.open(png_new).convert("RGB")).astype(int)
    ok(a.shape == b.shape, "the two figures have the same size %s vs %s" % (a.shape, b.shape))
    if a.shape != b.shape:
        return
    h, w = a.shape[:2]
    ink = np.array(Image.open(png_old).convert("L")) < 250

    # Boundary between the upper and lower rows: the widest all-white horizontal band in the
    # middle of the whole figure
    sy = blank_bands(ink, 1, int(0.42 * h), int(0.60 * h))
    # Boundary between the left and right columns: searched within the upper row only (the
    # white band between C and D in the lower row sits at a different position)
    sx = blank_bands(ink[:sy, :], 0, int(0.40 * w), int(0.60 * w))
    ok(sy is not None and sx is not None,
       "boundaries found: rows y=%s / columns x=%s (px)" % (sy, sx))
    if sy is None or sx is None:
        return

    d = (np.abs(a - b).sum(axis=2) > 0)
    ok(d[:sy, :sx].sum() == 0, "(A) area %d x %d px identical pixel by pixel, %d differences"
       % (sy, sx, d[:sy, :sx].sum()))
    ok(d[sy:, :].sum() == 0, "(C)(D) area (the whole lower row) identical pixel by pixel, "
       "%d differences" % d[sy:, :].sum())
    n = d[:sy, sx:].sum()
    print("      (B) area differs by %d px (%.2f%% of the figure) -- this is the block that is "
          "meant to change" % (n, 100.0 * n / d.size))
    ok(n > 0, "(B) area really did change")
    ys, xs = np.where(d)
    print("      bounding box of all differences: x %d-%d, y %d-%d" % (xs.min(), xs.max(),
                                                                       ys.min(), ys.max()))


def part2(datadir):
    print("[2] reconciling the graphical elements and the numbers of panel (B)")
    D = PF.load(datadir)
    fig, axes = PF.build(D)
    ax = axes["B"]

    # --- data side: q7 and q6 corroborate each other, then both against the expected values ---
    cnt, tot, allb = {}, {}, {}
    for r in D["q7"]:
        if r["species"] == SC_SPECIES and r["source"] in DENOVO_ORDER:
            cnt[(r["source"], r["bucket"])] = int(r["n"])
            tot[r["source"]] = tot.get(r["source"], 0) + int(r["n"])
            allb[r["bucket"]] = allb.get(r["bucket"], 0) + int(r["n"])
    q6 = {}
    for r in D["q6"]:
        if r["species"] == SC_SPECIES and r["source"] in DENOVO_ORDER:
            q6[(r["source"], r["bucket"])] = q6.get((r["source"], r["bucket"]), 0) + 1
    ok(all(q6.get(k, 0) == v for k, v in cnt.items()),
       "the 18 cells of q7 equal the per-entry tally of q6 (stacked bars and the scatter "
       "fallback share the same origin)")
    ok(tot == EXP_N, "n of the three rows = %s" % tot)
    ok(allb == EXP_BUCKET, "panel-wide totals of the six buckets = %s"
       % {BUCKET_LABEL_LINE[k]: allb[k] for k in BUCKET_ORDER})
    ok(sum(allb.values()) == sum(tot.values()) == 868,
       "the totals in both directions agree = %d" % sum(allb.values()))

    # --- element side: segment order, colour and width of the bar segments ---
    bars = list(ax.patches)
    want, left = [], {}
    for s in DENOVO_ORDER:
        acc = 0.0
        for b in BUCKET_ORDER:
            if cnt[(s, b)] > 0:
                want.append((s, b))
                left[(s, b)] = acc
            acc += cnt[(s, b)] / float(tot[s])
    ok(len(bars) == len(want), "%d bar segments (buckets with a count of 0 draw no segment, "
       "%d of them)" % (len(bars), 18 - len(want)))
    good_seq = good_col = good_w = True
    for p, (s, b) in zip(bars, want):
        rgb = tuple(int(BUCKET_COLOR_LINE[b][i:i + 2], 16) / 255.0 for i in (1, 3, 5))
        good_col &= max(abs(u - v) for u, v in zip(p.get_facecolor()[:3], rgb)) < 1e-9
        good_w &= abs(p.get_width() - cnt[(s, b)] / float(tot[s])) < 1e-9
        # Segment order: the left edge of a segment == the summed share of the buckets ahead of
        # it (following BUCKET_ORDER)
        good_seq &= abs(p.get_x() - left[(s, b)]) < 1e-9
    ok(good_seq, "segment order = BUCKET_ORDER: %s" % " -> ".join(BUCKET_ORDER))
    ok(good_col, "colour of each segment = BUCKET_COLOR_LINE of that bucket")
    ok(good_w, "width of each segment = count of that bucket / n of that row (each row "
       "stretched to 100%)")
    for s in DENOVO_ORDER:
        w = sum(p.get_width() for p, (t, _) in zip(bars, want) if t == s)
        ok(abs(w - 1.0) < 1e-9, "%s six segments of a row sum to %.12f" % (s, w))

    # --- text side: the panel should carry nothing but the in-segment counts, matching the
    #     seg_fits decision segment by segment ---
    #     (since 2026-08-18 the end-of-row "n = " and the per-bucket count string have been
    #     removed, so this turns into a negative assertion: they must not appear any more)
    data_pt = (ax.get_position().width * fig.get_size_inches()[0] * 72.0 / SB_XMAX)
    exp_seg = sorted("%s/%s=%d" % (s, b, cnt[(s, b)])
                     for s in DENOVO_ORDER for b in BUCKET_ORDER
                     if cnt[(s, b)] > 0
                     and seg_fits(cnt[(s, b)], cnt[(s, b)] / float(tot[s]) * data_pt))
    got_seg, got_stray = [], []
    for t in ax.texts:
        txt = t.get_text()
        if txt.startswith("n = ") or CELL_SEP in txt:
            got_stray.append(txt)      # leftovers of the two end-of-row lines; there should be none
        else:
            got_seg.append(txt)
    ok(not got_stray,
       "no end-of-row n / per-bucket count string on the panel (leftovers found: %s)"
       % (got_stray or "none"))
    ok(len(got_seg) == len(exp_seg),
       "%d counts printed inside segments (exactly those that fit): %s" % (len(got_seg), exp_seg))
    ok(sorted(int(x) for x in got_seg) == sorted(int(x.split("=")[1]) for x in exp_seg),
       "each number printed inside a segment equals that segment's count: %s"
       % sorted(got_seg, key=int))

    # --- legend side: the six short keys (since 2026-08-18 no panel-wide count follows a key) ---
    leg = [t.get_text() for t in ax.get_legend().get_texts()]
    ok(leg == [BUCKET_LABEL_LINE[k] for k in BUCKET_ORDER],
       "six legend keys (order = segment order, no counts appended): %s" % leg)
    PF.plt.close(fig)


def main():
    part1(sys.argv[1], sys.argv[2])
    part2(sys.argv[3])
    print()
    if BAD:
        print("Verification failed on %d items" % len(BAD))
        sys.exit(1)
    print("All verification checks passed")


if __name__ == "__main__":
    main()
