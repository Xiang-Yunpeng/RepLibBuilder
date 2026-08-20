#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pixel-by-pixel regression check: baseline PNG vs new PNG, with the differences localised to
ink blocks that are cut out automatically.

Usage: check_pixel_regression.py <baseline.png> <new.png> [minimum white gutter px]

How the blocks are cut: the figure is first cut into horizontal bands on "entirely white rows",
then each band is cut into blocks on "entirely white columns"; a run of white pixels counts as a
gutter only once it reaches the "minimum white gutter", otherwise the two sides are treated as one
block (default 40 px = 3.4 mm, which is just enough to merge a panel together with its tick labels
and legend into a single block while keeping adjacent panels apart).
No coordinate box is hard-coded anywhere -- change the layout and the blocks follow.
"""
import sys

import numpy as np
from PIL import Image

MM = 25.4 / 300.0


def cut(flag, gap):
    """flag[i]=True means row/column i carries ink. Returns [(start, end)]; white gutters < gap are not cut."""
    idx = np.where(flag)[0]
    if not len(idx):
        return []
    seg, s, prev = [], idx[0], idx[0]
    for k in idx[1:]:
        if k - prev - 1 >= gap:
            seg.append((int(s), int(prev)))
            s = k
        prev = k
    seg.append((int(s), int(prev)))
    return seg


def blocks(ink, gap):
    out = []
    for y0, y1 in cut(ink.any(axis=1), gap):
        band = ink[y0:y1 + 1]
        for x0, x1 in cut(band.any(axis=0), gap):
            sub = ink[y0:y1 + 1, x0:x1 + 1]
            ys = np.where(sub.any(axis=1))[0]
            xs = np.where(sub.any(axis=0))[0]
            out.append((y0 + ys[0], y0 + ys[-1], x0 + xs[0], x0 + xs[-1]))
    return out


def main():
    base, new = sys.argv[1], sys.argv[2]
    gap = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    a = np.array(Image.open(base).convert("RGB")).astype(int)
    b = np.array(Image.open(new).convert("RGB")).astype(int)
    if a.shape != b.shape:
        print("ERROR: sizes differ %s vs %s" % (a.shape, b.shape))
        sys.exit(1)
    diff = (np.abs(a - b).sum(axis=2) > 0)
    ink = ((a.mean(axis=2) < 250) | (b.mean(axis=2) < 250))
    print("figure %s   (baseline %s)" % (new.split("/")[-1], base.split("/")[-1]))
    print("  size %d x %d px, differing pixels over the whole figure %d (%.4f%%), white-gutter threshold %d px"
          % (a.shape[1], a.shape[0], diff.sum(), 100.0 * diff.mean(), gap))
    bl = blocks(ink, gap)
    for i, (y0, y1, x0, x1) in enumerate(bl):
        d = int(diff[y0:y1 + 1, x0:x1 + 1].sum())
        print("    block%-2d  x %6.1f-%6.1f mm  y %6.1f-%6.1f mm   diff %7d  %s"
              % (i, x0 * MM, x1 * MM, y0 * MM, y1 * MM, d,
                 "CHANGED" if d else "0 diff"))
    inside = sum(int(diff[y0:y1 + 1, x0:x1 + 1].sum()) for y0, y1, x0, x1 in bl)
    print("  total differences inside blocks %d, differences outside blocks %d"
          % (inside, int(diff.sum()) - inside))


if __name__ == "__main__":
    main()
