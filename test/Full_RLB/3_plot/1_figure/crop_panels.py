#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Crop the assembled PNG into the 7 panels for panel-by-panel visual inspection.
Usage: crop_panels.py <png> [outdir]

The edge check cannot detect overlaps inside a panel (the "18161918" run in A, and C
riding over B's legend, only became visible in the crops), so this step must be run after
every change to the figure. The cut positions are given as fractions of the figure width
and height; the left and right columns are deliberately overlapped a little so that text
sitting right on the boundary does not get sliced off.
"""
import os
import sys

from PIL import Image

BOX = {
    "A": (0.00, 0.000, 0.56, 0.275),
    "B": (0.44, 0.000, 1.00, 0.275),
    "C": (0.00, 0.260, 1.00, 0.510),
    "D": (0.00, 0.495, 0.56, 0.785),
    "E": (0.44, 0.495, 1.00, 0.785),
    "F": (0.00, 0.770, 0.56, 1.000),
    "G": (0.44, 0.770, 1.00, 1.000),
}


def main():
    png = sys.argv[1]
    outdir = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(png) or "."
    im = Image.open(png)
    w, h = im.size
    for k in sorted(BOX):
        x0, y0, x1, y1 = BOX[k]
        sub = im.crop((int(x0 * w), int(y0 * h), int(x1 * w), int(y1 * h)))
        out = os.path.join(outdir, "crop_%s.png" % k)
        sub.save(out)
        print("OK: %s  %d x %d px" % (out, sub.size[0], sub.size[1]))


if __name__ == "__main__":
    main()
