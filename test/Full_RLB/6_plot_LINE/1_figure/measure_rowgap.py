#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Measures the blank band between the upper and lower rows of panels.
Usage: measure_rowgap.py <png> [<png> ...]

Definition: within the 42%-60% band of the figure height, find the widest run of
      consecutive horizontal lines that span the full width without a single non-white
      pixel, i.e. the clear gap between the lowest ink of the upper row and the highest
      ink of the lower row. Reported in px and mm.
Read-only, no file is modified.
"""
import sys

import numpy as np
from PIL import Image

FIG_H_MM = 121.9


def gap(path):
    g = np.array(Image.open(path).convert("L"))
    h = g.shape[0]
    empty = (g < 250).sum(axis=1) == 0
    lo, hi = int(0.42 * h), int(0.60 * h)
    best, run = (0, -1, -1), None
    for i in range(lo, hi + 1):
        if i <= hi and empty[i]:
            run = i if run is None else run
        else:
            if run is not None and i - run > best[0]:
                best = (i - run, run, i - 1)
            run = None
    if run is not None and hi + 1 - run > best[0]:
        best = (hi + 1 - run, run, hi)
    return best, h


def main():
    for p in sys.argv[1:]:
        (n, y0, y1), h = gap(p)
        print("%-46s  %3d px (y %d-%d)  = %.2f mm"
              % (p.split("/")[-1], n, y0, y1, n * FIG_H_MM / h))


if __name__ == "__main__":
    main()
