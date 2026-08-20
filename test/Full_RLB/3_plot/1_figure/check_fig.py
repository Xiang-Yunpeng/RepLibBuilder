#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure self-check: edge margins + ink bounding-box clearance + horizontal blank bands
across the whole figure. Usage: check_fig.py <png>

A blank band = a run of consecutive rows in which no pixel is non-white; it is used to
measure how many gaps are left in the layout and how wide each one is.
This beats eyeballing when evening out the layout: when every gap is about as wide as the
top and bottom clearance, the layout is even.
"""
import sys
import numpy as np
from PIL import Image

png = sys.argv[1]
im = Image.open(png).convert("L")
a = np.array(im)
h, w = a.shape
dpi = 300.0
mm = 25.4 / dpi
ink = a < 250          # non-white

print("PNG %s  %d x %d px = %.1f x %.1f mm" % (png, w, h, w * mm, h * mm))

band = 3
edges = {
    "top": ink[:band, :], "bottom": ink[-band:, :],
    "left": ink[:, :band], "right": ink[:, -band:],
}
bad = 0
for k, v in edges.items():
    c = int(v.sum())
    bad += c
    print("  edge %-6s 3 px band: %d non-white px" % (k, c))
print("  edge check: %s" % ("PASS" if bad == 0 else "FAIL"))

ys, xs = np.where(ink)
print("  ink bbox margins: top %.2f mm  bottom %.2f mm  left %.2f mm  right %.2f mm"
      % (ys.min() * mm, (h - 1 - ys.max()) * mm,
         xs.min() * mm, (w - 1 - xs.max()) * mm))

blank = ink.sum(axis=1) == 0
print("  blank bands (>= 1.0 mm):")
y = 0
while y < h:
    if blank[y]:
        y0 = y
        while y < h and blank[y]:
            y += 1
        if (y - y0) * mm >= 1.0:
            print("    y %5d-%5d  %.2f mm" % (y0, y - 1, (y - y0) * mm))
    else:
        y += 1
