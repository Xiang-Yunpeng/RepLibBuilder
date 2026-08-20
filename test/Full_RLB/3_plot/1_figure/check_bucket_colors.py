#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Colour-difference verification: the six bucket colours x the five source colours, with
CIEDE2000 and CIE76 computed for every pair.

Usage: check_bucket_colors.py [threshold]      threshold defaults to 10 (CIEDE2000)
Read-only; modifies no files. The colour values are taken straight from plot_style.py rather
than being copied out a second time here.
"""
import sys
import math

from plot_style import BUCKET_ORDER, BUCKET_COLOR, SRC_ORDER, SRC_COLOR

THRESH = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0


def srgb_to_lab(hexstr):
    """sRGB(hex) -> CIE Lab, D65/2deg."""
    rgb = [int(hexstr[i:i + 2], 16) / 255.0 for i in (1, 3, 5)]
    lin = [(c / 12.92) if c <= 0.04045 else (((c + 0.055) / 1.055) ** 2.4)
           for c in rgb]
    r, g, b = lin
    x = 0.4124564 * r + 0.3575761 * g + 0.1804375 * b
    y = 0.2126729 * r + 0.7151522 * g + 0.0721750 * b
    z = 0.0193339 * r + 0.1191920 * g + 0.9503041 * b
    wx, wy, wz = 0.95047, 1.00000, 1.08883
    f = []
    for v, w in ((x, wx), (y, wy), (z, wz)):
        t = v / w
        f.append(t ** (1.0 / 3.0) if t > 216.0 / 24389.0
                 else (841.0 / 108.0) * t + 4.0 / 29.0)
    return (116.0 * f[1] - 16.0, 500.0 * (f[0] - f[1]), 200.0 * (f[1] - f[2]))


def de76(p, q):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(p, q)))


def de2000(p, q):
    """CIEDE2000, kL = kC = kH = 1. Formulae follow Sharma et al. 2005."""
    l1, a1, b1 = p
    l2, a2, b2 = q
    c1 = math.hypot(a1, b1)
    c2 = math.hypot(a2, b2)
    cbar = (c1 + c2) / 2.0
    g = 0.5 * (1.0 - math.sqrt(cbar ** 7 / (cbar ** 7 + 25.0 ** 7)))
    a1p, a2p = (1.0 + g) * a1, (1.0 + g) * a2
    c1p, c2p = math.hypot(a1p, b1), math.hypot(a2p, b2)
    h1p = math.degrees(math.atan2(b1, a1p)) % 360.0 if (a1p or b1) else 0.0
    h2p = math.degrees(math.atan2(b2, a2p)) % 360.0 if (a2p or b2) else 0.0
    dlp = l2 - l1
    dcp = c2p - c1p
    if c1p * c2p == 0.0:
        dhp = 0.0
    elif abs(h2p - h1p) <= 180.0:
        dhp = h2p - h1p
    elif h2p - h1p > 180.0:
        dhp = h2p - h1p - 360.0
    else:
        dhp = h2p - h1p + 360.0
    dHp = 2.0 * math.sqrt(c1p * c2p) * math.sin(math.radians(dhp) / 2.0)
    lbar = (l1 + l2) / 2.0
    cbarp = (c1p + c2p) / 2.0
    if c1p * c2p == 0.0:
        hbarp = h1p + h2p
    elif abs(h1p - h2p) <= 180.0:
        hbarp = (h1p + h2p) / 2.0
    elif h1p + h2p < 360.0:
        hbarp = (h1p + h2p + 360.0) / 2.0
    else:
        hbarp = (h1p + h2p - 360.0) / 2.0
    t = (1.0
         - 0.17 * math.cos(math.radians(hbarp - 30.0))
         + 0.24 * math.cos(math.radians(2.0 * hbarp))
         + 0.32 * math.cos(math.radians(3.0 * hbarp + 6.0))
         - 0.20 * math.cos(math.radians(4.0 * hbarp - 63.0)))
    dtheta = 30.0 * math.exp(-(((hbarp - 275.0) / 25.0) ** 2))
    rc = 2.0 * math.sqrt(cbarp ** 7 / (cbarp ** 7 + 25.0 ** 7))
    sl = 1.0 + (0.015 * (lbar - 50.0) ** 2) / math.sqrt(20.0 + (lbar - 50.0) ** 2)
    sc = 1.0 + 0.045 * cbarp
    sh = 1.0 + 0.015 * cbarp * t
    rt = -math.sin(math.radians(2.0 * dtheta)) * rc
    return math.sqrt((dlp / sl) ** 2 + (dcp / sc) ** 2 + (dHp / sh) ** 2
                     + rt * (dcp / sc) * (dHp / sh))


def main():
    keys = ([("bucket:" + k, BUCKET_COLOR[k]) for k in BUCKET_ORDER]
            + [("src:" + s, SRC_COLOR[s]) for s in SRC_ORDER])
    lab = {n: srgb_to_lab(c) for n, c in keys}

    print("Colour table")
    for n, c in keys:
        L, a, b = lab[n]
        print("  %-22s %s   L*=%6.2f a*=%7.2f b*=%7.2f" % (n, c, L, a, b))

    print("")
    print("CIEDE2000 matrix (threshold %.1f)" % THRESH)
    names = [n for n, _ in keys]
    print("%-22s%s" % ("", "".join("%8s" % n.split(":")[1][:7] for n in names)))
    for n in names:
        row = "%-22s" % n
        for m in names:
            row += "%8.2f" % (0.0 if n == m else de2000(lab[n], lab[m]))
        print(row)

    print("")
    print("CIE76 dE*ab matrix")
    print("%-22s%s" % ("", "".join("%8s" % n.split(":")[1][:7] for n in names)))
    for n in names:
        row = "%-22s" % n
        for m in names:
            row += "%8.2f" % (0.0 if n == m else de76(lab[n], lab[m]))
        print(row)

    print("")
    bad = []
    pairs = []
    for i, n in enumerate(names):
        for m in names[i + 1:]:
            d0, d7 = de2000(lab[n], lab[m]), de76(lab[n], lab[m])
            pairs.append((d0, d7, n, m))
            if d0 < THRESH:
                bad.append((d0, d7, n, m))
    pairs.sort()
    print("The 10 closest pairs:")
    for d0, d7, n, m in pairs[:10]:
        print("  dE00=%6.2f  dE76=%6.2f  %s  vs  %s" % (d0, d7, n, m))
    print("")
    if bad:
        print("ERROR: %d pairs fall below the threshold %.1f" % (len(bad), THRESH))
        for d0, d7, n, m in sorted(bad):
            print("  dE00=%6.2f  dE76=%6.2f  %s  vs  %s" % (d0, d7, n, m))
        sys.exit(1)
    print("OK: %d pairs in total, all with dE00 >= %.1f (minimum %.2f)" % (len(pairs), THRESH, pairs[0][0]))


if __name__ == "__main__":
    main()
