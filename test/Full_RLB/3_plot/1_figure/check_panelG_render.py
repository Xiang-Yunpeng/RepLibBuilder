#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Recover the value of every bar of panel (G) back out of the rendered PNG and compare it cell
by cell against the value computed on the fly from p10.

Usage: check_panelG_render.py <Fig_zebrafish_SINE.png> <p10_buckets6_sine.tsv>

The scale is taken from the figure itself rather than from hard-coded coordinates: set_bounds(0,
1.0) on the left spine fixes "spine length = 100%", and the bar base = the spine base. Bars are
located by the exact colour values in SRC_COLOR and grouped by clustering along x.
"""
import sys
from collections import defaultdict

import numpy as np
from PIL import Image

from plot_style import SRC_COLOR, XS_SPECIES, XS_SRC, XS_SKIP, BUCKET_ORDER, read_tsv


def hex2rgb(h):
    return tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))


def main():
    png, tsv = sys.argv[1], sys.argv[2]
    im = np.array(Image.open(png).convert("RGB")).astype(int)
    ink = im.mean(axis=2) < 250

    # Panel block: cut the whole figure into blocks and take the bottom-right one (= panel (G));
    # no hard-coded coordinates
    rows = np.where(ink.any(axis=1))[0]
    ymid = (rows[0] + rows[-1]) // 2
    low = ink[ymid:]
    yy = np.where(low.any(axis=1))[0] + ymid
    cols = np.where(ink[yy[0]:yy[-1] + 1].any(axis=0))[0]
    xmid = (cols[0] + cols[-1]) // 2
    sub_y0, sub_y1 = yy[0], yy[-1]
    sub = im[sub_y0:sub_y1 + 1, xmid:]
    sink = sub.mean(axis=2) < 250

    # Left spine: the longest vertical dark line within that block
    dark = sub.mean(axis=2) < 120
    best_x, best_run, best_seg = None, 0, None
    for x in range(dark.shape[1]):
        idx = np.where(dark[:, x])[0]
        if not len(idx):
            continue
        s = idx[0]
        prev = idx[0]
        for k in list(idx[1:]) + [10 ** 9]:
            if k - prev > 2:
                if prev - s > best_run:
                    best_run, best_x, best_seg = prev - s, x, (s, prev)
                s = k
            prev = k
    spine_top, spine_bot = best_seg
    scale = float(spine_bot - spine_top)
    print("left spine x=%d, y %d-%d, spine length %d px = 100%%"
          % (best_x + xmid, spine_top, spine_bot, scale))

    got = {}
    for s in XS_SRC:
        rgb = hex2rgb(SRC_COLOR[s])
        m = ((sub[:, :, 0] == rgb[0]) & (sub[:, :, 1] == rgb[1]) & (sub[:, :, 2] == rgb[2]))
        xs = np.where(m.any(axis=0))[0]
        if not len(xs):
            continue
        groups, cur = [], [xs[0]]
        for x in xs[1:]:
            if x - cur[-1] > 3:
                groups.append(cur)
                cur = []
            cur.append(x)
        groups.append(cur)
        for g in groups:
            colmask = m[:, g[0]:g[-1] + 1]
            ys = np.where(colmask.any(axis=1))[0]
            if len(g) < 10:          # legend swatches and the like: too narrow to be a bar
                continue
            got.setdefault(s, []).append((int(g[0]), int(ys[0]), int(ys[-1])))

    base = spine_bot          # bar base = spine base (the spine has set_bounds(0,1.0)); the solid-colour
                              # pixels of a bar stop about 3 px above the spine base, which is the antialiased edge
    print("bar base y=%d (spine base y=%d)" % (base, spine_bot))

    cnt, tot = defaultdict(int), defaultdict(int)
    for r in read_tsv(tsv):
        cnt[(r["species"], r["source"], r["bucket"])] = int(r["n"])
        tot[(r["species"], r["source"])] += int(r["n"])

    print("")
    print("%-12s %-8s %10s %10s %10s" % ("species", "source", "figure(%)", "p10(%)", "diff"))
    bad = 0
    for sp in XS_SPECIES:
        for s in XS_SRC:
            if (sp, s) in XS_SKIP or tot[(sp, s)] == 0:
                print("%-12s %-8s %10s %10s %10s"
                      % (sp, s, "-", "-", "blank (omitted / no output)"))
                continue
            exp = 100.0 * cnt[(sp, s, "A_true_SINE")] / tot[(sp, s)]
            lst = sorted(got.get(s, []))
            # Pick which bar of this source it is, following the species order
            order = [x for x in XS_SPECIES
                     if (x, s) not in XS_SKIP and tot[(x, s)] > 0]
            k = order.index(sp)
            x0, ytop, ybot = lst[k]
            obs = 100.0 * (base - ytop) / scale
            d = obs - exp
            bad += abs(d) > 0.6
            print("%-12s %-8s %10.2f %10.2f %10.2f %s"
                  % (sp, s, obs, exp, d, "" if abs(d) <= 0.6 else "  ERROR: out of tolerance"))
    print("")
    print("OK: all within +-0.6%%" if not bad
          else "ERROR: %d cells out of tolerance" % bad)
    print("(a tolerance of 0.6%% corresponds to %.1f px; the antialiased edge at the bar top is about 1-2 px)"
          % (0.006 * scale))


if __name__ == "__main__":
    main()
