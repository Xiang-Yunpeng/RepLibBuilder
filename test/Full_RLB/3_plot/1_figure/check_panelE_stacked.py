#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Self-check for the stacked version of panel (E): is every number printed on the figure a number
from p10, and which of them fit inside their segment?

Usage: check_panelE_stacked.py <0_data directory>

Four checks:
  1. The total number of entries n in each of the three rows == the expected value
     (HiTE 31 / EDTA 40 / RM2 48)
  2. The whole-panel totals of the six buckets == the expected values (30 / 3 / 4 / 62 / 16 / 4)
     -- these are the numbers on the legend keys
  3. The sum over the six buckets in each row == that row's n (the premise for stretching to 100%)
  4. Recompute "does it fit" segment by segment, listing the segments in which a number was written
     and those in which it was not
     The criterion is the same formula as in panel_E: segment width in points >= digit width in
     points + 2 x padding
Return code 0 = passed.
"""
import os
import sys
from collections import defaultdict

from plot_style import (DENOVO_ORDER, BUCKET_ORDER, BUCKET_LABEL,
                        CELL_SEP, read_tsv)
from plot_panels import (PANEL_SPECIES, E_XMAX, E_SEG_FS, E_SEG_PAD_PT, DIGIT_EM)

EXP_N = {"HiTE": 31, "EDTA": 40, "RM2": 48}
EXP_BUCKET = {"A_true_SINE": 30, "E_truncated": 3, "B2_overextended": 4,
              "B1_chimeric": 62, "C_mislabeled": 16, "D_unresolved": 4}
# Width of the axes box of panel (E): the 0.34553 x 6.693 inch given by GridSpec, the same value
# in both products
AX_W_PT = 0.34553 * 6.693 * 72.0


def main():
    datadir = sys.argv[1]
    cnt, tot = defaultdict(int), defaultdict(int)
    for r in read_tsv(os.path.join(datadir, "p10_buckets6_sine.tsv")):
        if r["species"] == PANEL_SPECIES and r["source"] in DENOVO_ORDER:
            cnt[(r["source"], r["bucket"])] = int(r["n"])
            tot[r["source"]] += int(r["n"])
    allcnt = {k: sum(cnt[(s, k)] for s in DENOVO_ORDER) for k in BUCKET_ORDER}

    bad = 0
    for s in DENOVO_ORDER:
        ok = tot[s] == EXP_N[s]
        bad += 0 if ok else 1
        print("1. %-5s n = %-3d expected %-3d %s" % (s, tot[s], EXP_N[s],
                                                     "OK" if ok else "ERROR"))
    for k in BUCKET_ORDER:
        ok = allcnt[k] == EXP_BUCKET[k]
        bad += 0 if ok else 1
        print("2. %-16s whole panel %-3d expected %-3d %s" % (BUCKET_LABEL[k], allcnt[k],
                                                              EXP_BUCKET[k],
                                                              "OK" if ok else "ERROR"))
    for s in DENOVO_ORDER:
        ssum = sum(cnt[(s, k)] for k in BUCKET_ORDER)
        ok = ssum == tot[s]
        bad += 0 if ok else 1
        print("3. %-5s sum over the six buckets %-3d == n %-3d %s" % (s, ssum, tot[s],
                                                                      "OK" if ok else "ERROR"))

    span_pt = AX_W_PT / E_XMAX
    print("4. bar region %.2f pt wide; in-segment criterion = segment width >= digit width + 2 x %.1f pt"
          % (span_pt, E_SEG_PAD_PT))
    for s in DENOVO_ORDER:
        wrote, skipped = [], []
        for k in BUCKET_ORDER:
            n = cnt[(s, k)]
            if n == 0:
                continue
            seg = n / float(tot[s]) * span_pt
            need = len("%d" % n) * DIGIT_EM * E_SEG_FS + 2 * E_SEG_PAD_PT
            (wrote if seg >= need else skipped).append(
                "%s=%d(%.2fpt)" % (BUCKET_LABEL[k], n, seg))
        print("   %-5s written inside the segment: %s" % (s, "  ".join(wrote)))
        print("   %-5s not written inside the segment: %s"
              % (s, "  ".join(skipped) if skipped else "none"))
        # ★ 2026-08-18 the "n =" at the right of each row and the per-bucket count strings have
        #   been removed from the panel; they are printed here only as a data-side reference and
        #   are no longer claimed to appear on the figure (the buckets not written inside a segment
        #   are now carried by the SI table table_six_bucket_counts_20260818.{md,tsv})
        print("   %-5s data-side reference (not printed on the panel): n = %d  /  %s"
              % (s, tot[s], CELL_SEP.join("%d" % cnt[(s, k)] for k in BUCKET_ORDER)))

    print("Conclusion: %s" % ("OK all checks passed" if bad == 0
                              else "ERROR: %d inconsistencies" % bad))
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
