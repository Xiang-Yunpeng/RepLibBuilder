#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assembles the plotting data for the LINE companion figure (writes TSVs only, draws
nothing).

Usage:
    python3 make_data.py [outdir]

Default outdir = the directory this script lives in. All inputs are read-only; no
upstream file is modified. The inputs are existing products of 5_check_LINE, and this
script only extracts columns and aggregates them -- no criterion is recomputed.

Inputs (all from 5_check_LINE):
  zebrafish coverage.tsv       per-entry triage (1543 entries, both bucket sets plus the
                               six gold-side columns)
  zebrafish buckets.tsv        summary of both bucket sets
  zebrafish gold_side_summary  gold-side recovery per source
  zebrafish gold-standard fasta  length quantiles of the gold-standard LINEs (used to
                               draw the reference band)
  6_summary/summary_by_species.tsv  five-species summary

Outputs:
  q1_line_lengths.tsv    zebrafish, per entry: source/qlen/line_frac/max_gold_cov/
                         gold_len/gold_len_ratio/bucket_strict/bucket_gold
  q2_buckets.tsv         zebrafish, both bucket sets (judgement/source/bucket counts)
  q3_gold_restore.tsv    zebrafish gold side: recovery rate and median coverage per source
  q4_xspecies.tsv        core columns for five species x five sources
  q5_gold_stats.tsv      five-number summary of zebrafish gold-standard LINE lengths
                         (for the reference band)

★ Zebrafish is the lead case: of the five species it is the only one whose gold standard
  is both a consensus library and a thick reference set (393 LINE entries, median
  4196 bp). Arabidopsis is a copy-level annotation (gold side unusable), while maize and
  fruit fly have thin reference sets.
"""
import os
import sys

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"
LINE = BASE + "/5_check_LINE"
ZF = LINE + "/3_Zebrafish"
COVERAGE = ZF + "/2_classify/coverage.tsv"
BUCKETS = ZF + "/2_classify/buckets.tsv"
GOLD_SIDE = ZF + "/3_gold_side/gold_side_summary.tsv"
XSPECIES = LINE + "/6_summary/summary_by_species.tsv"
GOLD_FA = (BASE + "/../Model_Organism/Danio_rerio/TE_lib/Public/"
           "Repbase_zebra_fixed.normalized.fa")

SOURCES = ("Repbase", "Dfam", "HiTE", "EDTA", "RM2")


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append(dict(zip(head, f)))
    return rows


def write_tsv(path, cols, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("OK: %-24s %d rows" % (os.path.basename(path), len(rows)))


def quantiles(vals):
    v = sorted(vals)
    n = len(v)

    def q(p):
        i = p * (n - 1)
        lo = int(i)
        hi = min(lo + 1, n - 1)
        return v[lo] + (v[hi] - v[lo]) * (i - lo)

    return v[0], q(0.25), q(0.50), q(0.75), v[-1]


def gold_line_lengths(path):
    """Lengths of the entries whose class is LINE in the gold-standard library. The
    decision rule is the same as in classify_line.py."""
    lens = []
    ident = None
    cur = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if ident is not None and ident.partition("#")[2].partition("/")[0] == "LINE":
                    lens.append(cur)
                ident = line[1:].split()[0]
                cur = 0
            else:
                cur += len(line.strip())
    if ident is not None and ident.partition("#")[2].partition("/")[0] == "LINE":
        lens.append(cur)
    return lens


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(outdir, exist_ok=True)

    cov = read_tsv(COVERAGE)
    write_tsv(os.path.join(outdir, "q1_line_lengths.tsv"),
              ["seq_id", "source", "qlen", "line_frac", "max_gold_cov",
               "gold_len", "gold_len_ratio", "n_gold_line_hits",
               "bucket_strict", "bucket_gold"],
              cov)

    write_tsv(os.path.join(outdir, "q2_buckets.tsv"),
              ["judgement", "source", "n_total", "n_A_true_LINE", "n_E_truncated",
               "n_B1_chimeric", "n_B2_overextended", "n_C_mislabeled", "n_D_unresolved"],
              read_tsv(BUCKETS))

    write_tsv(os.path.join(outdir, "q3_gold_restore.tsv"),
              ["source", "n_gold_line", "n_gold_line_covered", "frac_gold_line_covered",
               "med_cov_union", "med_cov_best", "n_full_restored",
               "frac_full_of_all", "n_full_shortgold"],
              read_tsv(GOLD_SIDE))

    write_tsv(os.path.join(outdir, "q4_xspecies.tsv"),
              ["species", "source", "gold_line_n", "gold_line_med_len", "thin_gold",
               "gold_side_usable", "n_line_seqs", "small_sample", "median_len",
               "frac_A_strict", "frac_A_gold", "frac_E_truncated",
               "med_max_gold_cov", "med_gold_len_ratio"],
              read_tsv(XSPECIES))

    lens = gold_line_lengths(GOLD_FA)
    lo, q25, med, q75, hi = quantiles(lens)
    with open(os.path.join(outdir, "q5_gold_stats.tsv"), "w") as fh:
        fh.write("n\tmin\tq25\tmed\tq75\tmax\n")
        fh.write("%d\t%d\t%.0f\t%.0f\t%.0f\t%d\n" % (len(lens), lo, q25, med, q75, hi))
    print("OK: q5_gold_stats.tsv          %d gold-standard LINE entries, "
          "min %d / Q25 %.0f / med %.0f / Q75 %.0f / max %d"
          % (len(lens), lo, q25, med, q75, hi))


if __name__ == "__main__":
    main()
