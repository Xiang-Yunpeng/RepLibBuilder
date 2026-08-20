#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cross-species summary table. One row = species x source.

Usage: summarize.py <species.tsv> <root directory> <output directory>

Outputs:
  summary_by_species.tsv   main table
  buckets_by_species.tsv   concatenation of each species' 2_classify/buckets.tsv (both the strict and the gold set)
  hite_by_module.tsv       bucket counts of the HiTE entries split by the module that produced them
                           (Denovo_Non_LTR / Homology_Non_LTR / TIR); this table is what tells whether the
                           mislabelling is concentrated in one module

* Honesty convention:
  When the gold standard library contains 0 entries of class SINE, the triage criteria of this pipeline do not
  hold (the guard has already aborted); that species is recorded as evaluable=NO and every column that depends
  on the gold standard is written as NA, **never as 0**.
  Facts on the query side (entry count, median length, total bases) do not depend on the gold standard and are
  filled in as observed.

* Bucket convention (as of 2026-08-18):
  The upstream coverage.tsv has two columns, bucket_strict (the old five buckets) and bucket_gold (the new six
  buckets, with one extra E_truncated), and the first column judgement of buckets.tsv splits it into a strict
  block and a gold block.
  The primary convention of this table is switched to the **gold six buckets**: n_A_true_SINE /
  frac_A_true_SINE / n_C_mislabeled and the rest are all counted from bucket_gold, and n_E_truncated /
  frac_E_truncated are added.
  The old five-bucket convention is kept as the single comparison column n_A_strict / frac_A_strict; the
  difference between the two is exactly the number of entries called truncated.
  buckets_by_species.tsv concatenates the two upstream blocks as they are, the judgement column states which
  convention applies, and any citation must say which block it uses.

The three-way decomposition of covered bases follows the same convention as 2_check_SINE README 3.1; the three
sum to 1:
  sine_cov_frac      = sum(sine_bp) / sum(qlen)          covered by gold standard SINE
  nonsine_cov_frac   = sum(any_bp - sine_bp) / sum(qlen) covered only by gold standard non-SINE
  unassigned_frac    = sum(qlen - any_bp) / sum(qlen)    no assignment at all in the gold standard
"""
import os
import re
import sys
from collections import defaultdict

SOURCES = ("Repbase", "Dfam", "HiTE", "EDTA", "RM2")
SMALL_N = 20      # entry counts below this value are flagged small_sample=YES in the table
NA = "NA"

BUCKETS = ["A_true_SINE", "E_truncated", "B1_chimeric", "B2_overextended",
           "C_mislabeled", "D_unresolved"]

COLS = ["species", "gold_total", "gold_sine_n", "evaluable", "source",
        "n_sine_seqs", "small_sample", "median_len", "bp_total",
        "n_A_strict", "frac_A_strict",
        "n_A_true_SINE", "frac_A_true_SINE", "n_E_truncated", "frac_E_truncated",
        "sine_cov_frac", "nonsine_cov_frac", "unassigned_frac",
        "n_C_mislabeled", "n_C_dom_Unknown",
        "n_dom_SINE", "n_tier80_partner", "n_tier80_gold_SINE", "note"]


def hite_module(seq_id):
    """The producing module inside a HiTE entry name: HiTE_<diagnostic tag>_<module>_<number>#<class>."""
    s = re.sub(r"^HiTE_[A-Za-z]+_", "", seq_id)
    return re.sub(r"_\d+#.*$", "", s)


def median(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return 0.0
    return float(xs[n // 2]) if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2.0


def count_gold(path):
    total = 0
    sine = 0
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            total += 1
            if line[1:].split()[0].partition("#")[2].partition("/")[0] == "SINE":
                sine += 1
    return total, sine


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(head, line.rstrip("\n").split("\t"))))
    return rows


def main():
    spec_path, root, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    spec = read_tsv(spec_path)

    out = []
    bucket_lines = []
    hite = defaultdict(lambda: defaultdict(int))
    for sp in spec:
        name, sdir = sp["species"], sp["dir"]
        base = os.path.join(root, sdir)
        gold_total, gold_sine = count_gold(sp["gold"])
        evaluable = gold_sine > 0
        note = sp.get("note", "")

        qrows = read_tsv(os.path.join(base, "0_extract/SINE_query.tsv"))
        lens = defaultdict(list)
        for r in qrows:
            lens[r["source"]].append(int(r["length"]))

        cov_path = os.path.join(base, "2_classify/coverage.tsv")
        tier_path = os.path.join(base, "2_classify/bm_rlb_tier80.tsv")
        if evaluable and not os.path.exists(cov_path):
            print("Error: the gold standard of %s has %d SINE entries but %s is missing" % (name, gold_sine, cov_path))
            sys.exit(1)
        if not evaluable and os.path.exists(cov_path):
            print("Error: the gold standard of %s has 0 SINE entries, yet triage results %s exist" % (name, cov_path))
            sys.exit(1)

        agg = defaultdict(lambda: defaultdict(int))
        if evaluable:
            for r in read_tsv(cov_path):
                s = r["source"]
                agg[s]["qlen"] += int(r["qlen"])
                agg[s]["sine_bp"] += int(r["sine_bp"])
                agg[s]["any_bp"] += int(r["any_bp"])
                if r["bucket_strict"] == "A_true_SINE":
                    agg[s]["A_strict"] += 1
                if r["bucket_gold"] == "A_true_SINE":
                    agg[s]["A"] += 1
                if r["bucket_gold"] == "E_truncated":
                    agg[s]["E"] += 1
                if r["bucket_gold"] == "C_mislabeled":
                    agg[s]["C"] += 1
                    if r["dom_class"] == "Unknown":
                        agg[s]["C_unk"] += 1
                if r["dom_class"] == "SINE":
                    agg[s]["domSINE"] += 1
                if s == "HiTE":
                    hite[(name, hite_module(r["seq_id"]))][r["bucket_gold"]] += 1
            for r in read_tsv(tier_path):
                s = r["source"]
                if r["has_partner"] == "YES":
                    agg[s]["t80"] += 1
                    if r["gold_class"] == "SINE":
                        agg[s]["t80sine"] += 1
            bfile = os.path.join(base, "2_classify/buckets.tsv")
            with open(bfile) as fh:
                head = fh.readline().rstrip("\n")
                if not bucket_lines:
                    bucket_lines.append("species\t" + head)
                for line in fh:
                    bucket_lines.append(name + "\t" + line.rstrip("\n"))

        for s in SOURCES:
            # Sources with n = 0 still get a row: that tool took part in the merged library but output not a single
            # SINE, which is a different matter from "not evaluable", and leaving it blank would make readers think
            # the data are missing.
            n = len(lens[s])
            row = {"species": name, "gold_total": gold_total, "gold_sine_n": gold_sine,
                   "evaluable": "YES" if evaluable else "NO", "source": s,
                   "n_sine_seqs": n,
                   "small_sample": "YES" if 0 < n < SMALL_N else "NO" if n else NA,
                   "median_len": "%.1f" % median(lens[s]) if n else NA,
                   "bp_total": sum(lens[s]), "note": note}
            if evaluable and n:
                a = agg[s]
                q = a["qlen"]
                row.update({
                    "n_A_strict": a["A_strict"],
                    "frac_A_strict": "%.3f" % (a["A_strict"] / n),
                    "n_A_true_SINE": a["A"],
                    "frac_A_true_SINE": "%.3f" % (a["A"] / n),
                    "n_E_truncated": a["E"],
                    "frac_E_truncated": "%.3f" % (a["E"] / n),
                    "n_C_mislabeled": a["C"],
                    "n_C_dom_Unknown": a["C_unk"],
                    "sine_cov_frac": "%.3f" % (a["sine_bp"] / q),
                    "nonsine_cov_frac": "%.3f" % ((a["any_bp"] - a["sine_bp"]) / q),
                    "unassigned_frac": "%.3f" % ((q - a["any_bp"]) / q),
                    "n_dom_SINE": a["domSINE"],
                    "n_tier80_partner": a["t80"],
                    "n_tier80_gold_SINE": a["t80sine"]})
                if q != sum(lens[s]):
                    print("Error: for %s %s the qlen total %d does not match the query set %d"
                          % (name, s, q, sum(lens[s])))
                    sys.exit(1)
            else:
                for c in COLS:
                    if c not in row:
                        row[c] = NA
            out.append(row)

        print("%-12s gold_SINE=%-4d evaluable=%-3s query set %d entries %s"
              % (name, gold_sine, "YES" if evaluable else "NO", len(qrows),
                 dict((s, len(v)) for s, v in lens.items())))

    main_out = os.path.join(outdir, "summary_by_species.tsv")
    with open(main_out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in out:
            fh.write("\t".join(str(r[c]) for c in COLS) + "\n")

    with open(os.path.join(outdir, "buckets_by_species.tsv"), "w") as fh:
        fh.write("\n".join(bucket_lines) + "\n")

    with open(os.path.join(outdir, "hite_by_module.tsv"), "w") as fh:
        fh.write("species\tmodule\tn\t" + "\t".join("n_" + b for b in BUCKETS) + "\n")
        for (spname, mod) in sorted(hite):
            c = hite[(spname, mod)]
            fh.write("%s\t%s\t%d\t%s\n" % (
                spname, mod, sum(c.values()),
                "\t".join(str(c[b]) for b in BUCKETS)))

    print("OK: %s (%d rows)" % (main_out, len(out)))


if __name__ == "__main__":
    main()
