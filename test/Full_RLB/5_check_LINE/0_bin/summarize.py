#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cross-species summary table. One row = species x source.

Usage: summarize.py <species.tsv> <root_dir> <out_dir>

Outputs:
  summary_by_species.tsv   main table
  buckets_by_species.tsv   concatenation of each species' 2_classify/buckets.tsv (both the strict and the gold set)
  hite_by_module.tsv       bucket counts for HiTE entries broken down by the module that produced them (same approach as the SINE version)

★ Three differences from the SINE summary table:
  1. The two criteria are reported side by side: frac_A_strict (the SINE criteria
     carried over verbatim) versus frac_A_gold / frac_E_truncated (with the
     truncation bucket added). The gap between the two columns is exactly "the part
     the carried-over criteria cannot see", which is the main result of this round.
  2. Two new gold-side columns, med_max_gold_cov and med_gold_len_ratio, answer the
     question "too short?" directly.
  3. A new gold_side_usable column. The criterion is data-driven: NO whenever the
     median length of the gold-standard LINEs is < GOLD_MED_MIN -- a real full-length
     LINE is kilobases long, so the median LINE of a consensus library should be in
     the kb range as well; a median of only a few hundred bp means that library is a
     **copy-level annotation** rather than a consensus library, its entries are
     themselves fragments, and using it as the yardstick for "completeness" would
     manufacture a pile of spurious "too short" calls. Measured: Arabidopsis TAIR10
     median 302 bp (NO), rice 1991 / zebrafish 4196 / maize 6588 / fruit fly 4662 (YES).

★ Honesty convention (inherited from the SINE version):
  when the gold-standard library contains 0 entries of class LINE the guard aborts,
  that species gets evaluable=NO, and every gold-standard-dependent column is written
  as NA -- **never as 0**. Query-side facts are still reported as measured.
  ★ In the LINE version all five species do have > 0 gold-standard LINEs, so the guard
  never fires; but maize (32 entries) and fruit fly (44 entries) count as a "thin
  reference set", flagged in the thin_gold column, and must be down-weighted when
  interpreting the results.

Three-way decomposition of covered bases (the three sum to 1, same convention as the SINE version):
  line_cov_frac      = sum(line_bp) / sum(qlen)          covered by gold-standard LINEs
  nonline_cov_frac   = sum(any_bp - line_bp) / sum(qlen) covered only by non-LINE gold-standard entries
  unassigned_frac    = sum(qlen - any_bp) / sum(qlen)    with no assignment at all in the gold standard
"""
import os
import re
import sys
from collections import defaultdict

SOURCES = ("Repbase", "Dfam", "HiTE", "EDTA", "RM2")
SMALL_N = 20        # entry counts below this value are flagged small_sample=YES in the table
THIN_GOLD_N = 50    # fewer gold-standard LINEs than this is flagged thin_gold=YES (same value as in classify_line.py)
GOLD_MED_MIN = 500  # a median gold-standard LINE length below this marks the library as a copy-level annotation, gold side unusable
NA = "NA"

BUCKETS = ["A_true_LINE", "E_truncated", "B1_chimeric", "B2_overextended",
           "C_mislabeled", "D_unresolved"]

COLS = ["species", "gold_total", "gold_line_n", "gold_line_med_len",
        "evaluable", "thin_gold", "gold_side_usable", "source",
        "n_line_seqs", "small_sample", "median_len", "bp_total",
        "n_A_strict", "frac_A_strict",
        "n_A_gold", "frac_A_gold", "n_E_truncated", "frac_E_truncated",
        "med_max_gold_cov", "med_gold_len_ratio",
        "line_cov_frac", "nonline_cov_frac", "unassigned_frac",
        "n_C_mislabeled", "n_C_dom_Unknown",
        "n_dom_LINE", "n_tier80_partner", "n_tier80_gold_LINE", "note"]


def hite_module(seq_id):
    """The producing module encoded in a HiTE entry name: HiTE_<diagnostic tag>_<module>_<number>#<class>."""
    s = re.sub(r"^HiTE_[A-Za-z]+_", "", seq_id)
    return re.sub(r"_\d+#.*$", "", s)


def median(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return 0.0
    return float(xs[n // 2]) if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2.0


def count_gold_line(path):
    """Count the gold-standard entries of class LINE and their median length, recounted here independently of classify_line.py."""
    total = 0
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
                total += 1
            else:
                cur += len(line.strip())
    if ident is not None and ident.partition("#")[2].partition("/")[0] == "LINE":
        lens.append(cur)
    return total, lens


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
        gold_total, gold_lens = count_gold_line(sp["gold"])
        gold_line = len(gold_lens)
        gold_med = median(gold_lens)
        evaluable = gold_line > 0
        thin = gold_line < THIN_GOLD_N
        gs_usable = evaluable and gold_med >= GOLD_MED_MIN
        note = sp.get("note", "")

        qrows = read_tsv(os.path.join(base, "0_extract/LINE_query.tsv"))
        lens = defaultdict(list)
        for r in qrows:
            lens[r["source"]].append(int(r["length"]))

        cov_path = os.path.join(base, "2_classify/coverage.tsv")
        tier_path = os.path.join(base, "2_classify/bm_rlb_tier80.tsv")
        if evaluable and not os.path.exists(cov_path):
            print("ERROR: %s has %d gold-standard LINEs but %s is missing" % (name, gold_line, cov_path))
            sys.exit(1)
        if not evaluable and os.path.exists(cov_path):
            print("ERROR: %s has 0 gold-standard LINEs, yet triage output %s exists" % (name, cov_path))
            sys.exit(1)

        agg = defaultdict(lambda: defaultdict(int))
        gcov_vals = defaultdict(list)
        ratio_vals = defaultdict(list)
        if evaluable:
            for r in read_tsv(cov_path):
                s = r["source"]
                agg[s]["qlen"] += int(r["qlen"])
                agg[s]["line_bp"] += int(r["line_bp"])
                agg[s]["any_bp"] += int(r["any_bp"])
                if r["bucket_strict"] == "A_true_LINE":
                    agg[s]["A_strict"] += 1
                if r["bucket_gold"] == "A_true_LINE":
                    agg[s]["A_gold"] += 1
                if r["bucket_gold"] == "E_truncated":
                    agg[s]["E"] += 1
                if r["bucket_gold"] == "C_mislabeled":
                    agg[s]["C"] += 1
                    if r["dom_class"] == "Unknown":
                        agg[s]["C_unk"] += 1
                if r["dom_class"] == "LINE":
                    agg[s]["domLINE"] += 1
                # the two gold-side metrics are accumulated only over entries that did
                # hit a gold-standard LINE; an entry with no hit has max_gold_cov == 0
                # by construction, and letting those in would crush the median to 0
                if int(r["n_gold_line_hits"]) > 0:
                    gcov_vals[s].append(float(r["max_gold_cov"]))
                    if float(r["gold_len_ratio"]) > 0:
                        ratio_vals[s].append(float(r["gold_len_ratio"]))
                if s == "HiTE":
                    hite[(name, hite_module(r["seq_id"]))][r["bucket_gold"]] += 1
            for r in read_tsv(tier_path):
                s = r["source"]
                if r["has_partner"] == "YES":
                    agg[s]["t80"] += 1
                    if r["gold_class"] == "LINE":
                        agg[s]["t80line"] += 1
            bfile = os.path.join(base, "2_classify/buckets.tsv")
            with open(bfile) as fh:
                head = fh.readline().rstrip("\n")
                if not bucket_lines:
                    bucket_lines.append("species\t" + head)
                for line in fh:
                    bucket_lines.append(name + "\t" + line.rstrip("\n"))

        for s in SOURCES:
            n = len(lens[s])
            row = {"species": name, "gold_total": gold_total, "gold_line_n": gold_line,
                   "gold_line_med_len": "%.1f" % gold_med if gold_line else NA,
                   "evaluable": "YES" if evaluable else "NO",
                   "thin_gold": "YES" if thin else "NO",
                   "gold_side_usable": "YES" if gs_usable else "NO",
                   "source": s, "n_line_seqs": n,
                   "small_sample": "YES" if 0 < n < SMALL_N else "NO" if n else NA,
                   "median_len": "%.1f" % median(lens[s]) if n else NA,
                   "bp_total": sum(lens[s]), "note": note}
            if evaluable and n:
                a = agg[s]
                q = a["qlen"]
                row.update({
                    "n_A_strict": a["A_strict"],
                    "frac_A_strict": "%.3f" % (a["A_strict"] / n),
                    "n_A_gold": a["A_gold"],
                    "frac_A_gold": "%.3f" % (a["A_gold"] / n),
                    "n_E_truncated": a["E"],
                    "frac_E_truncated": "%.3f" % (a["E"] / n),
                    "med_max_gold_cov": "%.3f" % median(gcov_vals[s]) if gcov_vals[s] else NA,
                    "med_gold_len_ratio": "%.3f" % median(ratio_vals[s]) if ratio_vals[s] else NA,
                    "n_C_mislabeled": a["C"],
                    "n_C_dom_Unknown": a["C_unk"],
                    "line_cov_frac": "%.3f" % (a["line_bp"] / q),
                    "nonline_cov_frac": "%.3f" % ((a["any_bp"] - a["line_bp"]) / q),
                    "unassigned_frac": "%.3f" % ((q - a["any_bp"]) / q),
                    "n_dom_LINE": a["domLINE"],
                    "n_tier80_partner": a["t80"],
                    "n_tier80_gold_LINE": a["t80line"]})
                if q != sum(lens[s]):
                    print("ERROR: for %s %s the qlen total %d does not match the query set %d"
                          % (name, s, q, sum(lens[s])))
                    sys.exit(1)
            else:
                for c in COLS:
                    if c not in row:
                        row[c] = NA
            out.append(row)

        print("%-12s gold_LINE=%-5d med=%-7.1f evaluable=%-3s thin=%-3s gold_side_usable=%-3s query set %d entries"
              % (name, gold_line, gold_med, "YES" if evaluable else "NO",
                 "YES" if thin else "NO", "YES" if gs_usable else "NO", len(qrows)))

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
