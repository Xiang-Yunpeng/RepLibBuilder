#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepares the data for FigS_SINE_across_species. Read-only on the upstream inputs, safe to re-run.

Usage: make_data.py <4_SINE_multispecies directory> <output directory>

Produces three tsv files:
  d1_sine_lengths.tsv   per-entry SINE sequence length (species x source)
  d2_gold_sine.tsv      length quantiles of the true gold-standard SINEs per species
  d3_frac_A.tsv         proportion judged as true SINE per species per source (share of bucket A)
"""
import os
import sys

SPECIES = [
    ("Arabidopsis", "1_Arabidopsis"),
    ("Rice", "2_Rice"),
    ("Zebrafish", "3_Zebrafish"),
    ("Corn", "4_Corn"),
    ("Fruitfly", "5_Fruitfly"),
]


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append(dict(zip(head, f)))
    return rows


def gold_sine_lengths(fa):
    """Returns the list of entry lengths whose class is SINE in the gold-standard library. The ID is taken the same way as in classify_sine.py."""
    out = []
    keep = False
    n = 0
    with open(fa) as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    out.append(n)
                sid = line[1:].split()[0]
                cls = sid.split("#", 1)[1].split("/")[0] if "#" in sid else "Unknown"
                keep = (cls == "SINE")
                n = 0
            elif keep:
                n += len(line.strip())
    if keep:
        out.append(n)
    return out


def pct(v, q):
    """Linearly interpolated quantile, without pulling in numpy."""
    v = sorted(v)
    if not v:
        return float("nan")
    k = (len(v) - 1) * q / 100.0
    lo = int(k)
    hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (k - lo)


def main():
    root, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    summary = read_tsv(os.path.join(root, "6_summary", "summary_by_species.tsv"))
    spec = read_tsv(os.path.join(root, "0_bin", "species.tsv"))
    gold_of = {r["species"]: r["gold"] for r in spec}

    # d1 per-entry lengths
    with open(os.path.join(outdir, "d1_sine_lengths.tsv"), "w") as fh:
        fh.write("species\tsource\tseq_id\tlength\n")
        for sp, d in SPECIES:
            for r in read_tsv(os.path.join(root, d, "0_extract", "SINE_query.tsv")):
                fh.write("%s\t%s\t%s\t%s\n" % (sp, r["source"], r["seq_id"], r["length"]))

    # d2 length quantiles of the true gold-standard SINEs
    with open(os.path.join(outdir, "d2_gold_sine.tsv"), "w") as fh:
        fh.write("species\tevaluable\tn_gold_sine\tp10\tp25\tmedian\tp75\tp90\tmin\tmax\n")
        for sp, d in SPECIES:
            ev = [r for r in summary if r["species"] == sp][0]["evaluable"]
            v = gold_sine_lengths(gold_of[sp])
            if not v:
                fh.write("%s\t%s\t0\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n" % (sp, ev))
                continue
            fh.write("%s\t%s\t%d\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f\t%d\t%d\n"
                     % (sp, ev, len(v), pct(v, 10), pct(v, 25), pct(v, 50),
                        pct(v, 75), pct(v, 90), min(v), max(v)))

    # d3 share of bucket A
    with open(os.path.join(outdir, "d3_frac_A.tsv"), "w") as fh:
        fh.write("species\tsource\tevaluable\tn_sine_seqs\tsmall_sample"
                 "\tn_A_true_SINE\tfrac_A_true_SINE\n")
        for r in summary:
            fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\n"
                     % (r["species"], r["source"], r["evaluable"], r["n_sine_seqs"],
                        r["small_sample"], r["n_A_true_SINE"], r["frac_A_true_SINE"]))

    print("OK: the three data tables have been written to %s" % outdir)


if __name__ == "__main__":
    main()
