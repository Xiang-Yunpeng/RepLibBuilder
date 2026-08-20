#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verify that p9_scatter2d_sine.tsv / p10_buckets6_sine.tsv agree with upstream (read-only,
modifies no file).

Usage:
    python3 check_scatter2d_sine.py [datadir]

Checks (in one-to-one correspondence with 6_plot_LINE/0_data/check_scatter2d.py):
  1. x/y/bucket/qlen on every p9 row are byte-for-byte identical to coverage.tsv (except for NA in y)
  2. p9 contains only HiTE/EDTA/RM2 and every evaluable species; the number of entries = the number
     of entries of the three tools in coverage.tsv
  3. has_gold_hit corresponds exactly to n_gold_sine_hits>0 in coverage.tsv
  4. y_gold_cov must be NA on rows with has_gold_hit=NO (the default 0.0 must not be taken for a true value)
  5. no row has n_gold_sine_hits>0 yet max_gold_cov==0.0 (otherwise the NA marking would be ambiguous)
  6. the n values in p10 are equal one by one to buckets.tsv (judgement=gold) under 4_SINE_multispecies
  7. the frac values of every (species, source) in p10 sum to 1.0 (exempted when that source's query
     set has 0 entries, but then every n is required to be 0)
  8. species aborted by the guard (no coverage.tsv) must not appear in p9 / p10 on a single row
  9. the headers of p9 / p10 are word-for-word identical to q6 / q7 on the LINE side (with LINE simply
     replaced by SINE)
"""
import os
import sys

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"
SINE = BASE + "/4_SINE_multispecies"
LINE_DATA = BASE + "/6_plot_LINE/0_data"
SPECIES = [("Arabidopsis", "1_Arabidopsis"), ("Rice", "2_Rice"),
           ("Zebrafish", "3_Zebrafish"), ("Corn", "4_Corn"),
           ("Fruitfly", "5_Fruitfly")]
DENOVO = ["HiTE", "EDTA", "RM2"]
BUCKETS6 = ["A_true_SINE", "E_truncated", "B1_chimeric", "B2_overextended",
            "C_mislabeled", "D_unresolved"]


def head_of(path):
    with open(path) as fh:
        return fh.readline().rstrip("\n").split("\t")


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append(dict(zip(head, f)))
    return rows


def main():
    datadir = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    p9path = os.path.join(datadir, "p9_scatter2d_sine.tsv")
    p10path = os.path.join(datadir, "p10_buckets6_sine.tsv")
    q6 = read_tsv(p9path)
    q7 = read_tsv(p10path)
    err = 0

    live = []
    dead = []
    cov = {}
    for sp, d in SPECIES:
        path = os.path.join(SINE, d, "2_classify", "coverage.tsv")
        if not os.path.exists(path):
            dead.append(sp)
            continue
        live.append((sp, d))
        for r in read_tsv(path):
            key = (sp, r["seq_id"])
            if key in cov:
                print("ERROR: duplicate seq_id within coverage.tsv %s %s" % key)
                err += 1
            cov[key] = r

    # 1-5
    n_expect = sum(1 for k, r in cov.items() if r["source"] in DENOVO)
    if len(q6) != n_expect:
        print("ERROR: p9 has %d rows != %d entries of the three tools in coverage" % (len(q6), n_expect))
        err += 1
    seen_sp = set()
    n_no = 0
    for r in q6:
        seen_sp.add(r["species"])
        if r["source"] not in DENOVO:
            print("ERROR: a non-de novo source appears in p9: %s" % r["source"])
            err += 1
            continue
        c = cov.get((r["species"], r["seq_id"]))
        if c is None:
            print("ERROR: p9 row not found in coverage %s %s" % (r["species"], r["seq_id"]))
            err += 1
            continue
        if r["qlen"] != c["qlen"] or r["x_self_frac"] != c["sine_frac"] \
                or r["bucket"] != c["bucket_gold"]:
            print("ERROR: p9 inconsistent with coverage %s %s" % (r["species"], r["seq_id"]))
            err += 1
        has = int(c["n_gold_sine_hits"]) > 0
        if (r["has_gold_hit"] == "YES") != has:
            print("ERROR: has_gold_hit contradicts n_gold_sine_hits %s %s"
                  % (r["species"], r["seq_id"]))
            err += 1
        if has:
            if r["y_gold_cov"] != c["max_gold_cov"]:
                print("ERROR: y_gold_cov inconsistent with max_gold_cov %s %s"
                      % (r["species"], r["seq_id"]))
                err += 1
        else:
            n_no += 1
            if r["y_gold_cov"] != "NA":
                print("ERROR: y_gold_cov is not NA on a row with no hit %s %s"
                      % (r["species"], r["seq_id"]))
                err += 1
            if float(c["max_gold_cov"]) != 0.0:
                print("ERROR: max_gold_cov is not 0 on a row with no hit %s %s"
                      % (r["species"], r["seq_id"]))
                err += 1
    want_sp = set(sp for sp, d in live if any(
        r["source"] in DENOVO for k, r in cov.items() if k[0] == sp))
    if seen_sp != want_sp:
        print("ERROR: p9 species set %s != expected %s" % (sorted(seen_sp), sorted(want_sp)))
        err += 1
    amb = [k for k, c in cov.items()
           if int(c["n_gold_sine_hits"]) > 0 and float(c["max_gold_cov"]) == 0.0]
    if amb:
        print("ERROR: %d entries have a hit yet max_gold_cov==0.0, so the NA marking is ambiguous" % len(amb))
        err += 1

    # 6-7
    q7d = {(r["species"], r["source"], r["bucket"]): r for r in q7}
    for sp, d in live:
        for r in read_tsv(os.path.join(SINE, d, "2_classify", "buckets.tsv")):
            if r["judgement"] != "gold":
                continue
            ssum = 0.0
            for b in BUCKETS6:
                got = q7d.get((sp, r["source"], b))
                if got is None:
                    print("ERROR: p10 is missing a row %s %s %s" % (sp, r["source"], b))
                    err += 1
                    continue
                if int(got["n"]) != int(r["n_" + b]):
                    print("ERROR: p10 count %s %s %s: p10=%s buckets.tsv=%s"
                          % (sp, r["source"], b, got["n"], r["n_" + b]))
                    err += 1
                ssum += float(got["frac"])
            if abs(ssum - 1.0) > 0.001:
                print("ERROR: p10 frac values sum to %s %s = %.4f" % (sp, r["source"], ssum))
                err += 1
    # (species, source) combinations whose query set has 0 entries: buckets.tsv has no such row at
    # all, so p10 is required to emit all zeros
    n_zero = 0
    for sp, d in live:
        have = set(r["source"] for r in
                   read_tsv(os.path.join(SINE, d, "2_classify", "buckets.tsv")))
        for s in ["Repbase", "Dfam"] + DENOVO:
            if s in have:
                continue
            n_zero += 1
            for b in BUCKETS6:
                got = q7d.get((sp, s, b))
                if got is None or int(got["n"]) != 0 or float(got["frac"]) != 0.0:
                    print("ERROR: empty source %s %s %s should be zero-valued, but is %s" % (sp, s, b, got))
                    err += 1

    # 8
    for r in q6 + q7:
        if r["species"] in dead:
            print("ERROR: species %s, aborted by the guard, appears in the plotting data" % r["species"])
            err += 1
            break

    # 9
    for got, want, name in [(head_of(p9path), head_of(LINE_DATA + "/q6_scatter2d.tsv"), "p9 vs q6"),
                            (head_of(p10path), head_of(LINE_DATA + "/q7_buckets6.tsv"), "p10 vs q7")]:
        if got != want:
            print("ERROR: header inconsistent with the LINE side %s: %s != %s" % (name, got, want))
            err += 1

    print("evaluable species %s; species aborted by the guard %s"
          % (sorted(x[0] for x in live), sorted(dead)))
    print("p9 has %d rows, of which %d have has_gold_hit=NO" % (len(q6), n_no))
    print("p10 has %d rows, including %d (species,source) groups whose query set has 0 entries "
          "(each emitting 6 zero-valued rows)" % (len(q7), n_zero))
    print("Verification result: %s" % ("all checks passed, 0 inconsistencies" if err == 0
                                       else "%d inconsistencies" % err))
    return 0 if err == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
