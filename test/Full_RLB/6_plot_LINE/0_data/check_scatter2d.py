#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verifies that q6_scatter2d.tsv / q7_buckets6.tsv agree with upstream (read-only, no
file is modified).

Usage:
    python3 check_scatter2d.py [datadir]

Checks:
  1. x/y/bucket/qlen of every q6 row are byte-identical to coverage.tsv (except where y
     is NA)
  2. q6 contains HiTE/EDTA/RM2 only and all five species; the row count equals the number
     of entries from the three tools in coverage.tsv
  3. has_gold_hit corresponds exactly to n_gold_line_hits>0 in coverage.tsv
  4. rows with has_gold_hit=NO must have y_gold_cov = NA (the default 0.0 must never be
     taken for a real value)
  5. no row has n_gold_line_hits>0 together with max_gold_cov==0.0 (otherwise the NA flag
     would be ambiguous)
  6. every n in q7 equals its counterpart in buckets.tsv (judgement=gold) of 5_check_LINE
  7. for every (species, source) in q7 the frac values sum to 1.0
"""
import os
import sys

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"
LINE = BASE + "/5_check_LINE"
SPECIES = [("Arabidopsis", "1_Arabidopsis"), ("Rice", "2_Rice"),
           ("Zebrafish", "3_Zebrafish"), ("Corn", "4_Corn"),
           ("Fruitfly", "5_Fruitfly")]
DENOVO = ["HiTE", "EDTA", "RM2"]
BUCKETS6 = ["A_true_LINE", "E_truncated", "B1_chimeric", "B2_overextended",
            "C_mislabeled", "D_unresolved"]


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
    q6 = read_tsv(os.path.join(datadir, "q6_scatter2d.tsv"))
    q7 = read_tsv(os.path.join(datadir, "q7_buckets6.tsv"))
    err = 0

    cov = {}
    for sp, d in SPECIES:
        for r in read_tsv(os.path.join(LINE, d, "2_classify", "coverage.tsv")):
            key = (sp, r["seq_id"])
            if key in cov:
                print("ERROR: duplicate seq_id inside coverage.tsv %s %s" % key)
                err += 1
            cov[key] = r

    # 1-5
    n_expect = sum(1 for k, r in cov.items() if r["source"] in DENOVO)
    if len(q6) != n_expect:
        print("ERROR: q6 has %d rows != %d entries of the three tools in coverage"
              % (len(q6), n_expect))
        err += 1
    seen_sp = set()
    n_no = 0
    for r in q6:
        seen_sp.add(r["species"])
        if r["source"] not in DENOVO:
            print("ERROR: non-de novo source found in q6: %s" % r["source"])
            err += 1
            continue
        c = cov.get((r["species"], r["seq_id"]))
        if c is None:
            print("ERROR: q6 row not found in coverage %s %s" % (r["species"], r["seq_id"]))
            err += 1
            continue
        if r["qlen"] != c["qlen"] or r["x_self_frac"] != c["line_frac"] \
                or r["bucket"] != c["bucket_gold"]:
            print("ERROR: q6 disagrees with coverage %s %s" % (r["species"], r["seq_id"]))
            err += 1
        has = int(c["n_gold_line_hits"]) > 0
        if (r["has_gold_hit"] == "YES") != has:
            print("ERROR: has_gold_hit contradicts n_gold_line_hits %s %s"
                  % (r["species"], r["seq_id"]))
            err += 1
        if has:
            if r["y_gold_cov"] != c["max_gold_cov"]:
                print("ERROR: y_gold_cov disagrees with max_gold_cov %s %s"
                      % (r["species"], r["seq_id"]))
                err += 1
        else:
            n_no += 1
            if r["y_gold_cov"] != "NA":
                print("ERROR: y_gold_cov of a no-hit row is not NA %s %s"
                      % (r["species"], r["seq_id"]))
                err += 1
            if float(c["max_gold_cov"]) != 0.0:
                print("ERROR: max_gold_cov of a no-hit row is not 0 %s %s"
                      % (r["species"], r["seq_id"]))
                err += 1
    if len(seen_sp) != len(SPECIES):
        print("ERROR: species incomplete in q6 %s" % sorted(seen_sp))
        err += 1
    amb = [k for k, c in cov.items()
           if int(c["n_gold_line_hits"]) > 0 and float(c["max_gold_cov"]) == 0.0]
    if amb:
        print("ERROR: %d entries have hits yet max_gold_cov==0.0, the NA flag is ambiguous"
              % len(amb))
        err += 1

    # 6-7
    q7d = {(r["species"], r["source"], r["bucket"]): r for r in q7}
    for sp, d in SPECIES:
        for r in read_tsv(os.path.join(LINE, d, "2_classify", "buckets.tsv")):
            if r["judgement"] != "gold":
                continue
            ssum = 0.0
            for b in BUCKETS6:
                got = q7d.get((sp, r["source"], b))
                if got is None:
                    print("ERROR: q7 is missing a row %s %s %s" % (sp, r["source"], b))
                    err += 1
                    continue
                if int(got["n"]) != int(r["n_" + b]):
                    print("ERROR: q7 count %s %s %s: q7=%s buckets.tsv=%s"
                          % (sp, r["source"], b, got["n"], r["n_" + b]))
                    err += 1
                ssum += float(got["frac"])
            if abs(ssum - 1.0) > 0.001:
                print("ERROR: q7 frac sum %s %s = %.4f" % (sp, r["source"], ssum))
                err += 1

    print("q6 rows %d, of which has_gold_hit=NO %d rows" % (len(q6), n_no))
    print("q7 rows %d" % len(q7))
    print("Verification result: %s"
          % ("all checks passed, 0 discrepancies" if err == 0
             else "%d discrepancies" % err))
    return 0 if err == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
