#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepare the plotting data for the zebrafish SINE case-study figure (emits TSV only, draws nothing).

Usage:
    python3 make_data.py [outdir]

outdir defaults to the directory containing this script. All inputs are read-only; no upstream
file is modified.

Inputs:
  MERGED   step1 five-source merged library    step1_combined_raw.fa   (19327 entries)
  FINAL    step2 deduplicated final library    step2_clustered_final.fa (12420 entries)
  REPORT   step1 evaluation report             evaluation_report.json
  COVERAGE 2_check_SINE per-entry coverage decomposition  coverage.tsv (152 entries)
  BUCKETS  2_check_SINE buckets by source      buckets.tsv
  TIER80   2_check_SINE BM_RLB same convention bm_rlb_tier80.tsv
  QUERY    2_check_SINE SINE query set         SINE_query.tsv

Outputs (the first line of every file is the header):
  p1_source_composition.tsv  entry/base counts for the five sources + totals for the merged and final libraries
  p2_diag_tags.tsv           three de novo tools x five diagnostic tags + confidence index
  p3_class_composition.tsv   merged library, entry and base counts by (source x normalised class), long table
  p4_length_by_class.tsv     merged library, source/class/length entry by entry, long table of 19327 rows
  p5_sine_lengths.tsv        length/sine_frac/bucket of the 152 SINEs (including the 18 gold-standard entries)
  p6_base_fate.tsv           three-way base decomposition per source
  p7_buckets.tsv             five buckets by source, long table (strict convention, see the comment in panel7)
  p8_filter_scenarios.tsv    the ledger of three kinds of filtering scenario for the 88 EDTA+RM2 entries

Header parsing rules (following 2_check_SINE/0_extract/extract_sine.py):
  take the token before the first whitespace; `name#Class/Superfam`;
  names from the three de novo sources look like `SOURCE_TAG_originalname`, while the two public
  libraries carry no TAG;
  Dfam headers carry a whitespace-separated annotation tail after the label.
"""
import json
import os
import sys
from collections import defaultdict

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"
ZF = BASE + "/Zebrafish/1_RLB"
MERGED = ZF + "/step1/step1_result/03.merge_db/step1_combined_raw.fa"
FINAL = ZF + "/step2/step2_result/02.cluster/step2_clustered_final.fa"
REPORT = ZF + "/step1/step1_result/04.report/evaluation_report.json"
SINE = BASE + "/2_check_SINE"
COVERAGE = SINE + "/2_classify/coverage.tsv"
BUCKETS = SINE + "/2_classify/buckets.tsv"
TIER80 = SINE + "/2_classify/bm_rlb_tier80.tsv"
QUERY = SINE + "/0_extract/SINE_query.tsv"

SOURCES = ("Repbase", "Dfam", "HiTE", "EDTA", "RM2")
DENOVO = ("HiTE", "EDTA", "RM2")
TAGS = ("Confirmed", "Corrected", "Recovered", "Exempted", "Unverified")
BUCKET_ORDER = ("A_true_SINE", "B1_chimeric", "B2_overextended",
                "C_mislabeled", "D_unresolved")
TRUE_BUCKET = "A_true_SINE"


# ---------- generic helpers ----------

def parse_header(line):
    """Returns (seq_id, source, diag_tag, cls, superfamily)."""
    ident = line[1:].split()[0]
    name, _, label = ident.partition("#")
    cls, _, sup = label.partition("/")
    src = "NA"
    for s in SOURCES:
        if name.startswith(s + "_"):
            src = s
            break
    rest = name[len(src) + 1:] if src != "NA" else name
    tag = "NA"
    for t in TAGS:
        if rest.startswith(t + "_"):
            tag = t
            break
    return ident, src, tag, (cls or "Unknown"), (sup or "Unknown")


def read_fasta(path):
    header = None
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, n
                header = line.rstrip("\n")
                n = 0
            else:
                n += len(line.strip())
    if header is not None:
        yield header, n


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            yield dict(zip(head, line.rstrip("\n").split("\t")))


def write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("OK: wrote %s (%d data rows)" % (os.path.basename(path), len(rows)))


def pct(a, b):
    return "%.4f" % (a / b) if b else "0.0000"


# ---------- load the merged and final libraries ----------

def load_lib(path):
    recs = []
    for header, ln in read_fasta(path):
        ident, src, tag, cls, sup = parse_header(header)
        recs.append((ident, src, tag, cls, sup, ln))
    return recs


# ---------- panels ----------

def panel1(out, merged, final):
    rows = []
    for stage, recs in (("merged", merged), ("final", final)):
        n_all = bp_all = 0
        for src in SOURCES:
            n = sum(1 for r in recs if r[1] == src)
            bp = sum(r[5] for r in recs if r[1] == src)
            rows.append([stage, src, n, bp])
            n_all += n
            bp_all += bp
        rows.append([stage, "TOTAL", n_all, bp_all])
    write_tsv(os.path.join(out, "p1_source_composition.tsv"),
              ["stage", "source", "n_seq", "n_bp"], rows)
    return rows


def panel2(out, merged):
    rep = json.load(open(REPORT))
    rows = []
    for tool in DENOVO:
        d = rep[tool]
        ci = d["1_Confidence_Index"]
        counts = d["2_Repair_Statistics"]["Counts"]
        total = sum(counts[t] for t in TAGS)
        for t in TAGS:
            rows.append([tool, t, counts[t], pct(counts[t], total), total,
                         ci["Normalized_Score"], ci["Absolute_Score"],
                         ci["Scored_Count"], ci["Total_Count"],
                         d["2_Repair_Statistics"]["Repair_Rate_Percent"]])
    write_tsv(os.path.join(out, "p2_diag_tags.tsv"),
              ["tool", "diag_tag", "n", "frac_of_tool", "n_tool_total",
               "normalized_score", "absolute_score", "scored_count",
               "total_count", "repair_rate_percent"], rows)

    # Verification: the tag counts in the JSON must match the tags on the merged-library headers cell by cell
    obs = defaultdict(int)
    for _, src, tag, _, _, _ in merged:
        if src in DENOVO:
            obs[(src, tag)] += 1
    bad = 0
    for r in rows:
        if obs[(r[0], r[1])] != r[2]:
            bad += 1
            print("WARNING: %s %s JSON=%d merged library=%d" % (r[0], r[1], r[2], obs[(r[0], r[1])]))
    print("OK: p2 cross-checked against the merged-library header tags, %d cells inconsistent" % bad)
    return rows


def panel3(out, merged):
    agg = defaultdict(lambda: [0, 0])
    for _, src, _, cls, _, ln in merged:
        a = agg[(src, cls)]
        a[0] += 1
        a[1] += ln
    rows = []
    for src in SOURCES:
        for (s, cls), (n, bp) in sorted(agg.items(), key=lambda kv: -kv[1][0]):
            if s == src:
                rows.append([src, cls, n, bp])
    write_tsv(os.path.join(out, "p3_class_composition.tsv"),
              ["source", "class", "n", "bp"], rows)
    return rows


def panel4(out, merged):
    rows = [[r[0], r[1], r[2], r[3], r[4], r[5]] for r in merged]
    write_tsv(os.path.join(out, "p4_length_by_class.tsv"),
              ["seq_id", "source", "diag_tag", "class", "superfamily", "length"], rows)
    return rows


def panel5(out, cov, tier):
    rows = []
    for r in cov:
        src = r["source"]
        rows.append([r["seq_id"], src, r["diag_tag"], r["superfamily"],
                     int(r["qlen"]), int(r["sine_bp"]), r["sine_frac"],
                     r["any_frac"], r["dom_class"], r["bucket"],
                     "YES" if src == "Repbase" else "NO",
                     tier.get(r["seq_id"], ("NA", "NA"))[0],
                     tier.get(r["seq_id"], ("NA", "NA"))[1]])
    rows.sort(key=lambda x: (SOURCES.index(x[1]), -x[4]))
    write_tsv(os.path.join(out, "p5_sine_lengths.tsv"),
              ["seq_id", "source", "diag_tag", "superfamily", "length",
               "sine_bp", "sine_frac", "any_frac", "dom_class", "bucket",
               "is_gold_reference", "tier80_has_partner", "tier80_gold_class"], rows)
    return rows


def panel6(out, cov):
    agg = defaultdict(lambda: [0, 0, 0, 0, 0])   # n, qlen, sine, other, none
    for r in cov:
        qlen = int(r["qlen"])
        sine = int(r["sine_bp"])
        any_bp = int(r["any_bp"])
        a = agg[r["source"]]
        a[0] += 1
        a[1] += qlen
        a[2] += sine
        a[3] += any_bp - sine
        a[4] += qlen - any_bp
    rows = []
    for src in SOURCES:
        n, qlen, sine, other, none = agg[src]
        rows.append([src, n, qlen, sine, other, none,
                     pct(sine, qlen), pct(other, qlen), pct(none, qlen)])
    write_tsv(os.path.join(out, "p6_base_fate.tsv"),
              ["source", "n_seq", "bp_total", "bp_gold_SINE", "bp_gold_nonSINE",
               "bp_unassigned", "frac_gold_SINE", "frac_gold_nonSINE",
               "frac_unassigned"], rows)
    return rows


def panel7(out):
    """The old five-bucket long table; takes only the strict block of buckets.tsv.

    Since 2026-08-17 the first column of the upstream buckets.tsv is judgement, and the strict
    block (old five buckets) coexists with the gold block (new six buckets, with E_truncated added);
    without filtering, the row count doubles and two conventions get mixed into one table.
    This is pinned to strict, so p7's convention and contents are byte-for-byte identical to what
    they were before the change.
    The new six-bucket data does not come through here: it is p10_buckets6_sine.tsv, produced by
    make_scatter2d_sine.py, which panels (E) and (G) read.
    """
    rows = []
    for r in read_tsv(BUCKETS):
        if r["judgement"] != "strict":
            continue
        for b in BUCKET_ORDER:
            rows.append([r["source"], b, int(r["n_" + b]), int(r["bp_" + b]),
                         int(r["n_total"]), int(r["bp_total"])])
    write_tsv(os.path.join(out, "p7_buckets.tsv"),
              ["source", "bucket", "n", "bp", "n_source_total", "bp_source_total"], rows)
    return rows


def panel8(out, cov):
    """The filtering-scenario ledger for the 88 EDTA+RM2 entries.

    True SINE = bucket A_true_SINE; false SINE = the other four buckets (B1/B2/C/D).
    Discard rules: drop_all_SINE discards everything; len_cap_X discards entries with length > X.
    """
    pool = [r for r in cov if r["source"] in ("EDTA", "RM2")]
    scen = [("no_filter", "keep all", lambda L: False),
            ("drop_all_SINE", "drop every SINE-labelled seq", lambda L: True),
            ("len_cap_600", "drop length > 600 bp", lambda L: L > 600),
            ("len_cap_800", "drop length > 800 bp", lambda L: L > 800),
            ("len_cap_1000", "drop length > 1000 bp", lambda L: L > 1000)]
    rows = []
    for grp in ("EDTA", "RM2", "EDTA+RM2"):
        sub = pool if grp == "EDTA+RM2" else [r for r in pool if r["source"] == grp]
        for name, rule, drop in scen:
            acc = defaultdict(lambda: [0, 0])
            for r in sub:
                L = int(r["qlen"])
                is_true = r["bucket"] == TRUE_BUCKET
                d = drop(L)
                key = ("dropped" if d else "kept",
                       "true" if is_true else "false")
                acc[key][0] += 1
                acc[key][1] += L
                acc[("all", "all")][0] += 1
                acc[("all", "all")][1] += L

            def g(k):
                return acc[k][0], acc[k][1]

            n_all, bp_all = g(("all", "all"))
            n_dt, bp_dt = g(("dropped", "true"))
            n_df, bp_df = g(("dropped", "false"))
            n_kt, bp_kt = g(("kept", "true"))
            n_kf, bp_kf = g(("kept", "false"))
            rows.append([grp, name, rule, n_all, bp_all,
                         n_dt + n_df, bp_dt + bp_df,
                         n_kt + n_kf, bp_kt + bp_kf,
                         n_dt, bp_dt, n_df, bp_df, n_kf, bp_kf, n_kt, bp_kt,
                         pct(n_df, n_df + n_kf), pct(n_dt, n_dt + n_kt)])
    write_tsv(os.path.join(out, "p8_filter_scenarios.tsv"),
              ["group", "scenario", "rule", "n_total", "bp_total",
               "n_dropped", "bp_dropped", "n_kept", "bp_kept",
               "n_true_sine_lost", "bp_true_sine_lost",
               "n_false_sine_removed", "bp_false_sine_removed",
               "n_false_sine_kept", "bp_false_sine_kept",
               "n_true_sine_kept", "bp_true_sine_kept",
               "frac_false_sine_removed", "frac_true_sine_lost"], rows)
    return rows


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out, exist_ok=True)

    merged = load_lib(MERGED)
    final = load_lib(FINAL)
    print("OK: merged library %d entries, final library %d entries" % (len(merged), len(final)))
    if any(r[1] == "NA" for r in merged):
        print("WARNING: %d entries of the merged library have a header whose source cannot be identified"
              % sum(1 for r in merged if r[1] == "NA"))

    cov = list(read_tsv(COVERAGE))
    query = list(read_tsv(QUERY))
    if len(cov) != len(query):
        print("WARNING: coverage %d entries != SINE_query %d entries" % (len(cov), len(query)))
    tier = {}
    for r in read_tsv(TIER80):
        tier[r["seq_id"]] = (r["has_partner"], r["gold_class"])

    # Verification: the lengths in coverage must match the actual lengths of the same-named
    # sequences in the merged library
    mlen = {r[0]: r[5] for r in merged}
    bad = sum(1 for r in cov if mlen.get(r["seq_id"]) != int(r["qlen"]))
    print("OK: coverage lengths cross-checked against the merged library, %d entries inconsistent" % bad)

    panel1(out, merged, final)
    panel2(out, merged)
    panel3(out, merged)
    panel4(out, merged)
    panel5(out, cov, tier)
    panel6(out, cov)
    panel7(out)
    panel8(out, cov)
    print("OK: everything written to %s" % out)


if __name__ == "__main__":
    main()
