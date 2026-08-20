#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Aggregate the provenance table into the nodes and edges of the Sankey diagram.

Left side  = (source, raw label); each source keeps only its top N contributors, the
rest are merged into that source's Other.
Right side = canonical label; only the top M are kept, the rest merged into Other.
Edge width = number of sequences. Totals are conserved left to right (merged-library
convention, i.e. before step2 redundancy removal).

Usage: python build_sankey_data.py <species> [entries kept per source] [entries kept on the right]
       species = Arabidopsis | Rice | Corn | Fruitfly | Zebrafish | ALL
"""

import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TRACE = os.path.join(os.path.dirname(HERE), "1_trace", "trace_table.tsv")

SPECIES = sys.argv[1] if len(sys.argv) > 1 else "Rice"
TOP_SRC = int(sys.argv[2]) if len(sys.argv) > 2 else 8
TOP_NORM = int(sys.argv[3]) if len(sys.argv) > 3 else 12

SRC_ORDER = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]
EMPTY = "(no label)"
OTHER = "Other"

rows = [l.rstrip("\n").split("\t") for l in open(TRACE)][1:]
if SPECIES != "ALL":
    rows = [r for r in rows if r[0] == SPECIES]
if not rows:
    sys.exit(f"Error: no data for species {SPECIES}")

# raw edges: (source, raw label) -> canonical label
raw_edges = collections.Counter()
for sp, src, sid, raw, norm, tag, fin in rows:
    raw_edges[(src, raw if raw else EMPTY, norm)] += 1

# left side: take the top contributors within each source
src_label_tot = collections.defaultdict(collections.Counter)
for (src, raw, norm), n in raw_edges.items():
    src_label_tot[src][raw] += n
keep_left = {}
for src in SRC_ORDER:
    keep_left[src] = set(k for k, _ in src_label_tot[src].most_common(TOP_SRC))

# right side: take the global top by sequence count
norm_tot = collections.Counter()
for (src, raw, norm), n in raw_edges.items():
    norm_tot[norm] += n
keep_right = set(k for k, _ in norm_tot.most_common(TOP_NORM))

# collapse
edges = collections.Counter()
for (src, raw, norm), n in raw_edges.items():
    L = raw if raw in keep_left[src] else OTHER
    R = norm if norm in keep_right else OTHER
    edges[(src, L, R)] += n

left_nodes = collections.Counter()
right_nodes = collections.Counter()
for (src, L, R), n in edges.items():
    left_nodes[(src, L)] += n
    right_nodes[R] += n

# How many label types actually got folded into Other has to be stated on the figure,
# otherwise readers assume the information was simply erased
other_n = {}
for src in SRC_ORDER:
    other_n[("left", src)] = sum(1 for k in src_label_tot[src]
                                 if k not in keep_left[src])
other_n[("right", "")] = sum(1 for k in norm_tot if k not in keep_right)

total = sum(edges.values())
kept_left_seq = sum(n for (src, L), n in left_nodes.items() if L != OTHER)
kept_right_seq = sum(n for R, n in right_nodes.items() if R != OTHER)

# Two different conventions; either may be quoted on the figure but they must never be mixed:
#   variants = number of (source, label) combinations, so the same string in several
#              sources is counted several times
#   distinct = number of distinct label strings after deduplication
n_variants = sum(len(src_label_tot[s]) for s in SRC_ORDER)
n_distinct = len(set(raw for src in SRC_ORDER for raw in src_label_tot[src]))
n_norm_all = len(norm_tot)
with open(os.path.join(HERE, f"sankey_{SPECIES}_meta.tsv"), "w") as fh:
    fh.write("key\tvalue\n")
    for k, v in [("species", SPECIES), ("total_seq", total),
                 ("n_raw_variants", n_variants), ("n_raw_distinct", n_distinct),
                 ("n_norm_labels", n_norm_all),
                 ("left_named_frac", f"{kept_left_seq/total:.4f}"),
                 ("right_named_frac", f"{kept_right_seq/total:.4f}")]:
        fh.write(f"{k}\t{v}\n")
print(f"Raw labels: {n_variants} (source, label) combinations = {n_distinct} distinct strings")
print(f"Canonical labels: {n_norm_all} types")

print(f"Species {SPECIES}   total sequences {total}   parameters top{TOP_SRC} per source, top{TOP_NORM} on the right")
print(f"Left-side nodes {len(left_nodes)} (including {sum(1 for k in left_nodes if k[1]==OTHER)} Other), "
      f"named coverage {kept_left_seq/total*100:.1f}%")
print(f"Right-side nodes {len(right_nodes)}, named coverage {kept_right_seq/total*100:.1f}%")
print(f"Edges {len(edges)}")
print()

print("Left side (grouped by source, counts in parentheses):")
for src in SRC_ORDER:
    items = sorted([(L, n) for (s, L), n in left_nodes.items() if s == src],
                   key=lambda x: -x[1])
    tot = sum(n for _, n in items)
    body = "  ".join(f"{L}({n})" for L, n in items)
    print(f"  {src:<9}{tot:>7}   {body}")

print()
print("Right side (ranked by count):")
for R, n in sorted(right_nodes.items(), key=lambda x: -x[1]):
    print(f"  {R:<28}{n:>7}")

base = os.path.join(HERE, f"sankey_{SPECIES}")
with open(base + "_edges.tsv", "w") as fh:
    fh.write("source\tleft_label\tright_label\tcount\n")
    for (src, L, R), n in sorted(edges.items(), key=lambda x: (-x[1], x[0])):
        fh.write(f"{src}\t{L}\t{R}\t{n}\n")
with open(base + "_nodes.tsv", "w") as fh:
    fh.write("side\tsource\tlabel\tcount\tn_merged_labels\n")
    for (src, L), n in sorted(left_nodes.items(), key=lambda x: (SRC_ORDER.index(x[0][0]), -x[1])):
        m = other_n[("left", src)] if L == OTHER else 1
        fh.write(f"left\t{src}\t{L}\t{n}\t{m}\n")
    for R, n in sorted(right_nodes.items(), key=lambda x: -x[1]):
        m = other_n[("right", "")] if R == OTHER else 1
        fh.write(f"right\t\t{R}\t{n}\t{m}\n")
print(f"\nOutput: {base}_edges.tsv / {base}_nodes.tsv")
