#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Quantify the scale of namespace convergence: number of raw label types per source
-> number of canonical label types after normalization.

The numbers this step produces can go straight into the main text and the three-line
tables, and they also decide whether the Sankey diagram will fit at all.

Honesty requirement (important): the count of raw label types must be reported in
strata, not lumped together as "N synonyms were unified". The HiTE raw labels contain
a large number of one-off malformed strings (headers with no # at all, or a coordinate
fragment sitting in the label position). Those are "dirty data of the source library
itself being absorbed by RLB", which is a different matter from "genuine cross-source
synonyms being collapsed".
"""

import collections
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TRACE = os.path.join(os.path.dirname(HERE), "1_trace", "trace_table.tsv")
OUT = os.path.join(HERE, "label_space_summary.tsv")

SP = ["Arabidopsis", "Rice", "Corn", "Fruitfly", "Zebrafish"]
SRC = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]

rows = [l.rstrip("\n").split("\t") for l in open(TRACE)][1:]

by = collections.defaultdict(list)
for sp, src, sid, raw, norm, tag, fin in rows:
    by[(sp, src)].append((raw, norm))

out = [("species", "source", "n_seq", "n_raw_label", "n_raw_recurrent",
        "n_raw_once", "n_empty_label", "n_norm_label", "convergence_ratio")]

print("Three numbers per cell: raw label types / of which occurring >=2 times / entries with an empty label")
head = f"{'':<13}" + "".join(f"{s:>21}" for s in SRC)
print(head)
for sp in SP:
    cells = []
    for src in SRC:
        pairs = by[(sp, src)]
        craw = collections.Counter(r for r, _ in pairs)
        n_empty = craw.get("", 0)
        named = {k: v for k, v in craw.items() if k != ""}
        n_once = sum(1 for v in named.values() if v == 1)
        n_rec = len(named) - n_once
        n_norm = len(set(n for _, n in pairs))
        ratio = len(craw) / n_norm if n_norm else 0
        cells.append(f"{len(craw):>5} /{n_rec:>4} /{n_empty:>5}")
        out.append((sp, src, str(len(pairs)), str(len(craw)), str(n_rec),
                    str(n_once), str(n_empty), str(n_norm), f"{ratio:.2f}"))
    print(f"{sp:<13}" + "".join(f"{c:>21}" for c in cells))

print()
print("=== Global (all five species and five sources pooled) ===")
all_raw = set(r for r, _ in [(x[3], x[4]) for x in rows])
all_norm = set(x[4] for x in rows)
all_edge = set((x[3], x[4]) for x in rows)
craw_all = collections.Counter(x[3] for x in rows)
once_all = sum(1 for k, v in craw_all.items() if v == 1 and k != "")
print(f"distinct raw labels    {len(all_raw)}  (of which {once_all} occur only once)")
print(f"distinct canonical labels  {len(all_norm)}")
print(f"distinct flow edges    {len(all_edge)}")
print(f"total sequences        {len(rows)}")

print()
print("=== Global distribution of canonical labels (right side of the Sankey) ===")
for k, v in collections.Counter(x[4] for x in rows).most_common(30):
    print(f"  {k:<30}{v:>7}")

print()
print("=== Raw label types per source (deduplicated, pooled across species) ===")
for src in SRC:
    labs = set(x[3] for x in rows if x[1] == src)
    print(f"  {src:<10}{len(labs):>5} types")

with open(OUT, "w") as fh:
    for r in out:
        fh.write("\t".join(r) + "\n")
print(f"\nOutput: {OUT}")
