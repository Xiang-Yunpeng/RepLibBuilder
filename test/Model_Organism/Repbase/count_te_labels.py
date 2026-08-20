#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
count_te_labels.py  (v2)

Counts the occurrences of classification labels (the part of the header after `#`)
across multiple TE library FASTA files.

Changes (v2):
  - HiTE-style bare headers (no '#', e.g. '>Chr24:3639803-3640168-tir_0-tsd_AAT')
    are semantically equivalent to 'Unknown' and are therefore counted directly as 'Unknown'.
  - The number of bare headers per library is also counted separately and reported in the
    summary, so that HiTE-style (bare) can be told apart from an explicit '#Unknown'.
  - Genuinely malformed 'name#' (a '#' present but an empty label) is still recorded as
    '__empty_label__' and is not merged into Unknown.

Outputs:
  - <species>__<source>.counts.txt  (single library, including bare/empty counts)
  - all_libs_label_matrix.tsv       (wide matrix)
  - all_unique_labels.txt           (union across libraries)
  - summary.txt                     (with bare_headers / empty_labels columns)
"""

from __future__ import annotations
import os
import sys
from collections import Counter
from pathlib import Path

# ---------------------------------------------------------------------------
# 1) list of libraries to be counted
# ---------------------------------------------------------------------------
LIBRARIES: dict[tuple[str, str], str] = {
    # ----- authoritative public libraries -----
    ("Zea_mays",                "Repbase_MTEC"):    "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Repbase/Corn/Corn_TE02052020.fa",
    ("Drosophila_melanogaster", "Repbase_MCTE"):    "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Repbase/Fruitfly/MCTE_renamed.fasta",
    ("Oryza_sativa",            "Repbase_riceTE"):  "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Repbase/Rice/rice7.0.0.liban",
    ("Arabidopsis_thaliana",    "Repbase_TAIR10"):  "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Repbase/Thalecress/TAIR10_TE_renamed.fa",

    # ----- Arabidopsis thaliana de novo -----
    ("Arabidopsis_thaliana",    "HiTE"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa",
    ("Arabidopsis_thaliana",    "EDTA"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/4_EDTA_mask/1_EDTA/EDTA_result/Arabidopsis_thaliana.fa.mod.EDTA.TElib.fa",
    ("Arabidopsis_thaliana",    "RM2"):  "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/5_RM2_mask/1_RM2/1_build_db/build_db_result/Arabidopsis_thaliana_db-families.fa",

    # ----- Danio rerio de novo -----
    ("Danio_rerio",             "HiTE"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa",
    ("Danio_rerio",             "EDTA"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/4_EDTA_mask/1_EDTA/EDTA_result/Danio_rerio_normalized.fa.mod.EDTA.TElib.fa",
    ("Danio_rerio",             "RM2"):  "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/5_RM2_mask/1_RM2/1_build_db/build_db_result/Danio_rerio_db-families.fa",

    # ----- Oryza sativa de novo -----
    ("Oryza_sativa",            "HiTE"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Oryza_sativa/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa",
    ("Oryza_sativa",            "EDTA"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Oryza_sativa/4_EDTA_mask/1_EDTA/EDTA_result/Oryza_sativa.fa.mod.EDTA.TElib.fa",
    ("Oryza_sativa",            "RM2"):  "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Oryza_sativa/5_RM2_mask/1_RM2/1_build_db/build_db_result/Oryza_sativa_db-families.fa",

    # ----- Drosophila melanogaster de novo -----
    ("Drosophila_melanogaster", "HiTE"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa",
    ("Drosophila_melanogaster", "EDTA"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/4_EDTA_mask/1_EDTA/EDTA_result/Drosophila_melanogaster.fa.mod.EDTA.TElib.fa",
    ("Drosophila_melanogaster", "RM2"):  "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/5_RM2_mask/1_RM2/1_build_db/build_db_result/Drosophila_melanogaster_db-families.fa",

    # ----- Zea mays de novo -----
    ("Zea_mays",                "HiTE"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa",
    ("Zea_mays",                "EDTA"): "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/4_EDTA_mask/1_EDTA/EDTA_result/Zea_mays_normalized.fa.mod.EDTA.TElib.fa",
    ("Zea_mays",                "RM2"):  "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/5_RM2_mask/1_RM2/1_build_db/build_db_result/Zea_mays_db-families.fa",
}

OUTDIR = Path("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Repbase/label_audit")

# used in the summary to recognise "unknown in the broad sense"
_UNKNOWN_LIKE = {"unknown", "unspecified", "unclassified", "na", "n/a", "__empty_label__"}


# ---------------------------------------------------------------------------
# 2) parsing logic
# ---------------------------------------------------------------------------
def extract_label(header: str) -> tuple[str, str]:
    """
    Returns (label, kind).
      kind in {'normal', 'bare', 'empty'}
        normal : header of the form 'name#Class/Family ...'
        bare   : header with no '#' (HiTE-style unclassified) -> label goes straight to 'Unknown'
        empty  : header of the form 'name#' (a '#' present but nothing after it) -> label = '__empty_label__'
    """
    line = header.lstrip(">").rstrip("\n").rstrip("\r")
    token = line.split()[0] if line else ""
    if "#" not in token:
        # unclassified sequences from tools such as HiTE come with a bare header
        return ("Unknown", "bare")
    label = token.split("#", 1)[1]
    label = label.split("#", 1)[0]   # the very rare second-level '#'
    if not label:
        return ("__empty_label__", "empty")
    return (label, "normal")


def count_labels(fasta_path: str) -> tuple[Counter, int, int, int]:
    """
    Returns (Counter[label], total_seqs, bare_count, empty_count).
    """
    counter: Counter = Counter()
    total = 0
    bare = 0
    empty = 0
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                total += 1
                label, kind = extract_label(line)
                counter[label] += 1
                if kind == "bare":
                    bare += 1
                elif kind == "empty":
                    empty += 1
    return counter, total, bare, empty


# ---------------------------------------------------------------------------
# 3) main program
# ---------------------------------------------------------------------------
def main() -> int:
    OUTDIR.mkdir(parents=True, exist_ok=True)

    per_lib_counts: dict[str, Counter] = {}
    per_lib_totals: dict[str, int] = {}
    per_lib_bare:   dict[str, int] = {}
    per_lib_empty:  dict[str, int] = {}
    missing: list[str] = []

    for (species, source), path in LIBRARIES.items():
        lib_key = f"{species}__{source}"
        if not os.path.isfile(path):
            print(f"[WARN] missing file: {path}", file=sys.stderr)
            missing.append(f"{lib_key}\t{path}")
            continue

        counter, total, bare, empty = count_labels(path)
        per_lib_counts[lib_key] = counter
        per_lib_totals[lib_key] = total
        per_lib_bare[lib_key]   = bare
        per_lib_empty[lib_key]  = empty

        out_path = OUTDIR / f"{lib_key}.counts.txt"
        with open(out_path, "w", encoding="utf-8") as out:
            out.write(f"# library          : {lib_key}\n")
            out.write(f"# source           : {path}\n")
            out.write(f"# total_sequences  : {total}\n")
            out.write(f"# unique_labels    : {len(counter)}\n")
            out.write(f"# bare_headers     : {bare}   (no '#', merged into 'Unknown')\n")
            out.write(f"# empty_labels     : {empty}  (header 'name#' with no class)\n")
            out.write("# label\tcount\tpercent\n")
            for label, cnt in counter.most_common():
                pct = 100.0 * cnt / total if total else 0.0
                out.write(f"{label}\t{cnt}\t{pct:.2f}\n")
        print(f"[OK] {lib_key}: {total} seqs, {len(counter)} labels, "
              f"bare={bare}, empty={empty}  -> {out_path.name}")

    # cross-library matrix
    all_labels: Counter = Counter()
    for c in per_lib_counts.values():
        all_labels.update(c)

    matrix_path = OUTDIR / "all_libs_label_matrix.tsv"
    lib_keys = list(per_lib_counts.keys())
    with open(matrix_path, "w", encoding="utf-8") as out:
        out.write("label\ttotal\t" + "\t".join(lib_keys) + "\n")
        for label, total_cnt in all_labels.most_common():
            row = [label, str(total_cnt)]
            for k in lib_keys:
                row.append(str(per_lib_counts[k].get(label, 0)))
            out.write("\t".join(row) + "\n")

    # unique labels across libraries
    unique_path = OUTDIR / "all_unique_labels.txt"
    with open(unique_path, "w", encoding="utf-8") as out:
        out.write("# unique labels across all libraries (sorted by total count desc)\n")
        out.write("# label\ttotal_count\tn_libs_present\n")
        for label, total_cnt in all_labels.most_common():
            n_libs = sum(1 for k in lib_keys if per_lib_counts[k].get(label, 0) > 0)
            out.write(f"{label}\t{total_cnt}\t{n_libs}\n")

    # summary
    summary_path = OUTDIR / "summary.txt"
    with open(summary_path, "w", encoding="utf-8") as out:
        out.write("library\ttotal_seqs\tunique_labels\tunknown_pct\tbare_headers\tempty_labels\n")
        for k in lib_keys:
            total = per_lib_totals[k]
            n_uniq = len(per_lib_counts[k])
            unk = sum(v for lbl, v in per_lib_counts[k].items()
                      if lbl.lower() in _UNKNOWN_LIKE)
            unk_pct = 100.0 * unk / total if total else 0.0
            out.write(f"{k}\t{total}\t{n_uniq}\t{unk_pct:.2f}"
                      f"\t{per_lib_bare[k]}\t{per_lib_empty[k]}\n")
        if missing:
            out.write("\n# Missing files:\n")
            for m in missing:
                out.write(m + "\n")

    print(f"\n[DONE] outputs written to: {OUTDIR}")
    print(f"  - per-library counts : *.counts.txt ({len(per_lib_counts)} files)")
    print(f"  - cross-lib matrix   : {matrix_path.name}")
    print(f"  - unique label list  : {unique_path.name}")
    print(f"  - summary            : {summary_path.name}")
    if missing:
        print(f"[WARN] {len(missing)} file(s) missing, see summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
