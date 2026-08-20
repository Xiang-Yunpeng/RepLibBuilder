#!/usr/bin/env python3
"""
rename_TAIR10_TE.py
Rewrites the sequence IDs of TAIR10_TE.fa into RepeatMasker-compatible form.

The original header looks like:
    >AT1TE52125|-|15827287|15838845|ATHILA2|LTR/Gypsy|11559 bp
The new header looks like:
    >AT1TE52125_ATHILA2#LTR/Gypsy strand=- loc=15827287-15838845 len=11559 bp

Usage:
    python rename_TAIR10_TE.py <input.fa> <output.fa> [--fix-map FIX_MAP.tsv] [--report REPORT.txt]

Optional arguments:
    --fix-map FIX_MAP.tsv   patch mapping table (TSV, 2 or 3 columns; see the comments in class_fix_map.tsv)
    --report  REPORT.txt    output path for the report of non-conforming classifications; default '<output.fa>.bad_class_report.txt'

Behaviour:
    - if field 6 is not in 'Class/Subclass' form, a replacement is first looked up in the fix-map
    - if it is still non-conforming after replacement, it is written to the report
    - the report is deduplicated by (classification, family), sorted by descending occurrence count, with the first 3 example loci attached
"""

import sys
import re
import argparse
from collections import defaultdict


RM_CLASS_RE = re.compile(r"^[A-Za-z][\w-]*\??\/[\w-]+$")  # allows 'Class?/Subclass'
SAFE_NAME_RE = re.compile(r"[^\w\-.]")
# single-token forms without a Subclass that RepeatMasker accepts
SINGLE_TOKEN_OK = {
    "Unknown", "Simple_repeat", "Low_complexity",
    "tRNA", "rRNA", "snRNA", "scRNA", "srpRNA", "Satellite",
}


def is_valid_classif(s):
    return bool(RM_CLASS_RE.match(s)) or s in SINGLE_TOKEN_OK


def safe(s):
    return SAFE_NAME_RE.sub("_", s.strip())


def load_fix_map(path):
    """
    Loads the patch mapping table. Returns (by_pair, by_classif).
        by_pair[(classif, family)] = new_classif    # 3 columns, higher priority
        by_classif[classif]        = new_classif    # 2 columns, fallback
    """
    by_pair = {}
    by_classif = {}
    with open(path, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n").rstrip("\r")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) == 2:
                bad_cls, new_cls = parts[0].strip(), parts[1].strip()
                if bad_cls and new_cls:
                    by_classif[bad_cls] = new_cls
            elif len(parts) == 3:
                bad_cls, fam, new_cls = (p.strip() for p in parts)
                if bad_cls and fam and new_cls:
                    by_pair[(bad_cls, fam)] = new_cls
            else:
                print(f"[WARNING] line {lineno} of the patch table has neither 2 nor 3 fields, skipped: {line!r}",
                      file=sys.stderr)
    return by_pair, by_classif


def apply_fix(classif, family, by_pair, by_classif):
    """Looks up (classif, family) first, then classif. Returns the input unchanged if neither is found."""
    if (classif, family) in by_pair:
        return by_pair[(classif, family)], "pair"
    if classif in by_classif:
        return by_classif[classif], "classif"
    return classif, None


def reformat_header(header_line, stats, bad_records, by_pair, by_classif):
    raw = header_line[1:].rstrip("\n").rstrip("\r")
    fields = raw.split("|")

    if len(fields) < 6:
        stats["malformed"] += 1
        if len(stats["malformed_examples"]) < 5:
            stats["malformed_examples"].append(raw)
        return ">" + raw

    locus = safe(fields[0])
    strand = fields[1].strip()
    start = fields[2].strip()
    end = fields[3].strip()
    family = safe(fields[4])
    classif_orig = fields[5].strip()
    length_field = fields[6].strip() if len(fields) >= 7 else ""

    classif, fix_kind = apply_fix(classif_orig, family, by_pair, by_classif)
    if fix_kind:
        stats["fixed"] += 1

    if not is_valid_classif(classif):
        stats["bad_class"] += 1
        rec = bad_records[(classif, family)]
        rec["count"] += 1
        if len(rec["loci"]) < 3:
            rec["loci"].append(locus)

    new_name = f"{locus}_{family}#{classif}"

    desc_parts = []
    if strand:
        desc_parts.append(f"strand={strand}")
    if start and end:
        desc_parts.append(f"loc={start}-{end}")
    if length_field:
        desc_parts.append(f"len={length_field}")
    desc = " ".join(desc_parts)

    stats["renamed"] += 1
    if desc:
        return f">{new_name} {desc}"
    return f">{new_name}"


def write_bad_class_report(report_path, bad_records, total_seqs):
    by_class = defaultdict(int)
    for (classif, family), rec in bad_records.items():
        by_class[classif] += rec["count"]
    sorted_classes = sorted(by_class.items(), key=lambda kv: (-kv[1], kv[0]))
    total_bad = sum(by_class.values())

    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write("# Bad-classification report for TAIR10 TE renaming\n")
        fh.write(f"# Total sequences scanned       : {total_seqs}\n")
        fh.write(f"# Sequences with bad classif    : {total_bad}\n")
        fh.write(f"# Distinct bad classif strings  : {len(by_class)}\n")
        fh.write(f"# Distinct (classif, family)    : {len(bad_records)}\n")
        fh.write("#\n")
        fh.write("# RepeatMasker expects 'Class/Subclass' (e.g. 'LTR/Gypsy').\n")
        fh.write("# Anything not matching that pattern -- AFTER applying the fix map -- is here.\n")
        fh.write("#\n")
        fh.write("classif\tfamily\tcount\texample_loci\n")

        per_class_groups = defaultdict(list)
        for (classif, family), rec in bad_records.items():
            per_class_groups[classif].append((family, rec["count"], rec["loci"]))

        for classif, _ in sorted_classes:
            groups = sorted(per_class_groups[classif], key=lambda x: (-x[1], x[0]))
            for family, count, loci in groups:
                fh.write(f"{classif}\t{family}\t{count}\t{','.join(loci)}\n")


def main():
    ap = argparse.ArgumentParser(description="Rename TAIR10 TE FASTA for RepeatMasker.")
    ap.add_argument("input_fa")
    ap.add_argument("output_fa")
    ap.add_argument("--fix-map", default=None,
                    help="TSV with 2 or 3 columns; see class_fix_map.tsv")
    ap.add_argument("--report", default=None,
                    help="Path for the bad-classification report (default: <output>.bad_class_report.txt)")
    args = ap.parse_args()

    report_path = args.report or (args.output_fa + ".bad_class_report.txt")

    by_pair, by_classif = ({}, {})
    if args.fix_map:
        by_pair, by_classif = load_fix_map(args.fix_map)
        print(f"[OK] patch mapping loaded: {len(by_pair)} 3-column rules, {len(by_classif)} 2-column rules",
              file=sys.stderr)

    stats = {"total": 0, "renamed": 0, "fixed": 0, "malformed": 0,
             "malformed_examples": [], "bad_class": 0}
    bad_records = defaultdict(lambda: {"count": 0, "loci": []})

    with open(args.input_fa, "r", encoding="utf-8") as fin, \
         open(args.output_fa, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                stats["total"] += 1
                fout.write(reformat_header(line, stats, bad_records,
                                           by_pair, by_classif) + "\n")
            else:
                fout.write(line)

    print(f"[OK] total sequences: {stats['total']}", file=sys.stderr)
    print(f"[OK] renamed: {stats['renamed']}", file=sys.stderr)
    if args.fix_map:
        print(f"[OK] classifications corrected via the patch table: {stats['fixed']}", file=sys.stderr)
    if stats["malformed"]:
        print(f"[WARNING] sequences whose header has too few fields (<6): {stats['malformed']}", file=sys.stderr)
        for x in stats["malformed_examples"]:
            print(f"    - {x}", file=sys.stderr)
    if stats["bad_class"]:
        print(f"[WARNING] classifications still non-conforming after patching: {stats['bad_class']}", file=sys.stderr)
        write_bad_class_report(report_path, bad_records, stats["total"])
        print(f"[OK] non-conforming classification report: {report_path}", file=sys.stderr)
    else:
        print(f"[OK] all classifications conform to the 'Class/Subclass' format", file=sys.stderr)
    print(f"[OK] output FASTA: {args.output_fa}", file=sys.stderr)


if __name__ == "__main__":
    main()
