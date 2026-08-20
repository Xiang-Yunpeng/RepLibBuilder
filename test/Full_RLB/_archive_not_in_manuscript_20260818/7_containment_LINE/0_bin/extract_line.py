#!/usr/bin/env python3
"""Extracts the LINE entries from the RLB step1 merged library and splits them by source into query (EDTA+RM2) and subject (HiTE).

Usage: extract_line.py <step1_combined_raw.fa> <output directory>
"""
import os
import sys

QUERY_SRC = ("EDTA", "RM2")
SUBJECT_SRC = ("HiTE",)


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:], []
            else:
                buf.append(line)
    if name is not None:
        yield name, "".join(buf)


def source_of(header):
    return header.split("_", 1)[0]


def top_class(header):
    if "#" not in header:
        return ""
    return header.rsplit("#", 1)[1].split("/", 1)[0].upper()


def main():
    fa, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)

    picked = {"query": [], "subject": []}
    for name, seq in read_fasta(fa):
        if top_class(name) != "LINE":
            continue
        src = source_of(name)
        if src in QUERY_SRC:
            picked["query"].append((name, seq))
        elif src in SUBJECT_SRC:
            picked["subject"].append((name, seq))

    for kind, path in (("query", "query_EDTA_RM2.fa"), ("subject", "subject_HiTE.fa")):
        with open(os.path.join(outdir, path), "w") as out:
            for name, seq in picked[kind]:
                out.write(">%s\n%s\n" % (name, seq))

    with open(os.path.join(outdir, "counts.tsv"), "w") as out:
        out.write("role\tsource\tn\n")
        for kind in ("query", "subject"):
            per = {}
            for name, _ in picked[kind]:
                per[source_of(name)] = per.get(source_of(name), 0) + 1
            for src in sorted(per):
                out.write("%s\t%s\t%d\n" % (kind, src, per[src]))

    n_q = len(picked["query"])
    n_s = len(picked["subject"])
    print("OK: query(EDTA+RM2) %d entries, subject(HiTE) %d entries" % (n_q, n_s))
    if n_q == 0 or n_s == 0:
        print("WARNING: one side has 0 entries; the containment test cannot be run for this species")


if __name__ == "__main__":
    main()
