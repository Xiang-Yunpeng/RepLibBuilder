#!/usr/bin/env python3
"""Applies the 80-80-80 rule to decide whether each LINE from EDTA/RM2 is contained within a single HiTE LINE.

Criteria (Wicker et al. 2007; coverage is computed on the shorter sequence, i.e. the query side):
  - HSP identity >= 80%
  - HSP alignment length >= 80 bp
  - after the qualifying HSPs of the same (query, subject) pair are merged in query coordinates, they cover >= 80% of the query length
If any single HiTE sequence satisfies the above, the query is judged contained.

Usage: containment.py <query.fa> <query_vs_HiTE.m6> <output directory>
"""
import os
import sys

MIN_PIDENT = 80.0
MIN_ALN = 80
COV_CUT = 0.80


def read_query_lengths(path):
    lens, order = {}, []
    name, n = None, 0
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    lens[name] = n
                name, n = line[1:], 0
                order.append(name)
            else:
                n += len(line)
    if name is not None:
        lens[name] = n
    return lens, order


def merged_length(intervals):
    intervals.sort()
    total, cur_s, cur_e = 0, None, None
    for s, e in intervals:
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    if cur_s is not None:
        total += cur_e - cur_s + 1
    return total


def main():
    qfa, m6, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    qlen, order = read_query_lengths(qfa)

    pairs = {}
    with open(m6) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q, s, pident, aln = f[0], f[1], float(f[2]), int(f[4])
            if pident < MIN_PIDENT or aln < MIN_ALN:
                continue
            qs, qe = int(f[7]), int(f[8])
            pairs.setdefault((q, s), []).append((min(qs, qe), max(qs, qe)))

    best = {}
    nsub = {}
    for (q, s), iv in pairs.items():
        cov = merged_length(iv) / qlen[q] if qlen.get(q) else 0.0
        nsub[q] = nsub.get(q, 0) + 1
        if q not in best or cov > best[q][1]:
            best[q] = (s, cov)

    rows = []
    for q in order:
        s, cov = best.get(q, ("NA", 0.0))
        rows.append({
            "qseqid": q,
            "source": q.split("_", 1)[0],
            "qlen": qlen[q],
            "n_hit_subjects": nsub.get(q, 0),
            "best_subject": s,
            "best_cov": round(cov, 4),
            "contained": "YES" if cov >= COV_CUT else "NO",
        })

    cols = ["qseqid", "source", "qlen", "n_hit_subjects", "best_subject", "best_cov", "contained"]
    with open(os.path.join(outdir, "containment_per_seq.tsv"), "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")

    def median(xs):
        xs = sorted(xs)
        if not xs:
            return 0.0
        m = len(xs) // 2
        return xs[m] if len(xs) % 2 else (xs[m - 1] + xs[m]) / 2

    with open(os.path.join(outdir, "containment_summary.tsv"), "w") as out:
        out.write("source\tn_total\tn_contained\tfrac_contained\tmedian_best_cov\tn_no_hit\n")
        for src in ("EDTA", "RM2", "ALL"):
            sel = rows if src == "ALL" else [r for r in rows if r["source"] == src]
            if not sel:
                continue
            n_c = sum(1 for r in sel if r["contained"] == "YES")
            n_0 = sum(1 for r in sel if r["n_hit_subjects"] == 0)
            out.write("%s\t%d\t%d\t%.4f\t%.4f\t%d\n" % (
                src, len(sel), n_c, n_c / len(sel),
                median([r["best_cov"] for r in sel]), n_0))

    print("OK: %d queries in total" % len(rows))
    for src in ("EDTA", "RM2", "ALL"):
        sel = rows if src == "ALL" else [r for r in rows if r["source"] == src]
        if not sel:
            continue
        n_c = sum(1 for r in sel if r["contained"] == "YES")
        print("  %-4s n=%-4d contained %-4d (%.1f%%)  median coverage %.3f" % (
            src, len(sel), n_c, 100.0 * n_c / len(sel),
            median([r["best_cov"] for r in sel])))


if __name__ == "__main__":
    main()
