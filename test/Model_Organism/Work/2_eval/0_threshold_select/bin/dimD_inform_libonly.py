#!/usr/bin/env python3
"""Dimension D — library-level statistics only (no coverage columns). The Unknown rule is exactly the same as in ../../4_evalD/dimD_inform.py:
take the CLASS-level token after the first '#' and before the first '/' in the header; it counts as Unknown only if it == 'Unknown' (case-insensitive).
Reads a manifest (species\tlabel\tcategory\tfasta) and, for each library, outputs:
  Seq_count / Total_bp / Total_Mb / Unknown_count / Unknown_pct / Unknown_bp_pct
Genome_cov / Cov_efficiency are not computed (this round does not touch the genomes).
"""
import argparse, os, sys

UNKNOWN_LABELS = {"unknown"}


def class_of(header_line):
    name = header_line[1:].split()[0]
    if "#" not in name: return None
    return name.split("#", 1)[1].split("/", 1)[0]


def scan_fasta(path):
    n_seq = n_unknown = total_bp = unknown_bp = no_class = 0
    cur_len = 0; cur_unknown = False; have_rec = False
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if have_rec:
                    total_bp += cur_len
                    if cur_unknown: unknown_bp += cur_len
                n_seq += 1
                cls = class_of(line.rstrip("\n"))
                if cls is None: no_class += 1; cur_unknown = False
                else: cur_unknown = cls.lower() in UNKNOWN_LABELS
                if cur_unknown: n_unknown += 1
                cur_len = 0; have_rec = True
            else:
                cur_len += len(line.strip())
        if have_rec:
            total_bp += cur_len
            if cur_unknown: unknown_bp += cur_len
    if no_class:
        sys.stderr.write(f"[WARN] {os.path.basename(path)}: {no_class} headers without '#classification'\n")
    return n_seq, total_bp, n_unknown, unknown_bp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    header = ["species", "label", "category", "Seq_count", "Total_bp", "Total_Mb",
              "Unknown_count", "Unknown_pct", "Unknown_bp_pct"]
    rows = []
    with open(args.manifest) as mf:
        next(mf)  # skip header
        for line in mf:
            line = line.rstrip("\n")
            if not line: continue
            sp, label, cat, fasta = line.split("\t")
            if not os.path.isfile(fasta):
                sys.stderr.write(f"[WARN] file missing, skipping: {fasta}\n"); continue
            n_seq, total_bp, n_unk, unk_bp = scan_fasta(fasta)
            total_mb = total_bp / 1e6
            unk_pct = 100.0 * n_unk / n_seq if n_seq else 0.0
            unk_bp_pct = 100.0 * unk_bp / total_bp if total_bp else 0.0
            rows.append([sp, label, cat, n_seq, total_bp, f"{total_mb:.3f}",
                         n_unk, f"{unk_pct:.2f}", f"{unk_bp_pct:.2f}"])
            print(f"  {sp:26s} {label:16s} seq={n_seq:7d} {total_mb:8.2f}Mb Unknown={unk_pct:5.1f}%")
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as out:
        out.write("\t".join(header) + "\n")
        for r in rows: out.write("\t".join(str(x) for x in r) + "\n")
    print(f"[OK] inform -> {args.out}  ({len(rows)} rows)")


if __name__ == "__main__":
    main()
