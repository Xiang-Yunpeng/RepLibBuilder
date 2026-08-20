#!/usr/bin/env python3
"""
rename_fasta.py
Rewrites the sequence IDs of MCTE.fasta into RepeatMasker-compatible form
according to a mapping table.

Usage:
    python rename_fasta.py <input.fasta> <mapping.tsv> <output.fasta>

Input mapping table (TSV, containing at least the two columns original_id and
new_id, produced by generate_mapping.py).

Notes:
    - Only the ID part before the first whitespace in the sequence header is
      replaced; any trailing description in the header is preserved
    - Fallback matching: some IDs in the FASTA are written 'DBGP_xxx' whereas the
      Excel file has 'BDGP_xxx' (a B/D transposition typo), so the script
      automatically retries the lookup with BDGP <-> DBGP swapped and flags it in the log
    - IDs that still fail to match are left untouched and a warning is printed
"""

import sys


# known ID transposition fixes: prefix in the FASTA -> prefix in the Excel file
# only the BDGP/DBGP letter-order error is corrected here; nothing else is guessed at
ID_TYPO_FIXES = [
    ("DBGP_", "BDGP_"),
    ("BDGP_", "DBGP_"),
]


def load_mapping(tsv_path):
    """Reads the TSV mapping table and returns an {original_id: new_id} dict."""
    mapping = {}
    with open(tsv_path, "r", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_orig = header.index("original_id")
            i_new = header.index("new_id")
        except ValueError:
            print("ERROR: the mapping table header must contain the 'original_id' and 'new_id' columns", file=sys.stderr)
            print(f"Actual header: {header}", file=sys.stderr)
            sys.exit(2)

        for lineno, line in enumerate(fh, start=2):
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) <= max(i_orig, i_new):
                print(f"WARNING: line {lineno} has too few fields, skipping", file=sys.stderr)
                continue
            mapping[parts[i_orig]] = parts[i_new]
    return mapping


def lookup_with_typo_fallback(seq_id, mapping):
    """
    Tries an exact match first, then the known transposition fixes.
    Returns (new_id, fixed_from): on a fallback match, fixed_from is the original
    seq_id; if nothing matched, returns (None, None).
    """
    if seq_id in mapping:
        return mapping[seq_id], None

    for wrong, right in ID_TYPO_FIXES:
        if seq_id.startswith(wrong):
            candidate = right + seq_id[len(wrong):]
            if candidate in mapping:
                return mapping[candidate], seq_id
    return None, None


def rename_fasta(in_path, mapping, out_path):
    n_total = 0
    n_renamed_exact = 0
    n_renamed_typo = 0
    n_missing = 0
    typo_examples = []
    missing_ids = []

    with open(in_path, "r", encoding="utf-8") as fin, \
         open(out_path, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                n_total += 1
                rest = line[1:].rstrip("\n")
                parts = rest.split(None, 1)
                seq_id = parts[0]
                desc = parts[1] if len(parts) > 1 else ""

                new_id, typo_src = lookup_with_typo_fallback(seq_id, mapping)
                if new_id is None:
                    new_id = seq_id  # keep the original ID
                    n_missing += 1
                    missing_ids.append(seq_id)
                elif typo_src is not None:
                    n_renamed_typo += 1
                    if len(typo_examples) < 5:
                        typo_examples.append((typo_src, new_id))
                else:
                    n_renamed_exact += 1

                if desc:
                    fout.write(f">{new_id} {desc}\n")
                else:
                    fout.write(f">{new_id}\n")
            else:
                fout.write(line)

    print(f"[OK] total sequences: {n_total}", file=sys.stderr)
    print(f"[OK] renamed by exact match: {n_renamed_exact}", file=sys.stderr)
    if n_renamed_typo:
        print(f"[OK] renamed via the BDGP/DBGP typo fix: {n_renamed_typo}", file=sys.stderr)
        print(f"     NOTE: for these IDs the letter order in the FASTA differs from that in the Excel file (BDGP <-> DBGP); "
              f"they have been written out using the Excel naming as the standard.", file=sys.stderr)
        for src, dst in typo_examples:
            print(f"     example: {src}  ->  {dst}", file=sys.stderr)
    if n_missing:
        print(f"[WARNING] number of IDs not found in the mapping table: {n_missing}", file=sys.stderr)
        for x in missing_ids[:20]:
            print(f"    - {x}", file=sys.stderr)
        if n_missing > 20:
            print(f"    ... and {n_missing - 20} more", file=sys.stderr)
    print(f"[OK] output file: {out_path}", file=sys.stderr)


def main():
    if len(sys.argv) != 4:
        print("Usage: python rename_fasta.py <input.fasta> <mapping.tsv> <output.fasta>",
              file=sys.stderr)
        sys.exit(1)

    in_fasta, mapping_tsv, out_fasta = sys.argv[1], sys.argv[2], sys.argv[3]
    mapping = load_mapping(mapping_tsv)
    print(f"[OK] mapping entries loaded: {len(mapping)}", file=sys.stderr)
    rename_fasta(in_fasta, mapping, out_fasta)


if __name__ == "__main__":
    main()
