#!/usr/bin/env python3
"""
generate_mapping.py
Reads the classification information from MCTE_info.xlsx and generates a
RepeatMasker-compatible ID mapping table.

Usage:
    python generate_mapping.py MCTE_info.xlsx MCTE_mapping.tsv

Output TSV format (4 columns, tab-separated):
    original_id   rm_class   rm_subclass   new_id
where:
    new_id = original_id + "#" + rm_class + "/" + rm_subclass
"""

import sys
import pandas as pd


def map_to_repeatmasker(class_, order, superfamily):
    """
    Maps (Class, Order, SuperFamily) onto RepeatMasker's Class/Subclass.
    Returns (rm_class, rm_subclass).
    """
    # defensive handling
    order = (order or "").strip()
    superfamily = (superfamily or "").strip()
    class_ = (class_ or "").strip()

    # when SuperFamily is NewFam it cannot be classified precisely, so label it Unknown
    sub = "Unknown" if superfamily.lower() == "newfam" else superfamily

    # Helitron -> RC/Helitron (Rolling Circle)
    if order == "Helitron":
        return ("RC", "Helitron" if sub in ("Helitron", "Unknown") else sub)

    # DNA classes (TIR, MITE) -> DNA/SuperFamily
    if class_ == "DNA" or order in ("TIR", "MITE"):
        return ("DNA", sub)

    # LTR / TRIM / LARD -> LTR/SuperFamily
    if order in ("LTR", "TRIM", "LARD"):
        return ("LTR", sub)

    # LINE -> LINE/SuperFamily
    if order == "LINE":
        return ("LINE", sub)

    # PLE (Penelope-like elements) -> LINE/Penelope
    if order == "PLE":
        return ("LINE", sub if sub != "Unknown" else "Penelope")

    # SINE -> SINE/SuperFamily (defensive; absent from this dataset)
    if order == "SINE":
        return ("SINE", sub)

    # fallback: keep the original Order/SuperFamily
    return (order or "Unknown", sub or "Unknown")


def main():
    if len(sys.argv) != 3:
        print("Usage: python generate_mapping.py <MCTE_info.xlsx> <output_mapping.tsv>",
              file=sys.stderr)
        sys.exit(1)

    xlsx_path = sys.argv[1]
    out_path = sys.argv[2]

    # sheet S7 of MCTE_info.xlsx: the first 8 rows are explanatory text, row 9 (index=8) is the header
    df = pd.read_excel(xlsx_path, sheet_name="S7", header=8)

    required_cols = ["Consensus ID", "Class", "Order", "SuperFamily"]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        print(f"ERROR: required columns missing from the Excel file: {missing}", file=sys.stderr)
        print(f"Actual column names: {list(df.columns)}", file=sys.stderr)
        sys.exit(2)

    rows = []
    for _, r in df.iterrows():
        original_id = str(r["Consensus ID"]).strip()
        if not original_id or original_id.lower() == "nan":
            continue
        rm_class, rm_sub = map_to_repeatmasker(
            str(r["Class"]) if pd.notna(r["Class"]) else "",
            str(r["Order"]) if pd.notna(r["Order"]) else "",
            str(r["SuperFamily"]) if pd.notna(r["SuperFamily"]) else "",
        )
        new_id = f"{original_id}#{rm_class}/{rm_sub}"
        rows.append((original_id, rm_class, rm_sub, new_id))

    out_df = pd.DataFrame(rows, columns=["original_id", "rm_class", "rm_subclass", "new_id"])
    out_df.to_csv(out_path, sep="\t", index=False)

    print(f"[OK] {len(out_df)} mappings generated in total", file=sys.stderr)
    print(f"[OK] output file: {out_path}", file=sys.stderr)
    print("[preview] first 5 entries:", file=sys.stderr)
    print(out_df.head().to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
