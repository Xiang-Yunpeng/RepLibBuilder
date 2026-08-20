#!/usr/bin/env python3
"""
Build the comprehensive Dimension E (element-level reciprocal recovery, BM_HiTE)
table for the RepLibBuilder manuscript: a journal three-line (booktabs) table
plus a self-contained master CSV, program-generated from the evalE source files.

Reads, under the 5_evalE directory (--evale, default '..'):
  1_data/<token>/evalE_recovery_tiers.tsv   -> per (library, side) the five
        mutually-exclusive recovery tiers (Perfect99, Perfect95, Good80,
        Partial, Missed) and their total (they sum to total). Two rows per
        library: side=gold (recall) and side=test (precision).
  1_data/<token>/evalE_bmhite_metrics.tsv   -> per (library, threshold in
        {0.80, 0.95, 0.99}) the length-weighted Sensitivity / Precision / F1.

Writes, next to this script:
  TableS_dimE_element_recovery.csv   master data; raw tier counts (gold + test)
        and the Sens/Prec/F1 rates at all three thresholds are copied VERBATIM
        from the source TSVs (no recompute, no rounding). The five gold-side
        tier percentages are DERIVED here and named *_pct_derived (the verifier
        recomputes and checks them independently).
  TableS_dimE_element_recovery.docx  Word three-line table (top/header/bottom
        rules only, no vertical or internal rules; Times New Roman), directly
        insertable into RLB_manuscript.docx. Shows the five gold-side tier %s
        (Missed = headline, gold-side incompleteness) plus the @0.95 rates.

Faithfulness guard: the .docx re-formats the SAME source / derived strings for
display only; main() (and the companion verify_dimE.py) asserts every rendered
number round-trips to its source before anything is scp'd.
"""

import argparse
import csv
import os
import sys

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from docx.shared import Pt, RGBColor, Inches

# ---------------------------------------------------------------------------
# Layout constants
# ---------------------------------------------------------------------------

# Species, ordered TOP->BOTTOM by genome coverage descending (same order the
# Dimension figures use).
#   (full binomial [CSV], abbreviated binomial [docx], directory token)
# The docx repeats the abbreviated name on EVERY row (no vertical merge) so each
# row stays self-describing wherever a page break falls in the manuscript.
SPECIES = [
    ("Zea mays",                "Z. mays",         "Zea_mays"),
    ("Danio rerio",             "D. rerio",        "Danio_rerio"),
    ("Oryza sativa",            "O. sativa",       "Oryza_sativa"),
    ("Drosophila melanogaster", "D. melanogaster", "Drosophila_melanogaster"),
    ("Arabidopsis thaliana",    "A. thaliana",     "Arabidopsis_thaliana"),
]

# Libraries in report order (de novo tools, then the four RLB 2x2 ablation
# variants). NO Public row: the Public gold annotation is the REFERENCE the
# recovery is scored against, not a scored library. (source key, display label)
LIBS = [
    ("HiTE",               "HiTE"),
    ("EDTA",               "EDTA"),
    ("RM2",                "RM2"),
    ("repair_cluster",     "RLB-full"),
    ("repair_nocluster",   "RLB-rep"),
    ("norepair_cluster",   "RLB-clu"),
    ("norepair_nocluster", "RLB-raw"),
]

# The five mutually-exclusive gold-side recovery tiers, in report order.
TIERS = ["Perfect99", "Perfect95", "Good80", "Partial", "Missed"]

# BM_HiTE reporting thresholds (as they appear in evalE_bmhite_metrics.tsv).
THRESHOLDS = ["0.80", "0.95", "0.99"]

# Metric columns shown in the DOCX (9 metric cols -> 11 total with Species,
# Library). (field key in the per-lib record, display header, kind)
#   kind: 'int_n' -> integer, thousands-separated for display (gold total)
#         'pct'   -> derived 2-dp percentage string, shown verbatim
#         'rate'  -> source rate string (4 dp), shown verbatim
DOCX_METRICS = [
    ("gold_total",                  "Gold elements (n)", "int_n"),
    ("gold_Perfect99_pct_derived",  "r ≥ 0.99 (%)", "pct"),
    ("gold_Perfect95_pct_derived",  "0.95–0.99 (%)", "pct"),
    ("gold_Good80_pct_derived",     "0.80–0.95 (%)", "pct"),
    ("gold_Partial_pct_derived",    "Partial (%)",       "pct"),
    ("gold_Missed_pct_derived",     "Missed (%)",        "pct"),   # HEADLINE
    ("Sens_0.95",                   "Sens@0.95",         "rate"),
    ("Prec_0.95",                   "Prec@0.95",         "rate"),
    ("F1_0.95",                     "F1@0.95",           "rate"),
]

# Fixed column widths (inches). 11 columns -> LANDSCAPE (usable width ~9.6" with
# 0.7" side margins); widths sum to ~9.5" and leave every long header word
# ("elements", "melanogaster", ...) room to sit on one line. Order: Species,
# Library, then the 9 metric columns.
COLW_IN = [1.15, 0.80, 1.00, 0.86, 0.86, 0.86, 0.80, 0.80, 0.82, 0.82, 0.75]

FONT = "Times New Roman"
FONT_PT = 8.5


# ---------------------------------------------------------------------------
# Data loading (verbatim strings + derived gold-side percentages)
# ---------------------------------------------------------------------------

def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _pct(numer, total):
    """Derived gold-side percentage: 100 * count / total, 2 dp string."""
    return f"{100.0 * int(numer) / int(total):.2f}"


def load(evale):
    """Return {sp_token: {lib_key: record}} where record holds gold+test raw
    tier counts (verbatim), the derived gold-side tier percentages, and the
    Sens/Prec/F1 rates at all three thresholds (verbatim)."""
    data = {}
    for _full, _abbr, sp in SPECIES:
        tiers_path = os.path.join(evale, "1_data", sp, "evalE_recovery_tiers.tsv")
        metrics_path = os.path.join(evale, "1_data", sp, "evalE_bmhite_metrics.tsv")

        tiers = {(r["library"], r["side"]): r for r in read_tsv(tiers_path)}
        metrics = {(r["library"], r["threshold"]): r for r in read_tsv(metrics_path)}

        per_lib = {}
        for key, _disp in LIBS:
            g = tiers.get((key, "gold"))
            t = tiers.get((key, "test"))
            if g is None or t is None:
                sys.exit(f"[ERROR] {sp}: library '{key}' missing gold/test row in {tiers_path}")

            # the five bins must sum to total, on BOTH sides
            for side_name, row in (("gold", g), ("test", t)):
                s = sum(int(row[b]) for b in TIERS)
                if s != int(row["total"]):
                    sys.exit(f"[ERROR] {sp}/{key}/{side_name}: bins sum {s} != total {row['total']}")

            rec = {}
            for b in TIERS + ["total"]:
                rec["gold_" + b] = g[b].strip()
                rec["test_" + b] = t[b].strip()
            # derived gold-side percentages (of gold elements)
            for b in TIERS:
                rec[f"gold_{b}_pct_derived"] = _pct(g[b], g["total"])
            # Sens/Prec/F1 at all three thresholds (verbatim source strings)
            for th in THRESHOLDS:
                m = metrics.get((key, th))
                if m is None:
                    sys.exit(f"[ERROR] {sp}/{key}: threshold {th} missing in {metrics_path}")
                rec[f"Sens_{th}"] = m["Sensitivity"].strip()
                rec[f"Prec_{th}"] = m["Precision"].strip()
                rec[f"F1_{th}"] = m["F1"].strip()
            per_lib[key] = rec
        data[sp] = per_lib
    return data


# ---------------------------------------------------------------------------
# Display formatting (with a round-trip check against the source string)
# ---------------------------------------------------------------------------

def fmt_display(kind, val):
    """Record string -> display string. Raises AssertionError if the value does
    not round-trip back (guards against silent drift)."""
    if kind == "int_n":
        v = int(val)
        assert str(v) == val.strip(), f"int mismatch {val!r}"
        return f"{v:,}"
    if kind == "pct":
        float(val)                      # already a 2-dp derived string
        return val.strip()
    if kind == "rate":
        float(val)                      # verbatim 4-dp source string
        return val.strip()
    raise ValueError(kind)


# ---------------------------------------------------------------------------
# CSV  (fully comprehensive master; docx shows only a subset)
# ---------------------------------------------------------------------------

# Raw / derived / rate column groups written to the CSV, in order.
CSV_RAW = (["gold_" + b for b in TIERS] + ["gold_total"]
           + ["test_" + b for b in TIERS] + ["test_total"])
CSV_DERIVED = [f"gold_{b}_pct_derived" for b in TIERS]
CSV_RATES = [f"{m}_{th}" for th in THRESHOLDS for m in ("Sens", "Prec", "F1")]
CSV_FIELDS = CSV_RAW + CSV_DERIVED + CSV_RATES


def write_csv(data, path):
    headers = ["Species", "Library", "Library_key"] + CSV_FIELDS
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(headers)
        for full_sp, _abbr, sp in SPECIES:
            for key, disp_lib in LIBS:
                rec = data[sp][key]
                cells = [full_sp, disp_lib, key] + [rec[f] for f in CSV_FIELDS]
                w.writerow(cells)
    print(f"[OK] wrote {path}")


# ---------------------------------------------------------------------------
# DOCX three-line table  (machinery copied verbatim from make_table_dimD.py)
# ---------------------------------------------------------------------------

def _set_border(cell, edge, sz, color="000000"):
    """Add/replace one border edge ('top'|'bottom') on a table cell."""
    tcPr = cell._tc.get_or_add_tcPr()
    borders = tcPr.find(qn("w:tcBorders"))
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tcPr.append(borders)
    tag = qn("w:" + edge)
    el = borders.find(tag)
    if el is None:
        el = OxmlElement("w:" + edge)
        borders.append(el)
    el.set(qn("w:val"), "single")
    el.set(qn("w:sz"), str(sz))       # eighths of a point: 8 = 1.0pt, 4 = 0.5pt
    el.set(qn("w:space"), "0")
    el.set(qn("w:color"), color)


def _row_border(row, edge, sz):
    for cell in row.cells:
        _set_border(cell, edge, sz)


def _fixed_layout(table, widths_in):
    """Pin the table to a fixed column layout (Word won't re-flow widths). Must be
    called before any cell merge so row.cells still exposes all grid columns."""
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    table.allow_autofit = False
    tblPr = table._tbl.tblPr
    for el in tblPr.findall(qn("w:tblLayout")):
        tblPr.remove(el)
    layout = OxmlElement("w:tblLayout")
    layout.set(qn("w:type"), "fixed")
    # schema order: tblLayout must precede tblLook (else Word repairs the file)
    tblLook = tblPr.find(qn("w:tblLook"))
    if tblLook is not None:
        tblLook.addprevious(layout)
    else:
        tblPr.append(layout)
    for j, w in enumerate(widths_in):
        table.columns[j].width = Inches(w)
    for row in table.rows:
        for j, w in enumerate(widths_in):
            row.cells[j].width = Inches(w)


def _row_flag(row, tag):
    """Add a boolean <w:trPr> child (e.g. 'tblHeader' to repeat the header row on
    every page, 'cantSplit' to keep a row from breaking across a page)."""
    trPr = row._tr.get_or_add_trPr()
    if trPr.find(qn("w:" + tag)) is None:
        trPr.append(OxmlElement("w:" + tag))


def _style_run(run, bold=False, italic=False):
    run.font.name = FONT
    run.font.size = Pt(FONT_PT)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = RGBColor(0x00, 0x00, 0x00)
    # ensure east-asian fallback also uses the same face
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.append(rFonts)
    for a in ("w:ascii", "w:hAnsi", "w:cs"):
        rFonts.set(qn(a), FONT)


def _set_cell(cell, text, align="left", bold=False, italic=False, valign="center"):
    cell.vertical_alignment = {
        "center": WD_ALIGN_VERTICAL.CENTER,
        "top": WD_ALIGN_VERTICAL.TOP,
    }[valign]
    p = cell.paragraphs[0]
    p.alignment = {
        "left": WD_ALIGN_PARAGRAPH.LEFT,
        "right": WD_ALIGN_PARAGRAPH.RIGHT,
        "center": WD_ALIGN_PARAGRAPH.CENTER,
    }[align]
    p.paragraph_format.space_before = Pt(1.5)
    p.paragraph_format.space_after = Pt(1.5)
    # clear any existing runs, then add ours
    for r in list(p.runs):
        r._element.getparent().remove(r._element)
    run = p.add_run(text)
    _style_run(run, bold=bold, italic=italic)
    return run


def write_docx(data, path, table_number="Table S4"):
    doc = Document()
    # landscape page (11-column comprehensive table); swap W/H then set margins
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = Inches(11), Inches(8.5)
    sec.left_margin = sec.right_margin = Inches(0.7)
    sec.top_margin = sec.bottom_margin = Inches(0.8)

    # ---- title / caption above the table --------------------------------
    cap = doc.add_paragraph()
    cap.paragraph_format.space_after = Pt(6)
    r = cap.add_run(f"{table_number}. ")
    _style_run(r, bold=True)
    r2 = cap.add_run(
        "Element-level reciprocal recovery (Dimension E, BM_HiTE) for seven "
        "de novo / RLB libraries across five model genomes."
    )
    _style_run(r2, bold=False)

    ncol = 2 + len(DOCX_METRICS)                # Species, Library, + metrics
    nrow = 1 + len(SPECIES) * len(LIBS)         # header + 35 data rows
    table = doc.add_table(rows=nrow, cols=ncol)
    # strip any inherited table style/grid; we draw only the three rules
    table.style = None
    # pin fixed column widths BEFORE any merge (so headers never break mid-word)
    _fixed_layout(table, COLW_IN)
    # keep every row intact across page breaks
    for row in table.rows:
        _row_flag(row, "cantSplit")

    # ---- header row ------------------------------------------------------
    hdr = table.rows[0]
    headers = ["Species", "Library"] + [d for _, d, _ in DOCX_METRICS]
    for j, h in enumerate(headers):
        align = "left" if j <= 1 else "right"
        _set_cell(hdr.cells[j], h, align=align, bold=True)
    _row_flag(hdr, "tblHeader")      # repeat header on every page
    _row_border(hdr, "top", 8)       # \toprule  (1.0 pt)
    _row_border(hdr, "bottom", 4)    # \midrule  (0.5 pt)

    # ---- data rows (species abbreviation repeated on every row) ----------
    ri = 1
    for _full, abbr, sp in SPECIES:
        for key, disp_lib in LIBS:
            row = table.rows[ri]
            rec = data[sp][key]
            _set_cell(row.cells[0], abbr, align="left", italic=True)
            _set_cell(row.cells[1], disp_lib, align="left")
            for j, (field, _hdr, kind) in enumerate(DOCX_METRICS, start=2):
                txt = fmt_display(kind, rec[field])
                _set_cell(row.cells[j], txt, align="right")
            ri += 1

    # ---- bottom rule on the final data row -------------------------------
    _row_border(table.rows[nrow - 1], "bottom", 8)   # \bottomrule (1.0 pt)

    # ---- footnotes -------------------------------------------------------
    notes = [
        ("Libraries. ",
         "HiTE, EDTA and RM2 (RepeatModeler2), de novo repeat tools; RLB, "
         "RepLibBuilder. The four RLB rows are the 2×2 ablation: "
         "RLB-full = +repair +cluster (the default pipeline); RLB-rep = repair "
         "only (−cluster); RLB-clu = cluster only (−repair); "
         "RLB-raw = naïve merge (−repair −cluster). The Public "
         "gold annotation is the reference, not a scored library."),
        ("Metrics. ",
         "Each gold element is scored by its best reciprocal length-coverage "
         "overlap r = |Q∩R| / max(|Q|,|R|) against the test library on the "
         "same chromosome, then binned into five mutually exclusive tiers "
         "(r ≥ 0.99; 0.95 ≤ r < 0.99; 0.80 ≤ r < 0.95; "
         "0 < r < 0.80, Partial; no overlap, Missed); the five percentage "
         "columns give the share of gold elements in each tier. Missed = "
         "complete misses (gold elements with no overlapping test annotation) "
         "and is the headline gold-side incompleteness metric (lower is "
         "better). Sens/Prec/F1@0.95 are length-weighted (bp) at the 0.95 "
         "reciprocal tier: gold-side Sensitivity = recovered gold bp / total "
         "gold bp; test-side Precision = matched test bp / total test bp; "
         "F1 = 2·P·S/(P+S). Test-side bin counts and the 0.80 / 0.99 "
         "tiers are tabulated in the accompanying CSV. BM_HiTE benchmark "
         "(Hu et al. 2024, Nat. Commun. 15:5573)."),
    ]
    for lead, body in notes:
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(4)
        p.paragraph_format.space_after = Pt(0)
        rl = p.add_run(lead)
        _style_run(rl, bold=True)
        rl.font.size = Pt(8)
        rb = p.add_run(body)
        _style_run(rb, bold=False)
        rb.font.size = Pt(8)

    doc.save(path)
    print(f"[OK] wrote {path}")


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evale", default="..",
                    help="the 5_evalE dir (has 1_data/<token>/); default '..'")
    ap.add_argument("--outdir", default=".", help="output directory")
    ap.add_argument("--table_number", default="Table S4")
    args = ap.parse_args()

    data = load(args.evale)
    os.makedirs(args.outdir, exist_ok=True)
    csv_path = os.path.join(args.outdir, "TableS_dimE_element_recovery.csv")
    docx_path = os.path.join(args.outdir, "TableS_dimE_element_recovery.docx")

    write_csv(data, csv_path)
    write_docx(data, docx_path, table_number=args.table_number)

    n = len(SPECIES) * len(LIBS)
    print(f"[DONE] {n} data rows ({len(SPECIES)} species x {len(LIBS)} libraries), "
          f"{len(DOCX_METRICS)} metric columns in docx, {len(CSV_FIELDS)} data "
          f"columns in CSV.")


if __name__ == "__main__":
    main()
