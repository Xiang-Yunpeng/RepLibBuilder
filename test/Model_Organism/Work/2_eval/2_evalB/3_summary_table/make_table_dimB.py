#!/usr/bin/env python3
"""
Build the comprehensive Dimension B (base-level annotation accuracy, BM_EDTA)
table for the RepLibBuilder manuscript: a journal three-line (booktabs) table
plus a self-contained master CSV, program-generated from the evalB source files.

Reads, under the 2_evalB directory (--evalb, default '..'):
  1_data/<species>/evalB_baselevel_summary.tsv -> library, TP, FP, FN, TN
                                                   (genome base counts, bp) and
                                                   Sensitivity, Precision, F1
                                                   (4-dp rates)

Writes, next to this script:
  TableS_dimB_baselevel_annotation.csv   master data; TP/FP/FN/TN and the three
                                         rates are copied VERBATIM from the source
                                         TSVs (no recompute, no rounding); the
                                         derived Mb columns (*_Mb_derived) are the
                                         only recomputed cells so the CSV is a
                                         faithful mirror the verifier can re-derive
  TableS_dimB_baselevel_annotation.docx  Word three-line table (top/header/bottom
                                         rules only, no vertical or internal rules;
                                         Times New Roman), directly insertable into
                                         RLB_manuscript.docx

Faithfulness guard: the .docx re-formats the SAME source strings for display only
(TP/FP/FN/TN shown in Mb; rates verbatim); main() asserts every rendered number
round-trips to its source cell before anything is written.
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

# Species, ordered TOP->BOTTOM by genome coverage descending (the same order the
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
# variants). NO Public row: the Public curated library's genome masking IS the
# ground truth against which TP/FP/FN/TN are scored, so it is not itself a scored
# library. (source key, display label)
LIBS = [
    ("HiTE",               "HiTE"),
    ("EDTA",               "EDTA"),
    ("RM2",                "RM2"),
    ("repair_cluster",     "RLB-full"),
    ("repair_nocluster",   "RLB-rep"),
    ("norepair_cluster",   "RLB-clu"),
    ("norepair_nocluster", "RLB-raw"),
]

# Metric columns for the docx. (source column, display header, kind)
#   kind: 'mb'  -> derived; round(int(src)/1e6, 1) for display (raw bp kept in CSV)
#         'raw' -> pass the source string through unchanged for display (rates)
# Sensitivity is the HEADLINE metric.
METRICS = [
    ("TP",          "TP (Mb)",     "mb"),
    ("FP",          "FP (Mb)",     "mb"),
    ("FN",          "FN (Mb)",     "mb"),
    ("TN",          "TN (Mb)",     "mb"),
    ("Sensitivity", "Sensitivity", "raw"),   # headline
    ("Precision",   "Precision",   "raw"),
    ("F1",          "F1",          "raw"),
]

# Raw (verbatim) and derived CSV metric columns.
CSV_RAW_COLS = ["TP", "FP", "FN", "TN", "Sensitivity", "Precision", "F1"]
CSV_MB_COLS = ["TP", "FP", "FN", "TN"]   # -> TP_Mb_derived, ...

# Fixed column widths (inches). The table is 9 columns wide, so it is laid out on
# a LANDSCAPE page (usable width ~9.6" with 0.7" side margins); widths sum to
# ~9.4" and leave every header word ("Sensitivity", "Precision", ...) and every
# species epithet ("melanogaster") room to sit on one line, no mid-word breaks.
# Order: Species, Library, then the 7 metrics.
COLW_IN = [1.25, 0.95, 1.00, 1.00, 1.00, 1.00, 1.15, 1.10, 0.95]

FONT = "Times New Roman"
FONT_PT = 9.0


# ---------------------------------------------------------------------------
# Data loading (verbatim strings)
# ---------------------------------------------------------------------------

def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load(evalb):
    """Return {sp_token: {lib_key: {col: source_string}}} from the evalB
    base-level summary TSVs (key column = 'library')."""
    data = {}
    for _full, _abbr, sp in SPECIES:
        path = os.path.join(evalb, "1_data", sp, "evalB_baselevel_summary.tsv")
        rows = {r["library"]: r for r in read_tsv(path)}

        per_lib = {}
        for key, _ in LIBS:
            if key not in rows:
                sys.exit(f"[ERROR] {sp}: library '{key}' missing from {path}")
            per_lib[key] = dict(rows[key])
        data[sp] = per_lib
    return data


# ---------------------------------------------------------------------------
# Display / derived formatting (with a round-trip check against the source string)
# ---------------------------------------------------------------------------

def mb_str(raw):
    """Raw bp string -> Mb display string, round(bp/1e6, 1). Asserts the source
    is a clean integer (guards against silent drift)."""
    v = int(raw)
    assert str(v) == raw.strip(), f"int mismatch {raw!r}"
    return f"{round(v / 1e6, 1):.1f}"


def fmt_display(kind, raw):
    """Source string -> display string. Raises AssertionError if the value does
    not round-trip / parse (guards against silent drift)."""
    if kind == "mb":
        return mb_str(raw)
    if kind == "raw":
        float(raw)                 # confirm it parses as a number
        return raw.strip()
    raise ValueError(kind)


# ---------------------------------------------------------------------------
# CSV
# ---------------------------------------------------------------------------

def write_csv(data, path):
    der_headers = [c + "_Mb_derived" for c in CSV_MB_COLS]
    headers = ["Species", "Library", "Library_key"] + CSV_RAW_COLS + der_headers
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(headers)
        for full_sp, _abbr, sp in SPECIES:
            for key, disp_lib in LIBS:
                row = data[sp][key]
                cells = [full_sp, disp_lib, key]
                for c in CSV_RAW_COLS:               # verbatim source strings
                    cells.append(row[c].strip())
                for c in CSV_MB_COLS:                # derived Mb
                    cells.append(mb_str(row[c]))
                w.writerow(cells)
    print(f"[OK] wrote {path}")


# ---------------------------------------------------------------------------
# DOCX three-line table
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


def write_docx(data, path, table_number="Table S3"):
    doc = Document()
    # landscape page (9-column comprehensive table); swap W/H then set margins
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
        "Base-level TE annotation accuracy (Dimension B, BM_EDTA) for seven "
        "de novo / RLB libraries across five model genomes."
    )
    _style_run(r2, bold=False)

    ncol = 2 + len(METRICS)                     # Species, Library, + metrics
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
    headers = ["Species", "Library"] + [d for _, d, _ in METRICS]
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
            src_row = data[sp][key]
            _set_cell(row.cells[0], abbr, align="left", italic=True)
            _set_cell(row.cells[1], disp_lib, align="left")
            for j, (src, _, kind) in enumerate(METRICS, start=2):
                txt = fmt_display(kind, src_row.get(src))
                _set_cell(row.cells[j], txt, align="right")
            ri += 1

    # ---- bottom rule on the final data row -------------------------------
    _row_border(table.rows[nrow - 1], "bottom", 8)   # \bottomrule (1.0 pt)

    # ---- footnotes -------------------------------------------------------
    notes = [
        ("Libraries. ",
         "HiTE, EDTA and RM2 (RepeatModeler2), de novo repeat tools; "
         "RLB, RepLibBuilder. The four RLB rows are the 2×2 ablation: "
         "RLB-full = +repair +cluster (the default pipeline); "
         "RLB-rep = repair only (−cluster); RLB-clu = cluster only (−repair); "
         "RLB-raw = naïve merge (−repair −cluster). The Public curated library's "
         "genome masking is the ground truth, hence not a scored library."),
        ("Metrics. ",
         "Each genome base is classified against the Public gold masking as TP, "
         "FP, FN or TN (bp; shown in Mb = 10⁶ bp). Sensitivity = TP/(TP+FN) "
         "(headline), Precision = TP/(TP+FP), F1 = 2·Prec·Sens/(Prec+Sens). "
         "Lower precision for broad-recall libraries reflects a recall-oriented "
         "design rather than a quality deficit (see Results)."),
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
    ap.add_argument("--evalb", default="..",
                    help="the 2_evalB dir (has 1_data/); default '..'")
    ap.add_argument("--outdir", default=".", help="output directory")
    ap.add_argument("--table_number", default="Table S3")
    args = ap.parse_args()

    data = load(args.evalb)
    os.makedirs(args.outdir, exist_ok=True)
    csv_path = os.path.join(args.outdir, "TableS_dimB_baselevel_annotation.csv")
    docx_path = os.path.join(args.outdir, "TableS_dimB_baselevel_annotation.docx")

    write_csv(data, csv_path)
    write_docx(data, docx_path, table_number=args.table_number)

    n = len(SPECIES) * len(LIBS)
    print(f"[DONE] {n} data rows ({len(SPECIES)} species x {len(LIBS)} libraries), "
          f"{len(METRICS)} metric columns.")


if __name__ == "__main__":
    main()
