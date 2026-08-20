#!/usr/bin/env python3
"""
Build the comprehensive Dimension C (classification correctness) table for the
RepLibBuilder manuscript: a journal three-line (booktabs) table plus a
self-contained master CSV, program-generated from the evalC source file.

Reads a SINGLE cross-species Dimension-C file (--src, default
'../3_plotting/evalC_cross_species_tier80.tsv'), whose columns are:
  species, tool, tier, matched, judge, class_acc, misclass, unclass, sf_conc,
  score, novel
All rows are tier=80 (the headline tier T*=0.80). Rows are indexed by the
(species token, tool key) pair.

Writes, next to this script:
  TableS_dimC_classification_tier80.csv   master data; every cell copied
                                          VERBATIM from the source TSV (no
                                          recompute, no rounding); carries ALL
                                          source columns, including tier and the
                                          composite score that the docx omits.
  TableS_dimC_classification_tier80.docx  Word three-line table (top/header/
                                          bottom rules only, no vertical or
                                          internal rules; Times New Roman),
                                          directly insertable into
                                          RLB_manuscript.docx

Faithfulness guard: the .docx re-formats the SAME source strings for display
only; every rendered number round-trips to its source cell before anything is
written, and verify_dimC.py re-derives everything independently.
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
# Dimension-C/D small-multiples figures use).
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
# variants). NO Public: the curated gold library is the classification
# reference, not a scored tool. (source tool key, display label)
LIBS = [
    ("HiTE",               "HiTE"),
    ("EDTA",               "EDTA"),
    ("RM2",                "RM2"),
    ("repair_cluster",     "RLB-full"),
    ("repair_nocluster",   "RLB-rep"),
    ("norepair_cluster",   "RLB-clu"),
    ("norepair_nocluster", "RLB-raw"),
]

# docx METRIC columns. (source column, CSV header, display header, kind)
#   kind: 'int'  -> integer, thousands-separated for display
#         'raw'  -> pass the source string through unchanged for display
#         'r2'   -> round the source value to 2 decimals for display
# 'matched' is the headline metric.
METRICS = [
    ("matched",   "matched",   "Matched (n)",           "int"),
    ("judge",     "judge",     "Judged (n)",            "int"),
    ("class_acc", "class_acc", "Class. accuracy (%)",   "r2"),
    ("misclass",  "misclass",  "Misclass. (%)",         "r2"),
    ("unclass",   "unclass",   "Unclass. (%)",          "r2"),
    ("sf_conc",   "sf_conc",   "Superfamily conc. (%)", "r2"),
    ("novel",     "novel",     "Novel (n)",             "int"),
]

# Full set of source metric columns, in the source file's own column order, for
# the CSV master (superset of the docx METRICS: also carries tier and the
# composite score that the docx does not show). (source column, CSV header)
CSV_COLS = [
    ("tier",      "tier"),
    ("matched",   "matched"),
    ("judge",     "judge"),
    ("class_acc", "class_acc"),
    ("misclass",  "misclass"),
    ("unclass",   "unclass"),
    ("sf_conc",   "sf_conc"),
    ("score",     "score"),
    ("novel",     "novel"),
]

# Fixed column widths (inches). The table is 9 columns wide, so it is laid out on
# a LANDSCAPE page (usable width ~9.6" with 0.7" side margins); widths sum to
# ~9.4" and leave every long header word ("Superfamily", "accuracy", ...) and
# every species epithet ("melanogaster") room to sit on one line, no mid-word
# breaks. Order: Species, Library, then the 7 metrics.
COLW_IN = [1.25, 0.80, 1.00, 0.95, 1.20, 1.05, 1.00, 1.25, 0.90]

NA_DISPLAY = "—"     # em dash for not-applicable
NA_CSV = "NA"

FONT = "Times New Roman"
FONT_PT = 9.0


# ---------------------------------------------------------------------------
# Data loading (verbatim strings)
# ---------------------------------------------------------------------------

def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load(src):
    """Return {sp_token: {tool_key: {col: source_string}}} indexed from the
    single cross-species Dimension-C TSV (all rows tier=80)."""
    rows = read_tsv(src)
    idx = {(r["species"], r["tool"]): r for r in rows}
    data = {}
    for _full, _abbr, sp in SPECIES:
        per_lib = {}
        for key, _ in LIBS:
            if (sp, key) not in idx:
                sys.exit(f"[ERROR] {sp}: tool '{key}' missing from {src}")
            per_lib[key] = dict(idx[(sp, key)])
        data[sp] = per_lib
    return data


# ---------------------------------------------------------------------------
# Display formatting (with a round-trip check against the source string)
# ---------------------------------------------------------------------------

def fmt_display(kind, raw):
    """Source string -> display string. Raises AssertionError if the value does
    not round-trip back to the source (guards against silent drift)."""
    if kind == "redun" and raw is None:
        return NA_DISPLAY
    if kind == "int":
        v = int(raw)
        assert str(v) == raw.strip(), f"int mismatch {raw!r}"
        return f"{v:,}"
    if kind in ("raw", "redun"):
        # keep the source's own precision; just confirm it parses as a number
        float(raw)
        return raw.strip()
    if kind == "r2":
        out = f"{float(raw):.2f}"
        # 2-dp display must equal the source rounded to 2 dp (no further drift)
        assert abs(float(out) - round(float(raw), 2)) < 1e-9, f"r2 mismatch {raw!r}"
        return out
    raise ValueError(kind)


def fmt_csv(kind, raw):
    if kind == "redun" and raw is None:
        return NA_CSV
    return raw.strip()


# ---------------------------------------------------------------------------
# CSV
# ---------------------------------------------------------------------------

def write_csv(data, path):
    headers = ["Species", "Library", "Library_key"] + [c for _, c in CSV_COLS]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(headers)
        for full_sp, _abbr, sp in SPECIES:
            for key, disp_lib in LIBS:
                row = data[sp][key]
                cells = [full_sp, disp_lib, key]
                for src, _ in CSV_COLS:
                    cells.append(fmt_csv("raw", row.get(src)))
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


def write_docx(data, path, table_number="Table S5"):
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
        "Classification correctness (Dimension C, tier T*=0.80) for seven "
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
    headers = ["Species", "Library"] + [d for _, _, d, _ in METRICS]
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
            for j, (src, _, _, kind) in enumerate(METRICS, start=2):
                txt = fmt_display(kind, src_row.get(src))
                _set_cell(row.cells[j], txt, align="right")
            ri += 1

    # ---- bottom rule on the final data row -------------------------------
    _row_border(table.rows[nrow - 1], "bottom", 8)   # \bottomrule (1.0 pt)

    # ---- footnotes -------------------------------------------------------
    notes = [
        ("Libraries. ",
         "HiTE, EDTA and RM2 (RepeatModeler2), de novo repeat tools; RLB, "
         "RepLibBuilder. The four RLB rows are the 2×2 ablation: "
         "RLB-full = +repair +cluster (the default pipeline); "
         "RLB-rep = repair only (−cluster); RLB-clu = cluster only (−repair); "
         "RLB-raw = naïve merge (−repair −cluster). Public curated families are "
         "the classification reference, not a scored tool."),
        ("Metrics. ",
         "At tier T*=0.80: Matched = gold TE families matched by ≥1 library "
         "family (headline); Judged = matched families carrying a class label to "
         "score; Class. accuracy = % of judged with the correct repeat class; "
         "Misclass. = % assigned a wrong class; Unclass. = % left unclassified; "
         "Superfamily concordance = % agreeing at the superfamily level; "
         "Novel = library families with no gold match. A composite score is given "
         "in the CSV."),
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
    ap.add_argument("--src",
                    default="../3_plotting/evalC_cross_species_tier80.tsv",
                    help="the single cross-species Dimension-C TSV (all tier=80)")
    ap.add_argument("--outdir", default=".", help="output directory")
    ap.add_argument("--table_number", default="Table S5")
    args = ap.parse_args()

    data = load(args.src)
    os.makedirs(args.outdir, exist_ok=True)
    csv_path = os.path.join(args.outdir, "TableS_dimC_classification_tier80.csv")
    docx_path = os.path.join(args.outdir, "TableS_dimC_classification_tier80.docx")

    write_csv(data, csv_path)
    write_docx(data, docx_path, table_number=args.table_number)

    n = len(SPECIES) * len(LIBS)
    print(f"[DONE] {n} data rows ({len(SPECIES)} species x {len(LIBS)} libraries), "
          f"{len(METRICS)} metric columns.")


if __name__ == "__main__":
    main()
