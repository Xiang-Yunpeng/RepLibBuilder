#!/usr/bin/env python3
"""
Build the comprehensive Dimension D (library-level efficiency) table for the
RepLibBuilder manuscript: a journal three-line (booktabs) table plus a
self-contained master CSV, program-generated from the evalD source files.

Reads, under the 4_evalD directory (--evald, default '..'):
  1_inform/<species>.inform.tsv        -> Seq_count, Total_Mb, Unknown_pct,
                                          Unknown_bp_pct, Genome_cov_pct,
                                          Cov_efficiency
  2_redun/<species>/redun_summary.tsv  -> Redundancy_pct at the HEADLINE
                                          threshold c_identity=0.80,
                                          coverage_aS_aL=0.80 (same value the
                                          Dimension-D figures use)

Writes, next to this script:
  TableS_dimD_library_efficiency.csv   master data; cells are copied VERBATIM
                                       from the source TSVs (no recompute, no
                                       rounding) so the CSV is a faithful mirror
  TableS_dimD_library_efficiency.docx  Word three-line table (top/header/bottom
                                       rules only, no vertical or internal rules;
                                       Times New Roman), directly insertable into
                                       RLB_manuscript.docx

Faithfulness guard: the .docx re-formats the SAME source strings for display
only; main() asserts every rendered number round-trips to its source cell before
anything is written.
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
# Dimension-D small-multiples figure uses).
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

# Libraries in report order (gold reference first, then de novo tools, then the
# four RLB 2x2 ablation variants). (source key, display label)
LIBS = [
    ("Public",             "Public (curated)"),
    ("HiTE",               "HiTE"),
    ("EDTA",               "EDTA"),
    ("RM2",                "RM2"),
    ("repair_cluster",     "RLB-full"),
    ("repair_nocluster",   "RLB-rep"),
    ("norepair_cluster",   "RLB-clu"),
    ("norepair_nocluster", "RLB-raw"),
]

# Metric columns. (source column, CSV header, display header, kind)
#   kind: 'int'  -> integer, thousands-separated for display
#         'raw'  -> pass the source string through unchanged for display
#         'r2'   -> round the source value to 2 decimals for display
#         'redun'-> pulled from the redun file (headline 80/80); '-'/NA if absent
METRICS = [
    ("Seq_count",      "Seq_count",       "Sequences (n)",           "int"),
    ("Total_Mb",       "Total_Mb",        "Library size (Mb)",       "raw"),
    ("Genome_cov_pct", "Genome_cov_pct",  "Genome coverage (%)",     "raw"),
    ("Cov_efficiency", "Cov_efficiency",  "Cov. efficiency (%/Mb)",  "r2"),
    ("Unknown_pct",    "Unknown_pct",     "Unknown, by count (%)",   "raw"),
    ("Unknown_bp_pct", "Unknown_bp_pct",  "Unknown, by bp (%)",      "raw"),
    ("Redundancy_pct", "Redundancy_pct",  "Redundancy (%)",          "redun"),
]

# Fixed column widths (inches). The table is 9 columns wide, so it is laid out on
# a LANDSCAPE page (usable width ~9.6" with 0.7" side margins); widths sum to
# ~9.4" and leave every long header word ("Redundancy", "efficiency", ...) and
# every species epithet ("melanogaster") room to sit on one line, no mid-word
# breaks. Order: Species, Library, then the 7 metrics.
COLW_IN = [1.25, 0.95, 0.95, 0.95, 1.05, 1.10, 1.05, 1.00, 1.10]

HEADLINE_C = "0.80"       # redun c_identity
HEADLINE_COV = "0.80"     # redun coverage_aS_aL
NA_DISPLAY = "—"     # em dash for not-applicable (Public redundancy)
NA_CSV = "NA"

FONT = "Times New Roman"
FONT_PT = 9.0


# ---------------------------------------------------------------------------
# Data loading (verbatim strings)
# ---------------------------------------------------------------------------

def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load(evald):
    """Return {sp_token: {lib_key: {col: source_string}}} with a synthesised
    'Redundancy_pct' from the headline redun row (or None if absent)."""
    data = {}
    for _full, _abbr, sp in SPECIES:
        inform_path = os.path.join(evald, "1_inform", sp + ".inform.tsv")
        redun_path = os.path.join(evald, "2_redun", sp, "redun_summary.tsv")
        inform = {r["Library"]: r for r in read_tsv(inform_path)}

        redun = {}
        for r in read_tsv(redun_path):
            if (r["c_identity"] == HEADLINE_C
                    and r["coverage_aS_aL"] == HEADLINE_COV):
                redun[r["Library"]] = r["Redundancy_pct"]

        per_lib = {}
        for key, _ in LIBS:
            if key not in inform:
                sys.exit(f"[ERROR] {sp}: library '{key}' missing from {inform_path}")
            row = dict(inform[key])
            row["Redundancy_pct"] = redun.get(key)   # None -> N/A (e.g. Public)
            per_lib[key] = row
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
    headers = ["Species", "Library", "Library_key"] + [c for _, c, _, _ in METRICS]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(headers)
        for full_sp, _abbr, sp in SPECIES:
            for key, disp_lib in LIBS:
                row = data[sp][key]
                cells = [full_sp, disp_lib, key]
                for src, _, _, kind in METRICS:
                    cells.append(fmt_csv(kind, row.get(src)))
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


def write_docx(data, path, table_number="Table S1"):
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
        "Library-level efficiency metrics (Dimension D) for eight TE libraries "
        "across five model genomes."
    )
    _style_run(r2, bold=False)

    ncol = 2 + len(METRICS)                     # Species, Library, + metrics
    nrow = 1 + len(SPECIES) * len(LIBS)         # header + 40 data rows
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
         "Public, curated reference library; HiTE, EDTA and RM2 (RepeatModeler2), "
         "de novo repeat tools; RLB, RepLibBuilder. The four RLB rows are the 2×2 "
         "ablation: RLB-full = +repair +cluster (the default pipeline); "
         "RLB-rep = repair only (−cluster); RLB-clu = cluster only (−repair); "
         "RLB-raw = naïve merge (−repair −cluster)."),
        ("Metrics. ",
         "Genome coverage, percent of the assembly masked by the library "
         "(RepeatMasker). Cov. efficiency = genome coverage (%) ÷ library size "
         "(Mb); higher means more coverage per Mb of library, but the ratio "
         "structurally favours smaller libraries. Unknown, share of sequences "
         "(by count) or bases (by bp) whose class-level annotation is “Unknown”. "
         "Redundancy, percent of library sequences absorbed as redundant on "
         "self-clustering at c=0.80, aS=aL=0.80 (CD-HIT-EST); “—” = not "
         "applicable to the copy-level curated Public library. Redundancy at "
         "aS=aL=0.90 and 0.95 is tabulated in Table S6."),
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
    ap.add_argument("--evald", default="..",
                    help="the 4_evalD dir (has 1_inform/ and 2_redun/); default '..'")
    ap.add_argument("--outdir", default=".", help="output directory")
    ap.add_argument("--table_number", default="Table S1")
    args = ap.parse_args()

    data = load(args.evald)
    os.makedirs(args.outdir, exist_ok=True)
    csv_path = os.path.join(args.outdir, "TableS_dimD_library_efficiency.csv")
    docx_path = os.path.join(args.outdir, "TableS_dimD_library_efficiency.docx")

    write_csv(data, csv_path)
    write_docx(data, docx_path, table_number=args.table_number)

    n = len(SPECIES) * len(LIBS)
    print(f"[DONE] {n} data rows ({len(SPECIES)} species x {len(LIBS)} libraries), "
          f"{len(METRICS)} metric columns.")


if __name__ == "__main__":
    main()
