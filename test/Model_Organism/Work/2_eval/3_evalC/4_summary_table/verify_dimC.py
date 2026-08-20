#!/usr/bin/env python3
"""Independent read-back verification of the generated Dimension-C table.

Re-derives every expected value straight from the single cross-species source
TSV, then checks:
  (1) CSV cells == source verbatim (species = full binomial; ALL source columns
      carried, including tier and the composite score),
  (2) DOCX shape, every rendered cell (species = abbreviated binomial, repeated
      on every row), and that borders form a strict three-line table
      (top+bottom on header, bottom on last row, nowhere else).
Exits non-zero on any mismatch.

Usage: verify_dimC.py <src_tsv> <outdir>
"""
import csv, sys
from docx import Document
from docx.oxml.ns import qn

SRC_TSV, OUT = sys.argv[1], sys.argv[2]

# (full binomial [CSV], abbreviated [docx], dir token)
SPECIES = [("Zea mays","Z. mays","Zea_mays"),
           ("Danio rerio","D. rerio","Danio_rerio"),
           ("Oryza sativa","O. sativa","Oryza_sativa"),
           ("Drosophila melanogaster","D. melanogaster","Drosophila_melanogaster"),
           ("Arabidopsis thaliana","A. thaliana","Arabidopsis_thaliana")]
LIBS = [("HiTE","HiTE"),("EDTA","EDTA"),("RM2","RM2"),
        ("repair_cluster","RLB-full"),("repair_nocluster","RLB-rep"),
        ("norepair_cluster","RLB-clu"),("norepair_nocluster","RLB-raw")]

# CSV master columns (source order): tier + 7 metrics + score.
CSV_COLS = [("tier","raw"),("matched","int"),("judge","int"),
            ("class_acc","raw"),("misclass","raw"),("unclass","raw"),
            ("sf_conc","raw"),("score","raw"),("novel","int")]
# docx metric columns (source col, kind)
DOCX_COLS = [("matched","int"),("judge","int"),("class_acc","r2"),
             ("misclass","r2"),("unclass","r2"),("sf_conc","r2"),("novel","int")]

def rd(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))

# index source by (species token, tool key)
IDX = {(r["species"], r["tool"]): r for r in rd(SRC_TSV)}
SRC = {}
for _f,_a,sp in SPECIES:
    SRC[sp] = {}
    for key,_ in LIBS:
        SRC[sp][key] = dict(IDX[(sp,key)])

def disp(kind, raw):
    if kind=="int": return f"{int(raw):,}"
    if kind in ("raw","redun"): return raw.strip()
    if kind=="r2": return f"{float(raw):.2f}"

def csvval(raw):
    return raw.strip()

errs = []

# --- (1) CSV verbatim, species = full binomial, all source cols carried ---
with open(f"{OUT}/TableS_dimC_classification_tier80.csv") as f:
    rows = list(csv.reader(f))
hdr, body = rows[0], rows[1:]
exp_csv_hdr = ["Species","Library","Library_key"] + [c for c,_ in CSV_COLS]
if hdr != exp_csv_hdr:
    errs.append(f"CSV header {hdr} != {exp_csv_hdr}")
i = 0
for full_sp,_a,sp in SPECIES:
    for key, dlib in LIBS:
        r = body[i]; i += 1
        if [r[0],r[1],r[2]] != [full_sp,dlib,key]: errs.append(f"CSV row{i} labels {r[:3]}")
        for j,(src,kind) in enumerate(CSV_COLS, start=3):
            exp = csvval(SRC[sp][key].get(src))
            if r[j]!=exp: errs.append(f"CSV {sp}/{key}/{src}: {r[j]!r}!={exp!r}")
if len(body)!=35: errs.append(f"CSV rows={len(body)} (want 35)")
# also confirm tier really is 80 everywhere in source (headline tier)
for _f,_a,sp in SPECIES:
    for key,_ in LIBS:
        if SRC[sp][key]["tier"] != "80": errs.append(f"src tier!=80 {sp}/{key}")
print(f"[CSV]  {len(body)} data rows checked (species = full binomial; {len(CSV_COLS)} source cols verbatim incl. tier+score)")

# --- (2) DOCX, species = abbreviated on every row ---
doc = Document(f"{OUT}/TableS_dimC_classification_tier80.docx")
t = doc.tables[0]
nrow, ncol = len(t.rows), len(t.columns)
if (nrow,ncol)!=(36,9): errs.append(f"DOCX shape {nrow}x{ncol} (want 36x9)")

exp_hdr = ["Species","Library","Matched (n)","Judged (n)","Class. accuracy (%)",
           "Misclass. (%)","Unclass. (%)","Superfamily conc. (%)","Novel (n)"]
if [t.cell(0,j).text.strip() for j in range(ncol)] != exp_hdr:
    errs.append(f"DOCX header {[t.cell(0,j).text.strip() for j in range(ncol)]}")

ri = 1
for _f, abbr, sp in SPECIES:
    for key, dlib in LIBS:
        if t.cell(ri,0).text.strip()!=abbr: errs.append(f"DOCX sp r{ri} {t.cell(ri,0).text!r}!={abbr!r}")
        if t.cell(ri,1).text.strip()!=dlib: errs.append(f"DOCX lib r{ri} {t.cell(ri,1).text!r}!={dlib!r}")
        for j,(src,kind) in enumerate(DOCX_COLS, start=2):
            exp = disp(kind, SRC[sp][key].get(src)); got = t.cell(ri,j).text.strip()
            if got!=exp: errs.append(f"DOCX {sp}/{key}/{src}: {got!r}!={exp!r}")
        ri += 1

def edges(cell):
    tcPr = cell._tc.find(qn("w:tcPr")); out=set()
    if tcPr is None: return out
    b = tcPr.find(qn("w:tcBorders"))
    if b is None: return out
    for e in ("top","bottom","left","right","insideH","insideV"):
        el = b.find(qn("w:"+e))
        if el is not None and el.get(qn("w:val")) not in (None,"nil","none"):
            out.add((e, el.get(qn("w:sz"))))
    return out

# strict three-line borders (no merges -> uniform per-column checks)
LAST = nrow - 1   # 35
for j in range(ncol):
    e = edges(t.cell(0,j))
    if ("top","8") not in e: errs.append(f"header top rule missing col{j}: {e}")
    if ("bottom","4") not in e: errs.append(f"header bottom rule missing col{j}: {e}")
    extra = e - {("top","8"),("bottom","4")}
    if extra: errs.append(f"header stray border col{j}: {extra}")
    le = edges(t.cell(LAST,j))
    if ("bottom","8") not in le: errs.append(f"last-row bottom rule missing col{j}: {le}")
    extra = le - {("bottom","8")}
    if extra: errs.append(f"last-row stray border col{j}: {extra}")
for ri in range(1,LAST):
    for j in range(ncol):
        if edges(t.cell(ri,j)): errs.append(f"stray interior border r{ri} c{j}: {edges(t.cell(ri,j))}")
print(f"[DOCX] shape {nrow}x{ncol}; species repeated per row; border structure checked")

if errs:
    print(f"\n[FAIL] {len(errs)} mismatch(es):")
    for e in errs[:40]: print("  -", e)
    sys.exit(1)
print("\n[PASS] CSV + DOCX fully match source; strict three-line structure; every row self-describing.")
