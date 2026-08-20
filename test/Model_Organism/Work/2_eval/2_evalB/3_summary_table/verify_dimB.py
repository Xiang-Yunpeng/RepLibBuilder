#!/usr/bin/env python3
"""Independent read-back verification of the generated Dimension-B table.

Re-derives every expected value straight from the source TSVs, then checks:
  (1) CSV cells == source verbatim (species = full binomial): TP/FP/FN/TN and the
      three rates verbatim, plus the recomputed *_Mb_derived columns,
  (2) DOCX shape, every rendered cell (species = abbreviated binomial, repeated
      on every row; TP/FP/FN/TN shown in Mb; rates verbatim), and that borders
      form a strict three-line table (top+bottom on header, bottom on last row,
      nowhere else).
Exits non-zero on any mismatch.
"""
import csv, sys
from docx import Document
from docx.oxml.ns import qn

EVALB, OUT = sys.argv[1], sys.argv[2]

# (full binomial [CSV], abbreviated [docx], dir token)
SPECIES = [("Zea mays","Z. mays","Zea_mays"),
           ("Danio rerio","D. rerio","Danio_rerio"),
           ("Oryza sativa","O. sativa","Oryza_sativa"),
           ("Drosophila melanogaster","D. melanogaster","Drosophila_melanogaster"),
           ("Arabidopsis thaliana","A. thaliana","Arabidopsis_thaliana")]
LIBS = [("HiTE","HiTE"),("EDTA","EDTA"),("RM2","RM2"),
        ("repair_cluster","RLB-full"),("repair_nocluster","RLB-rep"),
        ("norepair_cluster","RLB-clu"),("norepair_nocluster","RLB-raw")]
RAW_COLS = ["TP","FP","FN","TN","Sensitivity","Precision","F1"]
MB_COLS  = ["TP","FP","FN","TN"]
# docx metric columns: (source col, kind)  kind mb=Mb-derived, raw=verbatim
DOCX_COLS = [("TP","mb"),("FP","mb"),("FN","mb"),("TN","mb"),
             ("Sensitivity","raw"),("Precision","raw"),("F1","raw")]

def rd(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))

SRC = {}
for _f,_a,sp in SPECIES:
    rows = {r["library"]: r for r in rd(f"{EVALB}/1_data/{sp}/evalB_baselevel_summary.tsv")}
    SRC[sp] = {key: dict(rows[key]) for key,_ in LIBS}

def mb_str(raw):
    v = int(raw)
    assert str(v) == raw.strip(), f"int mismatch {raw!r}"
    return f"{round(v/1e6, 1):.1f}"

def disp(kind, raw):
    return mb_str(raw) if kind=="mb" else raw.strip()

N = len(SPECIES)*len(LIBS)          # 35
errs = []

# --- (1) CSV verbatim + derived, species = full binomial ---
with open(f"{OUT}/TableS_dimB_baselevel_annotation.csv") as f:
    rdr = list(csv.reader(f))
exp_csv_hdr = (["Species","Library","Library_key"] + RAW_COLS
               + [c+"_Mb_derived" for c in MB_COLS])
if rdr[0] != exp_csv_hdr:
    errs.append(f"CSV header {rdr[0]}")
body = rdr[1:]
i = 0
for full_sp,_a,sp in SPECIES:
    for key, dlib in LIBS:
        r = body[i]; i += 1
        if [r[0],r[1],r[2]] != [full_sp,dlib,key]:
            errs.append(f"CSV row{i} labels {r[:3]}")
        base = 3
        for j,c in enumerate(RAW_COLS):             # verbatim
            exp = SRC[sp][key][c].strip()
            if r[base+j] != exp:
                errs.append(f"CSV {sp}/{key}/{c}: {r[base+j]!r}!={exp!r}")
        base = 3 + len(RAW_COLS)
        for j,c in enumerate(MB_COLS):              # derived
            exp = mb_str(SRC[sp][key][c])
            if r[base+j] != exp:
                errs.append(f"CSV {sp}/{key}/{c}_Mb_derived: {r[base+j]!r}!={exp!r}")
if len(body)!=N: errs.append(f"CSV rows={len(body)} (want {N})")
print(f"[CSV]  {len(body)} data rows checked (species = full binomial; raw verbatim + Mb derived)")

# --- (2) DOCX, species = abbreviated on every row ---
doc = Document(f"{OUT}/TableS_dimB_baselevel_annotation.docx")
t = doc.tables[0]
nrow, ncol = len(t.rows), len(t.columns)
if (nrow,ncol)!=(N+1,9): errs.append(f"DOCX shape {nrow}x{ncol} (want {N+1}x9)")

exp_hdr = ["Species","Library","TP (Mb)","FP (Mb)","FN (Mb)","TN (Mb)",
           "Sensitivity","Precision","F1"]
if [t.cell(0,j).text.strip() for j in range(ncol)] != exp_hdr:
    errs.append(f"DOCX header {[t.cell(0,j).text.strip() for j in range(ncol)]}")

ri = 1
for _f, abbr, sp in SPECIES:
    for key, dlib in LIBS:
        if t.cell(ri,0).text.strip()!=abbr: errs.append(f"DOCX sp r{ri} {t.cell(ri,0).text!r}!={abbr!r}")
        if t.cell(ri,1).text.strip()!=dlib: errs.append(f"DOCX lib r{ri} {t.cell(ri,1).text!r}!={dlib!r}")
        for j,(src,kind) in enumerate(DOCX_COLS, start=2):
            exp = disp(kind, SRC[sp][key][src]); got = t.cell(ri,j).text.strip()
            if got!=exp: errs.append(f"DOCX {sp}/{key}/{src}: {got!r}!={exp!r}")
        ri += 1

def edges(cell):
    tcPr = cell._tc.find(qn("w:tcPr")); out=set()
    if tcPr is None: return out
    b = tcPr.find(qn("w:tcBorders"))
    if b is None: return out
    for e in ("top","bottom"):
        el = b.find(qn("w:"+e))
        if el is not None and el.get(qn("w:val")) not in (None,"nil","none"):
            out.add((e, el.get(qn("w:sz"))))
    return out

# strict three-line borders (no merges -> uniform per-column checks)
last = N   # last data row index
for j in range(ncol):
    e = edges(t.cell(0,j))
    if ("top","8") not in e: errs.append(f"header top rule missing col{j}: {e}")
    if ("bottom","4") not in e: errs.append(f"header bottom rule missing col{j}: {e}")
    if ("bottom","8") not in edges(t.cell(last,j)): errs.append(f"last-row bottom rule missing col{j}")
for ri in range(1,last):
    for j in range(ncol):
        if edges(t.cell(ri,j)): errs.append(f"stray interior border r{ri} c{j}: {edges(t.cell(ri,j))}")
print(f"[DOCX] shape {nrow}x{ncol}; species repeated per row; border structure checked")

# --- cross-check anchor (Oryza sativa / RLB-full) ---
o = SRC["Oryza_sativa"]["repair_cluster"]
assert o["TP"]=="173751217" and o["FP"]=="51388507" and o["FN"]=="2880392" \
       and o["Sensitivity"]=="0.9837" and o["Precision"]=="0.7717", \
       f"anchor mismatch: {o}"
print("[ANCHOR] Oryza sativa / RLB-full TP/FP/FN + Sens/Prec match spec")

if errs:
    print(f"\n[FAIL] {len(errs)} mismatch(es):")
    for e in errs[:40]: print("  -", e)
    sys.exit(1)
print("\n[PASS] CSV + DOCX fully match source; strict three-line structure; every row self-describing.")
