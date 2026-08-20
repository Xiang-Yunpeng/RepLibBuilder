#!/usr/bin/env python3
"""Independent read-back verification of the generated Dimension-A table.

Re-reads the source TSVs straight, re-derives every expected value (including the
derived Perfect + Good %), then checks:
  (1) CSV cells == source verbatim (species = full binomial; the one derived
      column recomputed independently),
  (2) DOCX shape, every rendered cell (species = abbreviated binomial, repeated
      on every row; derived column recomputed independently), and that borders
      form a strict three-line table (top+bottom on header, bottom on last row,
      nowhere else).
Exits non-zero on any mismatch.

Usage: verify_dimA.py <evala_dir> <out_dir>
"""
import csv, sys
from docx import Document
from docx.oxml.ns import qn

EVALA, OUT = sys.argv[1], sys.argv[2]

# (full binomial [CSV], abbreviated [docx], dir token)
SPECIES = [("Zea mays","Z. mays","Zea_mays"),
           ("Danio rerio","D. rerio","Danio_rerio"),
           ("Oryza sativa","O. sativa","Oryza_sativa"),
           ("Drosophila melanogaster","D. melanogaster","Drosophila_melanogaster"),
           ("Arabidopsis thaliana","A. thaliana","Arabidopsis_thaliana")]
# 7 libraries, NO Public (Public is the gold reference in Dimension A)
LIBS = [("HiTE","HiTE"),("EDTA","EDTA"),("RM2","RM2"),
        ("repair_cluster","RLB-full"),("repair_nocluster","RLB-rep"),
        ("norepair_cluster","RLB-clu"),("norepair_nocluster","RLB-raw")]

# CSV metric columns in file order: (source key, kind)
CSV_COLS = [("total","int"),("Perfect","int"),("Good","int"),
            ("Present","int"),("Not_found","int"),
            ("Perfect_pct","raw"),("Good_pct","raw"),
            ("PerfectGood","derived"),("Present_pct","raw"),("Not_found_pct","raw")]
# docx metric columns in table order: (source key, kind)
DOCX_COLS = [("total","int"),("Perfect_pct","raw"),("Good_pct","raw"),
             ("PerfectGood","derived"),("Present_pct","raw"),("Not_found_pct","raw")]

NSP, NLIB = len(SPECIES), len(LIBS)
NDATA = NSP * NLIB                      # 35
NROW_DOCX = 1 + NDATA                   # 36
NCOL_DOCX = 2 + len(DOCX_COLS)          # 8

def rd(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))

# --- independently re-read source + recompute derived ---
SRC = {}
for _f,_a,sp in SPECIES:
    score = {r["library"]: r for r in rd(f"{EVALA}/2_score/{sp}/dimA_summary.tsv")}
    SRC[sp] = {}
    for key,_ in LIBS:
        row = dict(score[key])
        pg = round(100.0 * (int(row["Perfect"]) + int(row["Good"]))
                   / int(row["total"]), 2)
        row["PerfectGood"] = f"{pg:.2f}"          # independent recompute
        SRC[sp][key] = row

def disp(kind, raw):
    if kind == "int": return f"{int(raw):,}"
    if kind == "raw": return raw.strip()
    if kind == "derived": return f"{float(raw):.2f}"

def csvval(kind, raw):
    return raw.strip()   # CSV keeps source verbatim; derived is the recomputed 2dp string

errs = []

# --- anchor sanity: Oryza / RLB-full Perfect+Good must be 66.50 ---
anchor = SRC["Oryza_sativa"]["repair_cluster"]["PerfectGood"]
if anchor != "66.50":
    errs.append(f"ANCHOR Oryza/RLB-full Perfect+Good = {anchor!r} (want '66.50')")

# --- (1) CSV verbatim, species = full binomial ---
with open(f"{OUT}/TableS_dimA_family_recovery.csv") as f:
    rows = list(csv.reader(f))
csv_hdr, body = rows[0], rows[1:]
exp_csv_hdr = (["Species","Library","Library_key"]
               + ["total","Perfect","Good","Present","Not_found",
                  "Perfect_pct","Good_pct","PerfectGood_pct_derived",
                  "Present_pct","Not_found_pct"])
if csv_hdr != exp_csv_hdr: errs.append(f"CSV header {csv_hdr}")
i = 0
for full_sp,_a,sp in SPECIES:
    for key, dlib in LIBS:
        r = body[i]; i += 1
        if [r[0],r[1],r[2]] != [full_sp,dlib,key]: errs.append(f"CSV row{i} labels {r[:3]}")
        for j,(src,kind) in enumerate(CSV_COLS, start=3):
            exp = csvval(kind, SRC[sp][key].get(src))
            if r[j]!=exp: errs.append(f"CSV {sp}/{key}/{src}: {r[j]!r}!={exp!r}")
if len(body)!=NDATA: errs.append(f"CSV rows={len(body)} (want {NDATA})")
print(f"[CSV]  {len(body)} data rows checked (species = full binomial)")

# --- (2) DOCX, species = abbreviated on every row ---
doc = Document(f"{OUT}/TableS_dimA_family_recovery.docx")
t = doc.tables[0]
nrow, ncol = len(t.rows), len(t.columns)
if (nrow,ncol)!=(NROW_DOCX,NCOL_DOCX): errs.append(f"DOCX shape {nrow}x{ncol} (want {NROW_DOCX}x{NCOL_DOCX})")

exp_hdr = ["Species","Library","Gold families (n)","Perfect (%)","Good (%)",
           "Perfect + Good (%)","Present (%)","Not found (%)"]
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
last = NROW_DOCX - 1
for j in range(ncol):
    e = edges(t.cell(0,j))
    if ("top","8") not in e: errs.append(f"header top rule missing col{j}: {e}")
    if ("bottom","4") not in e: errs.append(f"header bottom rule missing col{j}: {e}")
    # header must carry ONLY top(8)+bottom(4)
    if e - {("top","8"),("bottom","4")}: errs.append(f"header stray border col{j}: {e}")
    le = edges(t.cell(last,j))
    if ("bottom","8") not in le: errs.append(f"last-row bottom rule missing col{j}: {le}")
    if le - {("bottom","8")}: errs.append(f"last-row stray border col{j}: {le}")
for ri in range(1,last):
    for j in range(ncol):
        if edges(t.cell(ri,j)): errs.append(f"stray interior border r{ri} c{j}: {edges(t.cell(ri,j))}")
print(f"[DOCX] shape {nrow}x{ncol}; species repeated per row; border structure checked")

if errs:
    print(f"\n[FAIL] {len(errs)} mismatch(es):")
    for e in errs[:40]: print("  -", e)
    sys.exit(1)
print("\n[PASS] CSV + DOCX fully match source; strict three-line structure; every row self-describing.")
