#!/usr/bin/env python3
"""Independent read-back verification of the generated Dimension-D table.

Re-derives every expected value straight from the source TSVs, then checks:
  (1) CSV cells == source verbatim (species = full binomial),
  (2) DOCX shape, every rendered cell (species = abbreviated binomial, repeated
      on every row), and that borders form a strict three-line table
      (top+bottom on header, bottom on last row, nowhere else).
Exits non-zero on any mismatch.
"""
import csv, sys
from docx import Document
from docx.oxml.ns import qn

EVALD, OUT = sys.argv[1], sys.argv[2]

# (full binomial [CSV], abbreviated [docx], dir token)
SPECIES = [("Zea mays","Z. mays","Zea_mays"),
           ("Danio rerio","D. rerio","Danio_rerio"),
           ("Oryza sativa","O. sativa","Oryza_sativa"),
           ("Drosophila melanogaster","D. melanogaster","Drosophila_melanogaster"),
           ("Arabidopsis thaliana","A. thaliana","Arabidopsis_thaliana")]
LIBS = [("Public","Public (curated)"),("HiTE","HiTE"),("EDTA","EDTA"),("RM2","RM2"),
        ("repair_cluster","RLB-full"),("repair_nocluster","RLB-rep"),
        ("norepair_cluster","RLB-clu"),("norepair_nocluster","RLB-raw")]
COLS = [("Seq_count","int"),("Total_Mb","raw"),("Genome_cov_pct","raw"),
        ("Cov_efficiency","r2"),("Unknown_pct","raw"),("Unknown_bp_pct","raw"),
        ("Redundancy_pct","redun")]

def rd(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))

SRC = {}
for _f,_a,sp in SPECIES:
    inform = {r["Library"]: r for r in rd(f"{EVALD}/1_inform/{sp}.inform.tsv")}
    redun = {r["Library"]: r["Redundancy_pct"] for r in rd(f"{EVALD}/2_redun/{sp}/redun_summary.tsv")
             if r["c_identity"]=="0.80" and r["coverage_aS_aL"]=="0.80"}
    SRC[sp] = {}
    for key,_ in LIBS:
        row = dict(inform[key]); row["Redundancy_pct"] = redun.get(key)
        SRC[sp][key] = row

def disp(kind, raw):
    if kind=="redun" and raw is None: return "—"
    if kind=="int": return f"{int(raw):,}"
    if kind in ("raw","redun"): return raw.strip()
    if kind=="r2": return f"{float(raw):.2f}"

def csvval(kind, raw):
    return "NA" if (kind=="redun" and raw is None) else raw.strip()

errs = []

# --- (1) CSV verbatim, species = full binomial ---
with open(f"{OUT}/TableS_dimD_library_efficiency.csv") as f:
    body = list(csv.reader(f))[1:]
i = 0
for full_sp,_a,sp in SPECIES:
    for key, dlib in LIBS:
        r = body[i]; i += 1
        if [r[0],r[1],r[2]] != [full_sp,dlib,key]: errs.append(f"CSV row{i} labels {r[:3]}")
        for j,(src,kind) in enumerate(COLS, start=3):
            exp = csvval(kind, SRC[sp][key].get(src))
            if r[j]!=exp: errs.append(f"CSV {sp}/{key}/{src}: {r[j]!r}!={exp!r}")
if len(body)!=40: errs.append(f"CSV rows={len(body)} (want 40)")
print(f"[CSV]  {len(body)} data rows checked (species = full binomial)")

# --- (2) DOCX, species = abbreviated on every row ---
doc = Document(f"{OUT}/TableS_dimD_library_efficiency.docx")
t = doc.tables[0]
nrow, ncol = len(t.rows), len(t.columns)
if (nrow,ncol)!=(41,9): errs.append(f"DOCX shape {nrow}x{ncol} (want 41x9)")

exp_hdr = ["Species","Library","Sequences (n)","Library size (Mb)","Genome coverage (%)",
           "Cov. efficiency (%/Mb)","Unknown, by count (%)","Unknown, by bp (%)","Redundancy (%)"]
if [t.cell(0,j).text.strip() for j in range(ncol)] != exp_hdr:
    errs.append(f"DOCX header {[t.cell(0,j).text.strip() for j in range(ncol)]}")

ri = 1
for _f, abbr, sp in SPECIES:
    for key, dlib in LIBS:
        if t.cell(ri,0).text.strip()!=abbr: errs.append(f"DOCX sp r{ri} {t.cell(ri,0).text!r}!={abbr!r}")
        if t.cell(ri,1).text.strip()!=dlib: errs.append(f"DOCX lib r{ri} {t.cell(ri,1).text!r}!={dlib!r}")
        for j,(src,kind) in enumerate(COLS, start=2):
            exp = disp(kind, SRC[sp][key].get(src)); got = t.cell(ri,j).text.strip()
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

# strict three-line borders (no merges now -> uniform per-column checks)
for j in range(ncol):
    e = edges(t.cell(0,j))
    if ("top","8") not in e: errs.append(f"header top rule missing col{j}: {e}")
    if ("bottom","4") not in e: errs.append(f"header bottom rule missing col{j}: {e}")
    if ("bottom","8") not in edges(t.cell(40,j)): errs.append(f"last-row bottom rule missing col{j}")
for ri in range(1,40):
    for j in range(ncol):
        if edges(t.cell(ri,j)): errs.append(f"stray interior border r{ri} c{j}: {edges(t.cell(ri,j))}")
print(f"[DOCX] shape {nrow}x{ncol}; species repeated per row; border structure checked")

if errs:
    print(f"\n[FAIL] {len(errs)} mismatch(es):")
    for e in errs[:40]: print("  -", e)
    sys.exit(1)
print("\n[PASS] CSV + DOCX fully match source; strict three-line structure; every row self-describing.")
