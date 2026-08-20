#!/usr/bin/env python3
"""Independent read-back verification of the generated Dimension-E table.

Re-reads BOTH source TSVs straight (recovery_tiers + bmhite_metrics), re-derives
every expected value from scratch, then checks:
  (0) the five recovery tiers sum to total on BOTH gold and test side,
  (1) CSV cells == source verbatim for raw tier counts + all nine rates, and the
      derived gold-side percentages recompute exactly (species = full binomial),
  (2) DOCX shape, header, every rendered cell (species = abbreviated binomial,
      repeated on every row), incl. gold total (thousands-sep), the five gold-side
      tier %s and the three @0.95 rates,
  (3) borders form a strict three-line table (header top sz8 + bottom sz4,
      last-row bottom sz8, nowhere else).
Exits non-zero on any mismatch; prints PASS only if all checks succeed.

Usage: python verify_dimE.py <evale_dir> <out_dir>
"""
import csv
import sys
from docx import Document
from docx.oxml.ns import qn

EVALE, OUT = sys.argv[1], sys.argv[2]

# (full binomial [CSV], abbreviated [docx], dir token)
SPECIES = [("Zea mays", "Z. mays", "Zea_mays"),
           ("Danio rerio", "D. rerio", "Danio_rerio"),
           ("Oryza sativa", "O. sativa", "Oryza_sativa"),
           ("Drosophila melanogaster", "D. melanogaster", "Drosophila_melanogaster"),
           ("Arabidopsis thaliana", "A. thaliana", "Arabidopsis_thaliana")]
LIBS = [("HiTE", "HiTE"), ("EDTA", "EDTA"), ("RM2", "RM2"),
        ("repair_cluster", "RLB-full"), ("repair_nocluster", "RLB-rep"),
        ("norepair_cluster", "RLB-clu"), ("norepair_nocluster", "RLB-raw")]
TIERS = ["Perfect99", "Perfect95", "Good80", "Partial", "Missed"]
THRESHOLDS = ["0.80", "0.95", "0.99"]

CSV_RAW = (["gold_" + b for b in TIERS] + ["gold_total"]
           + ["test_" + b for b in TIERS] + ["test_total"])
CSV_DERIVED = [f"gold_{b}_pct_derived" for b in TIERS]
CSV_RATES = [f"{m}_{th}" for th in THRESHOLDS for m in ("Sens", "Prec", "F1")]
CSV_FIELDS = CSV_RAW + CSV_DERIVED + CSV_RATES

# expected docx header + the 9 metric columns' (field, kind)
EXP_HDR = ["Species", "Library", "Gold elements (n)", "r ≥ 0.99 (%)",
           "0.95–0.99 (%)", "0.80–0.95 (%)", "Partial (%)", "Missed (%)",
           "Sens@0.95", "Prec@0.95", "F1@0.95"]
DOCX_METRICS = [("gold_total", "int_n"),
                ("gold_Perfect99_pct_derived", "pct"),
                ("gold_Perfect95_pct_derived", "pct"),
                ("gold_Good80_pct_derived", "pct"),
                ("gold_Partial_pct_derived", "pct"),
                ("gold_Missed_pct_derived", "pct"),
                ("Sens_0.95", "rate"),
                ("Prec_0.95", "rate"),
                ("F1_0.95", "rate")]


def rd(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


errs = []

# --- independently re-derive the expected record per (species, library) ---
SRC = {}
for _f, _a, sp in SPECIES:
    tiers = {(r["library"], r["side"]): r for r in rd(f"{EVALE}/1_data/{sp}/evalE_recovery_tiers.tsv")}
    metrics = {(r["library"], r["threshold"]): r for r in rd(f"{EVALE}/1_data/{sp}/evalE_bmhite_metrics.tsv")}
    SRC[sp] = {}
    for key, _ in LIBS:
        g = tiers[(key, "gold")]
        t = tiers[(key, "test")]
        # (0) bins sum to total on both sides
        for side_name, row in (("gold", g), ("test", t)):
            s = sum(int(row[b]) for b in TIERS)
            if s != int(row["total"]):
                errs.append(f"SUM {sp}/{key}/{side_name}: bins {s} != total {row['total']}")
        rec = {}
        for b in TIERS + ["total"]:
            rec["gold_" + b] = g[b].strip()
            rec["test_" + b] = t[b].strip()
        for b in TIERS:
            rec[f"gold_{b}_pct_derived"] = f"{100.0 * int(g[b]) / int(g['total']):.2f}"
        for th in THRESHOLDS:
            m = metrics[(key, th)]
            rec[f"Sens_{th}"] = m["Sensitivity"].strip()
            rec[f"Prec_{th}"] = m["Precision"].strip()
            rec[f"F1_{th}"] = m["F1"].strip()
        SRC[sp][key] = rec


def disp(kind, val):
    if kind == "int_n":
        return f"{int(val):,}"
    return val.strip()          # pct / rate shown verbatim


# --- (1) CSV verbatim + derived recompute, species = full binomial ---
with open(f"{OUT}/TableS_dimE_element_recovery.csv") as f:
    rows = list(csv.reader(f))
head, body = rows[0], rows[1:]
exp_head = ["Species", "Library", "Library_key"] + CSV_FIELDS
if head != exp_head:
    errs.append(f"CSV header mismatch: {head}")
i = 0
for full_sp, _a, sp in SPECIES:
    for key, dlib in LIBS:
        r = body[i]
        i += 1
        if [r[0], r[1], r[2]] != [full_sp, dlib, key]:
            errs.append(f"CSV row{i} labels {r[:3]}")
        for j, field in enumerate(CSV_FIELDS, start=3):
            exp = SRC[sp][key][field]
            if r[j] != exp:
                errs.append(f"CSV {sp}/{key}/{field}: {r[j]!r}!={exp!r}")
if len(body) != 35:
    errs.append(f"CSV rows={len(body)} (want 35)")
print(f"[CSV]  {len(body)} data rows x {len(CSV_FIELDS)} data cols checked "
      f"(raw verbatim + rates verbatim + derived %s recomputed; species = full binomial)")

# --- (2) DOCX, species = abbreviated on every row ---
doc = Document(f"{OUT}/TableS_dimE_element_recovery.docx")
t = doc.tables[0]
nrow, ncol = len(t.rows), len(t.columns)
if (nrow, ncol) != (36, 11):
    errs.append(f"DOCX shape {nrow}x{ncol} (want 36x11)")
got_hdr = [t.cell(0, j).text.strip() for j in range(ncol)]
if got_hdr != EXP_HDR:
    errs.append(f"DOCX header {got_hdr}")

ri = 1
for _f, abbr, sp in SPECIES:
    for key, dlib in LIBS:
        if t.cell(ri, 0).text.strip() != abbr:
            errs.append(f"DOCX sp r{ri} {t.cell(ri,0).text!r}!={abbr!r}")
        if t.cell(ri, 1).text.strip() != dlib:
            errs.append(f"DOCX lib r{ri} {t.cell(ri,1).text!r}!={dlib!r}")
        for j, (field, kind) in enumerate(DOCX_METRICS, start=2):
            exp = disp(kind, SRC[sp][key][field])
            got = t.cell(ri, j).text.strip()
            if got != exp:
                errs.append(f"DOCX {sp}/{key}/{field}: {got!r}!={exp!r}")
        ri += 1


def edges(cell):
    tcPr = cell._tc.find(qn("w:tcPr"))
    out = set()
    if tcPr is None:
        return out
    b = tcPr.find(qn("w:tcBorders"))
    if b is None:
        return out
    for e in ("top", "bottom"):
        el = b.find(qn("w:" + e))
        if el is not None and el.get(qn("w:val")) not in (None, "nil", "none"):
            out.add((e, el.get(qn("w:sz"))))
    return out


# (3) strict three-line borders (no merges -> uniform per-column checks)
for j in range(ncol):
    e = edges(t.cell(0, j))
    if ("top", "8") not in e:
        errs.append(f"header top rule missing col{j}: {e}")
    if ("bottom", "4") not in e:
        errs.append(f"header bottom rule missing col{j}: {e}")
    if ("bottom", "8") not in edges(t.cell(35, j)):
        errs.append(f"last-row bottom rule missing col{j}")
for r_i in range(1, 35):
    for j in range(ncol):
        if edges(t.cell(r_i, j)):
            errs.append(f"stray interior border r{r_i} c{j}: {edges(t.cell(r_i,j))}")
print(f"[DOCX] shape {nrow}x{ncol}; species repeated per row; border structure checked")

# --- cross-check anchor (Oryza / RLB-full gold side) ---
a = SRC["Oryza_sativa"]["repair_cluster"]
anchor = (a["gold_Perfect99"] == "89682" and a["gold_Perfect95"] == "57931"
          and a["gold_Good80"] == "85077" and a["gold_Partial"] == "157366"
          and a["gold_Missed"] == "4959" and a["gold_total"] == "395015"
          and a["gold_Missed_pct_derived"] == "1.26" and a["Sens_0.95"] == "0.4424")
if not anchor:
    errs.append(f"ANCHOR Oryza/RLB-full mismatch: {a}")
else:
    print("[ANCHOR] Oryza sativa / RLB-full gold side + Missed% 1.26 + Sens@0.95 0.4424  OK")

if errs:
    print(f"\n[FAIL] {len(errs)} mismatch(es):")
    for e in errs[:50]:
        print("  -", e)
    sys.exit(1)
print("\n[PASS] CSV + DOCX fully match source; tiers sum to total; derived %s recomputed; "
      "strict three-line structure; every row self-describing.")
