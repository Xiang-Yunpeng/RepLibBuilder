# 3_summary_table — Dimension E combined three-line table (for the manuscript)

**Purpose**: evalE (BM_HiTE, element/fragment-level reciprocal length-coverage recovery) produces a
great deal of output — both sides (gold = recall / test = precision) × 5 tiers × 3 thresholds
(0.80/0.95/0.99) — while the main figure only draws the stacked bars. This step consolidates the
**gold-side recovery stratification + the three rates @0.95** into **a single journal-style
three-line table** for direct insertion into `RLB_manuscript.docx`; the CSV master, by contrast,
records the raw counts from both sides + all rates at all three thresholds **in full**.

## Outputs

| File | Description |
|---|---|
| `make_table_dimE.py` | Generator script (programmatic, nothing transcribed by hand). By default `--evale ..` reads the parent 5_evalE. |
| `TableS_dimE_element_recovery.csv` | Machine-readable master; the raw tier counts (gold+test) and the Sens/Prec/F1 at all three thresholds are **copied verbatim from the source TSVs** (no recomputation), while the five gold-side percentages are **derived columns** (`*_pct_derived`, independently recomputed and checked by the verification script). |
| `TableS_dimE_element_recovery.docx` | Word three-line table (only the top / header / bottom rules; no vertical rules, no internal horizontal rules), ready to drop into the manuscript. |
| `TableS_dimE_element_recovery_preview.pdf` | LibreOffice rendering of the docx (for checking layout only). |
| `verify_dimE.py` | Independent read-back verification (see below). |

## Table structure (locked)

- **5 species × 7 libraries = 35 data rows**, species in descending order of genome coverage
  (Z.mays→D.rerio→O.sativa→D.mel→A.thal, matching the figures and Dimension D).
- **Landscape page, 11 columns**: Times New Roman **8.5 pt**; column widths sum to ~9.5", and the
  header wraps only between words (e.g. "Gold elements" / "(n)"), with no hyphenation and no
  colliding columns.
- **Species names abbreviated and repeated on every row** (`Z. mays` etc., italics), not merged
  vertically — every row still carries its species label across page breaks (the header row is also
  set to repeat across pages via `tblHeader`, and every row is `cantSplit`). The CSV uses full names.
- **Library order (7)**: `HiTE · EDTA · RM2 · RLB-full · RLB-rep · RLB-clu · RLB-raw`.
  The last four are the RLB 2×2 ablation. **No Public row**: the Public gold annotation is the
  **reference** everything is compared against, not a library being scored.
- **9 metric columns** (docx): Gold elements (n) · r ≥ 0.99 (%) · 0.95–0.99 (%) ·
  0.80–0.95 (%) · Partial (%) · **Missed (%)** (★headline, gold-side misses, lower is better) ·
  Sens@0.95 · Prec@0.95 · F1@0.95.

## Semantics (checked against evalE.py, written into the footnotes)

- **The 5 tiers are mutually exclusive** (assigned top-down; they always sum to total):
  Perfect99 = r≥0.99; Perfect95 = 0.95≤r<0.99; Good80 = 0.80≤r<0.95; Partial = 0<r<0.80;
  Missed = no overlap at all. Hence the column labels are written as the intervals
  `r≥0.99 / 0.95–0.99 / 0.80–0.95`.
- `r = |Q∩R| / max(|Q|,|R|)`, equivalent to the original HiTE bidirectional criterion. The gold side
  = recall, where Missed = complete misses (FN); the test side = precision (there Missed includes
  false positives/novel entries; not shown in this table, it goes into the CSV).
- **Sens/Prec/F1@0.95** are **length-weighted (bp)**, accumulated over the tiers ≥0.95:
  Sens = recovered gold bp/total gold bp (gold side); Prec = matched test bp/total test bp (test side); F1=2PS/(P+S). The source files already give 4 dp and are copied verbatim.

## Data source (2 files per species)

- `../1_data/<token>/evalE_recovery_tiers.tsv` → for each library, the gold/test rows carrying
  Perfect99/Perfect95/Good80/Partial/Missed/total.
- `../1_data/<token>/evalE_bmhite_metrics.tsv` → for each library, the
  Sensitivity/Precision/F1 at the 3 thresholds (0.80/0.95/0.99).

## Full CSV column list (29 columns)

Species, Library, Library_key,
gold_{Perfect99,Perfect95,Good80,Partial,Missed,total},
test_{same 6 columns as above},
gold_{the 5 tiers}_pct_derived,
Sens/Prec/F1 × {0.80,0.95,0.99} (9 columns in total).
→ The docx shows only the five gold-side tier percentages + the three rates @0.95; everything else
(test-side counts, the 0.80/0.99 levels) is in the CSV.

## Re-running

```bash
python make_table_dimE.py --evale .. --outdir .
python verify_dimE.py .. .           # must print [PASS]
```
> The local WSL mount is read-only SSHFS; the masters were originally generated in a local venv
> (python-docx) and verified cell by cell before being scp'd here.

## Verification (passed)

`verify_dimE.py` re-derives every value independently from the two source TSVs, confirming that:
(0) the 5 tiers sum to total on both the gold and the test side;
(1) every CSV cell == the source verbatim (raw counts + the 9 rates), and the derived % match the
independent recomputation (species = full name);
(2) the docx is 36×11, every rendered cell == the source (species = abbreviation, one per row),
including the thousands-separated gold total, the five tier percentages and the three rates @0.95;
(3) the borders are exactly three rules (header top sz8 + bottom sz4, last row bottom sz8, no
horizontal or vertical rules elsewhere).
An anchor is built in as well: O. sativa/RLB-full gold side (89682/57931/85077/157366/4959/395015),
Missed%=1.26, Sens@0.95=0.4424, all OK. The 2-page PDF rendered by LibreOffice was inspected by eye:
header repeats across pages, bottom rule on the last row, the special characters (∩ ≥ ≤ × − · –) in
the footnotes all render correctly, no hyphenation and no colliding columns.

## Notes

- **Cross-check against the main results** (gold-side Missed%, RLB the lowest in 5/5 species):
  Z.mays 0.50, D.rerio 2.66, O.sativa 1.26, D.mel 10.89, A.thal 43.56 — consistent with
  `2_eval/MAIN_RESULTS.md`.
- Same style as the Dimension D table (landscape three-line table, abbreviated species on every row,
  docx machinery reused verbatim); only the font size drops to 8.5 pt and the column widths are
  widened to ~9.5" to accommodate the 11 columns.
