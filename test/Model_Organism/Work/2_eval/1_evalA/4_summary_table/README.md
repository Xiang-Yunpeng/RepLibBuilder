# 4_summary_table — Dimension A family-level recovery three-line table (for the manuscript)

**Purpose**: evalA (family-level recovery, benchmark **BM_RM2**) takes every gold-standard TE family
as a query and scores it as Perfect / Good / Present / Not found according to its best match in the
library under evaluation. This step consolidates **all library-level family-recovery metrics** from
evalA into **a single journal-style three-line table** (Table S2), ready to be inserted directly into
`RLB_manuscript.docx`. The style is identical to Dimension D's `4_evalD/4_summary_table`.

## Outputs

| File | Description |
|---|---|
| `make_table_dimA.py` | Generator script (programmatic, nothing transcribed by hand). By default `--evala ..` reads the parent 1_evalA. |
| `verify_dimA.py` | Independent verification script: re-reads the source TSVs, independently recomputes the derived column, compares the CSV/docx cell by cell, and checks the three-line borders. |
| `TableS_dimA_family_recovery.csv` | Machine-readable master; **the source columns are copied verbatim from `dimA_summary.tsv`** (no recomputation, no rounding), only `PerfectGood_pct_derived` is derived. |
| `TableS_dimA_family_recovery.docx` | Word three-line table (only the top / header / bottom rules; no vertical rules, no internal horizontal rules), ready to drop into the manuscript. |
| `TableS_dimA_family_recovery_preview.pdf` | LibreOffice rendering of the docx (for checking layout only). |

## Table structure (locked)

- **5 species × 7 libraries = 35 data rows**, species in descending order of genome coverage
  (Z.mays→D.rerio→O.sativa→D.mel→A.thal, matching Dimension D and the small-multiples figure).
- **Landscape page**: 8 columns, Times New Roman 9 pt.
- **Species names abbreviated and repeated on every row** (`Z. mays`/`D. rerio`/… in italics),
  **not merged vertically** — when the table breaks across pages every row still carries its own
  species label; the header row is set to repeat across pages (`tblHeader`) and every row is
  `cantSplit`. The CSV uses **full names** (`Zea mays` etc.) for machine reading/sorting.
- **Library order (7)**: `HiTE · EDTA · RM2 · RLB-full · RLB-rep · RLB-clu · RLB-raw`.
  **No Public** — in Dimension A the Public curated library supplies the gold-standard families used
  as queries, so it **is the reference itself** and does not appear as a library under evaluation.
  The last four are the RLB 2×2 ablation: full=+repair+cluster; rep=repair only;
  clu=cluster only; raw=naive merge.
- **6 metric columns** (docx order):
  1. `Gold families (n)`  ← source `total` (integer, thousands separator)
  2. `Perfect (%)`        ← source `Perfect_pct` (verbatim, 2 decimals)
  3. `Good (%)`           ← source `Good_pct` (verbatim)
  4. `Perfect + Good (%)` ← **derived = round(100×(Perfect+Good)/total, 2)**, the **headline metric**
  5. `Present (%)`        ← source `Present_pct` (verbatim)
  6. `Not found (%)`      ← source `Not_found_pct` (verbatim; lower is better)
- Beyond the above the CSV **also keeps the raw counts** (Perfect / Good / Present / Not_found,
  verbatim), with the derived column named `PerfectGood_pct_derived` (independently recomputed and
  checked by `verify_dimA.py`).
  Note: the derived column is computed from the **raw counts**, not by adding two already-rounded
  percentages, so occasional differences at the 0.01 level occur (e.g. Zea RLB-full: 931/1477=63.03,
  whereas 26.95+36.09=63.04); the derived column is authoritative.

## Data source

- `../2_score/<species>/dimA_summary.tsv`
  columns: `library, total, Perfect, Good, Present, Not_found, Perfect_pct, Good_pct,
  Present_pct, Not_found_pct`, exactly 7 library rows per file.

## Re-running

```bash
python make_table_dimA.py --evala .. --outdir .
python verify_dimA.py .. .
```
> The local WSL mount is read-only SSHFS; the masters were originally generated in a local venv with
> python-docx, verified cell by cell, and then scp'd here.

## Verification (passed)

`verify_dimA.py` re-reads the source TSVs independently and **independently recomputes the derived
Perfect+Good%**, confirming that:
1. every CSV cell == the source TSV verbatim (species = full name), and the derived column matches
   the independent recomputation;
2. the docx is 36×8, every rendered cell == the source (species = abbreviation, one per row), and
   the **borders are exactly three rules** (header top 1.0 pt + bottom 0.5 pt, last row bottom
   1.0 pt, no other horizontal or vertical rules);
3. **anchor self-check**: Oryza / RLB-full → total=2627, Perfect_pct=41.72, Good_pct=24.78 →
   Perfect+Good=**66.50** (consistent with "rice RLB 66.5" in MAIN_RESULTS).
All 35 rows report `[PASS]`; the LibreOffice-rendered PDF was also inspected by eye (header repeats
across pages, bottom rule on the last row, the special characters ×/−/ï in the footnotes render
correctly, no hyphenation in the header).

## Notes

- Benchmark convention = **BM_RM2** (family-level recovery). Perfect ≈ essentially full-length
  recovery, Good/Present are progressively weaker, Not found = no hit; all percentages use the
  number of gold-standard families as the denominator.
- The docx master is produced by python-docx in Times New Roman 9 pt; the style is a strict replica
  of Dimension D.
