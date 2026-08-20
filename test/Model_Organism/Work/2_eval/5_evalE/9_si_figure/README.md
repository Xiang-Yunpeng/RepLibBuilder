# Step notes: Dimension E (BM_HiTE) supplementary figure — the remaining three blocks

Directory: `2_eval/5_evalE/9_si_figure/`
Products: `Fig_SI_BM_HiTE_remaining3.pdf` / `.png`
Date: 2026-08-19

---

## 1. What this directory solves

The original finished figure for Dimension E (BM_HiTE, bidirectional element recovery) was **one large four-row figure**:

`2_eval/5_evalE/2_plotting/Fig_moduleE_combined_allspecies.pdf`

It measures 1046.92 x 951.795 pt, 2.17 times the 170 mm text block (481.89 pt), so it cannot fit into the main text as a whole.
The plan settled on 2026-08-19 was: **split it**, put one block into main-text Figure 4 and leave the other three in the supplement.
This directory holds the re-laid-out "other three blocks".

---

## 2. The four-block structure of the combined source figure

In `plot_combined()` of the source script `../plot_moduleE_byside.py`, the `panels` list fixes the order:

```
panels = [("gold", ROW_CORE), ("gold", ROW_ABL),
          ("test", ROW_CORE), ("test", ROW_ABL)]
```

That is, {gold side, test side} x {de novo + RLB core row, 2x2 ablation row}, four blocks, each with 5 species columns and
4 stacked bars per species:

| Source block | side | Row | Meaning | x labels of the 4 bars per species |
|---|---|---|---|---|
| Block 1 | gold | ROW_CORE | Recall (gold side) · three de novo tools + RLB | HiTE / EDTA / RM2 / RLB |
| Block 2 | gold | ROW_ABL  | Recall (gold side) · 2x2 ablation | full / rep / clu / raw |
| Block 3 | test | ROW_CORE | Precision (test side) · three de novo tools + RLB | HiTE / EDTA / RM2 / RLB |
| Block 4 | test | ROW_ABL  | Precision (test side) · 2x2 ablation | full / rep / clu / raw |

Additional notes:

- The `gold` side = query with the gold-standard annotation and ask how many gold fragments the library recovers → recall.
- The `test` side = query with the library annotation and ask how many library annotations can be matched to the gold standard → precision.
- The four ablation tiers come from the library directory names: `repair_cluster`=full, `repair_nocluster`=rep,
  `norepair_cluster`=clu, `norepair_nocluster`=raw. full and the RLB of the core row are **the same library**
  (both are `repair_cluster`), which is why the two rows on one side share a single per-species y-axis ceiling (`_col_ymax()`),
  and only then do the RLB/full bars in the two rows line up.
- The five species are in fixed order: Arabidopsis thaliana, Danio rerio, Drosophila melanogaster,
  Oryza sativa, Zea mays.
- The five tiers (stacked bottom to top): Perfect99 / Perfect95 / Good80 / Partial / Missed,
  with legend text Perfect (r>=0.99) / Rough (r>=0.95) / Traditional (r>=0.80) /
  Partial (r<0.80) / Missed.

---

## 3. Which block was taken out, and where it went

**Source block 1 (gold · de novo + RLB) was taken out** and re-laid out as row (C) of main-text Figure 4:

- Extraction script: `../../9_main_figure/make_panel_C.py`
- Single-row product: `../../9_main_figure/panels/panel_C_BM_HiTE_gold_core.pdf`
- Composite product: `../../9_main_figure/Fig4_benchmark.pdf`

The approach is `import plot_moduleE_byside as E`, reusing its `_draw_panel` / `_col_ymax` /
`TIER_*` constants and drawing only the gold-side core row, so colours, tier labels, per-segment counts and y-axis ceiling match the source figure;
only the layout changes (single 170 mm row, horizontal x ticks, k/M notation on the y axis).
The block that was taken out **no longer appears in this SI figure**, to avoid duplication between main text and SI.

---

## 4. Old-to-new panel letter mapping

The combined source figure **draws no panel letters** (`plot_combined()` has only the two large vertical text blocks "Recall (gold side)" /
"Precision (test side)" on the left). This SI figure adds a continuous letter sequence.
**Since 2026-08-19 the figure draws bare letters A B C** (no parentheses, and the English descriptions after them are not drawn either; they belong in the caption),
so the last column of the table below is only a historical record — see section 10.

| This SI figure | Combined source figure | side | Row | Original panel title |
|---|---|---|---|---|
| (A) | Block 2 | gold | 2x2 ablation | `(A) Recall (gold side) — 2×2 ablation` |
| (B) | Block 3 | test | de novo + RLB | `(B) Precision (test side) — de novo + RLB` |
| (C) | Block 4 | test | 2x2 ablation | `(C) Precision (test side) — 2×2 ablation` |
| (none) | Block 1 | gold | de novo + RLB | moved out -> row (C) of main-text Figure 4 |

Note: **row (C) of main-text Figure 4** and **panel (C) of this SI figure** are two entirely different things;
the collision of letters is pure coincidence. Main-text (C) = source block 1 (gold core), SI (C) = source block 4 (test ablation).
Do not conflate them when writing captions.

(Historical) A light grey divider line (`#BBBBBB`, lw=0.7) used to be drawn between (A) and (B) to mark the switch from the gold side to the
test side; it was **removed on 2026-08-19**, see section 10.

---

## 5. Reproduction commands

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate repeat
cd /data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work/2_eval/5_evalE/9_si_figure

# plot (overwrites Fig_SI_BM_HiTE_remaining3.pdf / .png)
python make_si_hite.py

# read-only verification: are the three blocks bar-for-bar identical to the combined source figure
python verify_si_hite.py
```

Environment as measured: python 3.12.11, matplotlib 3.10.9.

The only data source is `../1_data/<species>/evalE_recovery_tiers.tsv` (7 libraries x 2 sides = 14 rows per species);
**nothing is recomputed**, `1_data/` is not touched, and the original figures under `2_plotting/` are not touched.

---

## 6. Measured page size and fonts

`pdfinfo Fig_SI_BM_HiTE_remaining3.pdf`:

```
Page size:  481.89 x 567.36 pts       # = 170.0 mm x 200.2 mm (since 2026-08-19)
Pages:      1
Producer:   Matplotlib pdf backend v3.10.9
```

The old size was `481.89 x 597.6 pts` (170.0 x 210.8 mm). After the two-line suptitle at the top was removed on 2026-08-19,
`TITLE_H` dropped from 0.50 in to 0.08 in, i.e. 0.42 in = 30.24 pt less height, while **the width of 481.89 pt is unchanged**.
When moving it into the docx, update the extent aspect ratio to the new values.

481.89 pt is exactly the 170 mm text block; `make_si_hite.py` **lays the page out by hand with `add_axes`**,
with no `tight_layout` and no `bbox_inches="tight"`, so the width is an exact value rather than something produced by cropping.

`pdffonts Fig_SI_BM_HiTE_remaining3.pdf`:

```
BGZIHO+LiberationSans-Italic   CID TrueType  emb yes sub yes
FRZNSF+LiberationSans-Bold     CID TrueType  emb yes sub yes
FRZNSF+LiberationSans          CID TrueType  emb yes sub yes
```

**No DejaVu**; all three fonts are embedded and subsetted, `pdf.fonttype = 42` (TrueType, editable vector text).
For contrast: the source figure `2_plotting/Fig_moduleE_combined_allspecies.pdf` uses DejaVu Sans and a page of
1046.92 x 951.795 pt — the two reasons it could not go into the main text.

The PNG is 500 dpi, 3346 x 3940 px (old version 3346 x 4150 px).

---

## 7. Verification results (actually run 2026-08-19)

`python verify_si_hite.py` output:

```
panel(A) <- source block 2 (gold . 2×2 ablation): source species=5 new species=5
panel(B) <- source block 3 (test . de novo + RLB): source species=5 new species=5
panel(C) <- source block 4 (test . 2×2 ablation): source species=5 new species=5
extracted block = source block 1 (gold . de novo + RLB) -> main-text Figure 4
retained blocks = 3
total differences = 0
OK all three blocks are bar-for-bar identical to the source figure
```

The script compares bar order, per-tier values, bar totals, per-column y-axis ceilings, and the complete string set of in-bar count labels,
with ground truth taken from the **unmodified** `../plot_moduleE_byside.py` (imported directly from the source file via importlib).

A separate, script-independent pixel-level check was also performed (reading the rendered PNG and locating the bars by the five tier colours):

```
panel(A) total bars=20 species groups=5 bars per group=[4,4,4,4,4] bar width=94-95 px
panel(B) total bars=20 species groups=5 bars per group=[4,4,4,4,4] bar width=94-95 px
panel(C) total bars=20 species groups=5 bars per group=[4,4,4,4,4] bar width=94-95 px
5 legend swatches, main colours left to right = #4E9E5B / #8FC98D / #F2C14E / #E8743B / #C2C2C2
```

x tick labels confirmed visually: (A) = full/rep/clu/raw, (B) = HiTE/EDTA/RM2/RLB, (C) = full/rep/clu/raw.

---

## 8. Pitfalls (read before changing anything)

1. **Do not modify `../plot_moduleE_byside.py`.** `verify_si_hite.py` treats it as ground truth and
   `../../9_main_figure/make_panel_C.py` imports it directly. Change it and main-text row (C) and the three SI blocks will all
   move together — and the verification script will not catch it, because both sides go wrong at once. To adjust styling, edit this directory's
   `make_si_hite.py` or `9_main_figure/fig4_style.py`.

2. **`ROWS` inside `_col_ymax()` must keep both rows.** This directory draws only the ablation rows and the test core row, but
   not a single entry of the constant `ROWS = [ROW_CORE, ROW_ABL]` may be deleted — the y-axis ceiling is computed as the maximum over the two rows on the
   same side, so dropping the core row would shorten the y axis of (A), the bar heights would no longer match the source figure, and `verify_si_hite.py`
   would immediately report a y-axis-ceiling difference.

3. **Main-text (C) and SI (C) are not the same thing** (see section 4).

4. **Do not use `tight_layout` / `bbox_inches="tight"`.** The moment you do, the page width stops being 481.89 pt and
   no longer matches the submission text block. The layout is currently done by hand with `add_axes` in inches (`FIG_W = 170 mm`,
   with `PANEL_H`/`XLAB_H`/`BLOCK_GAP` and other constants at the top of the file).

5. **The y ticks use the custom k/M notation of `_ytick()`**, not the matplotlib default. The default throws a `1e6` offset text
   at the top of the axis, and six-digit ticks would run into the neighbouring species column. Keep this in mind when changing font sizes.

6. **The font is pinned to Liberation Sans** (`font.sans-serif`); do not fall back to DejaVu. Also
   `axes.unicode_minus = False`, otherwise the Unicode minus loses its glyph in some typesetters.
   The `≥` `≤` `∩` `×` `—` used in the figure all have glyphs in Liberation Sans; no missing glyphs were observed.

7. **In-bar count labels have a 3% threshold** (`SEG_MIN_FRAC = 0.03`): a tier occupying less than 3% of its bar gets no number,
   to avoid overprinting. The verification script compares "the set of labels that passed the threshold", so changing this constant will make verification fail — that is expected behaviour,
   not a bug; but main-text row (C) uses the source script's 0.03, and the two sides should agree for visual consistency.

8. `verify_si_hite.py` loads the source file with importlib, which creates `__pycache__/` in this directory and in `../`;
   this is a normal by-product and may be deleted or kept.

---

## 9. Related files

- Upstream step notes: `../NOTES_step5_evalE_BMHiTE.md`, `../README.md`
- Source data: `../1_data/<species>/evalE_recovery_tiers.tsv`
- Source finished figure: `../2_plotting/Fig_moduleE_combined_allspecies.{pdf,png}`
- Main-text Figure 4: `../../9_main_figure/` (that directory has a README of its own)

---

## 10. Revision 2026-08-19: divider removed, panel labels reduced to bare letters, suptitle removed

Only `make_si_hite.py` was changed (original backed up as `make_si_hite.py.bak_20260819`), in three respects:

1. **Removed the light grey divider between (A) and (B)** (formerly `fig.add_artist(plt.Line2D(...))`,
   `#BBBBBB`, lw=0.7), together with the computation of `divider_y`.
2. **Panel labels changed from `(A) Recall (gold side) — 2×2 ablation` to the bare letter `A`**: parentheses dropped,
   and the English description after them not drawn at all (those three descriptions have gone into the caption). The description strings in `BLOCKS` are kept for reference.
3. **Removed the two-line suptitle at the top** (`Dimension E — BM_HiTE | bidirectional element recovery`
   and `METHOD_LINE`); the method description belongs in Methods and the caption. `TITLE_H` was tightened from 0.50 in to 0.08 in,
   reclaiming the freed top whitespace. The three constants `METHOD_LINE` / `FS_TITLE` / `FS_METHOD` are kept but no longer used.

**Untouched**: data, colours, bar heights, y-axis ceilings, x ticks, legend, font sizes, `BLOCK_GAP` and the other inter-block spacings,
and the page width of 481.89 pt (170 mm).

Verification (actually run 2026-08-19):

```
python verify_si_hite.py            -> total differences = 0, OK all three blocks bar-for-bar identical to the source figure
pdfinfo   -> Page size: 481.89 x 567.36 pts (width unchanged, height 597.6 -> 567.36)
pdffonts  -> Liberation Sans / -Bold / -Italic, three fonts; DejaVu count = 0
pdftotext -> the only letters standing alone on a line are A / B / C; (A) (B) (C) together with "Dimension E",
             "reciprocal length-coverage", "gold side", "test side", "ablation"
             each occur 0 times in the new figure (1 each in the old one)
```

Pixel-level verification (old vs new PNG, 500 dpi):

- Rows 1544-1546 of the old figure are a full-width `#BBBBBB` grey line (3323 grey pixels per row, x spanning 12..3334);
  **no such row exists anywhere** in the new figure.
- The reclaimed top whitespace is 0.42 in = 210 px, so row y of the new figure corresponds to row y+210 of the old one. Aligning on that and comparing row by row,
  after excluding the three panel-label bands (y≈85 / 1405 / 2645, ±45 px each) and the divider row (y≈1335),
  **the number of differing rows = 0** — apart from the letters, the deleted descriptions and the divider, every pixel is identical.
- In the new figure, y=1329..1341 (the former divider position) has pixel min = max = 255, i.e. pure white.

Backups of the old products: `Fig_SI_BM_HiTE_remaining3.pdf.bak_20260819`,
`Fig_SI_BM_HiTE_remaining3.png.bak_20260819`, `README.md.bak_20260819`.
