# SI Figure S9 (new) — two-panel composite for the clustering threshold T*

The existing `README.md` in this directory documents the three ablation figures S7 / S8 / S10 and is **unchanged**.
This file documents only the new composite, which merges two previously separate T* figures into one and thereby reduces the figure count.

Outputs:

| File | Description |
|------|------|
| `make_si_tstar_merged.py` | Plotting script (the single entry point) |
| `FigS9_Tstar_merged.pdf` | Vector version, 170.00 x 168.15 mm, single page |
| `FigS9_Tstar_merged.png` | 300 dpi raster version, 2007 x 1986 px |

---

## 1. Which original figure each row corresponds to

| Row | Row tag | Source figure (**new version, redo_flynn_Tstar**) |
|----|------|-----------------------------------|
| (A) | Recovered gold families under three clustering settings | `0_threshold_select/redo_flynn_Tstar/figs/Fig_Tstar_recovery_new.pdf` |
| (B) | Recovery-parsimony tradeoff across the five species | `0_threshold_select/redo_flynn_Tstar/figs/Fig_Tstar_tradeoff_new.pdf` |

Note: **not** the two old figures at `0_threshold_select/4_plotting/FigS_Tstar_*`.
The two sets use different conventions; the easiest tell is rice no-cluster Perfect = **898** (new version).

The overall title lines of the two source figures had already been removed in the new version (see the diff between
`redo_flynn_Tstar/plot_tstar_reverify.py.bak_20260718` and the current version:
both `fig.suptitle(...)` and the `ax.set_title(...)` of (B) are gone),
so in the composite the (A)/(B) row tags take over the titling role. Each row keeps its own axis labels;
row (A) keeps the Perfect/Good/Present legend, and row (B) follows the source figure —
no legend, with the three candidates labelled directly in bold text beside their mean points.

---

## 2. Data sources

The numbers for both rows are hard-coded at the top of `make_si_tstar_merged.py` (`SP` / `REDUN`),
**copied byte for byte from the source script `plot_tstar_reverify.py`**, and re-checked against the source in this round:

- The four-tier counts of row (A) → `redo_flynn_Tstar/2_score/<species>/dimA_summary.tsv`
  - The `no_cluster` and `strat_80-95-95` tiers: 5 species x 3 segments = **30 values, all matching**.
  - The `strat_80-80-80` tier: only fruit fly has its own scoring file in this directory (36/25/42, matching),
    while that tier for the other 4 species is quoted from `BM_RM2_validation_log.md §5` and agrees
    cell for cell with the four-tier table in `RESULT_Tstar_reverify.md`.
- The gold totals of row (A) → the `gold_total` column of `0_threshold_select/3_select/AD_crosstable.tsv`.
- The x axis of row (B), "residual redundancy %" → `0_threshold_select/2_dimD/2_redun/redun_all.tsv`,
  taking the rows with `category=RLB` and `c_identity=0.80 / coverage_aS_aL=0.80`;
  5 species x 3 candidates = **15 values, all matching**.
- The y axis of row (B), "PerfGood retention relative to no-cluster, %", is computed on the fly from the Perfect+Good of row (A),
  and agrees with the retention table in `RESULT_Tstar_reverify.md` (e.g. maize 80-80-80 = 422/473 = 89.2%).

---

## 3. Reuse vs. copy (important)

**This is a copy-and-adapt, not a reuse.** There are two reasons, both hard ones:

1. The source script `plot_tstar_reverify.py` exposes no reusable `draw()` function;
   it is a top-level script that runs straight from `import matplotlib` down to `plt.close(fig2)`.
2. It calls `savefig` into `figs/` at module level. Merely `import`ing it would **overwrite both source PDFs/PNGs on the spot**.

So this script carries its own adapted copy of the source's data literals and plotting sections;
it **neither imports nor modifies the source**. The source script and the source figures are left untouched.

The only thing reused is the layout module `9_main_figure/fig4_style.py`, specifically
`MM / ROW_W_IN / LEFT / RIGHT / WSPACE / FS_* / apply_rc / row_tag / tidy / intfmt`,
so this figure shares one set of font sizes with Figure 4 and S7/S8/S10.
`apply_rc()` is called after `import fig4_style`, and `pdffonts` shows no DejaVu.

---

## 4. How it is assembled (no PDF-level stitching)

None of the four conda environments on this machine has PyMuPDF / pypdf / pikepdf, and the system offers only `pdfunite` (which can only concatenate pages).
So it follows the same approach as `9_main_figure/make_fig4.py`: open one 170 mm wide Figure,
cut two SubFigures out of it with `add_gridspec(2, 1, height_ratios=[...])`,
and let `draw_A(host)` / `draw_B(host)` each render their own row into it. Vector throughout, with no raster intermediate.

**The two rows are not of equal height**; they are allocated according to the aspect ratio of their respective source figures:

| Item | Row (A) | Row (B) |
|----|--------|--------|
| SubFigure height | 2.42 in = 61.47 mm | 4.20 in = 106.68 mm |
| Inner axes | 1.0195 x 1.4762 in per species | 118.0 x 93.5 mm (centred) |
| Axes aspect ratio | 0.6906 (source measured 0.6210, +11.2% off) | 1.2622 (source measured **1.2622**, 0.00% off) |

The `B_AXES_ASPECT = 1.2622` of row (B) is the measured value of the axes box in the source figure `Fig_Tstar_tradeoff_new.pdf`
(the source script's `figsize=(6.6, 5.2)` + `tight_layout()` renders to a measured 5.6510 x 4.4772 in).
The script locks that ratio and back-solves the axes width from it, so row (B) is **not squashed at all**, merely scaled down to 0.82x overall.
Row (A) had to be redrawn at Figure 4 font sizes (6 pt / 5.5 pt / 5 pt) because its source figure is a large 15 x 4.7 in canvas
whose text would shrink to 3.4 pt at 170 mm; its aspect ratio therefore ends up 11% off, which is within the acceptable range.

The `hspace` of `add_subfigure` is spread across both cells, which makes the actual SubFigure heights differ from the declared ones
and so makes the aspect ratio impossible to lock; hence **`hspace=0`** here, with the gap between rows (measured 2.07 mm)
carried by row (A)'s own bottom margin and row (B)'s own top margin.

---

## 5. What was changed relative to the source figures (layout only, no data)

1. All font sizes switched to the Figure 4 house style (the source figures use 7.5–9.5 pt, here it is 5–6 pt).
2. The legend of row (A) moved from the top of the panel to the bottom (the top has to be given up to the row tag).
3. The x tick labels of row (A) are rotated 30 degrees — the text block is only 170 mm, and horizontal labels crowd together.
   The measured gap between adjacent labels after rotation is 3.55 px @100 dpi, i.e. no overlap.
4. Species names in row (A) are italicised (journal convention, consistent with Figure 4), with `gold N` moved to its own line beneath the species name.
5. Counts get thousands separators (`fig4_style.intfmt`); the source figures use bare numbers.
6. The white edge line of the bar segments goes 0.8 -> 0.4 pt and the scatter `s` goes 28/150 -> 18/100, both scaled down proportionally
   so that the visual weight matches the source figures.
7. Row (B) sets `xlim` / `ylim` explicitly (the source figure relies on autoscaling plus `bbox_inches="tight"` to catch the overflowing
   annotation text). This figure has a fixed page size, and without them the `no-cluster` annotation would run off the canvas.
   Only the visible window changes; no point's coordinates are touched.
8. Axis labels are capitalised (`Residual ...` / `Recovered ...`), consistent with Figure 4.

---

## 6. Reproduction

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base
cd /data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work/2_eval/9_si_figures

python make_si_tstar_merged.py     # -> FigS9_Tstar_merged.pdf / .png
```

Verification:

```bash
pdfinfo  FigS9_Tstar_merged.pdf | grep 'Page size'    # 481.89 x 476.64 pts
pdffonts FigS9_Tstar_merged.pdf | grep -ci dejavu     # 0
```

---

## 7. Verification actually measured in this round

- `pdfinfo` -> **481.89 x 476.64 pts = 170.00 x 168.15 mm**, single page. The width is exactly the 170 mm text block,
  and the height of 168.15 mm is below the 225 mm ceiling. The script contains a hard assertion on `FIG_H * MM > 225`.
- `pdffonts` -> only `LiberationSans` / `-Bold` / `-Italic`, **DejaVu hits 0**.
- PNG -> **2007 x 1986 px @ 300 dpi**, aspect ratio **1.0106**
  (170.00 mm -> 2007.9 px, 168.15 mm -> 1986.0 px; consistent).
- Numerical comparison: `pdftotext` was used to extract text from source figure A, source figure B and the composite, and the three were checked item by item —
  the 45 bar-segment counts + 15 bar-top totals + 5 gold totals of row (A),
  and the 3 candidate annotations + two axis labels + all ticks of row (B): **all present, none missing or wrong**.
  Spot checks: rice no-cluster 898/252/630 (total 1780),
  zebrafish 80-80-80 Present 453, maize 80-95-95 Perfect 309,
  Arabidopsis gold 31,189, and the mean point of `80-80-80 (T*)` in row (B) at x≈2.2 / y≈94.4.
- Visual check: both rows are complete, nothing clipped, nothing squashed, and the row tag no longer overprints the first species name.

---

## 8. Two things to watch (neither introduced by this figure)

1. **The gold total differs from the sum of the four tiers by 1**: the zebrafish figure prints `gold 2,641`, but
   `total` in `dimA_summary.tsv` is 2642 (1238+175+423+806 = 2642);
   fruit fly prints `gold 165` while `total` is 166. The cause is that the gold total on the figure comes from
   `AD_crosstable.tsv` (the denominator under the old, looser convention), whereas the four-tier counts come from the new `dimA_summary.tsv`.
   The other three species agree on both sides. **This discrepancy is already present in the source figures and is preserved here as is**;
   whether to reconcile them is for the manuscript side to decide.
2. **The meaning of the glyphs in row (B) must go into the caption**: small point = one species, large point = the 5-species mean for that candidate.
   An early version of the source figure carried this in the title (`(small = per species, diamond = mean)`),
   and it was deleted together with the title in the new version. Under the rule that a caption describes rather than prescribes method, this sentence describes glyphs and
   therefore belongs in the caption of Figure S9.
