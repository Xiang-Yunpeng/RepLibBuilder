# 2_figure — SI figure: accuracy of each source on SINEs, across species

**Output**: `FigS_SINE_across_species.{png,pdf}` 170.0 x 129.5 mm, png at 300 dpi,
pdf embedding LiberationSans / -Bold / -Italic (verified with `pdffonts`; no DejaVu fallback).

**Date**: 2026-08-15 **Environment**: conda base (python 3.12.2 / matplotlib 3.9.2)

---

## 1. How to reproduce

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base

D=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/4_SINE_multispecies
python3 $D/2_figure/make_data.py $D $D/2_figure     # prepare the data, read-only on everything upstream
cd $D/2_figure && python3 plot_fig.py . .
```

`plot_fig.py` directly `import`s `../../3_plot/1_figure/plot_style.py` from further up (the five source
colours, the fonts and the rcParams are all inherited; not one line of them is redefined here).
`sys.dont_write_bytecode = True` is set, so no `__pycache__` is written into that directory.

## 2. Where the data come from

| File | Source | Content |
|---|---|---|
| `d1_sine_lengths.tsv` | each species' `0_extract/SINE_query.tsv` | length of every SINE sequence, 346 entries |
| `d2_gold_sine.tsv` | the five gold-standard libraries listed in `0_bin/species.tsv` | length quantiles of gold-standard entries with class=SINE |
| `d3_frac_A.tsv` | `6_summary/summary_by_species.tsv` | bucket-A fraction, `small_sample`, `evaluable` |

The gold-standard SINE counts that `d2` arrives at are 522 / 239 / 18 / 0 / 0, in agreement with §3.1 of
`../README.md`; the zebrafish min–max is 164–590 bp, matching the constant
`GOLD_LO, GOLD_HI = 164, 590` in `3_plot/1_figure/plot_panels.py` character for character — which shows that
this directory counts the gold standard by the same convention as upstream.

## 3. What every element of the figure is

**Panel A** Length of every SINE sequence (scatter on a log axis + black median line, with HiTE's median line
drawn thicker). Each species gets one **green reference band = the P10–P90 of that species' gold-standard
true SINEs**, and the dashed green line inside the band is the median.
The x-axis tick labels give n; `0` means the tool took part in the merged library but emitted not a single SINE.

**Panel B** Fraction of entries called true SINEs (the triage bucket-A fraction). Pale bars = n < 20.
HiTE is drawn with a dark yellow outline plus a 73–86% interval band spanning the three species.
The **dashed-outline bar for `A. thaliana` Repbase = 71%, i.e. after removing the 16 SADHU entries**.

**Grey hatched area on the right** Maize and fruit fly; both panels state explicitly "not evaluable / gold
standard contains 0 SINE entries" — they are not omissions.

**The three footnotes a / b / 0** correspond, respectively, to the self-hit identity, the SADHU correction and
the genuine zero.

## 4. Pitfalls

1. **★ No 600 bp prior line is drawn.** That upper bound is supported only by the zebrafish gold standard
   (max 590 bp), whereas the longest Arabidopsis gold-standard SINE is 1423 bp. Drawing it straight across
   all species would be read as "SINEs in every species ought to be < 600 bp", which is flatly wrong.
   The parent figure `Fig_zebrafish_*` covers zebrafish only, which is why the line is drawn there;
   this figure must not copy it.
2. **★ The reference band is P10–P90, not min–max.** The parent figure used min–max for the 18 zebrafish
   entries (164–590); for the three species here to be comparable, everything was switched to quantiles.
   Do not mix the two when quoting band widths.
3. **The pale bars use a solid colour blended with white, not alpha.** With alpha, the HiTE interval band
   underneath shows through and fakes a horizontal division inside the bar (hit in practice).
4. **The "71" of panel B is not printed in the figure**; only the dashed outline is, and the number lives in
   footnote b. There is only 0.2 units of gap between bars, so printing it would inevitably collide with the
   neighbouring "67" and read as "7167" (hit in practice).
5. **All citation prohibitions are inherited from §3.4 of `../README.md`** (Arabidopsis Repbase 0.333, the
   `sine_cov_frac` 0.084 of rice Dfam, the n=7 small sample, and the fact that Repbase is a different kind of
   thing in each of the three species); they are not repeated here.

## 5. To do

- [ ] Caption not yet written (wording is the user's to decide; by convention a caption only describes the
      graphical elements, with the methods going into Methods)
- [ ] Figure number not yet assigned
- [ ] The TIR vs Non_LTR module attribution of §3.3 of `../README.md` has not made it into the figure;
      the data are ready in `6_summary/hite_by_module.tsv`, and whether to add a panel C is undecided
