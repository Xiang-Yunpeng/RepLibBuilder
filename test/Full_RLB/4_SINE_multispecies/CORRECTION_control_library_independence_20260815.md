## ★ Correction 2026-08-15: the note "Repbase is a clean, independent positive control" is void

The note column of `6_summary/summary_by_species.tsv` reads
"the gold standard TAIR10 (/rice7.0.0) and the merged library's Repbase source are independent files
(different ID systems, intersection 0), so Repbase is a clean, independent positive control".
**This does not hold at the sequence level; stop citing it.**

The original criterion compared only the intersection of IDs, and different IDs do not mean different
sequences. On 2026-08-15 an entry-by-entry comparison using the same blastn parameters as `2_check_SINE`
gave the following (criterion: ident ≥ 95% and coverage ≥ 0.90 on both sides, with HSPs merged into intervals
per (q,s)):

| Species | Source | n | Near-identical to the gold standard | of which ident = 100.000 |
|---|---|---|---|---|
| Arabidopsis | Repbase | 30 | **13 (43.3%)** | **10** |
| Arabidopsis | Dfam | 6 | 1 (16.7%) | 0 |
| Arabidopsis | HiTE | 7 | 3 (42.9%) | 2 |
| Rice | Repbase | 23 | **8 (34.8%)** | 1 |
| Rice | Dfam | 16 | 2 (12.5%) | 0 |
| Rice | HiTE | 30 | 7 (23.3%) | 1 |
| Zebrafish | Repbase | 18 | **18 (100%)** | 18 |
| Zebrafish | Dfam | 15 | **10 (66.7%)** | 0 |
| Zebrafish | HiTE | 31 | 5 (16.1%) | 1 |

The 10 Arabidopsis entries at ident = 100.000 are 9 Sadhu families plus ATSINE2A; in
`Repbase_ATSINE2A` ↔ `AT2TE23970_ATSINE2A` even the family name is character-for-character identical.

### Conclusions

1. **Repbase cannot serve as a clean control in any of these species**: zebrafish is a self-hit identity,
   Arabidopsis overlaps by 43%, rice by 35%.
2. **Dfam can serve as an auxiliary control only in Arabidopsis and rice** (contamination 16.7% / 12.5%), and
   two points must be stated: (a) n is only 6 / 16, so the percentages on their own carry no statistical
   meaning; (b) the Dfam entries retrieved for these two species are **100% uncurated DR entries**
   (Arabidopsis: 400 DR, 0 DF; rice: 1765 DR, 0 DF), whose headers state outright
   `De novo identified, putative TE family` — in substance "another set of RepeatModeler results hosted by
   Dfam", so **the text must not describe it as an independent curated database**.
   The 15 zebrafish entries, by contrast, are all curated DF entries drawn from the same families as Repbase
   (8 of the 10 near-identical pairs match in length entry for entry).
3. **"Near-identical" means opposite things for a de novo tool and for a public library**, and the text must
   keep the two apart:
   near-identity to a public library = the two are not independent sources and the test is circular;
   near-identity from a de novo tool (which sees only the genome and cannot touch the gold-standard file)
   = **the family was reconstructed correctly**, which counts in its favour.
4. **There is therefore no completely clean external yardstick in this dataset.** The narrative should shift
   from "scoring and ranking" to "a health check":
   a SINE is by definition a short non-autonomous element, and the gold standard supplies an empirical range
   of 164–590 bp;
   under that health check HiTE passes in all three species (medians 187/206/277 bp),
   while EDTA/RM2, in the only species where they produce any SINE at all, have medians of 2.3/3.3 kb with
   more than 90% of their bases belonging to another class.
   The role of the gold standard is to supply a **length prior and an identity call**, not a rankable score.

### One further limitation that must go into Methods

The 18 gold-standard SINEs are **themselves highly homologous to one another** (Repbase hits itself:
`SINE2-3_DR` is hit by 8 different Repbase SINEs); they are not 18 independent families. This metric
therefore measures **"whether each individual sequence is labelled correctly", not "how many families the
library covers"**, and must not be read as "HiTE recovered 18 SINE families". Family coverage is the
dimension of BM_RM2; redundancy is the dimension of Table S1.

### Reproduction

`/home/xiangyunpeng/tmp_dfam_indep_20260815/` (on qtp): `SUMMARY.txt` holds the main table,
each species has a `near_pairs.tsv` with the per-entry pairings, and `scripts/` contains five scripts.
The blastn parameters are exactly those of `2_check_SINE/1_blastn/run_blastn.sh`;
self-check: the rerun zebrafish m6 has the same md5 as the existing one (`59e5b604d39b0d51bb11ba401e22fe94`).
