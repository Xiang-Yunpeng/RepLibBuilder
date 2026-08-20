# 3_filter_length/2_shortfrag  --  short-fragment containment features (RLB axis-2)

RLB axis-2 studies short-fragment noise (esp. EDTA short DNA / MITE calls).
This step ADDS a single containment signal on top of the 1_FPTE per-consensus
features, computed ONLY for SHORT consensus (seq_len < CAP): for each genomic
copy of a short consensus, does it sit *inside* a substantially longer element
that some de-novo tool independently annotated?

  * many copies contained  -> the short consensus is a redundant FRAGMENT of a
                              longer element -> a length filter is defensible.
  * few  copies contained  -> it has independent short copies -> a real short
                              element (MITE-like) -> a length filter would
                              DISCARD real signal.

As in the FP study, the honest verdict on whether LENGTH is a usable filtering
axis is read from the distribution of contained_frac per (software x class);
it is NOT assumed.  A recommended MIN length per (software x class) for
`build --filter_length <software>:<class>:min:X` is derived downstream from
these tables (user-adjustable default).

## Layout
```
2_shortfrag/
  build_containment.py       # this generator (re-runnable, read-only inputs)
  README.md                  # this file
  <name>/                    # per-species output dir
    <name>.sf_features.tsv   # 1_FPTE columns + 5 containment columns
  _summary/                  # reserved for cross-species aggregates
```

## Inputs (READ-ONLY)
- existing FP features : Work/3_filter_length/1_FPTE/<name>/<name>.features.tsv
- RLB-full mask .out   : Work/1_TE_lib/5_repair_cluster/<name>/*.fa.out
- tool masks .out      : Work/1_TE_lib/{2_HiTE,3_EDTA,4_RM2}/<name>/*.fa.out
Coordinates on all masks are 1-based inclusive; chrom names match across masks.

## Parameters (constants at top of build_containment.py; user-adjustable)
- CAP                  = 2000     # only consensus with seq_len < CAP get containment
- CONTAIN_OVERLAP_FRAC = 0.80   # a copy must be >= this fraction covered by A
- CONTAIN_LEN_RATIO    = 1.50   # A must be >= this multiple of the copy length
- MAX_COPIES           = 3000     # cap copies tested per consensus (stride-sampled)

## Containment definition
A copy of consensus C is CONTAINED iff some annotation A from ANY of the 3 tool
masks, with A's name != C (excludes C's own rows), satisfies BOTH:
  overlap(copy, A) >= CONTAIN_OVERLAP_FRAC * len(copy)
  len(A)           >= CONTAIN_LEN_RATIO   * len(copy)
Tool annotations are used per-row (NOT merged) so each element's own span counts.

## Columns of <name>.sf_features.tsv
All 16 columns of 1_FPTE/<name>.features.tsv, verbatim, then:
17 is_short              True iff seq_len < CAP  (else the 4 below are NA)
18 copies_checked        # copies tested (== copy_number, capped at MAX_COPIES)
19 n_contained           # checked copies that are CONTAINED
20 contained_frac        n_contained / copies_checked  (NA if 0 copies)
21 n_independent_copies  copies_checked - n_contained

## Efficiency
The 3 tool masks are merged into one per-chrom annotation set sorted by start,
with the per-chrom max annotation length cached.  For a copy [s,e] any
overlapping A has start in [s - maxlen + 1, e]; we bisect that window and test
only those candidates, stopping at the first qualifying A.

## Regenerate
```
source ~/anaconda3/etc/profile.d/conda.sh && conda activate repeat
python3 build_containment.py --species Arabidopsis_thaliana
# or:
python3 build_containment.py --name <name>
```
