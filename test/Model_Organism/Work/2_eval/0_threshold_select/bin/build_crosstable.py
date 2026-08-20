#!/usr/bin/env python3
"""S4 — merges dimension A + dimension D into one cross-species master table, used to pick T*.
Dimension A: for RLB ①②③ take this round's 1_dimA/2_score/<sp>/dimA_summary.tsv;
        for the de novo tools (EDTA/HiTE/RM2) reuse the previous round's 2_eval/1_evalA/2_score/<sp>/dimA_summary.tsv.
Dimension D: inform_all.tsv (library level) + redun_all.tsv (taking the headline c80/cov80).
Outputs:
  3_select/AD_crosstable.tsv     long table, one row per (species, library), carrying all columns of A and D.
  3_select/selection_view.tsv    RLB ①②③ only; for each species the three settings side by side, plus the Perfect/Good retention relative to ①.
"""
import os

ROOT  = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work"
TS    = f"{ROOT}/2_eval/0_threshold_select"
A_RLB = f"{TS}/1_dimA/2_score"
A_DEN = f"{ROOT}/2_eval/1_evalA/2_score"
INFORM = f"{TS}/2_dimD/1_inform/inform_all.tsv"
REDUN  = f"{TS}/2_dimD/2_redun/redun_all.tsv"
OUT    = f"{TS}/3_select"

SPECIES   = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
             "Oryza_sativa", "Zea_mays"]
RLB_LIBS  = ["no_cluster", "strat_80-80-80", "strat_80-95-95"]
DEN_LIBS  = ["EDTA", "HiTE", "RM2"]


def read_tsv(path):
    if not os.path.isfile(path): return []
    with open(path) as f:
        rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    hdr = rows[0]
    return [dict(zip(hdr, r)) for r in rows[1:]]


def load_dimA(sp):
    """library -> dict(total,Perfect,Good,Present,Not_found,*_pct). RLB from this round + de novo reused."""
    out = {}
    for r in read_tsv(f"{A_RLB}/{sp}/dimA_summary.tsv"):
        out[r["library"]] = r
    for r in read_tsv(f"{A_DEN}/{sp}/dimA_summary.tsv"):
        if r["library"] in DEN_LIBS:
            out[r["library"]] = r
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    inform = {(r["species"], r["label"]): r for r in read_tsv(INFORM)}
    redun80 = {}
    for r in read_tsv(REDUN):
        if r["c_identity"] == "0.80" and r["coverage_aS_aL"] == "0.80":
            redun80[(r["species"], r["label"])] = r["Redundancy_pct"]

    cols = ["species", "label", "category", "gold_total",
            "Perfect", "Good", "Present", "Not_found",
            "Perfect_pct", "Good_pct", "PerfGood", "PerfGood_pct",
            "Seq_count", "Total_Mb", "Unknown_pct", "Redun_c80cov80_pct"]
    long_rows = []

    for sp in SPECIES:
        A = load_dimA(sp)
        for label, cat in ([(l, "RLB") for l in RLB_LIBS] + [(l, "denovo") for l in DEN_LIBS]):
            a = A.get(label)
            inf = inform.get((sp, label))
            if a:
                tot = int(a["total"]); perf = int(a["Perfect"]); good = int(a["Good"])
                pg = perf + good
                arow = [tot, perf, good, a["Present"], a["Not_found"],
                        a["Perfect_pct"], a["Good_pct"], pg, f"{100*pg/tot:.2f}" if tot else "NA"]
            else:
                arow = ["NA"]*9
            drow = [inf["Seq_count"] if inf else "NA",
                    inf["Total_Mb"] if inf else "NA",
                    inf["Unknown_pct"] if inf else "NA",
                    redun80.get((sp, label), "NA")]
            long_rows.append([sp, label, cat] + arow + drow)

    with open(f"{OUT}/AD_crosstable.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in long_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"[OK] {OUT}/AD_crosstable.tsv  ({len(long_rows)} rows)")

    # selection_view: RLB only, the three settings side by side per species, with retention relative to ①
    idx = {(r[0], r[1]): r for r in long_rows}
    sv_cols = ["species", "metric", "①no_cluster", "②80-80-80", "③80-95-95"]
    sv = []

    def cell(sp, lab, col):
        r = idx.get((sp, lab))
        return r[cols.index(col)] if r else "NA"

    for sp in SPECIES:
        for col in ["PerfGood", "PerfGood_pct", "Perfect", "Seq_count", "Total_Mb",
                    "Unknown_pct", "Redun_c80cov80_pct"]:
            sv.append([sp, col, cell(sp, "no_cluster", col),
                       cell(sp, "strat_80-80-80", col), cell(sp, "strat_80-95-95", col)])
        # Perfect/Good retention relative to ① (the closer to 100% the better; <100 means clustering lost good families)
        try:
            base = int(cell(sp, "no_cluster", "PerfGood"))
            ret = []
            for lab in RLB_LIBS:
                v = int(cell(sp, lab, "PerfGood"))
                ret.append(f"{100*v/base:.1f}" if base else "NA")
            sv.append([sp, "PerfGood_retain_vs①(%)"] + ret)
            # library size relative to ① (the smaller the leaner; reflects how hard the compression is)
            bs = int(cell(sp, "no_cluster", "Seq_count"))
            comp = [f"{100*int(cell(sp, lab, 'Seq_count'))/bs:.1f}" if bs else "NA" for lab in RLB_LIBS]
            sv.append([sp, "Seq_size_vs①(%)"] + comp)
        except (ValueError, TypeError):
            pass
        sv.append(["", "", "", "", ""])

    with open(f"{OUT}/selection_view.tsv", "w") as fh:
        fh.write("\t".join(sv_cols) + "\n")
        for r in sv:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"[OK] {OUT}/selection_view.tsv")


if __name__ == "__main__":
    main()
