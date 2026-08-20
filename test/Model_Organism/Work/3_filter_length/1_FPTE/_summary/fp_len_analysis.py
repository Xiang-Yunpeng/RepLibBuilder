#!/usr/bin/env python3
"""
FP length-separation analysis (Step 2 labeling + Step 3 criteria A/C) on verified feature tables.
Pure-numpy (conda env 'repeat': numpy+matplotlib only, no pandas/scipy).

Poles defined by MULTI-SIGNAL ground truth (NOT length):
  confident_FP   = copy_number<=CN_FP  AND cds_frac>=CDS_FP  AND public_frac<=PUB_FP
  confident_real = copy_number>=CN_R   AND n_chroms>=NCHR_R  AND cds_frac<=CDS_R
  else = ambiguous (excluded from threshold fitting).
Within each FP pool (P1,P2) length is a classifier (len>t => FP); t maximizes Youden's J.
F1-optimal t and AUC (Mann-Whitney) also reported. C = 95th pct of confident_real len.
PROVISIONAL: all cutoffs adjustable (DEF block / re-run).
"""
import os, csv, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/3_filter_length/1_FPTE"
SUMMARY = os.path.join(BASE, "_summary")
SPECIES = ["Arabidopsis_thaliana","Danio_rerio","Drosophila_melanogaster","Oryza_sativa","Zea_mays"]
SP_SHORT = {"Arabidopsis_thaliana":"Ath","Danio_rerio":"Dre","Drosophila_melanogaster":"Dme",
            "Oryza_sativa":"Osa","Zea_mays":"Zma"}
SP_ORDER=["Ath","Dre","Dme","Osa","Zma"]
CURRENT_LINE = 4000.0
DEF = dict(CN_FP=2, CDS_FP=0.5, PUB_FP=0.1, CN_R=10, NCHR_R=3, CDS_R=0.1)

NUMCOLS=["seq_len","copy_number","n_chroms","total_copy_bp","cds_overlap_bp",
         "cds_frac","public_overlap_bp","public_frac"]

def load_all():
    recs=[]
    for sp in SPECIES:
        with open(os.path.join(BASE,sp,f"{sp}.features.tsv")) as f:
            for r in csv.DictReader(f,delimiter="\t"):
                r["species"]=sp
                for c in NUMCOLS: r[c]=float(r[c])
                recs.append(r)
    return recs

def label_of(r,c):
    fp = (r["copy_number"]<=c["CN_FP"]) and (r["cds_frac"]>=c["CDS_FP"]) and (r["public_frac"]<=c["PUB_FP"])
    real = (r["copy_number"]>=c["CN_R"]) and (r["n_chroms"]>=c["NCHR_R"]) and (r["cds_frac"]<=c["CDS_R"])
    if fp and not real: return "confident_FP"
    if real and not fp: return "confident_real"
    return "ambiguous"

def rankdata(a):
    a=np.asarray(a,float); order=a.argsort(kind="mergesort")
    ranks=np.empty(len(a),float); sr=a[order]
    i=0;n=len(a)
    while i<n:
        j=i
        while j+1<n and sr[j+1]==sr[i]: j+=1
        avg=(i+j)/2.0+1.0
        ranks[order[i:j+1]]=avg
        i=j+1
    return ranks

def auc_mwu(fp_len,real_len):
    n1=len(fp_len);n0=len(real_len)
    if n1==0 or n0==0: return float("nan")
    ranks=rankdata(np.concatenate([fp_len,real_len]))
    U=ranks[:n1].sum()-n1*(n1+1)/2.0
    return U/(n1*n0)

def best_threshold(fp_len,real_len):
    n1=len(fp_len);n0=len(real_len)
    if n1==0 or n0==0:
        return dict(t_youden=np.nan,J=np.nan,tpr=np.nan,tnr=np.nan,t_f1=np.nan,f1=np.nan,
                    auc=auc_mwu(fp_len,real_len),n_fp=n1,n_real=n0)
    cand=np.unique(np.concatenate([fp_len,real_len]))
    ts=np.concatenate([[cand.min()-1],(cand[:-1]+cand[1:])/2.0,[cand.max()+1]])
    bestJ=-2;bJt=np.nan;bTPR=bTNR=np.nan;bestF=-1;bFt=np.nan
    for t in ts:
        tp=int((fp_len>t).sum());fn=n1-tp
        fe=int((real_len>t).sum());tn=n0-fe
        tpr=tp/n1;tnr=tn/n0;J=tpr+tnr-1
        if J>bestJ: bestJ=J;bJt=t;bTPR=tpr;bTNR=tnr
        den=2*tp+fe+fn;f1=2*tp/den if den>0 else 0
        if f1>bestF: bestF=f1;bFt=t
    return dict(t_youden=bJt,J=bestJ,tpr=bTPR,tnr=bTNR,t_f1=bFt,f1=bestF,
                auc=auc_mwu(fp_len,real_len),n_fp=n1,n_real=n0)

def split_at(fp_len,real_len,line):
    rec=(fp_len>line).sum()/len(fp_len) if len(fp_len) else float("nan")
    kill=(real_len>line).sum()/len(real_len) if len(real_len) else float("nan")
    return rec,kill

def pct(a,p):
    return float(np.percentile(a,p)) if len(a) else float("nan")

def lens(recs,pool,sp,lab):
    return np.array([r["seq_len"] for r in recs
                     if r["fp_pool"]==pool and (sp is None or r["species"]==sp) and r["_lab"]==lab],float)

def run(cut,write=True):
    recs=load_all()
    for r in recs: r["_lab"]=label_of(r,cut)
    elig=[r for r in recs if r["fp_pool"] in ("P1","P2")]
    rows=[];detail={}
    for pool in ("P1","P2"):
        for sp in SPECIES:
            fpl=lens(elig,pool,sp,"confident_FP");rl=lens(elig,pool,sp,"confident_real")
            r=best_threshold(fpl,rl);rec,kill=split_at(fpl,rl,CURRENT_LINE)
            rows.append(dict(pool=pool,species=SP_SHORT[sp],n_FP=len(fpl),n_real=len(rl),
                t_youden=r["t_youden"],t_f1=r["t_f1"],t_p95_real=pct(rl,95),auc=r["auc"],
                J=r["J"],tpr=r["tpr"],tnr=r["tnr"],f1=r["f1"],rec4k=rec,kill4k=kill))
        fpl=lens(elig,pool,None,"confident_FP");rl=lens(elig,pool,None,"confident_real")
        r=best_threshold(fpl,rl);rec,kill=split_at(fpl,rl,CURRENT_LINE)
        rows.append(dict(pool=pool,species="COMBINED",n_FP=len(fpl),n_real=len(rl),
            t_youden=r["t_youden"],t_f1=r["t_f1"],t_p95_real=pct(rl,95),auc=r["auc"],
            J=r["J"],tpr=r["tpr"],tnr=r["tnr"],f1=r["f1"],rec4k=rec,kill4k=kill))
        nam=sum(1 for r2 in elig if r2["fp_pool"]==pool and r2["_lab"]=="ambiguous")
        detail[pool]=dict(fp_len=fpl,real_len=rl,combined=r,p95=pct(rl,95),rec4k=rec,kill4k=kill,n_ambig=nam)
    if write:
        os.makedirs(SUMMARY,exist_ok=True)
        cols=["pool","species","n_FP","n_real","t_youden","t_f1","t_p95_real","auc","J","tpr","tnr","f1","rec4k","kill4k"]
        with open(os.path.join(SUMMARY,"fp_threshold_summary.tsv"),"w") as f:
            f.write("\t".join(cols)+"\n")
            for row in rows:
                f.write("\t".join(fmt(row[c]) for c in cols)+"\n")
        # per-species labeled artifacts
        hdr=None
        for sp in SPECIES:
            with open(os.path.join(BASE,sp,f"{sp}.features.tsv")) as f: hdr=f.readline().rstrip("\n")
            with open(os.path.join(BASE,sp,f"{sp}.labeled.tsv"),"w") as out:
                out.write(hdr+"\tpole_label\n")
                for r in recs:
                    if r["species"]!=sp: continue
                    vals=[r["consensus_id"],r["software"],r["tag"],r["seqid"],r["class"],
                          r["class_superfam"],r["has_domain"],ig(r["seq_len"]),ig(r["copy_number"]),
                          ig(r["n_chroms"]),ig(r["total_copy_bp"]),ig(r["cds_overlap_bp"]),
                          f'{r["cds_frac"]:.6f}',ig(r["public_overlap_bp"]),f'{r["public_frac"]:.6f}',
                          r["fp_pool"],r["_lab"]]
                    out.write("\t".join(str(v) for v in vals)+"\n")
        make_plots(detail,rows)
    return recs,elig,rows,detail

def fmt(v):
    if isinstance(v,str): return v
    if v!=v: return "NA"
    if float(v).is_integer() and abs(v)<1e6 and not (0<abs(v)<1): return str(int(v))
    return f"{v:.4g}"
def ig(v): return str(int(v))

def make_plots(detail,rows):
    for pool in ("P1","P2"):
        d=detail[pool];fpl=d["fp_len"];rl=d["real_len"]
        fig,ax=plt.subplots(figsize=(7,4.5))
        top=12000
        bins=np.linspace(0,top,50)
        if len(fpl): ax.hist(np.clip(fpl,0,top),bins=bins,alpha=0.55,color="#d1495b",density=True,label=f"confident_FP (n={len(fpl)})")
        if len(rl): ax.hist(np.clip(rl,0,top),bins=bins,alpha=0.55,color="#2e86ab",density=True,label=f"confident_real (n={len(rl)})")
        ty=d["combined"]["t_youden"]
        if ty==ty: ax.axvline(ty,color="black",ls="--",lw=1.8,label=f"t_Youden={ty:.0f}")
        ax.axvline(CURRENT_LINE,color="gray",ls=":",lw=1.8,label="current 4kb")
        if d["p95"]==d["p95"]: ax.axvline(d["p95"],color="green",ls="-.",lw=1.3,label=f"C p95_real={d['p95']:.0f}")
        ax.set_xlabel("consensus seq_len (bp, clipped @12kb)");ax.set_ylabel("density")
        ax.set_title(f"Pool {pool}: length of confident poles (5-species combined)")
        ax.legend(fontsize=8);fig.tight_layout()
        for e in ("png","pdf"): fig.savefig(os.path.join(SUMMARY,f"hist_{pool}.{e}"),dpi=140)
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.5,4.5))
    pc={"P1":"#d1495b","P2":"#2e86ab"}
    for pool in ("P1","P2"):
        for row in rows:
            if row["pool"]!=pool or row["species"]=="COMBINED": continue
            if row["t_youden"]!=row["t_youden"]: continue
            xi=SP_ORDER.index(row["species"])+(0.12 if pool=="P2" else -0.12)
            ax.scatter([xi],[row["t_youden"]],s=max(25,min(320,row["n_FP"]*2)),color=pc[pool],alpha=0.7)
        for row in rows:
            if row["pool"]==pool and row["species"]=="COMBINED" and row["t_youden"]==row["t_youden"]:
                ax.axhline(row["t_youden"],color=pc[pool],ls="--",lw=1,alpha=0.6,label=f"{pool} combined t")
    ax.axhline(CURRENT_LINE,color="gray",ls=":",lw=1.8,label="current 4kb")
    ax.set_xticks(range(len(SP_ORDER)));ax.set_xticklabels(SP_ORDER)
    ax.set_ylabel("fitted t_Youden (bp)")
    ax.set_title("Per-species fitted length threshold (dot size ~ n_confident_FP)")
    ax.legend(fontsize=8);fig.tight_layout()
    for e in ("png","pdf"): fig.savefig(os.path.join(SUMMARY,f"dotplot_t_perspecies.{e}"),dpi=140)
    plt.close(fig)

def sensitivity(base):
    variants=[("baseline",dict(base))]
    grid=dict(CN_FP=[1,3],CDS_FP=[0.4,0.6],PUB_FP=[0.05,0.2],CN_R=[8,15],NCHR_R=[2,4],CDS_R=[0.05,0.2])
    for k,vals in grid.items():
        for v in vals:
            c=dict(base);c[k]=v;variants.append((f"{k}={v}",c))
    out=[]
    for name,c in variants:
        _,_,rows,detail=run(c,write=False)
        row=dict(variant=name)
        for pool in ("P1","P2"):
            comb=[r for r in rows if r["pool"]==pool and r["species"]=="COMBINED"][0]
            row[f"{pool}_t"]=comb["t_youden"];row[f"{pool}_auc"]=comb["auc"]
            row[f"{pool}_nFP"]=comb["n_FP"];row[f"{pool}_nReal"]=comb["n_real"]
        out.append(row)
    return out

def ptable(rows,cols):
    w={c:max(len(c),*(len(fmt(r[c])) for r in rows)) for c in cols}
    print("  ".join(c.rjust(w[c]) for c in cols))
    for r in rows: print("  ".join(fmt(r[c]).rjust(w[c]) for c in cols))

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--sweep",action="store_true");a=ap.parse_args()
    recs,elig,rows,detail=run(DEF,write=True)
    print("=== ELIGIBLE label counts by pool ===")
    for pool in ("P1","P2"):
        cnt={l:sum(1 for r in elig if r["fp_pool"]==pool and r["_lab"]==l) for l in ("confident_FP","confident_real","ambiguous")}
        print(f"  {pool}: {cnt}")
    print("\n=== label counts by pool x species ===")
    for pool in ("P1","P2"):
        for sp in SPECIES:
            cnt={l:sum(1 for r in elig if r["fp_pool"]==pool and r["species"]==sp and r["_lab"]==l) for l in ("confident_FP","confident_real","ambiguous")}
            print(f"  {pool} {SP_SHORT[sp]}: FP={cnt['confident_FP']} real={cnt['confident_real']} amb={cnt['ambiguous']}")
    print("\n=== SUMMARY TABLE ===")
    ptable(rows,["pool","species","n_FP","n_real","t_youden","t_f1","t_p95_real","auc","J","tpr","tnr","f1","rec4k","kill4k"])
    print("\n=== 4kb split (combined) ===")
    for pool in ("P1","P2"):
        d=detail[pool]
        print(f"  {pool}: 4kb FP-recall={d['rec4k']:.3f} real-kill={d['kill4k']:.3f} n_ambiguous={d['n_ambig']} p95_real={d['p95']:.0f}")
    print("\n=== P2 FOCUS: confident labels among P2 by length band ===")
    for lo in [0,2000,3000,4000,6000]:
        nf=sum(1 for r in elig if r["fp_pool"]=="P2" and r["_lab"]=="confident_FP" and r["seq_len"]>lo)
        nr=sum(1 for r in elig if r["fp_pool"]=="P2" and r["_lab"]=="confident_real" and r["seq_len"]>lo)
        print(f"  len>{lo}: confident_FP={nf} confident_real={nr}")
    sw=sensitivity(DEF)
    scols=["variant","P1_t","P1_auc","P1_nFP","P1_nReal","P2_t","P2_auc","P2_nFP","P2_nReal"]
    with open(os.path.join(SUMMARY,"sensitivity_sweep.tsv"),"w") as f:
        f.write("\t".join(scols)+"\n")
        for r in sw: f.write("\t".join(fmt(r[c]) for c in scols)+"\n")
    print("\n=== SENSITIVITY SWEEP (combined t_youden) ===")
    ptable(sw,scols)
