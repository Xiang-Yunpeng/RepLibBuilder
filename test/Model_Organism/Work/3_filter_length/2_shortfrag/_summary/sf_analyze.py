#!/usr/bin/env python3
# Short-fragment (RLB axis-2) labeling + length-separation analysis.
# PROVISIONAL cutoffs; length-usability verdict mirrors the FP honesty rule.
import os, csv, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/3_filter_length/2_shortfrag"
OUT  = os.path.join(BASE, "_summary")
os.makedirs(OUT, exist_ok=True)
SPECIES = ["Arabidopsis_thaliana","Danio_rerio","Drosophila_melanogaster","Oryza_sativa","Zea_mays"]

# ---- PROVISIONAL cutoffs ----
NOISE = dict(contained_frac_ge=0.80, n_indep_le=2)
REAL  = dict(copy_number_ge=10, n_chroms_ge=3, contained_frac_le=0.20)

def fnum(x):
    if x is None or x=="" or x=="NA": return None
    try: return float(x)
    except: return None

rows=[]
for sp in SPECIES:
    p=os.path.join(BASE,sp,f"{sp}.sf_features.tsv")
    with open(p) as fh:
        r=csv.DictReader(fh,delimiter="\t")
        for d in r:
            if d["is_short"]!="True": continue
            rec=dict(species=sp,
                     software=d["software"], klass=d["class"],
                     seq_len=fnum(d["seq_len"]),
                     copy_number=fnum(d["copy_number"]),
                     n_chroms=fnum(d["n_chroms"]),
                     contained_frac=fnum(d["contained_frac"]),
                     n_indep=fnum(d["n_independent_copies"]))
            rows.append(rec)

def label(r):
    cf=r["contained_frac"]; ni=r["n_indep"]
    cn=r["copy_number"]; nc=r["n_chroms"]
    is_noise = (cf is not None and cf>=NOISE["contained_frac_ge"] and
                ni is not None and ni<=NOISE["n_indep_le"])
    is_real  = (cn is not None and cn>=REAL["copy_number_ge"] and
                nc is not None and nc>=REAL["n_chroms_ge"] and
                cf is not None and cf<=REAL["contained_frac_le"])
    if is_noise and not is_real: return "noise"
    if is_real and not is_noise: return "real"
    if is_noise and is_real: return "ambiguous"  # mutually exclusive by cf anyway
    return "ambiguous"

for r in rows: r["label"]=label(r)

# ---- ROC/Youden for length: noise=positive, predict noise if len<t ----
def length_stats(noise_lens, real_lens):
    nn,nr=len(noise_lens),len(real_lens)
    if nn==0 or nr==0: return None
    noise=np.array(noise_lens,float); real=np.array(real_lens,float)
    # AUC = P(len_noise < len_real) with 0.5 ties (Mann-Whitney)
    # rank-based
    allv=np.concatenate([noise,real])
    order=np.argsort(allv,kind="mergesort")
    ranks=np.empty(len(allv));
    # average ranks for ties
    sv=allv[order]
    r_tmp=np.empty(len(allv))
    i=0
    while i<len(sv):
        j=i
        while j+1<len(sv) and sv[j+1]==sv[i]: j+=1
        avg=(i+j)/2.0+1
        for k in range(i,j+1): r_tmp[k]=avg
        i=j+1
    ranks[order]=r_tmp
    Rnoise=ranks[:nn].sum()
    U_noise_lo = Rnoise - nn*(nn+1)/2.0   # counts pairs noise>real
    # we want P(noise<real): AUC_low = 1 - U/(nn*nr)
    auc_noise_lower = 1.0 - U_noise_lo/(nn*nr)  # prob noise len < real len
    # candidate thresholds: predict noise if len<t
    cand=np.unique(np.concatenate([noise,real]))
    best=None
    for t in cand:
        tp=(noise<t).sum(); fn=nn-tp
        fp=(real<t).sum(); tn=nr-fp
        sens=tp/nn; spec=tn/nr
        J=sens+spec-1
        prec=tp/(tp+fp) if (tp+fp)>0 else 0.0
        f1=2*prec*sens/(prec+sens) if (prec+sens)>0 else 0.0
        if best is None or J>best["J"]:
            best=dict(t=float(t),J=J,sens=sens,spec=spec,prec=prec,f1=f1)
    return dict(auc=auc_noise_lower,best=best,nn=nn,nr=nr,
                noise_med=float(np.median(noise)),real_med=float(np.median(real)))

def verdict(auc):
    a=abs(auc-0.5)
    if a<0.10: return "length NOT usable"
    if a<0.20: return "weak"
    return "usable"

# ---- aggregate per software x class ----
softs=sorted(set(r["software"] for r in rows))
classes=sorted(set(r["klass"] for r in rows))
summary=[]
for sw in softs:
    for cl in classes:
        sub=[r for r in rows if r["software"]==sw and r["klass"]==cl]
        if not sub: continue
        noise=[r for r in sub if r["label"]=="noise"]
        real =[r for r in sub if r["label"]=="real"]
        nl=[r["seq_len"] for r in noise if r["seq_len"] is not None]
        rl=[r["seq_len"] for r in real if r["seq_len"] is not None]
        st=length_stats(nl,rl)
        row=dict(software=sw,klass=cl,n_short=len(sub),
                 n_noise=len(noise),n_real=len(real),
                 n_ambiguous=len(sub)-len(noise)-len(real))
        if st:
            row.update(auc_len=round(st["auc"],3),
                       verdict=verdict(st["auc"]),
                       noise_med_len=round(st["noise_med"],0),
                       real_med_len=round(st["real_med"],0),
                       youden_min_len=round(st["best"]["t"],0),
                       youden_J=round(st["best"]["J"],3),
                       sens=round(st["best"]["sens"],3),
                       spec=round(st["best"]["spec"],3),
                       f1=round(st["best"]["f1"],3))
            v=verdict(st["auc"])
            if v=="length NOT usable":
                row["recommended_min_len"]="length not usable"
            else:
                row["recommended_min_len"]=str(int(round(st["best"]["t"])))
        else:
            row.update(auc_len="NA",verdict="insufficient (need both classes)",
                       noise_med_len="NA",real_med_len="NA",
                       youden_min_len="NA",youden_J="NA",sens="NA",spec="NA",f1="NA",
                       recommended_min_len="insufficient data")
        summary.append(row)

# per-species stability for the youden threshold (software x class)
def per_species_thresh(sw,cl):
    out={}
    for sp in SPECIES:
        sub=[r for r in rows if r["software"]==sw and r["klass"]==cl and r["species"]==sp]
        nl=[r["seq_len"] for r in sub if r["label"]=="noise" and r["seq_len"] is not None]
        rl=[r["seq_len"] for r in sub if r["label"]=="real" and r["seq_len"] is not None]
        st=length_stats(nl,rl)
        if st: out[sp]=(int(round(st["best"]["t"])),round(st["auc"],2),len(nl),len(rl))
    return out

# ---- write summary tsv ----
cols=["software","klass","n_short","n_noise","n_real","n_ambiguous",
      "noise_med_len","real_med_len","auc_len","verdict",
      "youden_min_len","youden_J","sens","spec","f1","recommended_min_len"]
with open(os.path.join(OUT,"shortfrag_summary.tsv"),"w") as fh:
    fh.write("\t".join(cols)+"\n")
    for row in summary:
        fh.write("\t".join(str(row.get(c,"")) for c in cols)+"\n")

# per-species stability tsv (only where pooled had both classes)
with open(os.path.join(OUT,"shortfrag_perspecies_stability.tsv"),"w") as fh:
    fh.write("software\tklass\tspecies\tyouden_min_len\tauc_len\tn_noise\tn_real\n")
    for row in summary:
        if row["n_noise"]>0 and row["n_real"]>0:
            ps=per_species_thresh(row["software"],row["klass"])
            for sp,(t,a,nn,nr) in ps.items():
                fh.write(f"{row['software']}\t{row['klass']}\t{sp}\t{t}\t{a}\t{nn}\t{nr}\n")

# ================= PLOTS =================
LOG=False
def savefig(fig,name):
    fig.savefig(os.path.join(OUT,name+".png"),dpi=140,bbox_inches="tight")
    fig.savefig(os.path.join(OUT,name+".pdf"),bbox_inches="tight")
    plt.close(fig)

# 1) per-software overlaid length hist noise vs real (focus classes with both)
for sw in softs:
    cls_both=[row for row in summary if row["software"]==sw and row["n_noise"]>=5 and row["n_real"]>=5]
    if not cls_both:
        cls_both=[row for row in summary if row["software"]==sw and row["n_noise"]>0 and row["n_real"]>0]
    if not cls_both: continue
    n=len(cls_both); ncol=min(3,n); nrow=math.ceil(n/ncol)
    fig,axes=plt.subplots(nrow,ncol,figsize=(5*ncol,3.4*nrow),squeeze=False)
    for ax in axes.flat: ax.axis("off")
    for i,row in enumerate(cls_both):
        ax=axes.flat[i]; ax.axis("on")
        cl=row["klass"]
        nl=[r["seq_len"] for r in rows if r["software"]==sw and r["klass"]==cl and r["label"]=="noise" and r["seq_len"]]
        rl=[r["seq_len"] for r in rows if r["software"]==sw and r["klass"]==cl and r["label"]=="real" and r["seq_len"]]
        bins=np.linspace(0,2000,41)
        ax.hist(nl,bins=bins,alpha=0.55,color="#d62728",label=f"noise(n={len(nl)})",density=True)
        ax.hist(rl,bins=bins,alpha=0.55,color="#2ca02c",label=f"real(n={len(rl)})",density=True)
        if row["recommended_min_len"] not in ("length not usable","insufficient data"):
            ax.axvline(float(row["recommended_min_len"]),color="k",ls="--",lw=1)
        ax.set_title(f"{sw} {cl}  AUC={row['auc_len']} [{row['verdict']}]",fontsize=9)
        ax.set_xlabel("seq_len (bp)"); ax.set_ylabel("density"); ax.legend(fontsize=7)
    fig.suptitle(f"{sw}: short-consensus length, noise vs real (PROVISIONAL labels)",fontsize=11)
    savefig(fig,f"lenhist_{sw}")

# 2) contained_frac vs copy_number scatter colored by label (per software, EDTA emphasis)
for sw in softs:
    sub=[r for r in rows if r["software"]==sw and r["contained_frac"] is not None and r["copy_number"] is not None]
    if not sub: continue
    fig,ax=plt.subplots(figsize=(6.5,5))
    colmap={"noise":"#d62728","real":"#2ca02c","ambiguous":"#c7c7c7"}
    for lab in ["ambiguous","noise","real"]:
        pts=[(r["contained_frac"],r["copy_number"]) for r in sub if r["label"]==lab]
        if not pts: continue
        x,y=zip(*pts)
        ax.scatter(x,np.array(y)+0.5,s=8,alpha=0.5,c=colmap[lab],label=f"{lab}(n={len(pts)})",edgecolors="none")
    ax.set_yscale("log"); ax.set_xlabel("contained_frac"); ax.set_ylabel("copy_number (log)")
    ax.axvline(0.8,color="#d62728",ls=":",lw=1); ax.axvline(0.2,color="#2ca02c",ls=":",lw=1)
    ax.axhline(10,color="#2ca02c",ls=":",lw=1)
    ax.set_title(f"{sw}: contained_frac vs copy_number (short consensus)")
    ax.legend(fontsize=8)
    savefig(fig,f"scatter_cf_cn_{sw}")

# 3) recommended-min dotplot per software x class
fig,ax=plt.subplots(figsize=(9,6))
ylabels=[]; yi=0
for row in summary:
    if row["n_noise"]==0 and row["n_real"]==0: continue
    lab=f"{row['software']} / {row['klass']}"
    ylabels.append(lab)
    if row["recommended_min_len"] not in ("length not usable","insufficient data"):
        col={"usable":"#2ca02c","weak":"#ff7f0e"}.get(row["verdict"],"#7f7f7f")
        ax.scatter(float(row["recommended_min_len"]),yi,s=60,c=col,zorder=3)
        ax.text(float(row["recommended_min_len"])+20,yi,f"AUC={row['auc_len']}",va="center",fontsize=7)
    else:
        ax.scatter(0,yi,s=60,marker="x",c="#d62728",zorder=3)
        ax.text(30,yi,f"{row['recommended_min_len']} (AUC={row['auc_len']})",va="center",fontsize=7,color="#d62728")
    yi+=1
ax.set_yticks(range(len(ylabels))); ax.set_yticklabels(ylabels,fontsize=8)
ax.set_xlabel("recommended min length (bp), x = length not usable")
ax.set_title("Per software x class recommended_min_len (PROVISIONAL)")
ax.set_xlim(-50,2100); ax.grid(axis="x",alpha=0.3)
savefig(fig,"recommended_min_dotplot")

# ---- console dump ----
print("== SUMMARY (software x class, short consensus) ==")
hdr=["software","klass","n_short","n_noise","n_real","n_amb","noise_med","real_med","AUC","verdict","rec_min","J","f1"]
print("\t".join(hdr))
for row in summary:
    print("\t".join(str(x) for x in [row["software"],row["klass"],row["n_short"],
        row["n_noise"],row["n_real"],row["n_ambiguous"],row["noise_med_len"],
        row["real_med_len"],row["auc_len"],row["verdict"],row["recommended_min_len"],
        row["youden_J"],row["f1"]]))
print("\nDONE outputs in",OUT)
