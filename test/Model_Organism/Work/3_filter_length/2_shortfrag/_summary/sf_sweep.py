#!/usr/bin/env python3
# Sensitivity sweep of PROVISIONAL cutoffs -> does the length-usability verdict hold?
import os, csv
import numpy as np
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/3_filter_length/2_shortfrag"
OUT=os.path.join(BASE,"_summary")
SPECIES=["Arabidopsis_thaliana","Danio_rerio","Drosophila_melanogaster","Oryza_sativa","Zea_mays"]
def fnum(x):
    if x in (None,"","NA"): return None
    try: return float(x)
    except: return None
rows=[]
for sp in SPECIES:
    with open(os.path.join(BASE,sp,f"{sp}.sf_features.tsv")) as fh:
        for d in csv.DictReader(fh,delimiter="\t"):
            if d["is_short"]!="True": continue
            rows.append(dict(sw=d["software"],cl=d["class"],
                seq_len=fnum(d["seq_len"]),cn=fnum(d["copy_number"]),
                nc=fnum(d["n_chroms"]),cf=fnum(d["contained_frac"]),ni=fnum(d["n_independent_copies"])))
def auc_low(noise,real):
    nn,nr=len(noise),len(real)
    if nn==0 or nr==0: return None,nn,nr
    a=np.concatenate([np.array(noise,float),np.array(real,float)])
    o=np.argsort(a,kind="mergesort"); sv=a[o]; rk=np.empty(len(a))
    i=0
    while i<len(sv):
        j=i
        while j+1<len(sv) and sv[j+1]==sv[i]: j+=1
        for k in range(i,j+1): rk[k]=(i+j)/2.0+1
        i=j+1
    ranks=np.empty(len(a)); ranks[o]=rk
    U=ranks[:nn].sum()-nn*(nn+1)/2.0
    return 1.0-U/(nn*nr),nn,nr
def run(cf_noise,ni_le,cn_real,nc_real,cf_real,sw,cl):
    nl=[];rl=[]
    for r in rows:
        if r["sw"]!=sw or r["cl"]!=cl or r["seq_len"] is None: continue
        isn=(r["cf"] is not None and r["cf"]>=cf_noise and r["ni"] is not None and r["ni"]<=ni_le)
        isr=(r["cn"] is not None and r["cn"]>=cn_real and r["nc"] is not None and r["nc"]>=nc_real and r["cf"] is not None and r["cf"]<=cf_real)
        if isn and not isr: nl.append(r["seq_len"])
        elif isr and not isn: rl.append(r["seq_len"])
    return auc_low(nl,rl)
print("Sensitivity sweep: EDTA DNA and EDTA LTR (AUC of length, n_noise, n_real)")
print("scenario\tEDTA_DNA_AUC(nn,nr)\tEDTA_LTR_AUC(nn,nr)")
scen=[("baseline",0.80,2,10,3,0.20),
      ("strict_noise cf>=0.9 ni<=1",0.90,1,10,3,0.20),
      ("loose_noise cf>=0.7 ni<=3",0.70,3,10,3,0.20),
      ("strict_real cn>=20 nc>=4 cf<=0.1",0.80,2,20,4,0.10),
      ("loose_real cn>=5 nc>=2 cf<=0.3",0.80,2,5,2,0.30)]
for name,a,b,c,d,e in scen:
    dnaa,nn1,nr1=run(a,b,c,d,e,"EDTA","DNA")
    ltra,nn2,nr2=run(a,b,c,d,e,"EDTA","LTR")
    def f(x): return f"{x:.3f}" if x is not None else "NA"
    print(f"{name}\t{f(dnaa)}({nn1},{nr1})\t{f(ltra)}({nn2},{nr2})")
