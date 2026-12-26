# -*- coding: utf-8 -*-
"""Post hoc exploratory pilot: do local microenvironment descriptors add AUC?

Uses the frozen data and the original model specification. No manuscript claims changed.
"""
import importlib.util, json, os, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score

warnings.filterwarnings("ignore")
HERE=Path(__file__).resolve().parent
PROJ=HERE.parents[1]
spec=importlib.util.spec_from_file_location("em",PROJ/"05-analysis"/"09_engagement_model.py")
em=importlib.util.module_from_spec(spec); spec.loader.exec_module(em)
spec2=importlib.util.spec_from_file_location("d16",PROJ/"05-analysis"/"16_decomposition_auc.py")
d16=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(d16)
an=em.an

df,cls_cols,inter_cols=d16.build()
me=pd.read_csv(HERE/"cys_microenv_pilot_features.csv")
ME=[c for c in me.columns if c.startswith("me_")]
df=df.merge(me,on=["uniprot","chain","resnum"],how="left",validate="many_to_one")
assert df[ME].notna().all().all(), df[ME].isna().sum()
groups=df["uniprot"].values; y=df["engaged"].values
G=em.SITE+["pka_filled"]; C=d16.CONF
models={"C":C,"C+G":C+G,"C+M":C+ME,"C+G+M":C+G+ME}
print("rows",len(df),"engaged",int(y.sum()),"proteins",df.uniprot.nunique(),"microenv",ME,flush=True)

def within_auc(yy,pp,gg):
    # Weighted mean within-group AUC, groups with both classes only.
    vals=[]
    for g in np.unique(gg):
        m=gg==g; yg=yy[m]
        if yg.min()==yg.max(): continue
        vals.append((roc_auc_score(yg,pp[m]),int(m.sum())))
    return float(np.average([v[0] for v in vals],weights=[v[1] for v in vals])),len(vals)

oofs={}; res={}
for name,feats in models.items():
    oof=d16.oof_auc(df,feats,groups)
    oofs[name]=oof
    w=within_auc(y,oof,groups)[0] if name in {"C","C+M"} else None
    res[name]={"auc":float(roc_auc_score(y,oof)),"auprc":float(average_precision_score(y,oof))}
    if w is not None: res[name]["within_protein_auc"]=w
    print(name,res[name],flush=True)

rng=np.random.default_rng(an.SEED); uniq=np.unique(groups)
B=1000
idx_by={p:np.where(groups==p)[0] for p in uniq}
boot={k:np.empty(B) for k in ["C","C+G","C+M","C+G+M"]}
boot_wp=np.empty(B)

# A protein's within-protein AUC is fixed. Precompute it once for each model.
# A cluster bootstrap then only needs the number of times each protein is drawn.
def group_auc_table(yy, pp, gg):
    out={}
    for g in np.unique(gg):
        m=gg==g; yg=yy[m]
        if yg.min()==yg.max():
            continue
        out[g]=(roc_auc_score(yg,pp[m]),int(m.sum()))
    return out

gtab={k:group_auc_table(y,oofs[k],groups) for k in ["C","C+M"]}
gkeys=list(gtab["C"].keys())
auc_C=np.array([gtab["C"][g][0] for g in gkeys]); auc_M=np.array([gtab["C+M"][g][0] for g in gkeys])
ns=np.array([gtab["C"][g][1] for g in gkeys],float)
pos={g:i for i,g in enumerate(gkeys)}

for b in range(B):
    pick=rng.choice(uniq,size=len(uniq),replace=True)
    # Fast within-protein weighted AUC differences from precomputed per-protein values.
    cnt={}
    for g in pick:
        if g in pos: cnt[g]=cnt.get(g,0)+1
    if cnt:
        ii=np.array([pos[g] for g in cnt],int)
        ww=np.array([cnt[g] for g in cnt],float)*ns[ii]
        boot_wp[b]=float(np.sum(ww*auc_M[ii])/ww.sum()-np.sum(ww*auc_C[ii])/ww.sum())
    else:
        boot_wp[b]=np.nan
    idx=np.concatenate([idx_by[p] for p in pick]); yy=y[idx]
    if yy.min()==yy.max():
        for k in boot: boot[k][b]=np.nan
        continue
    for k in boot: boot[k][b]=roc_auc_score(yy,oofs[k][idx])
    if b%100==0:
        print("bootstrap",b+1,"/",B,flush=True)

def delta(a,b):
    d=boot[a]-boot[b]; d=d[np.isfinite(d)]
    return {"point_pp":round((res[a]["auc"]-res[b]["auc"])*100,3),"ci95_pp":[round(float(np.percentile(d,2.5))*100,3),round(float(np.percentile(d,97.5))*100,3)]}
out={"status":"post hoc exploratory pilot only","n_rows":int(len(df)),"n_engaged":int(y.sum()),"n_proteins":int(len(uniq)),"microenv_features":ME,"models":res,
     "delta_auc":{ "M_minus_C":delta("C+M","C"),"G_minus_C":delta("C+G","C"),"GM_minus_G":delta("C+G+M","C+G")},
     "within_protein_M_minus_C":{"point_pp":round((res["C+M"]["within_protein_auc"]-res["C"]["within_protein_auc"])*100,3),"ci95_pp":[round(float(np.percentile(boot_wp[np.isfinite(boot_wp)],2.5))*100,3),round(float(np.percentile(boot_wp[np.isfinite(boot_wp)],97.5))*100,3)]},
     "bootstrap_replicates":B,"seed":an.SEED}
(HERE/"microenv_pilot_result.json").write_text(json.dumps(out,indent=2),encoding="utf-8")
print(json.dumps(out,indent=2))
