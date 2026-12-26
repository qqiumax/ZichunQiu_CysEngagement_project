# -*- coding: utf-8 -*-
"""Post hoc ENSEMBITS static-token pilot, prespecified primary analysis.

T = one-hot indicators for the 32 most frequent level-0 tokens across cysteine sites.
Frequencies use features only, never engagement. All models use the frozen decomposition
preprocessing and five-fold protein-grouped out-of-fold predictions.
"""
import importlib.util, json, warnings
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

tok=pd.read_csv(HERE/"ensembits_af_static_tokens.csv")
TOPK=32
counts=tok["token_L0"].value_counts()
top=counts.head(TOPK).index.tolist()
for i,t in enumerate(top):
    tok[f"tok_{i:02d}"]=(tok["token_L0"]==t).astype("int8")
T=[f"tok_{i:02d}" for i in range(len(top))]
freq=pd.DataFrame({"rank":np.arange(1,len(counts)+1),"token_L0":counts.index,"n_sites":counts.values})
freq.to_csv(HERE/"token_L0_frequency_all_sites.csv",index=False)

df,cls_cols,inter_cols=d16.build()
df=df.merge(tok[["uniprot","chain","resnum"]+T],on=["uniprot","chain","resnum"],how="left",validate="many_to_one")
assert df[T].notna().all().all(),df[T].isna().sum().sum()
groups=df["uniprot"].values; y=df["engaged"].values
G=em.SITE+["pka_filled"]; C=d16.CONF
models={"C":C,"C+G":C+G,"C+T":C+T,"C+G+T":C+G+T}
print("rows",len(df),"engaged",int(y.sum()),"proteins",df.uniprot.nunique(),"unique_L0_sites",len(counts),flush=True)
print("top32 sites",int(counts.head(TOPK).sum()),"coverage",float(counts.head(TOPK).sum()/len(tok)),flush=True)

def within_auc(yy,pp,gg):
    vals=[]
    for g in np.unique(gg):
        m=gg==g; yg=yy[m]
        if yg.min()==yg.max(): continue
        vals.append((roc_auc_score(yg,pp[m]),int(m.sum())))
    return float(np.average([v[0] for v in vals],weights=[v[1] for v in vals])),len(vals)

oofs={}; res={}
for name,feats in models.items():
    oof=d16.oof_auc(df,feats,groups); oofs[name]=oof
    res[name]={"auc":float(roc_auc_score(y,oof)),"auprc":float(average_precision_score(y,oof))}
    if name in {"C","C+T"}: res[name]["within_protein_auc"]=within_auc(y,oof,groups)[0]
    print(name,res[name],flush=True)

rng=np.random.default_rng(an.SEED); uniq=np.unique(groups); B=1000
idx_by={p:np.where(groups==p)[0] for p in uniq}
boot={k:np.empty(B) for k in models}
boot_wp=np.empty(B)
# Per-protein AUCs are fixed; precompute and reweight on cluster draws.
def group_auc_table(yy,pp,gg):
    out={}
    for g in np.unique(gg):
        m=gg==g; yg=yy[m]
        if yg.min()==yg.max(): continue
        out[g]=(roc_auc_score(yg,pp[m]),int(m.sum()))
    return out
gtab={k:group_auc_table(y,oofs[k],groups) for k in ["C","C+T"]}
gkeys=list(gtab["C"].keys()); pos={g:i for i,g in enumerate(gkeys)}
auc_C=np.array([gtab["C"][g][0] for g in gkeys]); auc_T=np.array([gtab["C+T"][g][0] for g in gkeys])
ns=np.array([gtab["C"][g][1] for g in gkeys],float)
for b in range(B):
    pick=rng.choice(uniq,size=len(uniq),replace=True)
    cnt={}
    for g in pick:
        if g in pos: cnt[g]=cnt.get(g,0)+1
    ii=np.array([pos[g] for g in cnt],int); ww=np.array([cnt[g] for g in cnt],float)*ns[ii]
    boot_wp[b]=float(np.sum(ww*auc_T[ii])/ww.sum()-np.sum(ww*auc_C[ii])/ww.sum())
    idx=np.concatenate([idx_by[p] for p in pick]); yy=y[idx]
    if yy.min()==yy.max():
        for k in boot: boot[k][b]=np.nan
        continue
    for k in boot: boot[k][b]=roc_auc_score(yy,oofs[k][idx])
    if b%100==0: print("bootstrap",b+1,"/",B,flush=True)

def delta(a,b):
    d=boot[a]-boot[b]; d=d[np.isfinite(d)]
    return {"point_pp":round((res[a]["auc"]-res[b]["auc"])*100,3),"ci95_pp":[round(float(np.percentile(d,2.5))*100,3),round(float(np.percentile(d,97.5))*100,3)]}
out={"status":"post hoc exploratory static-token pilot; P=1 single AlphaFold frame, not an ensemble","n_rows":int(len(df)),"n_engaged":int(y.sum()),"n_proteins":int(len(uniq)),"checkpoint":"bioemu_cath_misato_lam10","token_level":"L0 primary code","n_unique_tokens_all_sites":int(len(counts)),"topk":TOPK,"topk_site_coverage":float(counts.head(TOPK).sum()/len(tok)),"models":res,
     "delta_auc":{"T_minus_C":delta("C+T","C"),"G_minus_C":delta("C+G","C"),"GplusT_minus_G":delta("C+G+T","C+G")},
     "within_protein_T_minus_C":{"point_pp":round((res["C+T"]["within_protein_auc"]-res["C"]["within_protein_auc"])*100,3),"ci95_pp":[round(float(np.percentile(boot_wp[np.isfinite(boot_wp)],2.5))*100,3),round(float(np.percentile(boot_wp[np.isfinite(boot_wp)],97.5))*100,3)]},
     "bootstrap_replicates":B,"seed":an.SEED}
(HERE/"token_pilot_result.json").write_text(json.dumps(out,indent=2),encoding="utf-8")
print(json.dumps(out,indent=2))
