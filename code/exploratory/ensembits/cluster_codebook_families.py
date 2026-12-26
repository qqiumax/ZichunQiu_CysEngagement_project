# -*- coding: utf-8 -*-
"""Unsupervised grouping of observed ENSEMBITS L0 tokens in centered codebook space.
Tokenizer vectors only define families. Engagement labels enter after labels are fixed.
"""
import importlib.util, json, warnings
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
HERE=Path(__file__).resolve().parent; PROJ=HERE.parents[1]
def load(name,path):
    s=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
em=load("em",PROJ/"05-analysis"/"09_engagement_model.py"); d16=load("d16",PROJ/"05-analysis"/"16_decomposition_auc.py")
tok=pd.read_csv(HERE/"ensembits_af_static_tokens.csv"); counts=tok.token_L0.value_counts(); obs=counts.index.to_numpy()
W=np.load(HERE/"codebook_L0_vectors.npy"); Z=W[obs]-W[obs].mean(axis=0)
family=pd.DataFrame({"token_L0":obs.astype(int),"n_frozen_sites":counts.loc[obs].values})
meta={}
for K in [2,3,4]:
    km=KMeans(n_clusters=K,random_state=20261121,n_init=50).fit(Z)
    family[f"family_K{K}"]=km.labels_
    meta[f"K{K}"]={"inertia":float(km.inertia_),"silhouette_centered_L0_space":float(silhouette_score(Z,km.labels_)),"family_sizes_tokens":{str(i):int((km.labels_==i).sum()) for i in range(K)}}
print(meta,flush=True)
family.to_csv(HERE/"token_family_assignments.csv",index=False)
df,_,_=d16.build(); tokkeys=pd.read_csv(HERE/"ensembits_af_static_tokens.csv")[["uniprot","chain","resnum","token_L0"]]
df=df.merge(tokkeys,on=["uniprot","chain","resnum"],how="left",validate="many_to_one"); assert df.token_L0.notna().all(); df["token_L0"]=df.token_L0.astype(int)
df=df.merge(family[["token_L0","family_K2","family_K3","family_K4"]],on="token_L0",how="left",validate="many_to_one"); assert df.family_K2.notna().all()
df["family_K2"]=df.family_K2.astype(int); y=df.engaged.astype(int).values; groups=df.uniprot.values; C=d16.CONF
# Unique-site structural summaries.
sites=df.groupby("site_id").agg(token_L0=("token_L0","first"),sasa_rel=("sasa_rel","mean"),plddt=("plddt","mean"),depth=("depth","mean"),n_neighbors=("n_neighbors","mean"),pka_filled=("pka_filled","mean"),thiolate_f=("thiolate_f","mean")).reset_index()
res={}
for K in [2,3,4]:
    col=f"family_K{K}"; g=df.groupby(col).agg(n_rows=("engaged","size"),n_engaged=("engaged","sum"),raw_engagement_pct=("engaged",lambda s:100*s.mean())).reset_index()
    sf=df.groupby([col,"site_id"]).engaged.mean().reset_index().groupby(col).agg(n_sites_observed=("engaged","size"),site_engaged_fraction_median=("engaged","median"),site_engaged_fraction_mean=("engaged","mean")).reset_index(); g=g.merge(sf,on=col)
    feat=sites.merge(family[["token_L0",col]],on="token_L0").groupby(col).agg(n_sites_frozen=("token_L0","size"),sasa_rel_mean=("sasa_rel","mean"),plddt_mean=("plddt","mean"),depth_mean=("depth","mean"),n_neighbors_mean=("n_neighbors","mean"),pka_mean=("pka_filled","mean"),thiolate_mean=("thiolate_f","mean")).reset_index(); g=g.merge(feat,on=col)
    # Largest observed family is reference.
    ref=int(g.sort_values("n_rows",ascending=False).iloc[0][col]); others=[int(x) for x in sorted(g[col].unique()) if int(x)!=ref]
    X=df[C].astype(float).copy(); names=[]
    for a in others:
        name=f"family_{a}"; names.append(name); X[name]=(df[col].values==a).astype(float)
    X=sm.add_constant(X,has_constant="add"); print("fit K",K,"shape",X.shape,"ref",ref,flush=True)
    fit=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type="cluster",cov_kwds={"groups":groups},maxiter=100)
    for a in others:
        name=f"family_{a}"; beta=float(fit.params[name]); se=float(fit.bse[name]); pv=float(fit.pvalues[name]); g.loc[g[col]==a,"odds_ratio_vs_ref"]=np.exp(beta); g.loc[g[col]==a,"ci95_low"]=np.exp(beta-1.959963984540054*se); g.loc[g[col]==a,"ci95_high"]=np.exp(beta+1.959963984540054*se); g.loc[g[col]==a,"p_wald"]=pv
    # Reference has OR fixed 1, no p. FDR over nonreference families.
    estim=(g[col]!=ref)&g.n_engaged.gt(0)&g.n_engaged.lt(g.n_rows)
    g["estimable"]=estim; g["q_BH"]=np.nan
    if estim.any(): g.loc[estim,"q_BH"]=multipletests(g.loc[estim,"p_wald"].values,method="fdr_bh")[1]
    g.insert(0,"K",K); g["reference_family"]=ref; g["is_reference"]=g[col]==ref
    # Which individually notable tokens?
    notable=family[family.token_L0.isin([1119,699,1654,2035,74])][["token_L0",col]].copy(); g["notable_tokens"]=""
    for _,r in notable.iterrows():
        g.loc[g[col]==r[col],"notable_tokens"]+=f"{int(r.token_L0)} "
    g.to_csv(HERE/f"token_family_results_K{K}.csv",index=False); res[f"K{K}"]=g.to_dict(orient="records")
out={"status":"post hoc exploratory codebook-space family grouping; not causal","distance":"Euclidean in centered L0 codebook latent space; raw vectors have large shared offset","K_rule":"highest silhouette over K=2..12 on 1,504 observed tokens; primary K=2; K=3,4 sensitivity","n_observed_tokens":int(len(obs)),"n_sites_total":int(len(tok)),"n_rows":int(len(df)),"n_engaged":int(y.sum()),"clustering":meta,"results":res}
(HERE/"token_family_summary.json").write_text(json.dumps(out,indent=2),encoding="utf-8")
for K in [2,3,4]:
    print("\nK",K); print(pd.DataFrame(res[f"K{K}"])[["K",f"family_K{K}","n_rows","n_engaged","raw_engagement_pct","n_sites_frozen","odds_ratio_vs_ref","ci95_low","ci95_high","p_wald","q_BH","sasa_rel_mean","plddt_mean","thre","notable_tokens"] if False else ["K",f"family_K{K}","n_rows","n_engaged","raw_engagement_pct","n_sites_frozen","odds_ratio_vs_ref","ci95_low","ci95_high","p_wald","q_BH","sasa_rel_mean","plddt_mean","notable_tokens"]].to_string(index=False))
