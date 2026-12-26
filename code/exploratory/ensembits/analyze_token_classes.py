# -*- coding: utf-8 -*-
"""Which static ENSEMBITS local-geometry classes differ in cysteine engagement?
Prespecified post hoc class-level analysis. Requires token inference completed.
"""
import importlib.util, json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
HERE=Path(__file__).resolve().parent; PROJ=HERE.parents[1]
spec=importlib.util.spec_from_file_location("em",PROJ/"05-analysis"/"09_engagement_model.py"); em=importlib.util.module_from_spec(spec)
spec.loader.exec_module(em)
spec2=importlib.util.spec_from_file_location("d16",PROJ/"05-analysis"/"16_decomposition_auc.py"); d16=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(d16)
an=em.an
tok=pd.read_csv(HERE/"ensembits_af_static_tokens.csv")
# Eligibility uses features only, fixed in plan before outcomes.
g=tok.groupby("token_L0").agg(n_sites=("uniprot","size"),n_proteins=("uniprot","nunique")).reset_index()
elig=g[(g.n_sites>=50)&(g.n_proteins>=10)].sort_values(["n_sites","token_L0"],ascending=[False,True]).copy()
classes=elig.token_L0.astype(int).tolist()
print("eligible classes",len(classes),"of",len(g),"covering sites",elig.n_sites.sum(),"of",len(tok),flush=True)
df,cls_cols,inter_cols=d16.build()
df=df.merge(tok[["uniprot","chain","resnum","token_L0","token_L1","token_L2"]],on=["uniprot","chain","resnum"],how="left",validate="many_to_one")
assert df.token_L0.notna().all()
df["token_L0"]=df.token_L0.astype(int); y=df.engaged.astype(int).values; groups=df.uniprot.values
# Descriptive raw summaries.
raw=df.groupby("token_L0").agg(n_rows=("engaged","size"),n_engaged=("engaged","sum"),raw_engagement_pct=("engaged",lambda s:100*s.mean())).reset_index()
# Each site appears several times; per-site proportion is descriptive only.
sitefrac=df.groupby(["token_L0","site_id"]).engaged.mean().groupby("token_L0").agg(n_sites_observed=("size"),sitefrac_median=("median"),sitefrac_q1=("lambda s:s.quantile(.25)")).reset_index() if False else None
sf=df.groupby(["token_L0","site_id"]).engaged.mean().reset_index().groupby("token_L0").agg(n_sites_observed=("engaged","size"),sitefrac_median=("engaged","median"),sitefrac_q1=("engaged",lambda s:s.quantile(.25)),sitefrac_q3=("engaged",lambda s:s.quantile(.75))).reset_index()
raw=raw.merge(sf,on="token_L0")
# Label-free site features to interpret classes.
sitefeat=df.groupby(["token_L0","site_id"]).agg(sasa_rel=("sasa_rel","mean"),plddt=("plddt","mean"),depth=("depth","mean"),n_neighbors=("n_neighbors","mean"),rel_pos=("rel_pos","mean"),pka_filled=("pka_filled","mean"),thiolate_f=("thiolate_f","mean"),pka_missing=("pka_missing","mean")).reset_index()
fdesc=sitefeat.groupby("token_L0").agg(sasa_rel_mean=("sasa_rel","mean"),plddt_mean=("plddt","mean"),depth_mean=("depth","mean"),n_neighbors_mean=("n_neighbors","mean"),rel_pos_mean=("rel_pos","mean"),pka_mean=("pka_filled","mean"),thiolate_mean=("thiolate_f","mean"),pka_missing_frac=("pka_missing","mean")).reset_index()
# Primary adjusted association: unweighted logistic, C covariates + eligible L0 indicators.
C=d16.CONF
X=df[C].astype(float).copy(); names=[]
for t in classes:
    name=f"token_{t}"; names.append(name); X[name]=(df.token_L0.values==t).astype(float)
X=sm.add_constant(X,has_constant="add")
print("design",X.shape,"fitting GLM with protein-cluster covariance",flush=True)
fit=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type="cluster",cov_kwds={"groups":groups},maxiter=100)
coef=pd.DataFrame({"term":X.columns,"beta":fit.params.values,"se":fit.bse.values,"p":fit.pvalues.values})
coef=coef[coef.term.isin(names)].copy(); coef["token_L0"]=coef.term.str.replace("token_","",regex=False).astype(int)
coef["odds_ratio"]=np.exp(coef.beta); coef["ci95_low"]=np.exp(coef.beta-1.959963984540054*coef.se); coef["ci95_high"]=np.exp(coef.beta+1.959963984540054*coef.se)
coef["q_BH"]=multipletests(coef.p.values,method="fdr_bh")[1]
# Within-protein sensitivity: weighted risk difference in percentage points, cluster bootstrap by protein.
B=1000; rng=np.random.default_rng(an.SEED)
uniq=np.unique(groups); idx_by={p:np.where(groups==p)[0] for p in uniq}
sens=[]; boot_store={}
for t in classes:
    rd=[]; wt=[]; keys=[]
    for p,ii in idx_by.items():
        m=(df.token_L0.values[ii]==t); n1=int(m.sum()); n0=int(len(ii)-m.sum())
        if n1==0 or n0==0: continue
        a=float(y[ii][m].sum()); b=float(y[ii][~m].sum())
        keys.append(p); rd.append(100*(a/n1-b/n0)); wt.append(n1*n0/(n1+n0))
    rd=np.array(rd); wt=np.array(wt); point=float(np.sum(wt*rd)/np.sum(wt))
    pos={p:i for i,p in enumerate(keys)}
    bs=np.empty(200)
    for b in range(200):
        pick=rng.choice(keys,size=len(keys),replace=True); jj=np.array([pos[p] for p in pick]); bs[b]=float(np.sum(wt[jj]*rd[jj])/np.sum(wt[jj]))
    sens.append({"token_L0":t,"within_protein_weighted_RD_pp":point,"within_protein_RD_boot95_low":float(np.percentile(bs,2.5)),"within_protein_RD_boot95_high":float(np.percentile(bs,97.5)),"n_proteins_informative":len(keys)})
    print("sensitivity class",t,"done",flush=True)
sens=pd.DataFrame(sens)
# Bootstrap B above is 200 only, declared as sensitivity. Use same random stream independent of primary intervals.
out=elig.merge(raw,on="token_L0",how="left").merge(fdesc,on="token_L0",how="left").merge(coef[["token_L0","odds_ratio","ci95_low","ci95_high","p","q_BH"]],on="token_L0",how="left").merge(sens,on="token_L0",how="left")
out=out.sort_values("odds_ratio",ascending=False)
# Zero-event (or all-event) classes have no finite logistic MLE. Their huge Wald
# statistics from the fitted boundary are numerical artifacts, not evidence.
out["estimable_logistic_or"]=(out.n_engaged>0)&(out.n_engaged<out.n_rows)
bad=~out.estimable_logistic_or
out.loc[bad,["odds_ratio","ci95_low","ci95_high","p","q_BH"]]=np.nan
out["q_BH"]=np.nan
out.loc[~bad,"q_BH"]=multipletests(out.loc[~bad,"p"].values,method="fdr_bh")[1]
out["direction_vs_pooled_raw"]=np.where(out.raw_engagement_pct>100*y.mean(),"higher raw rate","lower raw rate")
out["boundary_or_not_estimable"]=bad
out.to_csv(HERE/"token_class_associations.csv",index=False)
summary={"status":"post hoc exploratory association; not causal","model":"unweighted binomial GLM, measurement covariates C + eligible token indicators; protein-cluster robust covariance; BH across estimable eligible classes","n_rows":int(len(df)),"n_sites":int(df.site_id.nunique()),"n_proteins":int(len(uniq)),"n_unique_L0_tokens_all_sites":int(len(g)),"eligibility":"at least 50 frozen cysteine sites and at least 10 proteins","n_eligible_classes":len(classes),"eligible_sites":int(elig.n_sites.sum()),"eligible_row_coverage":float(df.token_L0.isin(classes).mean()),"reference":"all noneligible classes pooled plus eligible classes with zero indicator due to no observations in structured subset","raw_engaged_rows":int(y.sum()),"n_estimable_or":int((~bad).sum()),"zero_event_classes_not_estimable":[int(x) for x in out.loc[bad,"token_L0"].tolist()],"fdr_significant_q005":int((out.q_BH<0.05).sum()),"nominal_p005":int((out.p<0.05).sum()),"within_protein_bootstrap_replicates":200,"note":"token_L0 is a static P=1 AlphaFold backbone code; no ensemble inference"}
(HERE/"token_class_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2))
print(out[["token_L0","n_sites","n_proteins","raw_engagement_pct","odds_ratio","ci95_low","ci95_high","q_BH","within_protein_weighted_RD_pp"]].to_string(index=False))
