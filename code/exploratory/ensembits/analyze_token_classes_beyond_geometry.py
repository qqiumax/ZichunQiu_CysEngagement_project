# -*- coding: utf-8 -*-
"""Sensitivity: do token-class associations survive adjustment for the original structural block?"""
import importlib.util, json, warnings
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
HERE=Path(__file__).resolve().parent; PROJ=HERE.parents[1]
def load(name,path):
    s=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
em=load("em",PROJ/"05-analysis"/"09_engagement_model.py"); d16=load("d16",PROJ/"05-analysis"/"16_decomposition_auc.py")
prior=pd.read_csv(HERE/"token_class_associations.csv")
classes=prior.token_L0.astype(int).tolist()
tok=pd.read_csv(HERE/"ensembits_af_static_tokens.csv")[["uniprot","chain","resnum","token_L0"]]
df,_,_=d16.build(); df=df.merge(tok,on=["uniprot","chain","resnum"],how="left",validate="many_to_one"); assert df.token_L0.notna().all(); df["token_L0"]=df.token_L0.astype(int)
C=d16.CONF; G=em.SITE+["pka_filled"]
X=df[C+G].astype(float).copy()
for t in classes: X[f"token_{t}"]=(df.token_L0.values==t).astype(float)
X=sm.add_constant(X,has_constant="add"); y=df.engaged.astype(int).values; groups=df.uniprot.values
print("fit C+G+token design",X.shape,flush=True)
fit=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type="cluster",cov_kwds={"groups":groups},maxiter=100)
c=pd.DataFrame({"term":X.columns,"beta_G":fit.params.values,"se_G":fit.bse.values,"p_G":fit.pvalues.values})
c=c[c.term.str.startswith("token_")].copy(); c["token_L0"]=c.term.str.replace("token_","",regex=False).astype(int)
c["OR_adjusted_for_G"]=np.exp(c.beta_G); c["CI_low_G"]=np.exp(c.beta_G-1.959963984540054*c.se_G); c["CI_high_G"]=np.exp(c.beta_G+1.959963984540054*c.se_G)
out=prior.merge(c[["token_L0","OR_adjusted_for_G","CI_low_G","CI_high_G","p_G"]],on="token_L0",how="left")
bad=~out.estimable_logistic_or; out.loc[bad,["OR_adjusted_for_G","CI_low_G","CI_high_G","p_G"]]=np.nan
out["q_G_BH"]=np.nan; out.loc[~bad,"q_G_BH"]=multipletests(out.loc[~bad,"p_G"].values,method="fdr_bh")[1]
out.to_csv(HERE/"token_class_sensitivity_adjusted_G.csv",index=False)
summary={"model":"sensitivity only: unweighted binomial GLM with C+G plus eligible token indicators, protein-cluster robust covariance, BH across estimable classes","n_estimable":int((~bad).sum()),"fdr_significant_q005":int((out.q_G_BH<0.05).sum()),"nominal_p005":int((out.p_G<0.05).sum()),"min_q":float(out.q_G_BH.min())}
(HERE/"token_class_beyond_G_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2))
e=out[out.estimable_logistic_or].sort_values("q_G_BH")
print(e[["token_L0","raw_engagement_pct","odds_ratio","q_BH","OR_adjusted_for_G","CI_low_G","CI_high_G","p_G","q_G_BH"]].head(15).to_string(index=False))
