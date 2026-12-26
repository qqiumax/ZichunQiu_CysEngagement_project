# -*- coding: utf-8 -*-
"""Soft-assignment boundary sensitivity for codebook-space families (exploratory)."""
import importlib.util,json,warnings
from pathlib import Path
import numpy as np,pandas as pd,torch,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
HERE=Path(__file__).resolve().parent; PROJ=HERE.parents[1]
def load(name,path):
    s=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
em=load("em",PROJ/"05-analysis"/"09_engagement_model.py"); d16=load("d16",PROJ/"05-analysis"/"16_decomposition_auc.py")
tok=pd.read_csv(HERE/"ensembits_af_static_tokens.csv"); fam=pd.read_csv(HERE/"token_family_assignments.csv")
counts=tok.token_L0.value_counts(); obs=counts.index.to_numpy(); W=np.load(HERE/"codebook_L0_vectors.npy"); Cbook=W[obs]; Z=np.load(HERE/"ensembits_L0_cys_latents.npy")
prov=json.loads((HERE/"latent_provenance.json").read_text()); sigma=float(prov["d_nearest_quantiles"][3]) # 50% quantile entry
print("sigma median nearest",sigma,flush=True)
D2=torch.cdist(torch.from_numpy(Z),torch.from_numpy(Cbook)).pow(2).cpu()
fam=fam.set_index("token_L0").loc[obs].reset_index()
df,_,_=d16.build(); df=df.merge(tok[["uniprot","chain","resnum","token_L0"]],on=["uniprot","chain","resnum"],how="left",validate="many_to_one"); assert df.token_L0.notna().all(); df["token_L0"]=df.token_L0.astype(int)
y=df.engaged.astype(int).values; groups=df.uniprot.values; C=d16.CONF
# df rows align to token table by key, not yet by positional index.
key_pos=pd.Series(np.arange(len(tok)),index=pd.MultiIndex.from_frame(tok[["uniprot","chain","resnum"]]))
rowpos=key_pos.loc[pd.MultiIndex.from_frame(df[["uniprot","chain","resnum"]])].to_numpy(); assert np.array_equal(tok.token_L0.values[rowpos],df.token_L0.values)
allrows=[]
for mult in [0.75,1.0,1.5]:
    sig=sigma*mult
    logits=-D2/(2*sig*sig); P=torch.softmax(logits,dim=1)
    if mult==1.0:
        entropy=-(P*torch.log(P.clamp_min(1e-30))).sum(1).numpy(); eff=np.exp(entropy)
        soft_store=pd.DataFrame({"uniprot":tok.uniprot,"chain":tok.chain,"resnum":tok.resnum,"token_L0":tok.token_L0,"entropy":entropy,"effective_codes":eff})
        for K in [2,3,4]:
            M=torch.zeros((len(obs),K))
            for f in range(K): M[:,f]=torch.from_numpy((fam[f"family_K{K}"].values==f).astype(np.float32))
            PF=(P@M).numpy()
            for f in range(K): soft_store[f"soft_K{K}_family{f}"]=PF[:,f]
        soft_store.to_csv(HERE/"soft_memberships_primary.csv",index=False)
    for K in [2,3,4]:
        M=torch.zeros((len(obs),K))
        for f in range(K): M[:,f]=torch.from_numpy((fam[f"family_K{K}"].values==f).astype(np.float32))
        PF=(P@M).numpy()
        labels=df.token_L0.map(fam.set_index("token_L0")[f"family_K{K}"])
        g=pd.DataFrame({"fam":labels,"engaged":df.engaged}).groupby("fam").engaged.agg(["size","sum"]).reset_index().rename(columns={"fam":f"family_K{K}","size":"n_rows","sum":"n_engaged"})
        ref=int(g.sort_values("n_rows",ascending=False).iloc[0][f"family_K{K}"]); others=[f for f in range(K) if f!=ref]
        X=df[C].astype(float).copy(); names=[]
        for f in others:
            name=f"soft_fam{f}"; names.append(name); X[name]=PF[rowpos,f]
        X=sm.add_constant(X,has_constant="add"); fit=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type="cluster",cov_kwds={"groups":groups},maxiter=100)
        for f in others:
            name=f"soft_fam{f}"; beta=float(fit.params[name]); se=float(fit.bse[name]); pv=float(fit.pvalues[name])
            allrows.append({"bandwidth_multiplier":mult,"sigma":sig,"K":K,"family":f,"reference_family":ref,"OR_per_0.10_membership":float(np.exp(.1*beta)),"ci95_low":float(np.exp(.1*(beta-1.959963984540054*se))),"ci95_high":float(np.exp(.1*(beta+1.959963984540054*se))),"p_wald":pv})
print(pd.DataFrame(allrows).to_string(index=False),flush=True)
out=pd.DataFrame(allrows); out["q_BH_within_bandwidth_K"]=np.nan
for keys,idx in out.groupby(["bandwidth_multiplier","K"]).groups.items(): out.loc[idx,"q_BH_within_bandwidth_K"]=multipletests(out.loc[idx,"p_wald"].values,method="fdr_bh")[1]
out.to_csv(HERE/"soft_assignment_associations.csv",index=False)
# Descriptive soft properties of hard-assigned nominal tokens. No inferential p.
selfw=[]
for h in [1119,699,1654,2035,74]:
    if h not in counts.index: continue
    ci=int(np.where(obs==h)[0][0]); hard=tok.token_L0.values==h; w=P[:,ci].numpy()[hard]
    selfw.append({"token_L0":h,"n_sites":int(hard.sum()),"mean_weight_on_hard_code":float(w.mean()),"median_weight_on_hard_code":float(np.median(w)),"fraction_self_weight_below_0.5":float((w<0.5).mean()),"mean_effective_codes":float(eff[hard].mean()),"median_effective_codes":float(np.median(eff[hard])),"mean_K2_family0_mass":float(soft_store.loc[hard,f"soft_K2_family0"].mean())})
pd.DataFrame(selfw).to_csv(HERE/"soft_properties_notable_tokens.csv",index=False)
summary={"status":"exploratory tokenizer-space kernel sensitivity; not posterior probability or physical quantity","sigma_rule":"median nearest observed code distance from label-free latent distribution","sigma":sigma,"n_sites":len(Z),"n_observed_codebook_centers":len(obs),"soft_effective_codes_quantiles":[float(x) for x in np.percentile(eff,[5,25,50,75,95])],"primary_bandwidth_multiplier":1.0,"sensitivity_multipliers":[0.75,1.0,1.5],"notable_token_descriptives":selfw}
(HERE/"soft_assignment_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2))
