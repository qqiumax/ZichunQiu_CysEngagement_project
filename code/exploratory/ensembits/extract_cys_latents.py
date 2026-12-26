# -*- coding: utf-8 -*-
"""Save pre-quantization L0 encoder latents for frozen cysteine sites (no labels).
Used only for soft-assignment boundary sensitivity of the exploratory token pilot.
"""
import sys,time,warnings
from pathlib import Path
warnings.filterwarnings("ignore")
import numpy as np,pandas as pd,torch
HERE=Path(__file__).resolve().parent; PROJ=HERE.parents[1]
CODE=Path(r"D:\workspace\research\.dsh-verify\Ensembits_release"); MODEL=CODE/"ckpt"/"bioemu_cath_misato_lam10"
sys.path.insert(0,str(CODE))
from ensembits.featurize import load_model
from ensembits.descriptor import _descriptor
device="cuda:0"; ens=load_model(str(MODEL),device=device)
tok=pd.read_csv(HERE/"ensembits_af_static_tokens.csv")
def parse(pdb):
    order=[]; atoms={}
    with open(pdb,encoding="utf-8",errors="replace") as fh:
        for line in fh:
            if not line.startswith("ATOM"): continue
            name=line[12:16].strip()
            if name not in ("N","CA","C"): continue
            k=(line[21].strip(),int(line[22:26]))
            if k not in atoms: atoms[k]={}; order.append(k)
            atoms[k][name]=[float(line[30:38]),float(line[38:46]),float(line[46:54])]
    return order,atoms
zz=[]; keys=[]; t0=time.time()
for i,pdb in enumerate(sorted((PROJ/"04-data"/"raw"/"alphafold").glob("*.pdb")),1):
    order,atoms=parse(pdb); acc=pdb.stem
    coords=np.array([[[atoms[k]["N"],atoms[k]["CA"],atoms[k]["C"]] for k in order]],dtype=np.float32)
    desc=_descriptor(torch.from_numpy(coords),device,convention=ens.dihedral_convention,chain_break_cutoff=ens.chain_break_cutoff).to(device)
    mu=torch.as_tensor(ens.mean,dtype=desc.dtype,device=desc.device); sd=torch.as_tensor(ens.std,dtype=desc.dtype,device=desc.device)
    inp=((desc-mu)/sd).transpose(0,1).contiguous()
    with torch.no_grad(): z=ens.model.encoder(inp).float().cpu().numpy()
    want=tok[tok.uniprot==acc]; idxmap={k:j for j,k in enumerate(order)}
    for _,r in want.iterrows():
        k=(str(r.chain),int(r.resnum)); assert k in idxmap,(acc,k); zz.append(z[idxmap[k]]); keys.append((acc,k[0],int(k[1])))
    if i%100==0: print(f"{i}/1092 elapsed {time.time()-t0:.1f}s rows {len(zz)}",flush=True)
Z=np.stack(zz).astype(np.float32); keydf=pd.DataFrame(keys,columns=["uniprot","chain","resnum"])
assert len(Z)==len(tok) and keydf.equals(tok[["uniprot","chain","resnum"]].reset_index(drop=True))
np.save(HERE/"ensembits_L0_cys_latents.npy",Z)
W=np.load(HERE/"codebook_L0_vectors.npy"); counts=tok.token_L0.value_counts(); obs=counts.index.to_numpy(); C=W[obs]
ZT=torch.from_numpy(Z); D=torch.cdist(ZT,torch.from_numpy(C)).numpy()
nn=obs[D.argmin(axis=1)]; mism=np.where(nn!=tok.token_L0.to_numpy())[0]
# Nearest observed code must reproduce the frozen hard token up to exact distance ties.
for j in mism:
    hard_idx=np.where(obs==tok.token_L0.values[j])[0][0]
    assert abs(D[j,hard_idx]-D[j].min())<=1e-5*max(1.0,D[j].min()),(j,D[j,hard_idx],D[j].min())
d2=np.sort(np.partition(D,2,axis=1)[:,:3],axis=1)
out={"n_sites":len(Z),"latent_dim":128,"observed_tokens":len(obs),"nearest_equals_hard_token":len(mism)==0,"exact_distance_ties_to_another_code":len(mism),"tie_site_row_indices":[int(x) for x in mism],"d_nearest_quantiles":[float(x) for x in np.percentile(d2[:,0],[0,5,25,50,75,95,100])],"d_second_quantiles":[float(x) for x in np.percentile(d2[:,1],[5,25,50,75,95])],"gap_second_minus_first_quantiles":[float(x) for x in np.percentile(d2[:,1]-d2[:,0],[5,25,50,75,95])],"elapsed_seconds":round(time.time()-t0,2)}
(HERE/"latent_provenance.json").write_text(__import__("json").dumps(out,indent=2),encoding="utf-8")
print(out,flush=True)
