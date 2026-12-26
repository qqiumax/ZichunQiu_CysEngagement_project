# -*- coding: utf-8 -*-
"""Static single-frame ENSEMBITS tokenization of frozen AlphaFold models.

No labels are loaded in this script. One P=1 frame per protein, official checkpoint as-is.
Outputs only derived token tables and QC; it does not modify frozen inputs or manuscript.
"""
import hashlib, json, os, sys, time, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import torch

HERE=Path(__file__).resolve().parent
PROJ=HERE.parents[1]
AF=PROJ/"04-data"/"raw"/"alphafold"
FEAT=PROJ/"04-data"/"derived"/"cys_structural_features.csv"
CODE=Path(r"D:\workspace\research\.dsh-verify\Ensembits_release")
MODEL=CODE/"ckpt"/"bioemu_cath_misato_lam10"
sys.path.insert(0,str(CODE))
from ensembits.featurize import load_model
from ensembits.descriptor import _descriptor

device="cuda:0" if torch.cuda.is_available() else "cpu"
print("device",device,torch.cuda.get_device_name(0) if device.startswith("cuda") else "",flush=True)
ens=load_model(str(MODEL),device=device)

def parse_backbone(pdb):
    order=[]; atoms={}
    with open(pdb,encoding="utf-8",errors="replace") as fh:
        for line in fh:
            if not line.startswith("ATOM"): continue
            name=line[12:16].strip()
            if name not in ("N","CA","C"): continue
            key=(line[21].strip(),int(line[22:26]),line[26].strip())
            if key not in atoms:
                atoms[key]={}; order.append(key)
            if name in atoms[key]:
                raise ValueError(f"duplicate atom {name} {key}")
            atoms[key][name]=[float(line[30:38]),float(line[38:46]),float(line[46:54])]
    for k in order:
        if any(a not in atoms[k] for a in ("N","CA","C")):
            raise ValueError(f"missing backbone atom at {k}")
    return order,atoms

feat=pd.read_csv(FEAT)
frozen_sites=set(zip(feat.uniprot.astype(str),feat.chain.astype(str),feat.resnum.astype(int)))
rows=[]; qc=[]; failures=[]; t0=time.time()
files=sorted(AF.glob("*.pdb"))
for i,pdb in enumerate(files,1):
    acc=pdb.stem
    try:
        order,atoms=parse_backbone(pdb)
        coords=np.array([[[atoms[k]["N"],atoms[k]["CA"],atoms[k]["C"]] for k in order]],dtype=np.float32) # (1,L,3,3)
        desc=_descriptor(torch.from_numpy(coords),device,convention=ens.dihedral_convention,chain_break_cutoff=ens.chain_break_cutoff).to(device)
        mu=torch.as_tensor(ens.mean,dtype=desc.dtype,device=desc.device); sd=torch.as_tensor(ens.std,dtype=desc.dtype,device=desc.device)
        inp=((desc-mu)/sd).transpose(0,1).contiguous()
        with torch.no_grad():
            toks=ens.model.encode_all(inp)
        arr=[t.detach().cpu().numpy().astype(np.int32).reshape(-1) for t in toks]
        assert all(len(a)==len(order) for a in arr),(acc,[len(a) for a in arr],len(order))
        pdb_sites={(acc,k[0],k[1]) for k in order if k[1] in set(feat.loc[feat.uniprot==acc,"resnum"].astype(int))}
        want={s for s in frozen_sites if s[0]==acc}
        # Select exactly the frozen cysteine residue keys, independent of residue name.
        for (chain,rn),j in [((k[0],k[1]),j) for j,k in enumerate(order)]:
            s=(acc,chain,rn)
            if s in frozen_sites:
                rows.append(dict(uniprot=acc,chain=chain,resnum=int(rn),token_L0=int(arr[0][j]),token_L1=int(arr[1][j]) if len(arr)>1 else -1,token_L2=int(arr[2][j]) if len(arr)>2 else -1))
        got={(r["uniprot"],r["chain"],r["resnum"]) for r in rows if r["uniprot"]==acc}
        if got!=want:
            failures.append({"uniprot":acc,"reason":"site key mismatch","missing":len(want-got),"extra":len(got-want)})
        qc.append({"uniprot":acc,"n_residues_backbone":len(order),"n_atom_rows":len(atoms),"n_frozen_cys":len(want),"n_token_rows":len(got),"ok":got==want})
    except Exception as e:
        failures.append({"uniprot":acc,"reason":str(e)})
    if i%100==0: print(f"{i}/{len(files)} elapsed {time.time()-t0:.1f}s rows {len(rows)} failures {len(failures)}",flush=True)

out=pd.DataFrame(rows)
out.to_csv(HERE/"ensembits_af_static_tokens.csv",index=False)
pd.DataFrame(qc).to_csv(HERE/"tokenization_qc.csv",index=False)
prov={"code_commit":"138702d66f3791a62c848a0955d82704459e639b","checkpoint":"bioemu_cath_misato_lam10","device":device,"gpu":torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,"checkpoint_sha256":hashlib.sha256((MODEL/"best.pt").read_bytes()).hexdigest(),"config_sha256":hashlib.sha256((MODEL/"config.json").read_bytes()).hexdigest(),"n_models":len(files),"n_token_rows":len(out),"n_failed":len(failures),"failures":failures,"elapsed_seconds":round(time.time()-t0,2),"interpretation":"single static AlphaFold frame P=1; not a conformational ensemble"}
(HERE/"tokenization_provenance.json").write_text(json.dumps(prov,indent=2),encoding="utf-8")
print(json.dumps(prov,indent=2),flush=True)
