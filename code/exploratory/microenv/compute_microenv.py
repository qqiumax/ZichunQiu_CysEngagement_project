# -*- coding: utf-8 -*-
"""Exploratory post hoc pilot. Local protein microenvironment around each cysteine.

Reads the frozen AlphaFold models only. Writes a new derived table beside this script.
No canonical data or manuscript files are modified.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
PROJ = HERE.parents[1]
PDB_DIR = PROJ / "04-data" / "raw" / "alphafold"
FEAT = PROJ / "04-data" / "derived" / "cys_structural_features.csv"
OUT = HERE / "cys_microenv_pilot_features.csv"

# Kyte-Doolittle hydropathy, used only as a residue-level local hydrophobic proxy.
KD = {"ILE":4.5,"VAL":4.2,"LEU":3.8,"PHE":2.8,"CYS":2.5,"MET":1.9,"ALA":1.8,"GLY":-0.4,"THR":-0.7,"SER":-0.8,"TRP":-0.9,"TYR":-1.3,"PRO":-1.6,"HIS":-3.2,"GLU":-3.5,"GLN":-3.5,"ASP":-3.5,"ASN":-3.5,"LYS":-3.9,"ARG":-4.5}
AROM = {"PHE","TRP","TYR","HIS"}
POLAR = {"SER","THR","ASN","GLN","HIS","TYR","CYS"}
POS = {"LYS","ARG"}
NEG = {"ASP","GLU"}

rows=[]
for i,pdb in enumerate(sorted(PDB_DIR.glob("*.pdb")),1):
    res=[]  # (chain, resseq, resname, CA)
    with open(pdb,encoding="utf-8",errors="replace") as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip()=="CA":
                res.append((line[21], int(line[22:26]), line[17:20].strip(), np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])],dtype=float)))
    if not res: continue
    coords=np.array([r[3] for r in res])
    tree=cKDTree(coords)
    for chain,rn,name,ca in res:
        if name!="CYS": continue
        idx=tree.query_ball_point(ca,8.0)
        neigh=[res[j][2] for j in idx if not (res[j][0]==chain and res[j][1]==rn)]
        n=len(neigh)
        if n==0:
            rows.append(dict(uniprot=pdb.stem,chain=chain,resnum=rn,n_shell8=0)); continue
        def frac(s): return sum(x in s for x in neigh)/n
        rows.append(dict(
            uniprot=pdb.stem, chain=chain, resnum=rn, n_shell8=n,
            me_frac_positive=frac(POS), me_frac_negative=frac(NEG),
            me_net_charge_per_res=(sum(x in POS for x in neigh)-sum(x in NEG for x in neigh))/n,
            me_frac_aromatic=frac(AROM), me_frac_polar=frac(POLAR),
            me_mean_hydropathy=float(np.mean([KD.get(x,0) for x in neigh])),
            me_frac_gly_pro=sum(x in {"GLY","PRO"} for x in neigh)/n,
        ))
    if i%200==0: print(f"parsed {i} models",flush=True)

out=pd.DataFrame(rows)
ref=pd.read_csv(FEAT)
key=["uniprot","chain","resnum"]
print("computed",len(out),"CYS rows in models; frozen feature rows",len(ref))
print("merge coverage",out.merge(ref[key],on=key,how="inner").shape[0])
out.to_csv(OUT,index=False)
print("wrote",OUT)
