"""11_dft_warhead.py — 弹头片段的 DFT 描述符（只做 Michael 受体类）。

为什么只做片段、只做一类：
  - 类别层面的交互已被否掉（p=0.627），唯一还站得住的质疑是"8 个类别太粗"。
  - 所以需要**类别内的连续反应性**。Michael 受体有 41 个药，是唯一有内部变异的类别。
  - 片段（最小亲电核心 + H 封端）比全分子更能代表"弹头内在反应性"，且计算量小一个数量级。

流程：SMARTS 定位亲电核心 -> FragmentOnBonds 切断并封 H -> RDKit 3D + MMFF -> pyscf B3LYP/6-31G*
描述符：HOMO、LUMO、gap、electrophilicity index omega = mu^2 / (2*eta)

输出：04-data/derived/warhead_dft.csv
运行：python 05-analysis/11_dft_warhead.py [--basis 6-31g*] [--max-atoms 30]
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
CORE = Chem.MolFromSmarts("[C]=[C]-[CX3](=[O])[*]")


def extract_core(smi, max_atoms):
    """返回封端后的亲电核心片段分子（含 H）。"""
    mol = Chem.MolFromSmiles(smi)
    if mol is None or not mol.HasSubstructMatch(CORE):
        return None, "no_match"
    match = set(mol.GetSubstructMatch(CORE))
    cut = [b.GetIdx() for b in mol.GetBonds()
           if (b.GetBeginAtomIdx() in match) != (b.GetEndAtomIdx() in match)]
    frag = Chem.FragmentOnBonds(mol, cut, addDummies=True) if cut else mol
    pieces = Chem.GetMolFrags(frag, asMols=False, sanitizeFrags=False)
    keep = None
    for p in pieces:
        if match <= set(p):
            keep = list(p)
            break
    if keep is None:
        return None, "piece_fail"
    if len(keep) > max_atoms:
        return None, "too_big"
    rw = Chem.RWMol(frag)
    # 只保留 keep 里的原子；dummy(0) 变 H
    for atom in rw.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomicNum(1)
    keep_set = set(keep)
    for idx in sorted([a.GetIdx() for a in rw.GetAtoms() if a.GetIdx() not in keep_set], reverse=True):
        rw.RemoveAtom(idx)
    m = rw.GetMol()
    try:
        Chem.SanitizeMol(m)
        m = Chem.AddHs(m)
    except Exception as e:
        return None, f"sanitize:{type(e).__name__}"
    return m, ""


def dft(atm_str, basis):
    from pyscf import dft, gto
    m = gto.M(atom=atm_str, basis=basis, verbose=0, max_memory=4000)
    mf = dft.RKS(m)
    mf.xc = "b3lyp"
    e = mf.kernel()
    if not mf.converged:
        return None
    occ = m.nelectron // 2
    mo = mf.mo_energy
    homo, lumo = float(mo[occ - 1]), float(mo[occ])
    mu = (homo + lumo) / 2
    eta = (lumo - homo) / 2
    omega = mu ** 2 / (2 * eta) if eta > 0 else np.nan
    return {"E_tot": float(e), "homo": homo, "lumo": lumo,
            "gap": lumo - homo, "omega": float(omega)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--basis", default="6-31g*")
    ap.add_argument("--max-atoms", type=int, default=30)
    a = ap.parse_args()

    wc = pd.read_csv(os.path.join(DER, "warhead_class.csv"))
    ma = wc[wc["primary_class"] == "michael_acceptor"].copy()
    print(f"[dft] {len(ma)} Michael acceptors, basis={a.basis}", flush=True)

    rows = []
    for i, r in enumerate(ma.itertuples(), 1):
        m, why = extract_core(r.smiles, a.max_atoms)
        if m is None:
            rows.append({"code": r.code, "drug_name": r.drug_name, "status": why})
            continue
        try:
            mh = Chem.AddHs(m)
            ps = AllChem.ETKDGv3()
            ps.randomSeed = 20261121
            if AllChem.EmbedMolecule(mh, ps) != 0:
                rows.append({"code": r.code, "drug_name": r.drug_name, "status": "embed_fail"})
                continue
            AllChem.MMFFOptimizeMolecule(mh, maxIters=500)
            conf = mh.GetConformer()
            lines = []
            for atom in mh.GetAtoms():
                p = conf.GetAtomPosition(atom.GetIdx())
                lines.append(f"{atom.GetSymbol()} {p.x:.6f} {p.y:.6f} {p.z:.6f}")
            res = dft("; ".join(lines), a.basis)
            if res is None:
                rows.append({"code": r.code, "drug_name": r.drug_name,
                             "status": "scf_not_converged", "n_atoms": mh.GetNumAtoms()})
                continue
            rows.append({"code": r.code, "drug_name": r.drug_name, "status": "ok",
                         "n_atoms": mh.GetNumAtoms(), "smiles_frag": Chem.MolToSmiles(m), **res})
        except Exception as e:
            rows.append({"code": r.code, "drug_name": r.drug_name,
                         "status": f"err:{type(e).__name__}"})
        if i % 5 == 0:
            ok = sum(1 for x in rows if x.get("status") == "ok")
            print(f"[dft] {i}/{len(ma)} ok={ok}", flush=True)

    df = pd.DataFrame(rows)
    for c in ["homo", "lumo", "gap", "omega", "E_tot", "n_atoms"]:
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    out = os.path.join(DER, "warhead_dft.csv")
    df.to_csv(out, index=False)
    ok = int((df.status == "ok").sum())
    print(f"\n[dft] done ok={ok}/{len(df)} -> {os.path.relpath(out, ROOT)}")
    if ok:
        print(df.loc[df.status == "ok", ["omega", "gap"]].describe().round(3).to_string())
    print("未成功的原因分布：")
    print(df.loc[df.status != "ok", "status"].value_counts().to_string())


if __name__ == "__main__":
    main()
