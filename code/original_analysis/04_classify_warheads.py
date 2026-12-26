"""04_classify_warheads.py — 把 70 个药物归到"弹头机理类别"（R 轴的第 1 层）。

为什么不能直接用 119 个 SMARTS 当类别：
  CovPDB 的 119 个 pattern 里混着大量**结构性子结构**（Alkene / Amide / Ester / Alcohol /
  Carboxylic Acid / Purine / Furan / Aryl Halide …），几乎任何药物都会命中。它们不是
  共价弹头。所以这里做两层：
    1) RDKit 对 119 个 SMARTS 全匹配（留作证据）
    2) 只保留"对硫醇有共价反应性"的机理类别，并按优先级取主类

优先级（先特异后泛化）：
  nitrosourea > nitroaromatic > isothiocyanate > disulfide > michael_acceptor >
  halo_carbonyl > epoxide_like > aldehyde > boronic > sulfonyl_halide > diazo
未命中任何一类 -> "none"（表示没有可识别亲电基团；这类药物的"engagement"需单独审视）

输出：04-data/derived/warhead_class.csv
运行：python 05-analysis/04_classify_warheads.py
"""
import os

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")

CLASS_MAP = {
    "Nitrosourea": "nitrosourea",
    "Nitroarene": "nitroaromatic",
    "Nitrosoarene": "nitroaromatic",
    "Isothiocyanate": "isothiocyanate",
    "Disulfide": "disulfide",
    "Disulfanyl-Ester": "disulfide",
    "Thiosulfonate": "disulfide",
    "Vinyl Carbonyl": "michael_acceptor",
    "Vinyl Sulfonyl": "michael_acceptor",
    "Alpha-Cyanovinyl Carbonyl": "michael_acceptor",
    "Alpha-Cyanovinyl": "michael_acceptor",
    "Butadienyl Carbonyl": "michael_acceptor",
    "Beta-Sulfonylvinyl Carbonyl": "michael_acceptor",
    "Beta-Sulfanylvinyl Carbonyl": "michael_acceptor",
    "Beta-Sulfonylvinyl Nitrile": "michael_acceptor",
    "Vinyl Nitroalkane": "michael_acceptor",
    "Vinyl Imine": "michael_acceptor",
    "Halomethyl Carbonyl": "halo_carbonyl",
    "Epoxide": "epoxide_like",
    "Aziridine": "epoxide_like",
    "Thiirane": "epoxide_like",
    "Beta-Lactone": "epoxide_like",
    "Beta-Lactam": "epoxide_like",
    "Gamma-Lactone": "epoxide_like",
    "Aldehyde": "aldehyde",
    "Boronic Acid": "boronic",
    "Sulfonyl Halide": "sulfonyl_halide",
    "Diazomethyl Carbonyl": "diazo",
    "Diazo Compound": "diazo",
    "Propargyl Carbonyl": "alkyne_activated",
    "Acyl Phosphonate": "acyl_activated",
}

PRIORITY = ["nitrosourea", "nitroaromatic", "isothiocyanate", "disulfide",
            "michael_acceptor", "halo_carbonyl", "epoxide_like", "aldehyde",
            "boronic", "sulfonyl_halide", "diazo", "alkyne_activated", "acyl_activated"]

EXTRA = {
    # 亚硝基脲：R-NH-C(=O)-N(N=O)-R'（carmustine / lomustine / streptozocin）
    "Nitrosourea(custom)": "[NX3][CX3](=O)[NX3][NX2]=O",
    # 1,2-二硫杂环戊烯-3-硫酮（anethole trithione 的三硫环）
    "DithioleThione(custom)": "[#16]1[#16][#6]=[#6][#6](=[#16])1",
}
EXTRA_CLASS = {
    "Nitrosourea(custom)": "nitrosourea",
    "DithioleThione(custom)": "disulfide",
}


def main():
    war = pd.read_csv(os.path.join(ROOT, "04-data", "raw", "covpdb", "CovPDB_warheads.tsv"),
                      sep="\t").dropna(subset=["warhead_smarts"])
    pats = []
    for _, r in war.iterrows():
        m = Chem.MolFromSmarts(r.warhead_smarts)
        if m is not None:
            pats.append((r.warhead_name, m))
    for name, sm in EXTRA.items():
        m = Chem.MolFromSmarts(sm)
        if m is not None:
            pats.append((name, m))
    print(f"[warheads] {len(pats)} usable SMARTS")

    drugs = pd.read_csv(os.path.join(DER, "drug_structures.csv"))
    rows = []
    for r in drugs.itertuples():
        smi = r.smiles
        rec = {"code": r.code, "drug_name": r.drug_name_raw, "smiles": smi}
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            rec.update({"primary_class": "unresolved", "reactive": 0,
                        "all_classes": "", "matched": "", "n_matched": 0, "mw": None})
            rows.append(rec)
            continue
        matched = [name for name, pat in pats if mol.HasSubstructMatch(pat)]
        classes = {CLASS_MAP[n] for n in matched if n in CLASS_MAP}
        classes |= {EXTRA_CLASS[n] for n in matched if n in EXTRA_CLASS}
        classes = sorted(classes, key=lambda c: PRIORITY.index(c) if c in PRIORITY else 99)
        primary = classes[0] if classes else "none"
        rec.update({
            "primary_class": primary,
            "reactive": int(bool(classes)),
            "all_classes": ";".join(classes),
            "matched": ";".join(matched),
            "n_matched": len(matched),
            "mw": round(Descriptors.MolWt(mol), 1),
        })
        rows.append(rec)

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DER, "warhead_class.csv"), index=False)
    print(f"[classify] -> {os.path.relpath(os.path.join(DER, 'warhead_class.csv'), ROOT)}")
    print("\nprimary class distribution:")
    print(out["primary_class"].value_counts().to_string())
    print(f"\nreactive drugs: {int(out['reactive'].sum())}/{len(out)}")
    print("\ndrugs with no reactive group:")
    print(out.loc[out.primary_class == "none", "drug_name"].to_string(index=False))


if __name__ == "__main__":
    main()
