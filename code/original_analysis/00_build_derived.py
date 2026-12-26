"""00_build_derived.py — S5 第 1 步：把 Tian 2025 的位点×药物矩阵展成长表，并检验与 CovPDB 的位点对齐。

输入（只读）：04-data/raw/tian2025/MOESM3, 04-data/raw/covpdb/*.tsv
输出：04-data/derived/tian_site_drug_long.csv.gz, 04-data/derived/alignment_report.json

随机种子：无（本步不含随机性）
运行：python 05-analysis/00_build_derived.py
"""
import json
import os
import re
import collections

import numpy as np
import openpyxl
import pandas as pd

SEED = 20261121
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RAW = os.path.join(ROOT, "04-data", "raw")
DER = os.path.join(ROOT, "04-data", "derived")
os.makedirs(DER, exist_ok=True)

MOESM3 = os.path.join(RAW, "tian2025", "41467_2025_60068_MOESM3_ESM.xlsx")
CENSOR_AT = 20.0          # Tian 的比值在此截断
ENGAGED_AT = 4.0          # 论文判据 RH/L >= 4


def load_code_map():
    """MOESM3 Description 表 -> {drug_code: drug_name}"""
    wb = openpyxl.load_workbook(MOESM3, read_only=True, data_only=True)
    ws = wb["Description"]
    out = {}
    for row in ws.iter_rows(values_only=True):
        line = " ".join(str(c) for c in row if c is not None)
        m = re.search(r"DMSO/(.+?)\s*\((\w+)\)", line)
        if m:
            out.setdefault(m.group(2).strip(), m.group(1).strip())
    wb.close()
    return out


def load_matrix(sheet):
    """位点 x 药物 矩阵 -> (meta DataFrame, values ndarray, codes)"""
    wb = openpyxl.load_workbook(MOESM3, read_only=True, data_only=True)
    ws = wb[sheet]
    rows = ws.iter_rows(values_only=True)
    hdr = next(rows)
    codes = [c for c in hdr[5:] if c is not None]
    ident, prot, resnum, gene = [], [], [], []
    vals = []
    for r in rows:
        ident.append(r[0])
        prot.append(r[1])
        resnum.append(r[2])
        gene.append(r[3])
        vec = np.full(len(codes), np.nan)
        for j, v in enumerate(r[5:5 + len(codes)]):
            if v is None:
                continue
            if isinstance(v, str):
                if v.strip().upper() == "NA":
                    continue
                try:
                    v = float(v)
                except ValueError:
                    continue
            vec[j] = float(v)
        vals.append(vec)
    wb.close()
    meta = pd.DataFrame({"site_id": ident, "uniprot": prot,
                         "resnum": pd.to_numeric(pd.Series(resnum), errors="coerce"),
                         "gene": gene})
    return meta, np.vstack(vals), codes


def main():
    np.random.seed(SEED)
    cmap = load_code_map()
    print(f"[code map] {len(cmap)} codes")

    meta, vals, codes = load_matrix("DPCC matrix")
    print(f"[DPCC matrix] sites={len(meta)} conditions={len(codes)} values={np.isfinite(vals).sum():,}")

    # 展成长表；只保留已观测值（NA 不当作 0）
    site_idx, drug_idx = np.where(np.isfinite(vals))
    long = pd.DataFrame({
        "site_id": meta["site_id"].values[site_idx],
        "uniprot": meta["uniprot"].values[site_idx],
        "resnum": meta["resnum"].values[site_idx],
        "gene": meta["gene"].values[site_idx],
        "drug_code": np.array(codes)[drug_idx],
        "ratio": vals[site_idx, drug_idx],
    })
    long["drug_name"] = long["drug_code"].map(cmap)
    long["censored"] = long["ratio"] >= CENSOR_AT
    long["engaged"] = long["ratio"] >= ENGAGED_AT
    out_long = os.path.join(DER, "tian_site_drug_long.csv.gz")
    long.to_csv(out_long, index=False, compression="gzip")
    print(f"[long] {len(long):,} rows -> {os.path.relpath(out_long, ROOT)}")
    print(f"        censored={long['censored'].mean()*100:.2f}%  engaged={long['engaged'].mean()*100:.2f}%")

    # ---- 与 CovPDB 对齐检验 ----
    report = {"seed": SEED, "n_sites": int(len(meta)), "n_obs": int(len(long))}
    # Tian 的位点 ID 形如 Q14980_C1930，直接给 UniProt 位置
    tian = meta.dropna(subset=["uniprot", "resnum"]).copy()
    tian["resnum"] = tian["resnum"].astype(int)
    tian_keys = set(zip(tian["uniprot"], tian["resnum"]))
    report["tian_unique_uniprot_resnum"] = len(tian_keys)
    report["tian_n_proteins"] = int(tian["uniprot"].nunique())

    for label, fn in [("af3", "CovPDB_modeled_AF3.tsv"), ("covalent", "CovPDB_Covalent.tsv")]:
        p = os.path.join(RAW, "covpdb", fn)
        d = pd.read_csv(p, sep="\t", low_memory=False)
        d = d[d["residue_name"] == "CYS"]
        k = set(zip(d["uniprot_id"], d["residue_number"]))
        inter = tian_keys & k
        report[f"covpdb_{label}_cys_rows"] = int(len(d))
        report[f"covpdb_{label}_keys"] = int(len(k))
        report[f"overlap_{label}"] = int(len(inter))
        report[f"overlap_{label}_pct_of_tian"] = round(100 * len(inter) / max(1, len(tian_keys)), 2)
        print(f"[align:{label}] covpdb keys={len(k):,}  与 Tian 交集={len(inter):,} "
              f"({report[f'overlap_{label}_pct_of_tian']}% of Tian sites)")

    # 抽查：同一位点在两边都出现时，sasa 是否合理
    p = os.path.join(RAW, "covpdb", "CovPDB_modeled_AF3.tsv")
    af3 = pd.read_csv(p, sep="\t", low_memory=False)
    af3 = af3[af3["residue_name"] == "CYS"][["uniprot_id", "residue_number", "sasa", "propka3", "plddt_anchor_cys"]]
    probe = tian.merge(af3, left_on=["uniprot", "resnum"],
                       right_on=["uniprot_id", "residue_number"], how="inner")
    report["probe_matched_rows"] = int(len(probe))
    if len(probe):
        report["probe_sasa_desc"] = {k: round(float(v), 2) for k, v in probe["sasa"].describe().items()}
        report["probe_examples"] = probe[["site_id", "gene", "sasa", "propka3", "plddt_anchor_cys"]] \
            .head(8).round(2).to_dict("records")
        print("\n[probe] 前 8 个对齐位点：")
        print(probe[["site_id", "gene", "sasa", "propka3", "plddt_anchor_cys"]].head(8).round(2).to_string(index=False))

    out_rep = os.path.join(DER, "alignment_report.json")
    json.dump(report, open(out_rep, "w"), indent=1, ensure_ascii=False)
    print(f"\n[report] -> {os.path.relpath(out_rep, ROOT)}")


if __name__ == "__main__":
    main()
