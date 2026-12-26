"""15_protein_level.py — 路线 3：蛋白层级的弹头类别偏好（正信号搜寻）。

问题：除了"整体反应性"与"蛋白丰度"，**是否存在蛋白对某类弹头的偏好**？

为什么这个层级更可靠：
  - 每个 (蛋白, 药物) 聚合了大量观测 -> 噪声被平均
  - **同蛋白内跨类别比较天然免疫蛋白丰度**（比的是同一蛋白在不同药下的相对反应）
  - 每个药先做跨蛋白标准化，去掉药物全局反应性

统计：
  1) 每个 (蛋白, 药物)：engagement 分数 = 被 engaged 的 Cys 数 / 被定量的 Cys 数（要求 >=3 个）
  2) 每个药跨蛋白标准化 -> z
  3) 每个 (蛋白, 类别)：z 的均值，再在蛋白内跨类别中心化
  4) 全局检验：蛋白内跨类别的组间方差 vs **蛋白内打乱类别标签**的置换零分布
  5) 逐蛋白：max|z| 的置换 p，BH-FDR 控制，输出 top hits

输出：05-analysis/results/protein_level.json, protein_class_pref.csv, protein_level_global.txt
运行：python 05-analysis/15_protein_level.py [--perms 200]
"""
import argparse
import json
import os

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")
SEED = 20261121
ENGAGED_AT = 4.0
MIN_Q = 3


def build():
    long = pd.read_csv(os.path.join(DER, "tian_site_drug_long.csv.gz"))
    wc = pd.read_csv(os.path.join(DER, "warhead_class.csv"))
    long = long.merge(wc[["code", "primary_class"]], left_on="drug_code",
                      right_on="code", how="left")
    long["primary_class"] = long["primary_class"].fillna("unresolved")
    long["eng"] = (long["ratio"] >= ENGAGED_AT).astype(int)
    g = long.groupby(["uniprot", "drug_code", "primary_class"]).agg(
        n_q=("ratio", "size"), n_e=("eng", "sum"), gene=("gene", "first")).reset_index()
    g = g[g["n_q"] >= MIN_Q].copy()
    g["frac"] = g["n_e"] / g["n_q"]
    # 每药跨蛋白标准化（去掉药物全局强弱）
    stats = g.groupby("drug_code")["frac"].agg(["mean", "std"]).reset_index()
    g = g.merge(stats, on="drug_code")
    g["z"] = (g["frac"] - g["mean"]) / g["std"].replace(0, np.nan)
    return g.dropna(subset=["z"])


def between_class_ss(z, cls):
    """蛋白内跨类别的组间平方和（按类别均值）。"""
    df = pd.DataFrame({"z": z, "c": cls})
    m = df.groupby("c")["z"].mean()
    n = df.groupby("c")["z"].size()
    gm = df["z"].mean()
    return float((n * (m - gm) ** 2).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--perms", type=int, default=200)
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)

    g = build()
    print(f"[data] {len(g):,} (protein, drug) cells, {g['uniprot'].nunique():,} proteins, "
          f"{g['drug_code'].nunique()} drugs", flush=True)
    print(g["primary_class"].value_counts().to_string(), flush=True)

    prots = g.groupby("uniprot")
    obs = {p: (d["z"].values, d["primary_class"].values) for p, d in prots}
    # 只保留跨类别有 >=2 个类别的蛋白
    obs = {p: v for p, v in obs.items() if len(np.unique(v[1])) >= 2}
    print(f"[eligible] {len(obs):,} proteins with >=2 categories", flush=True)

    def global_stat(permute=False):
        tot, cnt = 0.0, 0
        for p, (z, c) in obs.items():
            cc = rng.permutation(c) if permute else c
            tot += between_class_ss(z, cc)
            cnt += 1
        return tot / cnt

    obs_stat = global_stat(False)
    null = np.array([global_stat(True) for _ in range(a.perms)])
    p_global = float((np.sum(null >= obs_stat) + 1) / (a.perms + 1))
    print(f"\n[global] observed between-class SS = {obs_stat:.4f}")
    print(f"[global] null mean = {null.mean():.4f}, 95th pct = {np.percentile(null, 95):.4f}")
    print(f"[global] permutation p = {p_global:.4f}")

    # ---- 逐蛋白：max|centered class mean| 与置换 p ----
    rows = []
    for p, (z, c) in obs.items():
        df = pd.DataFrame({"z": z, "c": c})
        m = df.groupby("c")["z"].mean()
        if len(m) < 2:
            continue
        cen = m - m.mean()
        stat = float(cen.abs().max())
        # 置换
        ge = 0
        for _ in range(max(50, a.perms // 2)):
            cc = rng.permutation(c)
            mm = pd.DataFrame({"z": z, "c": cc}).groupby("c")["z"].mean()
            if len(mm) < 2:
                continue
            if float((mm - mm.mean()).abs().max()) >= stat:
                ge += 1
        pv = (ge + 1) / (max(50, a.perms // 2) + 1)
        best = cen.idxmax()
        rows.append({"uniprot": p, "gene": df_gene(g, p), "n_drugs": len(z),
                     "n_classes": len(m), "max_abs_centered_z": round(stat, 3),
                     "preferred_class": best, "max_z": round(float(cen.max()), 3),
                     "p_perm": round(pv, 4)})
    res = pd.DataFrame(rows)
    # BH-FDR
    res = res.sort_values("p_perm").reset_index(drop=True)
    m_ = len(res)
    res["q_BH"] = (res["p_perm"] * m_ / (res.index + 1)).cummin().clip(upper=1)
    res.to_csv(os.path.join(RES, "protein_class_pref.csv"), index=False)

    n_sig = int((res["q_BH"] < 0.05).sum())
    n_exp = int(0.05 * m_)
    out = {
        "n_cells": int(len(g)), "n_proteins": int(g["uniprot"].nunique()),
        "n_eligible": int(len(obs)),
        "global_between_class_ss": round(obs_stat, 4),
        "global_null_mean": round(float(null.mean()), 4),
        "global_null_p95": round(float(np.percentile(null, 95)), 4),
        "global_perm_p": round(p_global, 4),
        "n_significant_q05": n_sig,
        "n_expected_by_chance": n_exp,
        "top10": res.head(10)[["gene", "preferred_class", "max_z", "q_BH"]].to_dict("records"),
    }
    json.dump(out, open(os.path.join(RES, "protein_level.json"), "w"), indent=1)

    print("\n===== PROTEIN-LEVEL RESULT =====")
    for k, v in out.items():
        if k != "top10":
            print(f"  {k}: {v}")
    print("\nTop 10（蛋白对弹头类别的偏好）:")
    print(res.head(10).to_string(index=False))


def df_gene(g, p):
    try:
        return g.loc[g["uniprot"] == p, "gene"].iloc[0]
    except Exception:
        return ""


if __name__ == "__main__":
    main()
