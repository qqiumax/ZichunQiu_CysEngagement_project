"""19_class_concordance.py — 同机理类别的药物是否共享位点偏好？（正向信号搜寻）

与已有交互检验正交：
  - 交互检验问："几何特征能否解释类别之间的差异"（答：不能）
  - 本检验问："**类别之间到底有没有共享的位点偏好**"（即同类别药物的位点谱是否比跨类别更相似）

设计：
  1. 取体外 DPCC 矩阵（54 药，同一实验、同一裂解液，可比）
  2. 每个 (位点, 药物) 的 engagement 分数 = log1p(ratio)，再在药物内 z 标准化（去掉药物全局强弱）
  3. 对每对药物（共享位点 >= 20）：计算位点谱的 Spearman 相关
  4. 按"同一机理类别 / 跨类别"分层比较；类别标签置换 200 次作零分布
  5. 额外报告：同类别内的相关是否随"共享位点数"增加而稳定（排除小样本假象）

输出：05-analysis/results/class_concordance.json, class_concordance.csv
运行：python 05-analysis/19_class_concordance.py [--perms 200] [--min-shared 20]
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")
SEED = 20261121


def load_matrix():
    long = pd.read_csv(os.path.join(DER, "tian_site_drug_long.csv.gz"))
    wc = pd.read_csv(os.path.join(DER, "warhead_class.csv"))
    long = long.merge(wc[["code", "primary_class"]], left_on="drug_code",
                      right_on="code", how="left")
    long["primary_class"] = long["primary_class"].fillna("unresolved")
    # 药物内去掉全局强弱：log1p 后按药标准化
    long["y"] = np.log1p(long["ratio"])
    g = long.groupby("drug_code")["y"]
    long["z"] = (long["y"] - g.transform("mean")) / g.transform("std").replace(0, np.nan)
    piv = long.pivot_table(index="site_id", columns="drug_code", values="z")
    cls = long.drop_duplicates("drug_code").set_index("drug_code")["primary_class"]
    return piv, cls


def pair_corrs(piv, cls, min_shared):
    drugs = [d for d in piv.columns if d in cls.index]
    rows = []
    for i in range(len(drugs)):
        for j in range(i + 1, len(drugs)):
            a, b = drugs[i], drugs[j]
            sub = piv[[a, b]].dropna()
            if len(sub) < min_shared:
                continue
            r = spearmanr(sub[a], sub[b]).statistic
            if not np.isfinite(r):
                continue
            rows.append({"drug_a": a, "drug_b": b,
                         "class_a": cls[a], "class_b": cls[b],
                         "same_class": int(cls[a] == cls[b]),
                         "shared_sites": len(sub), "rho": float(r)})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--perms", type=int, default=200)
    ap.add_argument("--min-shared", type=int, default=20)
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)

    piv, cls = load_matrix()
    print(f"[data] {piv.shape[0]:,} sites x {piv.shape[1]} drugs", flush=True)
    pc = pair_corrs(piv, cls, a.min_shared)
    print(f"[pairs] {len(pc):,} drug pairs with >={a.min_shared} shared sites", flush=True)
    print(f"[pairs] same-class={int(pc['same_class'].sum())}, "
          f"diff-class={int((1-pc['same_class']).sum())}", flush=True)

    obs_same = float(pc.loc[pc.same_class == 1, "rho"].mean())
    obs_diff = float(pc.loc[pc.same_class == 0, "rho"].mean())
    obs_delta = obs_same - obs_diff
    print(f"\n[same-class] mean rho = {obs_same:.4f}  (n={int(pc.same_class.sum())})")
    print(f"[diff-class] mean rho = {obs_diff:.4f}  (n={int((1-pc.same_class).sum())})")
    print(f"[delta]      = {obs_delta:.4f}", flush=True)

    # 置换：在药物层面打乱类别标签
    drug_list = list(cls.index)
    labels = cls.values.copy()
    null = np.empty(a.perms)
    for p in range(a.perms):
        perm = dict(zip(drug_list, rng.permutation(labels)))
        same = np.array([1 if perm[r.drug_a] == perm[r.drug_b] else 0 for r in pc.itertuples()])
        if same.sum() == 0 or same.sum() == len(same):
            null[p] = np.nan
            continue
        null[p] = pc.loc[same == 1, "rho"].mean() - pc.loc[same == 0, "rho"].mean()
    pval = float((np.sum(null >= obs_delta) + 1) / (a.perms + 1))

    # 按共享位点数分层，看是否稳定
    pc["shared_bin"] = pd.cut(pc["shared_sites"], [20, 100, 500, 2000, 10**9],
                              labels=["20-100", "100-500", "500-2k", ">2k"])
    by_bin = pc.groupby(["shared_bin", "same_class"], observed=True)["rho"].agg(
        ["mean", "size"]).reset_index()

    out = {
        "n_sites": int(piv.shape[0]), "n_drugs": int(piv.shape[1]),
        "n_pairs": int(len(pc)),
        "n_same_class": int(pc["same_class"].sum()),
        "n_diff_class": int((1 - pc["same_class"]).sum()),
        "mean_rho_same": round(obs_same, 4),
        "mean_rho_diff": round(obs_diff, 4),
        "delta": round(obs_delta, 4),
        "perm_p": round(pval, 4),
        "null_mean": round(float(np.nanmean(null)), 4),
        "null_p95": round(float(np.nanpercentile(null, 95)), 4),
        "min_shared_sites": a.min_shared,
        "seed": SEED,
    }
    json.dump(out, open(os.path.join(RES, "class_concordance.json"), "w"), indent=1)
    pc.to_csv(os.path.join(RES, "class_concordance.csv"), index=False)
    by_bin.to_csv(os.path.join(RES, "class_concordance_by_bin.csv"), index=False)

    print(f"\n===== 类别内位点谱一致性 =====")
    print(f"  置换零分布：均值 {out['null_mean']}, 95 分位 {out['null_p95']}")
    print(f"  观察 delta = {out['delta']}, 置换 p = {out['perm_p']}")
    print("\n按共享位点数分层：")
    print(by_bin.to_string(index=False))


if __name__ == "__main__":
    main()
