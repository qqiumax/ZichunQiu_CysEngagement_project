"""05_analyze.py — 主分析：弹头亲电性是否在几何之外提供独立的位点排序信息。

预注册判据（methods §4，G2 已锁）：
  主检验：held-out protein 上，「G+R」相对「G-only」的 ΔTop-1，按蛋白聚类 bootstrap 95% CI 不含 0
          且 ΔTop-1 >= 3pp。
  F1：ΔTop-1 < 3pp 或 CI 含 0 → 反应性无独立排序贡献（H0 成立）
  F3：跨弹头位点排序一致性 Kendall W > 0.7 → 位点选择性由几何决定

建模：
  目标 y = log1p(ratio)（ratio 在 20 处删失，另报敏感性）
  模型 G   : 位点特征 sasa_rel/plddt/depth/n_neighbors/pka/pka_missing/n_res/rel_pos + k
  模型 G+R : 上述 + 弹头机理类别(one-hot) + 药物全局反应性(该药跨蛋白平均 ratio)
  切分     : GroupKFold(5) by UniProt（防同蛋白泄漏）
  归一     : 位点特征在细胞内做组内 z-score（因为只关心"同蛋白内谁更靠前"）
  评估     : 每个 L3 格内按预测值排序，算 Top-1 命中 与 NDCG@3

输出：05-analysis/results/{summary.json, per_cell_top1.csv, model_comparison.csv,
                          permutation_null.csv, kendall_w.csv}
运行：python 05-analysis/05_analyze.py [--reps 200] [--seed 20261121]
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import lightgbm as lgb
from scipy.stats import rankdata
from sklearn.model_selection import GroupKFold

SEED = 20261121
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")
os.makedirs(RES, exist_ok=True)

SITE_FEATS = ["sasa_rel", "plddt", "depth", "n_neighbors", "pka", "pka_missing", "n_res", "rel_pos"]


# ---------------------------------------------------------------- 数据
def load():
    long = pd.read_csv(os.path.join(DER, "tian_site_drug_long.csv.gz"))
    feat = pd.read_csv(os.path.join(DER, "cys_structural_features.csv")) \
        .drop_duplicates(["uniprot", "resnum"])
    wc = pd.read_csv(os.path.join(DER, "warhead_class.csv"))

    df = long.merge(feat, on=["uniprot", "resnum"], how="left", suffixes=("", "_f"))
    df = df.merge(wc[["code", "primary_class", "reactive"]],
                  left_on="drug_code", right_on="code", how="left")
    df["primary_class"] = df["primary_class"].fillna("unresolved")

    # 药物全局反应性：该药跨所有蛋白的平均 log1p(ratio)
    lg = np.log1p(df["ratio"])
    df["drug_global"] = df["drug_code"].map(lg.groupby(df["drug_code"]).mean())

    # 细胞内组内标准化位点特征（只关心同格内相对高低）——向量化，避免逐组 lambda
    grp = df.groupby(["uniprot", "drug_code"], sort=False)
    for c in SITE_FEATS:
        m = grp[c].transform("mean")
        s = grp[c].transform("std")          # pandas 默认 ddof=1
        df[c + "_z"] = (df[c] - m) / s.replace(0, np.nan)
    return df


def build_cells(df, min_struct=2):
    """返回可用 L3 格：>=2 个位点被同时定量、>=min_struct 个有位点结构特征、>=1 engaged。

    向量化实现（早期版本对 7.6 万个组做 Python 循环，慢到不可用）。
    """
    df = df.copy()
    df["has_struct"] = df["sasa_rel"].notna().astype(int)
    agg = df.groupby(["uniprot", "drug_code"], sort=False).agg(
        n=("ratio", "size"), maxr=("ratio", "max"), n_struct=("has_struct", "sum"))
    ok = agg[(agg["n"] >= 2) & (agg["maxr"] >= 4) & (agg["n_struct"] >= min_struct)].index
    cells = df.set_index(["uniprot", "drug_code"]).loc[ok].reset_index()
    cells = cells[cells["sasa_rel"].notna()].copy()
    cells["cell"] = cells["uniprot"] + "|" + cells["drug_code"]
    return cells, list(ok)


# ---------------------------------------------------------------- 指标
def top1_and_ndcg(sub, score_col, k_at=3):
    """单个格内：Top-1 命中 与 NDCG@3"""
    y = sub["ratio"].values
    s = sub[score_col].values
    if len(y) < 2:
        return np.nan, np.nan
    best = np.argmax(y)
    pred = np.argmax(s)
    top1 = float(pred == best)
    # NDCG@k：相关性用 ratio 的秩（越大越相关）
    k = min(k_at, len(y))
    order = np.argsort(-s)[:k]
    rel = rankdata(y)                       # 1..n
    gains = 2 ** rel[order] - 1
    discounts = 1 / np.log2(np.arange(2, k + 2))
    dcg = float(np.sum(gains * discounts))
    ideal_order = np.argsort(-y)[:k]
    gains_i = 2 ** rel[ideal_order] - 1
    idcg = float(np.sum(gains_i * discounts))
    ndcg = dcg / idcg if idcg > 0 else np.nan
    return top1, ndcg


def fit_predict(train, test, feats, seed):
    m = lgb.LGBMRegressor(
        n_estimators=400, learning_rate=0.05, num_leaves=31,
        min_child_samples=20, subsample=0.8, colsample_bytree=0.8,
        random_state=seed, verbose=-1, n_jobs=8,
    )
    m.fit(train[feats], np.log1p(train["ratio"].values))
    return m.predict(test[feats])


# ---------------------------------------------------------------- 置换零模型
def permute_within_protein(df, rng):
    """在蛋白内随机置换"药物身份"（即药物特征与全局反应性），保留 ratio 与位点特征不动。"""
    out = df.copy()
    drug_cols = ["primary_class", "drug_global", "drug_code"]
    for _, idx in out.groupby("uniprot").groups.items():
        perm = rng.permutation(len(idx))
        for c in drug_cols:
            out.loc[idx, c] = out.loc[idx, c].values[perm]
    return out


def add_drug_features(df, classes):
    """加弹头类别 one-hot（列名统一 cls_ 前缀），并清掉旧的那批，避免同名重复列。"""
    X = pd.get_dummies(df["primary_class"]).reindex(columns=classes, fill_value=0).astype(float)
    X.columns = [f"cls_{c}" for c in X.columns]
    df = df.drop(columns=[c for c in df.columns if c.startswith("cls_")], errors="ignore")
    out = pd.concat([df.reset_index(drop=True), X.reset_index(drop=True)], axis=1)
    return out, list(X.columns) + ["drug_global"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--min-struct", type=int, default=2)
    ap.add_argument("--seed", type=int, default=SEED)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    df = load()
    cells, keys = build_cells(df, a.min_struct)
    print(f"[cells] {cells['cell'].nunique():,} L3 cells, {cells['uniprot'].nunique():,} proteins, "
          f"{len(cells):,} site-drug rows", flush=True)

    all_classes = sorted(cells["primary_class"].unique())
    cells, drug_cols = add_drug_features(cells, all_classes)

    g_feats = [c + "_z" for c in SITE_FEATS] + ["k_sites"]
    cells["k_sites"] = cells.groupby("cell")["site_id"].transform("size")
    gr_feats = g_feats + drug_cols

    # ---- GroupKFold by protein ----
    gkf = GroupKFold(n_splits=5)
    preds = np.full(len(cells), np.nan)
    for tr, te in gkf.split(cells, groups=cells["uniprot"].values):
        tr_df, te_df = cells.iloc[tr], cells.iloc[te]
        preds[te] = fit_predict(tr_df, te_df, gr_feats, a.seed)
    cells["pred_GR"] = preds
    # G-only：同折同参数
    preds_g = np.full(len(cells), np.nan)
    for tr, te in gkf.split(cells, groups=cells["uniprot"].values):
        tr_df, te_df = cells.iloc[tr], cells.iloc[te]
        preds_g[te] = fit_predict(tr_df, te_df, g_feats, a.seed)
    cells["pred_G"] = preds_g
    cells["pred_rand"] = rng.random(len(cells))

    # ---- 逐格评估 ----
    per_cell = []
    for cid, g in cells.groupby("cell", sort=False):
        r_t1, r_nd = top1_and_ndcg(g, "pred_rand")
        g_t1, g_nd = top1_and_ndcg(g, "pred_G")
        gr_t1, gr_nd = top1_and_ndcg(g, "pred_GR")
        per_cell.append({"cell": cid, "uniprot": g["uniprot"].iloc[0],
                         "drug_code": g["drug_code"].iloc[0],
                         "drug_class": g["primary_class"].iloc[0],
                         "k": len(g), "chance": 1.0 / len(g),
                         "top1_rand": r_t1, "top1_G": g_t1, "top1_GR": gr_t1,
                         "ndcg_rand": r_nd, "ndcg_G": g_nd, "ndcg_GR": gr_nd})
    pc = pd.DataFrame(per_cell)
    pc.to_csv(os.path.join(RES, "per_cell_top1.csv"), index=False)

    d_t1 = (pc["top1_GR"] - pc["top1_G"]).values
    d_nd = (pc["ndcg_GR"] - pc["ndcg_G"]).values

    # ---- 按蛋白聚类 bootstrap ----
    prot_idx = {p: np.where(pc["uniprot"].values == p)[0] for p in pc["uniprot"].unique()}
    prot_list = list(prot_idx)
    boots = np.empty(a.reps)
    for b in range(a.reps):
        pick = rng.choice(prot_list, size=len(prot_list), replace=True)
        idx = np.concatenate([prot_idx[p] for p in pick])
        boots[b] = d_t1[idx].mean()
    ci = (float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5)))

    # ---- 置换零模型：打乱蛋白内药物身份 ----
    # 注：细胞位点特征与 ratio 不变，故 G-only 的逐格 Top-1 不受置换影响，直接复用
    g_only = dict(zip(pc["cell"], pc["top1_G"]))
    null_t1 = np.empty(a.reps)
    for b in range(a.reps):
        perm = permute_within_protein(cells, rng)
        # primary_class 变了，重算 one-hot（add_drug_features 会清掉旧的 cls_*）
        perm, _ = add_drug_features(perm, all_classes)
        perm["k_sites"] = perm.groupby("cell")["site_id"].transform("size")
        p_pred = np.full(len(perm), np.nan)
        for tr, te in gkf.split(cells, groups=cells["uniprot"].values):
            tr_df = cells.iloc[tr]
            te_df = perm.iloc[te]
            p_pred[te] = fit_predict(tr_df, te_df, gr_feats, a.seed)
        perm["pred_GRp"] = p_pred
        vals = []
        for cid, g in perm.groupby("cell", sort=False):
            t1p, _ = top1_and_ndcg(g, "pred_GRp")
            t1g = g_only.get(cid, np.nan)
            if not np.isnan(t1p) and not np.isnan(t1g):
                vals.append(t1p - t1g)
        null_t1[b] = np.mean(vals) if vals else np.nan
        if (b + 1) % 25 == 0:
            print(f"[perm] {b+1}/{a.reps}", flush=True)
    pd.Series(null_t1, name="delta_top1_null").to_csv(
        os.path.join(RES, "permutation_null.csv"), index=False)
    p_val = float((np.sum(null_t1 >= d_t1.mean()) + 1) / (a.reps + 1))

    # ---- 跨弹头排序一致性 Kendall W ----
    kw_rows = []
    for prot, g in cells.groupby("uniprot"):
        piv = g.pivot_table(index="site_id", columns="drug_code", values="ratio")
        piv = piv.dropna(thresh=2)
        if piv.shape[0] < 3 or piv.shape[1] < 2:
            continue
        m = piv.shape[1]
        R = piv.rank(axis=0, na_option="keep")
        sums = R.sum(axis=1)
        n = piv.shape[0]
        S = float(np.nansum((sums - sums.mean()) ** 2))
        W = 12 * S / (m ** 2 * (n ** 3 - n)) if n > 1 else np.nan
        kw_rows.append({"uniprot": prot, "n_sites": n, "n_drugs": m, "kendallW": W})
    kw = pd.DataFrame(kw_rows)
    kw.to_csv(os.path.join(RES, "kendall_w.csv"), index=False)

    summary = {
        "n_cells": int(pc.shape[0]),
        "n_proteins": int(pc["uniprot"].nunique()),
        "n_site_drug_rows": int(len(cells)),
        "top1_rand": round(float(pc["top1_rand"].mean()), 4),
        "top1_G": round(float(pc["top1_G"].mean()), 4),
        "top1_GR": round(float(pc["top1_GR"].mean()), 4),
        "delta_top1_GR_minus_G_pp": round(float(d_t1.mean()) * 100, 2),
        "delta_top1_cluster_boot_95CI_pp": [round(x * 100, 2) for x in ci],
        "delta_ndcg_GR_minus_G": round(float(np.nanmean(d_nd)), 4),
        "perm_p_value": round(p_val, 4),
        "perm_null_mean_pp": round(float(np.nanmean(null_t1)) * 100, 2),
        "kendallW_median": round(float(kw["kendallW"].median()), 4) if len(kw) else None,
        "kendallW_n_proteins": int(len(kw)),
        "seed": a.seed,
        "min_struct_sites_per_cell": a.min_struct,
    }
    json.dump(summary, open(os.path.join(RES, "summary.json"), "w"), indent=1)
    pd.DataFrame([summary]).to_csv(os.path.join(RES, "model_comparison.csv"), index=False)
    print("\n===== SUMMARY =====")
    for k, v in summary.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
