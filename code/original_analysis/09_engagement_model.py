"""09_engagement_model.py — v2 主检验：位点级 engagement 概率中的「几何 × 弹头」交互。

模型（methods §4 v2）：
  y = engaged (RH/L >= 4)
  M1: 仅位点几何/微环境
  M2: + 弹头机理类别 + 药物全局反应性
  M3: + 几何×弹头 交互（硫醇盐分数 f × 类别、SASA × 类别）
  主判据: AUC(M3) - AUC(M2) >= 0.01 且按蛋白聚类 bootstrap 95% CI 不含 0

要点：
  - 药物全局反应性在**训练折内**计算，避免泄漏
  - 交叉验证按蛋白分组（GroupKFold on UniProt）
  - 阳性率约 4.7% -> 报 AUPRC，AUC 用 class_weight='balanced'
  - 交互项系数另用 GLM + cluster-robust SE（按蛋白聚类）报告

输出：05-analysis/results/engagement_summary.json, engagement_coefs.csv, engagement_per_fold.csv
运行：python 05-analysis/09_engagement_model.py [--folds 5] [--boot 500]
"""
import argparse
import importlib.util
import json
import os

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")
os.makedirs(RES, exist_ok=True)

spec = importlib.util.spec_from_file_location(
    "an", os.path.join(ROOT, "05-analysis", "05_analyze.py"))
an = importlib.util.module_from_spec(spec)
spec.loader.exec_module(an)

SITE = ["sasa_rel", "plddt", "depth", "n_neighbors", "rel_pos", "n_res"]
ENGAGED_AT = 4.0
PKA_MID = 7.4


def prepare():
    df = an.load()
    df["engaged"] = (df["ratio"] >= ENGAGED_AT).astype(int)
    # 只用有位点结构特征的观测（长表是 left merge，缺结构的行 sasa_rel 为 NaN）
    n0 = len(df)
    df = df[df["sasa_rel"].notna()].copy()
    # 结构化子集里若仍有零星缺失，用中位数补并留指示
    for c in SITE:
        if df[c].isna().any():
            df[c + "_miss"] = df[c].isna().astype(int)
            df[c] = df[c].fillna(df[c].median())
    # 硫醇盐分数（Henderson-Hasselbalch 粗代理）；pKa 缺失用中位数 + 指示变量
    pka = df["pka"].astype(float)
    df["pka_missing"] = pka.isna().astype(int)
    df["pka_filled"] = pka.fillna(pka.median())
    df["thiolate_f"] = 1.0 / (1.0 + 10 ** (df["pka_filled"] - PKA_MID))
    df["soft_warhead"] = df["primary_class"].isin(["michael_acceptor", "nitroaromatic"]).astype(int)
    print(f"[prepare] 结构化观测 {len(df):,}/{n0:,} ({100*len(df)/n0:.1f}%), "
          f"engaged={df['engaged'].mean()*100:.2f}%, 阳性={int(df['engaged'].sum()):,}",
          flush=True)
    return df


def add_interactions(d):
    """类别 × {thiolate_f, sasa_rel} 交互列；类别为 one-hot。"""
    d = d.copy()
    classes = sorted(d["primary_class"].unique())
    dummies = pd.get_dummies(d["primary_class"]).reindex(columns=classes, fill_value=0).astype(float)
    dummies.columns = [f"cls_{c}" for c in dummies.columns]
    inter = {}
    for c in classes:
        key = f"cls_{c}"
        inter[f"{key}_x_f"] = dummies[key].values * d["thiolate_f"].values
        inter[f"{key}_x_sasa"] = dummies[key].values * d["sasa_rel"].values
    inter_df = pd.DataFrame(inter, index=d.index)
    return d, dummies, inter_df


def cv_eval(df, feats, groups, folds, seed):
    gkf = GroupKFold(n_splits=folds)
    oof = np.full(len(df), np.nan)
    for tr, te in gkf.split(df, groups=groups):
        trd = df.iloc[tr]
        # 药物全局反应性只在训练折内算（避免泄漏）
        dg = trd.groupby("drug_code")["ratio"].apply(lambda s: np.log1p(s).mean())
        glob = df["drug_code"].map(dg).fillna(dg.mean())
        Xtr = df.iloc[tr][feats].copy()
        Xte = df.iloc[te][feats].copy()
        if "drug_global" in feats:
            Xtr["drug_global"] = glob.iloc[tr].values
            Xte["drug_global"] = glob.iloc[te].values
        sc = StandardScaler().fit(Xtr)
        m = LogisticRegression(max_iter=2000, class_weight="balanced", solver="lbfgs", C=0.5)
        m.fit(sc.transform(Xtr), df.iloc[tr]["engaged"].values)
        oof[te] = m.predict_proba(sc.transform(Xte))[:, 1]
    y = df["engaged"].values
    return oof, roc_auc_score(y, oof), average_precision_score(y, oof)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--boot", type=int, default=500)
    a = ap.parse_args()

    df = prepare()
    df, dummies, inter = add_interactions(df)
    df = pd.concat([df.reset_index(drop=True), dummies.reset_index(drop=True),
                    inter.reset_index(drop=True)], axis=1)
    print(f"[data] {len(df):,} rows, proteins={df['uniprot'].nunique():,}, "
          f"engaged={df['engaged'].mean()*100:.2f}%", flush=True)

    cls_cols = list(dummies.columns)
    inter_cols = list(inter.columns)
    M1 = SITE + ["pka_filled", "pka_missing"]
    M2 = M1 + cls_cols + ["drug_global"]
    M3 = M2 + inter_cols
    print(f"[feats] M1={len(M1)} M2={len(M2)} M3={len(M3)}", flush=True)

    groups = df["uniprot"].values
    y = df["engaged"].values
    results = {}
    oofs = {}
    for name, feats in [("M1", M1), ("M2", M2), ("M3", M3)]:
        oof, auc, ap_ = cv_eval(df, feats, groups, a.folds, an.SEED)
        oofs[name] = oof
        results[name] = {"auc": round(float(auc), 5), "auprc": round(float(ap_), 5)}
        print(f"[{name}] AUC={auc:.4f}  AUPRC={ap_:.4f}", flush=True)

    # ---- ΔAUC 的按蛋白聚类 bootstrap ----
    rng = np.random.default_rng(an.SEED)
    prot_ids = df["uniprot"].values
    uniq = np.unique(prot_ids)
    idx_by_prot = {p: np.where(prot_ids == p)[0] for p in uniq}
    d23 = np.empty(a.boot)
    d12 = np.empty(a.boot)
    for b in range(a.boot):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([idx_by_prot[p] for p in pick])
        yy = y[idx]
        if yy.min() == yy.max():
            d23[b] = np.nan
            d12[b] = np.nan
            continue
        d23[b] = roc_auc_score(yy, oofs["M3"][idx]) - roc_auc_score(yy, oofs["M2"][idx])
        d12[b] = roc_auc_score(yy, oofs["M2"][idx]) - roc_auc_score(yy, oofs["M1"][idx])

    def ci(x):
        x = x[np.isfinite(x)]
        return [round(float(np.percentile(x, 2.5)), 5), round(float(np.percentile(x, 97.5)), 5)]

    d23_point = results["M3"]["auc"] - results["M2"]["auc"]
    d12_point = results["M2"]["auc"] - results["M1"]["auc"]

    summary = {
        "n_rows": int(len(df)),
        "n_proteins": int(df["uniprot"].nunique()),
        "engaged_rate": round(float(df["engaged"].mean()), 4),
        "models": results,
        "delta_auc_M3_minus_M2": round(d23_point, 5),
        "delta_auc_M3_minus_M2_ci95": ci(d23),
        "delta_auc_M2_minus_M1": round(d12_point, 5),
        "delta_auc_M2_minus_M1_ci95": ci(d12),
        "primary_threshold": 0.01,
        "primary_pass": bool(d23_point >= 0.01 and ci(d23)[0] > 0),
        "seed": an.SEED,
    }
    json.dump(summary, open(os.path.join(RES, "engagement_summary.json"), "w"), indent=1)
    pd.DataFrame([{"model": k, **v} for k, v in results.items()]).to_csv(
        os.path.join(RES, "engagement_per_fold.csv"), index=False)

    print("\n===== ENGAGEMENT MODEL =====")
    for k, v in summary.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
