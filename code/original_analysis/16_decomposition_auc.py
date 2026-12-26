"""16_decomposition_auc.py — 为图 1 准备"到底什么可学"的四层分解（并修正一处口径）。

四层嵌套（全部含同样的交叉验证与泄漏控制）：
  C    : 仅混杂/可检测性（log_spec, log_prot_spec, log_n_cys, pka_missing）
  C+G  : + 位点几何（SASA/pLDDT/埋深/邻居/位置/长度/pKa）
  C+G+R: + 弹头类别 + 药物全局反应性
  C+G+R+I: + 几何×弹头 交互

修正：早期我把 M1（几何+混杂）的 AUC 0.6377 说成"仅混杂项"，口径不对。
本脚本单独拟合"仅混杂"模型，给出正确数字，并通过 claim 更新。

输出：05-analysis/results/decomposition_auc.json, decomposition_auc.csv
运行：python 05-analysis/16_decomposition_auc.py [--boot 300]
"""
import argparse
import importlib.util
import json
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")

spec = importlib.util.spec_from_file_location(
    "em", os.path.join(ROOT, "05-analysis", "09_engagement_model.py"))
em = importlib.util.module_from_spec(spec)
spec.loader.exec_module(em)
an = em.an

CONF = ["log_spec", "log_prot_spec", "log_n_cys", "pka_missing"]


def build():
    df = em.prepare()
    rel = pd.read_csv(os.path.join(ROOT, "04-data", "derived", "tian_reliability.csv"))
    df = df.merge(rel[["site_id", "drug_code", "n_rep", "cv", "spec"]],
                  on=["site_id", "drug_code"], how="left")
    df["log_spec"] = np.log1p(df["spec"].fillna(0))
    df["log_prot_spec"] = np.log1p(df.groupby("uniprot")["spec"].transform("sum").fillna(0))
    df["log_n_cys"] = np.log1p(df.groupby("uniprot")["site_id"].transform("nunique"))
    df, dummies, inter = em.add_interactions(df)
    df = pd.concat([df.reset_index(drop=True), dummies.reset_index(drop=True),
                    inter.reset_index(drop=True)], axis=1).reset_index(drop=True)
    return df, list(dummies.columns), list(inter.columns)


def oof_auc(df, feats, groups, seeds_model=20261121):
    gkf = GroupKFold(n_splits=5)
    oof = np.full(len(df), np.nan)
    for tr, te in gkf.split(df, groups=groups):
        trd = df.iloc[tr]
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
    return oof


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=300)
    a = ap.parse_args()
    rng = np.random.default_rng(an.SEED)

    df, cls_cols, inter_cols = build()
    groups = df["uniprot"].values
    y = df["engaged"].values
    print(f"[data] {len(df):,} rows, engaged={y.mean()*100:.2f}%", flush=True)

    G = em.SITE + ["pka_filled"]
    models = {
        "C": CONF,
        "C+G": CONF + G,
        "C+G+R": CONF + G + cls_cols + ["drug_global"],
        "C+G+R+I": CONF + G + cls_cols + ["drug_global"] + inter_cols,
    }
    oofs, base = {}, {}
    for name, feats in models.items():
        oofs[name] = oof_auc(df, feats, groups)
        base[name] = {"auc": round(float(roc_auc_score(y, oofs[name])), 5),
                      "auprc": round(float(average_precision_score(y, oofs[name])), 5)}
        print(f"  {name:9s} AUC={base[name]['auc']:.4f}  AUPRC={base[name]['auprc']:.4f}",
              flush=True)

    # 聚类 bootstrap（只重采样已算好的 OOF，不重新拟合）
    uniq = np.unique(groups)
    idx_by = {p: np.where(groups == p)[0] for p in uniq}
    boot = {k: np.empty(a.boot) for k in models}
    for b in range(a.boot):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([idx_by[p] for p in pick])
        yy = y[idx]
        if yy.min() == yy.max():
            for k in boot:
                boot[k][b] = np.nan
            continue
        for k in models:
            boot[k][b] = roc_auc_score(yy, oofs[k][idx])

    out = {"n_rows": int(len(df)), "n_proteins": int(df["uniprot"].nunique()),
           "engaged_rate": round(float(y.mean()), 4),
           "models": {}, "seed": an.SEED}
    for k in models:
        ci = [round(float(np.percentile(boot[k][np.isfinite(boot[k])], 2.5)), 5),
              round(float(np.percentile(boot[k][np.isfinite(boot[k])], 97.5)), 5)]
        out["models"][k] = {**base[k], "auc_ci95": ci}

    def d(a, b):
        diff = boot[a][np.isfinite(boot[a])] - boot[b][np.isfinite(boot[a])]
        return {"point_pp": round((base[a]["auc"] - base[b]["auc"]) * 100, 2),
                "ci95_pp": [round(float(np.percentile(diff, 2.5)) * 100, 2),
                            round(float(np.percentile(diff, 97.5)) * 100, 2)]}

    out["delta"] = {"CtoCG": d("C+G", "C"), "CGtoCGR": d("C+G+R", "C+G"),
                    "CGRtoCGRI": d("C+G+R+I", "C+G+R")}
    json.dump(out, open(os.path.join(RES, "decomposition_auc.json"), "w"), indent=1)
    pd.DataFrame([{"model": k, **v} for k, v in out["models"].items()]).to_csv(
        os.path.join(RES, "decomposition_auc.csv"), index=False)

    print("\n===== 四层分解 =====")
    for k, v in out["models"].items():
        print(f"  {k:9s} AUC {v['auc']}  CI {v['auc_ci95']}")
    for k, v in out["delta"].items():
        print(f"  Δ{k}: {v['point_pp']}pp  CI {v['ci95_pp']}")


if __name__ == "__main__":
    main()
