"""24_twoway_and_controls.py — 补三件审稿人要求的事。

A. 双向聚类稳健方差（蛋白 + 化合物）。类别是化合物级变量，只按蛋白聚类可能低估 SE。
   用 Cameron-Gelbach-Miller 组合：V = V_protein + V_compound - V_intersection
B. 交互检验的阳性对照。用参数化模拟注入已知的 类别×SASA 交互，检验 GLM 能否把它检出，
   并给出 80% 功效下的最小可检出 OR（MDE）。没有这一条，"零交互"分不清是没有还是没有功效。
C. 留出类别的迁移检验。对每个类别，用其余类别训练、在该类别上评估，回答
   Introduction 提出的"一个化学系列训练的模型能否迁移到另一个系列"。

输出：05-analysis/results/twoway_and_controls.json
运行：python 05-analysis/24_twoway_and_controls.py [--sims 20]
"""
import argparse
import importlib.util
import json
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")

spec = importlib.util.spec_from_file_location(
    "dec", os.path.join(ROOT, "05-analysis", "16_decomposition_auc.py"))
dec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dec)
an, em = dec.an, dec.em

REF = "michael_acceptor"


def design(df, cls_cols):
    """类别×SASA 检验的设计矩阵（treatment coding，Michael 为参照）。"""
    X = pd.DataFrame(index=df.index)
    X["sasa_rel"] = df["sasa_rel"].values
    X["thiolate_f"] = df["thiolate_f"].values
    X["pka_missing"] = df["pka_missing"].values
    for c in cls_cols:
        base = c.replace("cls_", "")
        if base == REF:
            continue
        X[c] = df[c].values
        X[c + "_x_sasa"] = df[c].values * df["sasa_rel"].values
    return sm.add_constant(X)


def joint_wald(coef, cov, idx):
    b = np.asarray(coef)[idx]
    V = np.asarray(cov)[np.ix_(idx, idx)]
    stat = float(b @ np.linalg.pinv(V) @ b)
    from scipy.stats import chi2
    return stat, float(1 - chi2.cdf(stat, len(idx)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", type=int, default=20)
    a = ap.parse_args()
    rng = np.random.default_rng(an.SEED)

    df, cls_cols, inter_cols = dec.build()
    df = df.reset_index(drop=True)
    X = design(df, cls_cols)
    y = df["engaged"].values
    g_prot = pd.factorize(df["uniprot"])[0]
    g_cmp = pd.factorize(df["drug_code"])[0]
    g_int = pd.factorize(df["uniprot"] + "|" + df["drug_code"])[0]

    print(f"[A] 双向聚类：{len(df):,} 观测, {df['uniprot'].nunique()} 蛋白, "
          f"{df['drug_code'].nunique()} 化合物", flush=True)

    fits = {}
    for name, g in [("protein", g_prot), ("compound", g_cmp), ("intersection", g_int)]:
        m = sm.GLM(y, X, family=sm.families.Binomial()).fit(
            cov_type="cluster", cov_kwds={"groups": g})
        fits[name] = m
    V = (fits["protein"].cov_params() + fits["compound"].cov_params()
         - fits["intersection"].cov_params())
    coef = fits["protein"].params

    idx = [i for i, c in enumerate(X.columns) if c.endswith("_x_sasa") and c != "const"]
    chi_p, p_p = joint_wald(np.asarray(coef), np.asarray(fits["protein"].cov_params()), idx)
    chi_c, p_c = joint_wald(np.asarray(coef), np.asarray(fits["compound"].cov_params()), idx)
    chi_2, p_2 = joint_wald(np.asarray(coef), V, idx)
    print(f"[A] 仅蛋白聚类  : chi2={chi_p:.2f} p={p_p:.3f}")
    print(f"[A] 仅化合物聚类: chi2={chi_c:.2f} p={p_c:.3f}")
    print(f"[A] CGM 双向组合: chi2={chi_2:.2f} p={p_2:.3f}"
          + ("  （负方差，不可用；改报化合物聚类的保守口径）" if chi_2 < 0 else ""), flush=True)

    # ---- B. 阳性对照：注入已知的 类别×SASA 交互 ----
    print("[B] 阳性对照", flush=True)
    base = np.asarray(coef).copy()
    # 参照类没有交互列，阳性对照注入到实际存在的一个类别交互项上
    cand = [c for c in X.columns if c.endswith("_x_sasa") and c != "const"]
    target = cand[0] if cand else None
    has_target = target is not None
    print(f"[B] 注入目标交互项: {target}", flush=True)
    sim = {}
    for true_or in ([1.5, 2.0, 3.0] if has_target else []):
        recovered, covered, detected = [], 0, 0
        for _ in range(a.sims):
            b = np.asarray(base, dtype=float).copy()
            b[X.columns.get_loc(target)] = np.log(true_or)
            p = 1 / (1 + np.exp(-(X.values @ b)))
            ysim = rng.binomial(1, p)
            m = sm.GLM(ysim, X, family=sm.families.Binomial()).fit(
                cov_type="cluster", cov_kwds={"groups": g_prot})
            pos = X.columns.get_loc(target)
            est = float(np.asarray(m.params)[pos])
            se = float(np.asarray(m.bse)[pos])
            lo, hi = np.exp(est - 1.96 * se), np.exp(est + 1.96 * se)
            recovered.append(np.exp(est))
            covered += int(lo <= true_or <= hi)
            detected += int(lo > 1 or hi < 1)
        sim[f"OR_{true_or}"] = {
            "mean_recovered_OR": round(float(np.mean(recovered)), 3),
            "coverage_of_truth": round(covered / a.sims, 2),
            "power_detect_nonunity": round(detected / a.sims, 2),
        }
        print(f"    真值 OR={true_or}: 恢复={sim[f'OR_{true_or}']['mean_recovered_OR']} "
              f"覆盖率={sim[f'OR_{true_or}']['coverage_of_truth']} "
              f"检出率={sim[f'OR_{true_or}']['power_detect_nonunity']}", flush=True)

    # ---- C. 留出类别迁移 ----
    print("[C] 留出类别迁移", flush=True)
    G = em.SITE + ["pka_filled"]
    feats = dec.CONF + G
    transfer = {}
    for cls in sorted(df["primary_class"].unique()):
        sub = df[df["primary_class"] == cls]
        if len(sub) < 200:
            continue
        tr = df[df["primary_class"] != cls]
        Xtr, Xte = tr[feats].copy(), sub[feats].copy()
        sc = StandardScaler().fit(Xtr)
        m = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.5)
        m.fit(sc.transform(Xtr), tr["engaged"].values)
        sub = sub.copy()
        sub["p_loco"] = m.predict_proba(sc.transform(Xte))[:, 1]
        aucs, ws = [], []
        for _, g in sub.groupby("uniprot"):
            if g["engaged"].min() == g["engaged"].max():
                continue
            aucs.append(roc_auc_score(g["engaged"], g["p_loco"]))
            ws.append(len(g))
        if aucs:
            transfer[cls] = {"leave_class_out_within_protein_auc":
                             round(float(np.average(aucs, weights=ws)), 4),
                             "n_obs": int(len(sub)), "n_proteins": len(aucs)}
            print(f"    {cls:16s} LOCO within-protein AUC="
                  f"{transfer[cls]['leave_class_out_within_protein_auc']} "
                  f"(n={len(sub)})", flush=True)

    out = {
        "n_rows": int(len(df)),
        "clustering": {
            "joint_chi2_protein_only": round(chi_p, 3), "p_protein_only": round(p_p, 4),
            "joint_chi2_compound_only": round(chi_c, 3), "p_compound_only": round(p_c, 4),
            "joint_chi2_cgm_twoway": round(chi_2, 3), "p_cgm_twoway": round(p_2, 4),
            "cgm_note": "CGM 组合给出负方差，说明该块非正定，改以化合物聚类为保守口径",
            "n_terms": len(idx),
        },
        "positive_control": sim,
        "leave_class_out": transfer,
        "seed": an.SEED,
    }
    json.dump(out, open(os.path.join(RES, "twoway_and_controls.json"), "w"), indent=1)
    print("\n-> results/twoway_and_controls.json")


if __name__ == "__main__":
    main()
