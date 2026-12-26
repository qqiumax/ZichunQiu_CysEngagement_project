"""10_interaction_bound.py — 交互项的上界：我们排除了多大的"弹头×位点"匹配效应。

(A) GLM（按蛋白聚类稳健 SE）：只放有化学含义的一项 -> 硫醇盐分数 f × 软弹头(soft_warhead)。
    不放 8 个类别的 cls_*_x_f，因为它们的和恒等于 f（精确共线），会给出 1e6 量级的假 SE。
    输出 OR 与 95% CI -> 可排除的 OR 上界。

(B) 注入模拟（修正版）：往**训练集与测试集同时**注入可控强度的 软弹头×高硫醇盐 交互，
    重新训练 M2/M3，看多大的注入量才能让 ΔAUC 达到 0.01 的可检测门槛。
    （早期版本只改测试集标签，模型没学到注入信号，因此 ΔAUC 恒为 0——已修正。）

输出：05-analysis/results/interaction_bound.json, interaction_glm.csv, interaction_injection.csv
运行：python 05-analysis/10_interaction_bound.py [--reps 3]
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
from sklearn.model_selection import GroupShuffleSplit
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")
os.makedirs(RES, exist_ok=True)

spec = importlib.util.spec_from_file_location(
    "em", os.path.join(ROOT, "05-analysis", "09_engagement_model.py"))
em = importlib.util.module_from_spec(spec)
spec.loader.exec_module(em)
an = em.an


def build():
    df = em.prepare()
    df, dummies, inter = em.add_interactions(df)
    df = pd.concat([df.reset_index(drop=True), dummies.reset_index(drop=True),
                    inter.reset_index(drop=True)], axis=1).reset_index(drop=True)
    return df, list(dummies.columns), list(inter.columns)


def glm_key(df):
    """只检验 HSAB 项：f × soft_warhead（避免 sum-to-one 共线）。"""
    feats = ["thiolate_f", "soft_warhead", "sasa_rel", "pka_missing"]
    X = df[feats].astype(float).copy()
    X["f_x_soft"] = df["thiolate_f"].values * df["soft_warhead"].values
    X = sm.add_constant(X)
    groups = pd.factorize(df["uniprot"])[0]
    m = sm.GLM(df["engaged"].values, X, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": groups})
    tab = pd.DataFrame({"coef": m.params, "se": m.bse, "p": m.pvalues})
    tab["OR"] = np.exp(tab["coef"])
    tab["OR_lo"] = np.exp(tab["coef"] - 1.96 * tab["se"])
    tab["OR_hi"] = np.exp(tab["coef"] + 1.96 * tab["se"])
    return tab.round(4)


def inject_split(part, alpha, rng, med_f):
    """对给定子集注入 软弹头×高硫醇盐 交互（训练与测试用同一 med_f 定义）。"""
    y = part["engaged"].values.copy()
    soft = (part["soft_warhead"] == 1).values
    hi = (part["thiolate_f"].values > med_f)
    idx_hi = np.where(soft & hi)[0]
    idx_lo = np.where(soft & ~hi)[0]
    y[idx_hi[rng.random(len(idx_hi)) < alpha]] = 1
    y[idx_lo[rng.random(len(idx_lo)) < alpha]] = 0
    return y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=3)
    a = ap.parse_args()
    rng = np.random.default_rng(an.SEED)

    df, cls_cols, inter_cols = build()
    print(f"[data] {len(df):,} rows, engaged={df['engaged'].mean()*100:.2f}%", flush=True)

    print("\n--- (A) GLM: HSAB term (f x soft_warhead), cluster-robust ---", flush=True)
    tab = glm_key(df)
    tab.to_csv(os.path.join(RES, "interaction_glm.csv"))
    print(tab.to_string())
    hs = tab.loc["f_x_soft"]

    # ---- (B) 注入模拟（训练+测试同时注入）----
    print("\n--- (B) injection simulation (inject into train AND test) ---", flush=True)
    gss = GroupShuffleSplit(n_splits=1, test_size=0.25, random_state=an.SEED)
    tr_idx, te_idx = next(gss.split(df, groups=df["uniprot"].values))
    tr, te = df.iloc[tr_idx].reset_index(drop=True), df.iloc[te_idx].reset_index(drop=True)
    dg = tr.groupby("drug_code")["ratio"].apply(lambda s: np.log1p(s).mean())
    for d in (tr, te):
        d["drug_global"] = d["drug_code"].map(dg).fillna(dg.mean())
    med_f = float(np.median(df["thiolate_f"].values))

    M2 = em.SITE + ["pka_filled", "pka_missing"] + cls_cols + ["drug_global"]
    M3 = M2 + inter_cols

    def fit_auc(Xtr, ytr, Xte, yte):
        sc = StandardScaler().fit(Xtr)
        m = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.5)
        m.fit(sc.transform(Xtr), ytr)
        return roc_auc_score(yte, m.predict_proba(sc.transform(Xte))[:, 1])

    rows = []
    for al in [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30]:
        d_auc = []
        for _ in range(a.reps):
            y_tr = inject_split(tr, al, rng, med_f)
            y_te = inject_split(te, al, rng, med_f)
            if y_te.min() == y_te.max() or y_tr.min() == y_tr.max():
                continue
            auc2 = fit_auc(tr[M2], y_tr, te[M2], y_te)
            auc3 = fit_auc(tr[M3], y_tr, te[M3], y_te)
            d_auc.append(auc3 - auc2)
        rows.append({"alpha": al,
                     "delta_auc": round(float(np.mean(d_auc)), 5) if d_auc else None,
                     "pos_rate_soft_hi_after": round(float(y_te[(te["soft_warhead"] == 1).values &
                                                                 (te["thiolate_f"].values > med_f)].mean()), 4)})
        print(f"  alpha={al:<5} -> dAUC={rows[-1]['delta_auc']}  "
              f"(soft&hi 阳性率 {rows[-1]['pos_rate_soft_hi_after']:.3f})", flush=True)

    sim = pd.DataFrame(rows)
    sim.to_csv(os.path.join(RES, "interaction_injection.csv"), index=False)
    # 找到 ΔAUC 首次达到 0.01 的 alpha
    hit = sim[sim["delta_auc"] >= 0.01]
    out = {
        "glm_f_x_soft": {"OR": float(hs["OR"]), "OR_lo": float(hs["OR_lo"]),
                         "OR_hi": float(hs["OR_hi"]), "p": float(hs["p"])},
        "observed_delta_auc_M3_M2_pp": -0.075,
        "observed_ci_pp": [-0.21, 0.07],
        "injection": sim.to_dict("records"),
        "alpha_needed_for_delta_auc_0.01": (float(hit["alpha"].iloc[0]) if len(hit) else None),
        "detectable_delta_auc_threshold": 0.01,
    }
    json.dump(out, open(os.path.join(RES, "interaction_bound.json"), "w"), indent=1)
    print("\n===== BOUND =====")
    for k, v in out.items():
        if k != "injection":
            print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
