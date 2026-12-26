"""13_class_sasa_test.py — 类别特异的可及性规则检验（把关键结果落盘）。

早期这一检验只在交互式控制台跑过（p=0.627），没有落盘，违反"数字必须可追溯"。
本脚本把同一分析固化：treatment coding（参照类 = michael_acceptor，最大类别），
检验"每个弹头类别的 SASA 斜率是否不同"，并对所有类别×SASA 交互项做联合 Wald 检验。

输出：05-analysis/results/class_sasa_test.json, class_sasa_glm.csv
运行：python 05-analysis/13_class_sasa_test.py
"""
import importlib.util
import json
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")

spec = importlib.util.spec_from_file_location(
    "em", os.path.join(ROOT, "05-analysis", "09_engagement_model.py"))
em = importlib.util.module_from_spec(spec)
spec.loader.exec_module(em)

REF = "michael_acceptor"


def main():
    df = em.prepare()
    df, dummies, _ = em.add_interactions(df)
    classes = [c for c in sorted(df["primary_class"].unique()) if c != REF]

    X = pd.DataFrame(index=df.index)
    X["sasa_rel"] = df["sasa_rel"].values
    X["thiolate_f"] = df["thiolate_f"].values
    X["pka_missing"] = df["pka_missing"].values
    for c in classes:
        d = (df["primary_class"] == c).astype(float)
        X[f"cls_{c}"] = d.values
        X[f"cls_{c}_x_sasa"] = d.values * df["sasa_rel"].values
    X = sm.add_constant(X)

    groups = pd.factorize(df["uniprot"])[0]
    m = sm.GLM(df["engaged"].values, X, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": groups})

    tab = pd.DataFrame({"coef": m.params, "se": m.bse, "p": m.pvalues})
    tab["OR"] = np.exp(tab["coef"])
    tab["OR_lo"] = np.exp(tab["coef"] - 1.96 * tab["se"])
    tab["OR_hi"] = np.exp(tab["coef"] + 1.96 * tab["se"])
    tab = tab.round(4)
    tab.to_csv(os.path.join(RES, "class_sasa_glm.csv"))
    print(tab.to_string())

    inter = [i for i in tab.index if i.endswith("_x_sasa")]
    params = list(tab.index)
    R = np.zeros((len(inter), len(params)))
    for i, k in enumerate(inter):
        R[i, params.index(k)] = 1
    w = m.wald_test(R, scalar=True)

    out = {
        "n_obs": int(len(df)),
        "n_proteins": int(df["uniprot"].nunique()),
        "reference_class": REF,
        "sasa_main_reference": {
            "OR": float(tab.loc["sasa_rel", "OR"]),
            "OR_lo": float(tab.loc["sasa_rel", "OR_lo"]),
            "OR_hi": float(tab.loc["sasa_rel", "OR_hi"]),
            "p": float(tab.loc["sasa_rel", "p"]),
        },
        "per_class_sasa_slopes": {
            k: {"OR": float(tab.loc[k, "OR"]), "OR_lo": float(tab.loc[k, "OR_lo"]),
                "OR_hi": float(tab.loc[k, "OR_hi"]), "p": float(tab.loc[k, "p"])}
            for k in inter
        },
        "joint_wald_chi2": round(float(w.statistic), 3),
        "joint_wald_p": round(float(w.pvalue), 4),
        "n_interaction_terms": len(inter),
    }
    json.dump(out, open(os.path.join(RES, "class_sasa_test.json"), "w"), indent=1)
    print(f"\n联合检验（{len(inter)} 个 类别×SASA 交互同时为 0）: "
          f"chi2={out['joint_wald_chi2']}  p={out['joint_wald_p']}")
    print(f"参照类 SASA OR = {out['sasa_main_reference']['OR']} "
          f"[{out['sasa_main_reference']['OR_lo']}, {out['sasa_main_reference']['OR_hi']}] "
          f"p={out['sasa_main_reference']['p']}")


if __name__ == "__main__":
    main()
