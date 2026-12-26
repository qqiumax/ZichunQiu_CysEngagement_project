"""12_dft_interaction.py — 用连续 DFT 反应性(omega)检验"8 个类别太粗"这一质疑。

只在 Michael 受体内部：omega 是类别内的连续变异，可检验
    engaged ~ sasa_rel + omega + omega:sasa_rel + thiolate_f + omega:thiolate_f
按蛋白聚类稳健 SE。若 omega 的交互项仍为零，则"粗分箱"这一解释被排除。

omega 的系数按 0.01 单位报告（omega 实际范围 0.090-0.124，跨度仅 0.034，直接按 1 单位解释会失真）。

输出：05-analysis/results/dft_interaction.json, dft_interaction_glm.csv
运行：python 05-analysis/12_dft_interaction.py
"""
import json
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")

import importlib.util
spec = importlib.util.spec_from_file_location(
    "em", os.path.join(ROOT, "05-analysis", "09_engagement_model.py"))
em = importlib.util.module_from_spec(spec)
spec.loader.exec_module(em)


def main():
    df = em.prepare()
    dft = pd.read_csv(os.path.join(DER, "warhead_dft.csv"))
    dft = dft[dft["status"] == "ok"][["code", "omega", "gap", "lumo"]]
    df = df.merge(dft, left_on="drug_code", right_on="code", how="inner")
    df = df[df["primary_class"] == "michael_acceptor"].copy()
    df["omega_c"] = (df["omega"] - df["omega"].mean()) / 0.01       # 每 0.01 omega 单位
    print(f"[data] {len(df):,} Michael-acceptor observations, "
          f"{df['uniprot'].nunique():,} proteins, {df['drug_code'].nunique()} drugs, "
          f"engaged={df['engaged'].mean()*100:.2f}%", flush=True)

    X = pd.DataFrame(index=df.index)
    X["sasa_rel"] = df["sasa_rel"].values
    X["omega_c"] = df["omega_c"].values
    X["sasa_x_omega"] = (df["sasa_rel"] * df["omega_c"]).values
    X["thiolate_f"] = df["thiolate_f"].values
    X["f_x_omega"] = (df["thiolate_f"] * df["omega_c"]).values
    X["pka_missing"] = df["pka_missing"].values
    X = sm.add_constant(X)
    groups = pd.factorize(df["uniprot"])[0]
    m = sm.GLM(df["engaged"].values, X, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": groups})
    tab = pd.DataFrame({"coef": m.params, "se": m.bse, "p": m.pvalues})
    tab["OR"] = np.exp(tab["coef"])
    tab["OR_lo"] = np.exp(tab["coef"] - 1.96 * tab["se"])
    tab["OR_hi"] = np.exp(tab["coef"] + 1.96 * tab["se"])
    tab = tab.round(4)
    tab.to_csv(os.path.join(RES, "dft_interaction_glm.csv"))
    print("\n=== DFT（omega，每 0.01 单位）交互检验 ===")
    print(tab.to_string())

    # 联合检验：两个 omega 交互项同时为 0
    params = list(tab.index)
    R = np.zeros((2, len(params)))
    R[0, params.index("sasa_x_omega")] = 1
    R[1, params.index("f_x_omega")] = 1
    w = m.wald_test(R, scalar=True)
    out = {
        "n_obs": int(len(df)),
        "n_proteins": int(df["uniprot"].nunique()),
        "n_drugs": int(df["drug_code"].nunique()),
        "omega_range": [round(float(df['omega'].min()), 4), round(float(df['omega'].max()), 4)],
        "sasa_rel": {k: float(tab.loc["sasa_rel", k]) for k in ("OR", "OR_lo", "OR_hi", "p")},
        "omega_main": {k: float(tab.loc["omega_c", k]) for k in ("OR", "OR_lo", "OR_hi", "p")},
        "sasa_x_omega": {k: float(tab.loc["sasa_x_omega", k]) for k in ("OR", "OR_lo", "OR_hi", "p")},
        "f_x_omega": {k: float(tab.loc["f_x_omega", k]) for k in ("OR", "OR_lo", "OR_hi", "p")},
        "joint_wald_chi2": round(float(w.statistic), 3),
        "joint_wald_p": round(float(w.pvalue), 4),
    }
    json.dump(out, open(os.path.join(RES, "dft_interaction.json"), "w"), indent=1)
    print(f"\n联合检验（两个 omega 交互项同时为 0）: chi2={out['joint_wald_chi2']}  "
          f"p={out['joint_wald_p']}")


if __name__ == "__main__":
    main()
