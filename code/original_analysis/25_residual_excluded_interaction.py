"""25_residual_excluded_interaction.py — 交互联合检验的稳健版。

背景（评审 R1-m1 / R2-m3 / R3-M1 与后续诊断）：
  类别变量里有两个残余组，其性质不是"弹头机制"：
    - unresolved: 2 个化合物（源表中条码损坏，无法解析）
    - none:       4 个化合物（无可识别亲电基团）
  把它们放进 类别×SASA 的联合检验会主导统计量：仅 unresolved 一项就给出
  OR=0.616, t=-4.75（df=53），把联合 χ² 抬到 327.9，从而产生"存在类别依赖斜率"
  的假象。本脚本给出排除残余组后的联合检验，并同时报告蛋白聚类与化合物聚类
  两种口径，以及按簇数取的小样本自由度 F(k, G-1)。

输出：05-analysis/results/residual_excluded_interaction.json
运行：python 05-analysis/25_residual_excluded_interaction.py
"""
import importlib.util
import json
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")

spec = importlib.util.spec_from_file_location(
    "dec", os.path.join(ROOT, "05-analysis", "16_decomposition_auc.py"))
dec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dec)

REF = "michael_acceptor"
RESIDUAL = {"unresolved", "none"}


def design(df, cls_cols, drop):
    keep = [c for c in cls_cols if c.replace("cls_", "") not in drop]
    X = pd.DataFrame(index=df.index)
    X["sasa_rel"] = df["sasa_rel"].values
    X["thiolate_f"] = df["thiolate_f"].values
    X["pka_missing"] = df["pka_missing"].values
    for c in keep:
        b = c.replace("cls_", "")
        if b == REF:
            continue
        X[c] = df[c].values
        X[c + "_x_sasa"] = df[c].values * df["sasa_rel"].values
    return sm.add_constant(X)


def joint(X, y, groups, df_resid):
    m = sm.GLM(y, X, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": groups})
    idx = [i for i, c in enumerate(X.columns) if c.endswith("_x_sasa")]
    b = np.asarray(m.params)[idx]
    V = np.asarray(m.cov_params())[np.ix_(idx, idx)]
    wald = float(b @ np.linalg.pinv(V) @ b)
    k = len(idx)
    F = wald / k
    return {
        "n_terms": k,
        "wald": round(wald, 2),
        f"F_{k}_{df_resid}": round(F, 2),
        "p": round(float(1 - stats.f.cdf(F, k, df_resid)), 3),
    }


def main():
    df, cls_cols, _ = dec.build()
    df = df.reset_index(drop=True)
    y = df["engaged"].values
    g_cmp = pd.factorize(df["drug_code"])[0]
    g_prot = pd.factorize(df["uniprot"])[0]
    G = df["drug_code"].nunique()

    out = {"n_rows": int(len(df)), "n_compounds": int(G), "df_resid": G - 1, "tests": {}}
    for label, drop in [("all_groups", set()), ("drop_unresolved", {"unresolved"}),
                        ("drop_residuals", RESIDUAL)]:
        X = design(df, cls_cols, drop)
        out["tests"][label] = {
            "dropped": sorted(drop),
            "compound_clustered": joint(X, y, g_cmp, G - 1),
            "protein_clustered": joint(X, y, g_prot, G - 1),
        }
        c = out["tests"][label]["compound_clustered"]
        p = out["tests"][label]["protein_clustered"]
        print(f"{label:16s} 交互项={c['n_terms']:2d}  "
              f"化合物聚类 F={c[f'F_{c['n_terms']}_{G-1}']:5.2f} p={c['p']:.3f} | "
              f"蛋白聚类 F={p[f'F_{p['n_terms']}_{G-1}']:5.2f} p={p['p']:.3f}")

    out["note"] = ("unresolved 仅 2 个化合物且源表条码损坏，none 无亲电基团；"
                   "两者不是弹头机制类，纳入联合检验会单独主导统计量")
    json.dump(out, open(os.path.join(RES, "residual_excluded_interaction.json"), "w"),
              indent=1, ensure_ascii=False)
    print("-> results/residual_excluded_interaction.json")


if __name__ == "__main__":
    main()
