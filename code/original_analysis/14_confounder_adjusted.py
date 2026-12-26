"""14_confounder_adjusted.py — 补两件事（S5 收口）：
  (1) 把丰度/可检测性混杂真正放进模型，重跑三条交互检验与三档嵌套模型
  (2) 给衰减校正后的上界（因变量可靠性 rho=0.348）

混杂代理（全部来自本数据集内部，避免外部依赖）：
  log_spec        : 该 (位点,药物) 观测的总谱数 -> 肽段可检测性
  log_prot_spec   : 该蛋白跨全部药物的总谱数    -> 蛋白丰度×可检测性
  log_n_cys       : 该蛋白被定量到的 Cys 数     -> 蛋白大小/位点密度
  pka_missing     : pKa 是否缺失
  drug_global     : 该药跨蛋白平均 engagement（训练折内计算，防泄漏）

两个子集：
  full     : 全部结构化观测
  reliable : n_rep>=2 且 cv<=50%（测量更可信，用于看衰减）

输出：05-analysis/results/confounder_adjusted.json, confounder_adjusted.csv
运行：python 05-analysis/14_confounder_adjusted.py
"""
import importlib.util
import json
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")

spec = importlib.util.spec_from_file_location(
    "em", os.path.join(ROOT, "05-analysis", "09_engagement_model.py"))
em = importlib.util.module_from_spec(spec)
spec.loader.exec_module(em)
an = em.an

RHO = 0.348          # 同药跨重复位点排序 Kendall tau（noise_ceiling.json）
REF = "michael_acceptor"


def build():
    df = em.prepare()
    rel = pd.read_csv(os.path.join(DER, "tian_reliability.csv"))
    df = df.merge(rel[["site_id", "drug_code", "n_rep", "cv", "spec"]],
                  on=["site_id", "drug_code"], how="left")
    # 混杂代理
    df["log_spec"] = np.log1p(df["spec"].fillna(0))
    prot_spec = df.groupby("uniprot")["spec"].transform("sum")
    df["log_prot_spec"] = np.log1p(prot_spec.fillna(0))
    df["log_n_cys"] = np.log1p(df.groupby("uniprot")["site_id"].transform("nunique"))
    df, dummies, inter = em.add_interactions(df)
    df = pd.concat([df.reset_index(drop=True), dummies.reset_index(drop=True),
                    inter.reset_index(drop=True)], axis=1).reset_index(drop=True)
    return df, list(dummies.columns), list(inter.columns)


CONF = ["log_spec", "log_prot_spec", "log_n_cys", "pka_missing"]


def glm_fit(df, extra):
    X = df[CONF + extra].astype(float)
    X["pka_filled"] = df["pka_filled"].values
    X = sm.add_constant(X)
    g = pd.factorize(df["uniprot"])[0]
    m = sm.GLM(df["engaged"].values, X, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": g})
    tab = pd.DataFrame({"coef": m.params, "se": m.bse, "p": m.pvalues})
    tab["OR"] = np.exp(tab["coef"])
    tab["OR_lo"] = np.exp(tab["coef"] - 1.96 * tab["se"])
    tab["OR_hi"] = np.exp(tab["coef"] + 1.96 * tab["se"])
    return m, tab.round(4)


def class_sasa_test(df, cls_cols):
    extra = ["sasa_rel", "thiolate_f"]
    for c in cls_cols:
        base = c.replace("cls_", "")
        if base == REF:
            continue
        extra += [c, c + "_x_sasa"]
    m, tab = glm_fit(df, extra)
    inter = [i for i in tab.index if i.endswith("_x_sasa")]
    R = np.zeros((len(inter), len(tab.index)))
    for i, k in enumerate(inter):
        R[i, list(tab.index).index(k)] = 1
    w = m.wald_test(R, scalar=True)
    return {
        "sasa_rel": {k: float(tab.loc["sasa_rel", k]) for k in ("OR", "OR_lo", "OR_hi", "p")},
        "per_class_sasa_slopes": {
            k: {"OR": float(tab.loc[k, "OR"]), "OR_lo": float(tab.loc[k, "OR_lo"]),
                "OR_hi": float(tab.loc[k, "OR_hi"]), "p": float(tab.loc[k, "p"])}
            for k in inter
        },
        "joint_chi2": round(float(w.statistic), 3),
        "joint_p": round(float(w.pvalue), 4),
        "n_interaction_terms": len(inter),
    }


def hsab_test(df):
    d = df.copy()
    d["f_x_soft"] = d["thiolate_f"].values * d["soft_warhead"].values
    m, tab = glm_fit(d, ["soft_warhead", "thiolate_f", "sasa_rel", "f_x_soft"])
    return {k: {kk: float(tab.loc[k, kk]) for kk in ("OR", "OR_lo", "OR_hi", "p")}
            for k in ["sasa_rel", "thiolate_f", "soft_warhead", "f_x_soft"]}


def nested_auc(df, cls_cols, inter_cols):
    M1 = em.SITE + ["pka_filled"] + CONF
    M2 = M1 + cls_cols + ["drug_global"]
    M3 = M2 + inter_cols
    groups = df["uniprot"].values
    y = df["engaged"].values
    gkf = GroupKFold(n_splits=5)
    out = {}
    oofs = {}
    for name, feats in [("M1", M1), ("M2", M2), ("M3", M3)]:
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
        oofs[name] = oof
        out[name] = {"auc": round(float(roc_auc_score(y, oof)), 5),
                     "auprc": round(float(average_precision_score(y, oof)), 5)}
    out["delta_M2_M1_pp"] = round((out["M2"]["auc"] - out["M1"]["auc"]) * 100, 2)
    out["delta_M3_M2_pp"] = round((out["M3"]["auc"] - out["M2"]["auc"]) * 100, 2)
    return out


def main():
    df, cls_cols, inter_cols = build()
    full = df.copy()
    rel = df[(df["n_rep"] >= 2) & (df["cv"] <= 50)].copy()
    print(f"[full] {len(full):,} rows, engaged={full['engaged'].mean()*100:.2f}%", flush=True)
    print(f"[reliable] {len(rel):,} rows, engaged={rel['engaged'].mean()*100:.2f}%", flush=True)

    res = {"rho_reliability": RHO, "confounders": CONF,
           "full_n": int(len(full)), "reliable_n": int(len(rel))}
    for tag, d in [("full", full), ("reliable", rel)]:
        print(f"\n=== {tag} ===", flush=True)
        cs = class_sasa_test(d, cls_cols)
        hs = hsab_test(d)
        na = nested_auc(d, cls_cols, inter_cols)
        res[tag] = {"class_sasa": cs, "hsab": hs, "nested_auc": na}
        print(f"  SASA OR = {cs['sasa_rel']['OR']} [{cs['sasa_rel']['OR_lo']}, {cs['sasa_rel']['OR_hi']}] "
              f"p={cs['sasa_rel']['p']}")
        print(f"  class x SASA joint: chi2={cs['joint_chi2']} p={cs['joint_p']}")
        print(f"  HSAB term: OR {hs['f_x_soft']['OR']} [{hs['f_x_soft']['OR_lo']}, {hs['f_x_soft']['OR_hi']}] "
              f"p={hs['f_x_soft']['p']}")
        print(f"  AUC M1/M2/M3 = {na['M1']['auc']}/{na['M2']['auc']}/{na['M3']['auc']}  "
              f"dM2-M1={na['delta_M2_M1_pp']}pp dM3-M2={na['delta_M3_M2_pp']}pp")

    # ---- 衰减校正（近似：假设经典测量误差，系数与 SE 同比例放大 1/rho）----
    hs = res["full"]["hsab"]["f_x_soft"]
    coef = np.log(hs["OR"])
    lo, hi = np.log(hs["OR_lo"]), np.log(hs["OR_hi"])
    corrected = {
        "note": "近似：经典衰减校正，coef与CI同比例乘以 1/rho；rho 取同药跨重复排序一致性（tau=0.348）",
        "observed_OR": hs["OR"], "observed_CI": [hs["OR_lo"], hs["OR_hi"]],
        "rho": RHO,
        "corrected_OR": round(float(np.exp(coef / RHO)), 4),
        "corrected_CI": [round(float(np.exp(lo / RHO)), 4), round(float(np.exp(hi / RHO)), 4)],
    }
    res["attenuation_corrected_HSAB"] = corrected

    json.dump(res, open(os.path.join(RES, "confounder_adjusted.json"), "w"), indent=1)
    pd.DataFrame([
        {"subset": "full", "SASA_OR": res["full"]["class_sasa"]["sasa_rel"]["OR"],
         "class_x_sasa_p": res["full"]["class_sasa"]["joint_p"],
         "HSAB_OR": res["full"]["hsab"]["f_x_soft"]["OR"],
         "dAUC_M3_M2_pp": res["full"]["nested_auc"]["delta_M3_M2_pp"]},
        {"subset": "reliable", "SASA_OR": res["reliable"]["class_sasa"]["sasa_rel"]["OR"],
         "class_x_sasa_p": res["reliable"]["class_sasa"]["joint_p"],
         "HSAB_OR": res["reliable"]["hsab"]["f_x_soft"]["OR"],
         "dAUC_M3_M2_pp": res["reliable"]["nested_auc"]["delta_M3_M2_pp"]},
    ]).to_csv(os.path.join(RES, "confounder_adjusted.csv"), index=False)

    print("\n===== 衰减校正（HSAB 项）=====")
    for k, v in corrected.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
