"""18_rizio_filter.py — 采用 Riziotis et al. 2026 的"距离-理想肽"稳健性滤波，重跑分解。

Riziotis 的方法（Determinants of cysteine coverage by chemoproteomics, bioRxiv 2026）：
  把每个观测映射到"理想肽"= 最大强度、最大数据完整度 DC、最小 CV；三指标归一化后取
  欧氏距离；用两成分高斯混合的**交点**作阈值，保留稳健检测的观测。
  优于传统硬阈值（intensity>=100, DC>=0.75, CV<=0.4）。

我们用可得的等价指标：
  intensity 代理 : log1p(Total spectrum count)
  DC 代理        : n_rep / 该观测所属药物的最大重复数
  CV             : Ratio SD / Ratio average（已有）

然后用同一套四层分解（仅探测量 / +结构 / +弹头 / +交互）在滤波后的子集上重跑，
检验"结构零增量"这一结论是否稳健。

输出：05-analysis/results/rizio_filtered.json, rizio_filtered.csv
运行：python 05-analysis/18_rizio_filter.py
"""
import importlib.util
import json
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")

spec = importlib.util.spec_from_file_location(
    "dec", os.path.join(ROOT, "05-analysis", "16_decomposition_auc.py"))
dec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dec)
em = dec.em


def build_metrics():
    """直接用 16 的 build()，保证混杂列与 one-hot/交互列都在。"""
    df, cls_cols, inter_cols = dec.build()
    rel = pd.read_csv(os.path.join(DER, "tian_reliability.csv"))
    df = df.drop(columns=[c for c in ("n_rep", "cv", "spec") if c in df.columns], errors="ignore")
    df = df.merge(rel[["site_id", "drug_code", "n_rep", "cv", "spec"]],
                  on=["site_id", "drug_code"], how="left")
    # 归一化三指标
    inten = np.log1p(df["spec"].fillna(0))
    dc = df["n_rep"].fillna(1) / df.groupby("drug_code")["n_rep"].transform("max").fillna(1)
    cv = df["cv"].fillna(df["cv"].median())

    def nz(s, invert=False):
        s = (s - s.min()) / (s.max() - s.min() + 1e-12)
        return 1 - s if invert else s

    df["m_int"] = nz(inten)
    df["m_dc"] = nz(dc)
    df["m_cv"] = nz(cv, invert=True)          # CV 越小越好
    ideal = np.array([1.0, 1.0, 1.0])
    df["dist"] = np.sqrt(((df[["m_int", "m_dc", "m_cv"]].values - ideal) ** 2).sum(axis=1))
    return df, cls_cols, inter_cols


def gmm_cut(dist):
    """两成分 GMM，取**两峰之间**的交点作阈值（与 Riziotis 一致）。

    注意：不能在全域上找 |p1-p2| 的最小值——两个高斯在远端尾部都趋近 0，
    会在 0.01 附近产生假交点（早期版本就踩了这个坑，只保留 1 条观测）。
    """
    x = np.asarray(dist).reshape(-1, 1)
    gm = GaussianMixture(n_components=2, random_state=20261121).fit(x)
    means = gm.means_.ravel()
    sds = np.sqrt(gm.covariances_.ravel())
    w = gm.weights_.ravel()
    order = np.argsort(means)
    m1, s1, w1 = means[order[0]], sds[order[0]], w[order[0]]
    m2, s2, w2 = means[order[1]], sds[order[1]], w[order[1]]
    xs = np.linspace(m1, m2, 4000)                 # 只在两峰之间找
    p1 = w1 * np.exp(-0.5 * ((xs - m1) / s1) ** 2) / (s1 * np.sqrt(2 * np.pi))
    p2 = w2 * np.exp(-0.5 * ((xs - m2) / s2) ** 2) / (s2 * np.sqrt(2 * np.pi))
    i = int(np.argmin(np.abs(p1 - p2)))
    return float(xs[i]), (float(m1), float(m2))


def main():
    df, cls_cols, inter_cols = build_metrics()
    cut, means = gmm_cut(df["dist"].values)
    keep = df["dist"] <= cut
    print(f"[riziotis-filter] total={len(df):,}  cutoff={cut:.4f}  "
          f"kept={int(keep.sum()):,} ({100*keep.mean():.1f}%)  "
          f"gmm means={tuple(round(m,3) for m in means)}", flush=True)
    print(f"[riziotis-filter] 阳性率: 全量 {df['engaged'].mean()*100:.2f}%  "
          f"滤波后 {df.loc[keep,'engaged'].mean()*100:.2f}%", flush=True)

    sub = df[keep].copy()
    groups = sub["uniprot"].values
    y = sub["engaged"].values
    G = em.SITE + ["pka_filled"]
    CONF = dec.CONF
    models = {"C": CONF, "C+G": CONF + G,
              "C+G+R": CONF + G + cls_cols + ["drug_global"],
              "C+G+R+I": CONF + G + cls_cols + ["drug_global"] + inter_cols}
    oofs, base = {}, {}
    for name, feats in models.items():
        oofs[name] = dec.oof_auc(sub, feats, groups)
        base[name] = {"auc": round(float(dec.roc_auc_score(y, oofs[name])), 5),
                      "auprc": round(float(dec.average_precision_score(y, oofs[name])), 5)}
        print(f"  {name:9s} AUC={base[name]['auc']:.4f}  AUPRC={base[name]['auprc']:.4f}",
              flush=True)

    d = lambda a, b: round((base[a]["auc"] - base[b]["auc"]) * 100, 2)
    out = {
        "method": "Riziotis et al. 2026 distance-to-ideal-peptide filter, 2-component GMM cut",
        "cutoff": round(cut, 4),
        "gmm_component_means": [round(m, 4) for m in means],
        "n_total": int(len(df)), "n_kept": int(keep.sum()),
        "kept_fraction": round(float(keep.mean()), 4),
        "engaged_rate_full": round(float(df["engaged"].mean()), 4),
        "engaged_rate_kept": round(float(sub["engaged"].mean()), 4),
        "models": base,
        "delta_pp": {"C_to_CG": d("C+G", "C"),
                     "CG_to_CGR": d("C+G+R", "C+G"),
                     "CGR_to_CGRI": d("C+G+R+I", "C+G+R")},
    }
    json.dump(out, open(os.path.join(RES, "rizio_filtered.json"), "w"), indent=1)
    pd.DataFrame([{"model": k, **v} for k, v in base.items()]).to_csv(
        os.path.join(RES, "rizio_filtered.csv"), index=False)

    print("\n===== 用 Riziotis 滤波后的四层分解 =====")
    for k, v in out["models"].items():
        print(f"  {k:9s} AUC {v['auc']}")
    print(f"  ΔC->C+G  : {out['delta_pp']['C_to_CG']}pp   （对照：全量为 +0.05pp）")
    print(f"  ΔCG->CGR : {out['delta_pp']['CG_to_CGR']}pp")
    print(f"  ΔCGR->CGRI: {out['delta_pp']['CGR_to_CGRI']}pp")


if __name__ == "__main__":
    main()
