"""06_kendall_w_fixed.py — 跨弹头位点排序一致性的正确算法。

05_analyze.py 里的版本有偏：它对每个药物各自在有缺失的矩阵上排名（na_option='keep'），
各药排名的位点集合不同，W 会被系统性低估。正确做法是取**完整子矩阵**：
只保留在该蛋白内被全部所选药物同时定量到的位点，再算 Kendall W。

同时报两个版本以便对照：
  W_complete : 完整子矩阵（主报）
  W_pairwise : 所有位点对上的平均两两 Kendall tau（对缺失更宽容，作敏感性）

输出：05-analysis/results/kendall_w_fixed.csv
运行：python 05-analysis/06_kendall_w_fixed.py
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")
os.makedirs(RES, exist_ok=True)


def kendall_w(mat):
    """mat: sites x raters（无缺失）。返回 W。"""
    n, m = mat.shape
    if n < 3 or m < 2:
        return np.nan
    R = np.apply_along_axis(lambda col: pd.Series(col).rank().values, 0, mat)
    sums = R.sum(axis=1)
    S = float(np.sum((sums - sums.mean()) ** 2))
    return 12 * S / (m ** 2 * (n ** 3 - n))


def main():
    long = pd.read_csv(os.path.join(DER, "tian_site_drug_long.csv.gz"))
    feat = pd.read_csv(os.path.join(DER, "cys_structural_features.csv")) \
        .drop_duplicates(["uniprot", "resnum"])[["uniprot", "resnum"]]
    df = long.merge(feat, on=["uniprot", "resnum"], how="inner")   # 只要有位点结构的

    rows = []
    for prot, g in df.groupby("uniprot", sort=False):
        piv = g.pivot_table(index="site_id", columns="drug_code", values="ratio")
        # 完整子矩阵：只保留"所有药物都定量到"的位点；药物取该蛋白内覆盖最多的前 8 个
        keep_drugs = piv.notna().sum(axis=0).sort_values(ascending=False).head(8).index
        sub = piv[keep_drugs].dropna(axis=0, how="any")
        n_sites, n_drugs = sub.shape
        if n_sites >= 3 and n_drugs >= 2:
            rows.append({"uniprot": prot, "n_sites": n_sites, "n_drugs": n_drugs,
                         "W_complete": kendall_w(sub.values)})
        # 两两 tau（敏感性）
        taus = []
        cols = [c for c in piv.columns if piv[c].notna().sum() >= 3]
        for i in range(len(cols)):
            for j in range(i + 1, len(cols)):
                pair = piv[[cols[i], cols[j]]].dropna()
                if len(pair) >= 3:
                    t = kendalltau(pair.iloc[:, 0], pair.iloc[:, 1]).statistic
                    if np.isfinite(t):
                        taus.append(t)
        if taus and (n_sites >= 3 and n_drugs >= 2):
            rows[-1]["mean_pairwise_tau"] = float(np.mean(taus))
            rows[-1]["n_pairs"] = len(taus)

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RES, "kendall_w_fixed.csv"), index=False)
    print(f"[W] {len(out)} proteins with complete submatrix >=3 sites x >=2 drugs")
    if len(out):
        print(f"  W_complete: median={out.W_complete.median():.3f}  "
              f"q25={out.W_complete.quantile(.25):.3f}  q75={out.W_complete.quantile(.75):.3f}")
        print(f"  判据 F3 (W>0.7): {(out.W_complete>0.7).mean()*100:.1f}% 的蛋白超过阈值")
        print(f"  实际定义域: median sites={out.n_sites.median():.0f}, median drugs={out.n_drugs.median():.0f}")
    if "mean_pairwise_tau" in out:
        print(f"  mean pairwise Kendall tau (sensitivity): "
              f"median={out.mean_pairwise_tau.median():.3f}")


if __name__ == "__main__":
    main()
