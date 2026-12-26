"""07_noise_ceiling.py — 噪声天花板：同药跨重复的位点排序一致性 vs 跨药的排序一致性。

为什么必须做：
  05_analyze 发现跨药位点排序一致性很低（Kendall W 中位 0.263，两两 tau 中位 0.122）。
  但"跨药不一致"可能是真信号，也可能只是测量噪声。判断办法是拿**同一实验内部的重复**
  当噪声基线：如果同药重复间的 tau 也接近 0.12，那跨药差异就没超出噪声。

数据：MOESM5（in cellulo，5 个药，最多 6 重复）。`All ratio` 列是 "|r1|r2|..." 的逐重复值。
  - within-drug : 同 (蛋白, 药) 内，跨重复的位点排序 tau（噪声天花板）
  - across-drug : 同 (蛋白) 内，跨药的位点排序 tau（把各重复先取均值）
  两者在同一批蛋白、同一批位点上算，才可比。

输出：05-analysis/results/noise_ceiling.json / noise_ceiling_per_protein.csv
运行：python 05-analysis/07_noise_ceiling.py
"""
import json
import os
from itertools import combinations

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import kendalltau

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RAW = os.path.join(ROOT, "04-data", "raw", "tian2025")
RES = os.path.join(ROOT, "05-analysis", "results")
os.makedirs(RES, exist_ok=True)
MOESM5 = os.path.join(RAW, "41467_2025_60068_MOESM5_ESM.xlsx")
SHEETS = ["Parthenolide", "Natamycin", "Etacrynic acid", "Dimethyl fumarate", "Thiram"]


def parse_vec(s):
    """'|20.0|20.0' -> [20.0, 20.0]；NA/空 -> []"""
    if s is None:
        return []
    out = []
    for x in str(s).split("|"):
        x = x.strip()
        if not x or x.upper() == "NA":
            continue
        try:
            out.append(float(x))
        except ValueError:
            pass
    return out


def load():
    wb = openpyxl.load_workbook(MOESM5, read_only=True, data_only=True)
    records = []
    for sh in SHEETS:
        if sh not in wb.sheetnames:
            continue
        ws = wb[sh]
        rows = ws.iter_rows(values_only=True)
        hdr = list(next(rows))
        i_prot, i_site, i_ratio = hdr.index("Leading AC"), hdr.index("Site"), hdr.index("All ratio")
        for r in rows:
            prot, site = r[i_prot], r[i_site]
            vals = parse_vec(r[i_ratio])
            if not prot or not vals:
                continue
            records.append({"drug": sh, "uniprot": prot, "site": int(site),
                            "ratio": float(np.mean(vals)), "vals": vals})
    wb.close()
    return pd.DataFrame(records)


def mean_pair_tau(cols):
    """cols: list of arrays（同长度，无缺失）。返回平均两两 tau。"""
    taus = []
    for a, b in combinations(range(len(cols)), 2):
        t = kendalltau(cols[a], cols[b]).statistic
        if np.isfinite(t):
            taus.append(t)
    return float(np.mean(taus)) if taus else np.nan


def main():
    df = load()
    print(f"[data] {len(df):,} site-drug rows, drugs={df.drug.nunique()}, "
          f"proteins={df.uniprot.nunique()}", flush=True)

    per_prot = []
    for prot, g in df.groupby("uniprot", sort=False):
        # ---- 噪声天花板：同药内跨重复 ----
        within = []
        for drug, gd in g.groupby("drug"):
            gd = gd[gd["vals"].map(len) >= 2]
            if len(gd) < 3:
                continue
            nrep = min(gd["vals"].map(len).min(), 6)
            mat = np.array([v[:nrep] for v in gd["vals"]])
            t = mean_pair_tau([mat[:, j] for j in range(nrep)])
            if np.isfinite(t):
                within.append(t)
        # ---- 跨药 tau（各药先取重复均值）----
        piv = g.pivot_table(index="site", columns="drug", values="ratio")
        across = []
        cols = [c for c in piv.columns if piv[c].notna().sum() >= 3]
        for a, b in combinations(range(len(cols)), 2):
            pair = piv[[cols[a], cols[b]]].dropna()
            if len(pair) >= 3:
                t = kendalltau(pair.iloc[:, 0], pair.iloc[:, 1]).statistic
                if np.isfinite(t):
                    across.append(t)
        if within and across:
            per_prot.append({"uniprot": prot,
                             "within_drug_tau": float(np.mean(within)),
                             "across_drug_tau": float(np.mean(across)),
                             "n_drugs": len(cols),
                             "n_sites": len(piv)})

    pc = pd.DataFrame(per_prot)
    pc.to_csv(os.path.join(RES, "noise_ceiling_per_protein.csv"), index=False)
    w, a = pc["within_drug_tau"], pc["across_drug_tau"]
    out = {
        "n_proteins": int(len(pc)),
        "within_drug_tau_median": round(float(w.median()), 4),
        "within_drug_tau_q25": round(float(w.quantile(.25)), 4),
        "within_drug_tau_q75": round(float(w.quantile(.75)), 4),
        "across_drug_tau_median": round(float(a.median()), 4),
        "across_drug_tau_q25": round(float(a.quantile(.25)), 4),
        "across_drug_tau_q75": round(float(a.quantile(.75)), 4),
        "ratio_across_over_within": round(float(a.median() / w.median()), 4) if w.median() else None,
        "data_source": "MOESM5 (in cellulo, up to 6 replicates, 5 drugs)",
    }
    json.dump(out, open(os.path.join(RES, "noise_ceiling.json"), "w"), indent=1)
    print("\n===== NOISE CEILING =====")
    for k, v in out.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
