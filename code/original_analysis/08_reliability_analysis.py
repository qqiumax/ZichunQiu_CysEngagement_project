"""08_reliability_analysis.py — 误差感知重跑：只在高可靠位点观测上做 G vs G+R 主检验。

动机（见 results/noise_ceiling.json）：
  同药跨重复的位点排序 tau 中位仅 0.348 -> 因变量可靠性低，会把真实 ΔTop-1 压扁。
  因此按可测量的重复统计量筛观测，再重跑主检验：
    保留条件：Repeat counts >= 2 且 CV <= cv_max 且 Total spectrum count >= spec_min

第一步把 MOESM3 的 54 个单药明细表（1a..10j）里的 CV / 重复数 / 谱数抽出来缓存。
第二步用筛过的观测重建 L3 格并重跑（模型代码从 05_analyze.py 复用）。

输出：04-data/derived/tian_reliability.csv
      05-analysis/results/summary_reliable.json
运行：python 05-analysis/08_reliability_analysis.py [--cv-max 50] [--spec-min 2]
"""
import argparse
import importlib.util
import json
import os
import re

import numpy as np
import openpyxl
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RAW = os.path.join(ROOT, "04-data", "raw", "tian2025")
DER = os.path.join(ROOT, "04-data", "derived")
RES = os.path.join(ROOT, "05-analysis", "results")
MOESM3 = os.path.join(RAW, "41467_2025_60068_MOESM3_ESM.xlsx")
CODE_RE = re.compile(r"^\d+[a-z]$")

# 复用 05 里的建模/评估函数（文件名以数字开头，用 importlib 载入）
spec = importlib.util.spec_from_file_location(
    "an", os.path.join(ROOT, "05-analysis", "05_analyze.py"))
an = importlib.util.module_from_spec(spec)
spec.loader.exec_module(an)


def _parse_vec(s):
    out = []
    if s is None:
        return out
    for x in str(s).split("|"):
        x = x.strip()
        if not x or x.upper() == "NA":
            continue
        try:
            out.append(float(x))
        except ValueError:
            pass
    return out


def build_reliability():
    """从 MOESM3 的逐药明细表抽可靠性统计量。

    这些表没有 CV / Repeat counts 列，但有 All ratio（逐重复值）、Ratio average、Ratio SD、
    Total spectrum count，所以：
        n_rep = 可解析的重复比值个数
        cv    = Ratio SD / Ratio average * 100
    """
    cache = os.path.join(DER, "tian_reliability.csv")
    if os.path.exists(cache):
        print(f"[rel] cached -> {cache}")
        return pd.read_csv(cache)
    wb = openpyxl.load_workbook(MOESM3, read_only=True, data_only=True)
    sheets = [s for s in wb.sheetnames if CODE_RE.match(s)]
    print(f"[rel] {len(sheets)} per-drug sheets", flush=True)
    rows = []
    for sh in sheets:
        ws = wb[sh]
        it = ws.iter_rows(values_only=True)
        hdr = list(next(it))
        need = ["Identifier", "All ratio", "Ratio average", "Ratio SD", "Total spectrum count"]
        if not all(k in hdr for k in need):
            continue
        i_id, i_all = hdr.index("Identifier"), hdr.index("All ratio")
        i_avg, i_sd = hdr.index("Ratio average"), hdr.index("Ratio SD")
        i_spec = hdr.index("Total spectrum count")
        for r in it:
            ident = r[i_id]
            if not ident:
                continue
            reps = _parse_vec(r[i_all])
            try:
                avg = float(r[i_avg])
            except (TypeError, ValueError):
                avg = np.nan
            try:
                sd = float(r[i_sd])
            except (TypeError, ValueError):
                sd = np.nan
            try:
                spec = float(r[i_spec])
            except (TypeError, ValueError):
                spec = np.nan
            cv = (sd / avg * 100) if (np.isfinite(avg) and avg > 0 and np.isfinite(sd)) else np.nan
            rows.append({"site_id": ident, "drug_code": sh,
                         "n_rep": len(reps), "cv": cv, "spec": spec,
                         "ratio_avg": avg, "ratio_sd": sd})
    wb.close()
    rel = pd.DataFrame(rows)
    rel.to_csv(cache, index=False)
    print(f"[rel] {len(rel):,} rows -> {cache}  "
          f"(n_rep median={rel['n_rep'].median():.0f}, cv median={rel['cv'].median():.1f})")
    return rel


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cv-max", type=float, default=50.0)
    ap.add_argument("--spec-min", type=float, default=2.0)
    ap.add_argument("--min-rep", type=float, default=2.0)
    ap.add_argument("--reps", type=int, default=200)
    a = ap.parse_args()

    rel = build_reliability()
    df = an.load()
    df = df.merge(rel, on=["site_id", "drug_code"], how="left")
    n0 = len(df)
    ok = ((df["n_rep"] >= a.min_rep) & (df["cv"] <= a.cv_max) &
          (df["spec"] >= a.spec_min) & df["cv"].notna())
    print(f"[filter] keep {ok.sum():,}/{n0:,} ({100*ok.mean():.1f}%) "
          f"cv<={a.cv_max} n_rep>={a.min_rep} spec>={a.spec_min}")
    dff = df[ok].copy()

    cells, keys = an.build_cells(dff, min_struct=2)
    print(f"[cells-reliable] {cells['cell'].nunique():,} cells, "
          f"{cells['uniprot'].nunique():,} proteins, {len(cells):,} rows", flush=True)
    if cells["cell"].nunique() < 200:
        print("[warn] too few cells; 放宽阈值再试")

    classes = sorted(cells["primary_class"].unique())
    cells, drug_cols = an.add_drug_features(cells, classes)
    cells["k_sites"] = cells.groupby("cell")["site_id"].transform("size")
    g_feats = [c + "_z" for c in an.SITE_FEATS] + ["k_sites"]
    gr_feats = g_feats + drug_cols

    from sklearn.model_selection import GroupKFold
    gkf = GroupKFold(n_splits=5)
    p_g = np.full(len(cells), np.nan)
    p_gr = np.full(len(cells), np.nan)
    for tr, te in gkf.split(cells, groups=cells["uniprot"].values):
        trd, ted = cells.iloc[tr], cells.iloc[te]
        p_g[te] = an.fit_predict(trd, ted, g_feats, an.SEED)
        p_gr[te] = an.fit_predict(trd, ted, gr_feats, an.SEED)
    cells["pred_G"], cells["pred_GR"] = p_g, p_gr

    per_cell = []
    for cid, g in cells.groupby("cell", sort=False):
        t1g, ndg = an.top1_and_ndcg(g, "pred_G")
        t1r, ndr = an.top1_and_ndcg(g, "pred_GR")
        per_cell.append({"cell": cid, "uniprot": g["uniprot"].iloc[0], "k": len(g),
                         "top1_G": t1g, "top1_GR": t1r,
                         "ndcg_G": ndg, "ndcg_GR": ndr})
    pc = pd.DataFrame(per_cell)
    pc.to_csv(os.path.join(RES, "per_cell_reliable.csv"), index=False)

    d = (pc["top1_GR"] - pc["top1_G"]).values
    rng = np.random.default_rng(an.SEED)
    pidx = {p: np.where(pc["uniprot"].values == p)[0] for p in pc["uniprot"].unique()}
    plist = list(pidx)
    boots = np.array([d[np.concatenate([pidx[p] for p in rng.choice(plist, len(plist), True)])].mean()
                      for _ in range(a.reps)])

    out = {
        "filter": {"cv_max": a.cv_max, "min_rep": a.min_rep, "spec_min": a.spec_min},
        "n_cells": int(len(pc)),
        "n_proteins": int(pc["uniprot"].nunique()),
        "n_rows": int(len(cells)),
        "top1_G": round(float(pc["top1_G"].mean()), 4),
        "top1_GR": round(float(pc["top1_GR"].mean()), 4),
        "chance": round(float((1 / pc["k"]).mean()), 4),
        "delta_top1_pp": round(float(d.mean()) * 100, 2),
        "delta_top1_ci95_pp": [round(float(np.percentile(boots, 2.5)) * 100, 2),
                               round(float(np.percentile(boots, 97.5)) * 100, 2)],
        "delta_ndcg": round(float((pc["ndcg_GR"] - pc["ndcg_G"]).mean()), 4),
        "seed": an.SEED,
    }
    json.dump(out, open(os.path.join(RES, "summary_reliable.json"), "w"), indent=1)
    print("\n===== RELIABLE-SUBSET RESULT =====")
    for k, v in out.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
