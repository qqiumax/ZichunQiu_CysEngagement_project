"""26_unified_metric.py — 三个层级统一用 AUC，并补基准与严格子集复现。

审稿意见（单审稿人主要问题 1、2、3）：
  1. 原文三个层级分别用 全局AUC / 蛋白内AUC / 格内top-1，基线与分母都不同，
     "反转"可能只是指标差异。这里让三个层级都用 AUC（格内另附 top-1 作辅助）。
  2. 唯一有利的格内增量没有基准，也没在严格过滤子集上复现。这里两者都补。
  3. C+G+R 把 class 与 compound reactivity 混在一起，无法归因。这里拆成
     C+G+class（不含 reactivity）与 C+G+reactivity（不含 class）两个模型。

层级定义：
  across proteins : 全体 out-of-fold 预测的 AUC
  within protein  : 每个蛋白自己的观测集内 AUC（需两类都有），按观测数加权
  within compound : 每个 (蛋白,药物) 格内 AUC（需两类都有），按格内观测数加权
                    —— 格内所有位点共享同一药物，因此 R 项恒定，C+G 与 C+G+R 理应相同

输出：05-analysis/results/unified_metric.json
运行：python 05-analysis/26_unified_metric.py [--boot 200]
"""
import argparse
import importlib.util
import json
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")

spec = importlib.util.spec_from_file_location(
    "rf", os.path.join(ROOT, "05-analysis", "18_rizio_filter.py"))
rf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rf)
dec, em = rf.dec, rf.em


def model_set(cls_cols, inter_cols):
    G = em.SITE + ["pka_filled"]
    C = dec.CONF
    return {
        "C": C,
        "C+G": C + G,
        "C+G+class": C + G + cls_cols,
        "C+G+reactivity": C + G + ["drug_global"],
        "C+G+R": C + G + cls_cols + ["drug_global"],
        "C+G+R+I": C + G + cls_cols + ["drug_global"] + inter_cols,
    }


def oof(df, feats, groups):
    p = np.full(len(df), np.nan)
    for tr, te in GroupKFold(n_splits=5).split(df, groups=groups):
        trd = df.iloc[tr]
        dg = trd.groupby("drug_code")["ratio"].apply(lambda s: np.log1p(s).mean())
        glob = df["drug_code"].map(dg).fillna(dg.mean())
        Xtr, Xte = df.iloc[tr][feats].copy(), df.iloc[te][feats].copy()
        if "drug_global" in feats:
            Xtr["drug_global"] = glob.iloc[tr].values
            Xte["drug_global"] = glob.iloc[te].values
        sc = StandardScaler().fit(Xtr)
        m = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.5)
        m.fit(sc.transform(Xtr), df.iloc[tr]["engaged"].values)
        p[te] = m.predict_proba(sc.transform(Xte))[:, 1]
    return p


def unit_stats(df, col):
    """预计算单位级统计量：蛋白级 AUC、格级 AUC、格级 top-1。"""
    prot, cell = {}, []
    for p, g in df.groupby("uniprot"):
        if g["engaged"].nunique() == 2:
            prot[p] = (roc_auc_score(g["engaged"], g[col]), len(g))
    for (p, d), g in df.groupby(["uniprot", "drug_code"]):
        if g["engaged"].nunique() == 2:
            cell.append((p, len(g), roc_auc_score(g["engaged"], g[col])))
    return prot, pd.DataFrame(cell, columns=["uniprot", "n", "auc"])


def top1_stats(df, col, min_sites=2):
    rows = []
    for (p, d), g in df.groupby(["uniprot", "drug_code"]):
        if len(g) < min_sites:
            continue
        hit = int(g["ratio"].idxmax() == g[col].idxmax())
        rows.append((p, hit))
    return pd.DataFrame(rows, columns=["uniprot", "hit"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=200)
    a = ap.parse_args()
    rng = np.random.default_rng(an_seed := rf.dec.an.SEED)

    df_all, cls_cols, inter_cols = rf.build_metrics()
    cut, _ = rf.gmm_cut(df_all["dist"].values)
    keep = df_all["dist"] <= cut
    print(f"[filter] cutoff={cut:.4f} kept={int(keep.sum()):,} "
          f"({100*keep.mean():.1f}%)", flush=True)

    out = {"cutoff": round(cut, 4), "datasets": {}}
    for tag, sub in [("full", df_all), ("strict", df_all[keep].copy())]:
        sub = sub.reset_index(drop=True)
        groups = sub["uniprot"].values
        y = sub["engaged"].values
        feats = model_set(cls_cols, inter_cols)
        res, units, tops = {}, {}, {}
        for name, f in feats.items():
            col = "p_" + name
            sub[col] = oof(sub, f, groups)
            prot, cell = unit_stats(sub, col)
            units[name] = (prot, cell)
            tops[name] = top1_stats(sub, col)
            res[name] = {
                "global_auc": round(float(roc_auc_score(y, sub[col])), 4),
                "within_protein_auc": round(float(np.average(
                    [v[0] for v in prot.values()], weights=[v[1] for v in prot.values()])), 4),
                "n_proteins": len(prot),
                "within_compound_auc": round(float(np.average(
                    cell["auc"], weights=cell["n"])) if len(cell) else float("nan"), 4),
                "n_compound_cells": int(len(cell)),
                "within_compound_top1": round(float(tops[name]["hit"].mean()), 4),
                "n_top1_cells": int(len(tops[name])),
            }
            r = res[name]
            print(f"  [{tag}] {name:15s} global={r['global_auc']:.4f} "
                  f"wp={r['within_protein_auc']:.4f} "
                  f"wc={r['within_compound_auc']:.4f} (n={r['n_compound_cells']}) "
                  f"top1={r['within_compound_top1']:.4f}", flush=True)

        # 蛋白聚类 bootstrap（单位级统计量已算好）
        prots = np.array(sorted(sub["uniprot"].unique()))
        cell_by = {k: v[1] for k, v in units.items()}
        top_by = {k: v2 for k, v2 in tops.items()}
        boot = {k: {"wp": [], "wc": []} for k in feats}
        for _ in range(a.boot):
            pick = rng.choice(prots, size=len(prots), replace=True)
            cnt = pd.Series(pick).value_counts()
            for k in feats:
                prot = units[k][0]
                vals = [(prot[p][0], prot[p][1] * cnt.get(p, 0))
                        for p in cnt.index if p in prot]
                if vals:
                    boot[k]["wp"].append(np.average([v[0] for v in vals],
                                                    weights=[v[1] for v in vals]))
                c = cell_by[k]
                sel = c[c["uniprot"].isin(cnt.index)]
                if len(sel):
                    w = sel["uniprot"].map(cnt).astype(float).values
                    boot[k]["wc"].append(np.average(sel["auc"].values, weights=w))
        ci = {k: {m: [round(float(np.percentile(boot[k][m], 2.5)), 4),
                     round(float(np.percentile(boot[k][m], 97.5)), 4)]
                  for m in ("wp", "wc")} for k in feats}

        def delta(a_name, b_name, metric):
            va, vb = np.array(boot[a_name][metric]), np.array(boot[b_name][metric])
            d = va - vb
            d = d[np.isfinite(d)]
            key = "within_protein_auc" if metric == "wp" else "within_compound_auc"
            return {"point_pp": round(float((res[a_name][key] - res[b_name][key]) * 100), 2),
                    "ci95_pp": [round(float(np.percentile(d, 2.5)) * 100, 2),
                                round(float(np.percentile(d, 97.5)) * 100, 2)]}

        pairs = [("C+G", "C", "structure"), ("C+G+R", "C+G", "warhead_block"),
                 ("C+G+class", "C+G", "class_only"),
                 ("C+G+reactivity", "C+G", "reactivity_only"),
                 ("C+G+R+I", "C+G+R", "interaction")]
        out["datasets"][tag] = {
            "n_rows": int(len(sub)), "n_proteins": int(sub["uniprot"].nunique()),
            "engaged_rate": round(float(y.mean()), 4),
            "models": res, "ci95": ci,
            "delta_within_protein_auc_pp": {l: delta(x, z, "wp") for x, z, l in pairs},
            "delta_within_compound_auc_pp": {l: delta(x, z, "wc") for x, z, l in pairs},
        }

    json.dump(out, open(os.path.join(RES, "unified_metric.json"), "w"), indent=1)
    print("\n===== 统一指标（全量）=====")
    for k in ["structure", "class_only", "reactivity_only", "warhead_block", "interaction"]:
        w = out["datasets"]["full"]["delta_within_compound_auc_pp"][k]
        p = out["datasets"]["full"]["delta_within_protein_auc_pp"][k]
        print(f"  Δ{k:16s} 格内AUC {w['point_pp']:+.2f}pp {w['ci95_pp']} | "
              f"蛋白内 {p['point_pp']:+.2f}pp {p['ci95_pp']}")


if __name__ == "__main__":
    main()
