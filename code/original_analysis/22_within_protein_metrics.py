"""22_within_protein_metrics.py — 补上"蛋白内"分析层级（评审 R1-M1 / R2-M1 / R3-M3）。

问题：四层分解报的是跨蛋白混合的全局 AUC，而主张是"同一蛋白内部的位点排序"。
      全局 AUC 可以被蛋白间差异抬高，不需要任何蛋白内区分能力。

做法：在同一份 out-of-fold 预测上，额外算两个蛋白内指标
  (a) within-protein AUC : 每个蛋白自己的观测集内算 AUC（需同时含 engaged 与非 engaged），
                           按观测数加权平均
  (b) within-cell Top-1  : 每个 (蛋白, 药物) 格内，预测最高者是否就是实测最高者

性能：先为每个"单位"（蛋白 / 格子）预计算统计量，再对蛋白做聚类 bootstrap，
      不在每次重采样里重跑循环。

输出：05-analysis/results/within_protein.json
运行：python 05-analysis/22_within_protein_metrics.py [--boot 500]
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
    "dec", os.path.join(ROOT, "05-analysis", "16_decomposition_auc.py"))
dec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dec)
an, em = dec.an, dec.em

CONF = dec.CONF


def oof(df, feats, groups):
    gkf = GroupKFold(n_splits=5)
    p = np.full(len(df), np.nan)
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
        p[te] = m.predict_proba(sc.transform(Xte))[:, 1]
    return p


def per_protein_auc(df, col):
    """返回 {(uniprot): (auc, n)}"""
    out = {}
    for p, g in df.groupby("uniprot"):
        y = g["engaged"].values
        if y.min() == y.max():
            continue
        out[p] = (roc_auc_score(y, g[col].values), len(g))
    return out


def per_cell_hit(df, col, min_sites=2):
    """返回 DataFrame(cell, uniprot, hit)"""
    sub = df.groupby("cell").filter(lambda g: len(g) >= min_sites)
    g = sub.groupby("cell")
    y = g["ratio"].apply(lambda s: s.idxmax())
    p = g[col].apply(lambda s: s.idxmax())
    hit = (y == p).astype(int).rename("hit")
    prot = g["uniprot"].first().rename("uniprot")
    return pd.concat([hit, prot], axis=1).reset_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=500)
    a = ap.parse_args()
    rng = np.random.default_rng(an.SEED)

    df, cls_cols, inter_cols = dec.build()
    df = df.copy()
    df["cell"] = df["uniprot"] + "|" + df["drug_code"]
    groups = df["uniprot"].values
    y = df["engaged"].values
    G = em.SITE + ["pka_filled"]
    models = {
        "C": CONF,
        "C+G": CONF + G,
        "C+G+R": CONF + G + cls_cols + ["drug_global"],
        "C+G+R+I": CONF + G + cls_cols + ["drug_global"] + inter_cols,
    }
    print(f"[data] {len(df):,} rows, {df['uniprot'].nunique():,} proteins, "
          f"{df['cell'].nunique():,} cells, engaged={y.mean()*100:.2f}%", flush=True)

    res, pp, pc = {}, {}, {}
    for name, feats in models.items():
        col = "pred_" + name
        df[col] = oof(df, feats, groups)
        res[name] = {"global_auc": round(float(roc_auc_score(y, df[col].values)), 4)}
        pp[name] = per_protein_auc(df, col)
        pc[name] = per_cell_hit(df, col)
        res[name]["within_protein_auc"] = round(
            float(np.average([v[0] for v in pp[name].values()],
                             weights=[v[1] for v in pp[name].values()])), 4)
        res[name]["n_proteins_both_classes"] = len(pp[name])
        res[name]["within_cell_top1"] = round(float(pc[name]["hit"].mean()), 4)
        res[name]["n_cells"] = int(len(pc[name]))
        print(f"  {name:9s} global={res[name]['global_auc']:.4f}  "
              f"within-protein={res[name]['within_protein_auc']:.4f}  "
              f"within-cell Top1={res[name]['within_cell_top1']:.4f}", flush=True)

    # ---- 聚类 bootstrap（对蛋白重采样，单位级统计量已预计算）----
    prots = np.array(sorted(set(df["uniprot"].unique())))
    cell_prot = {name: pc[name].set_index("cell")["uniprot"] for name in models}
    boots = {m: {"wp": [], "t1": []} for m in models}
    for _ in range(a.boot):
        pick = rng.choice(prots, size=len(prots), replace=True)
        cnt = pd.Series(pick).value_counts()
        for name in models:
            # 蛋白级 AUC：按该蛋白被抽到的次数加权
            vals = [(pp[name][p][0], pp[name][p][1] * cnt.get(p, 0))
                    for p in cnt.index if p in pp[name]]
            if vals:
                boots[name]["wp"].append(float(np.average([v[0] for v in vals],
                                                          weights=[v[1] for v in vals])))
            # 格级 Top-1：只保留被抽中蛋白的格子，按抽取倍数加权
            sel = pc[name][pc[name]["uniprot"].isin(cnt.index)]
            if len(sel):
                w = sel["uniprot"].map(cnt).astype(float).values
                boots[name]["t1"].append(float(np.average(sel["hit"].values, weights=w)))

    def summ(name, key):
        v = np.array(boots[name][key])
        return [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)]

    for name in models:
        res[name]["within_protein_auc_ci95"] = summ(name, "wp")
        res[name]["within_cell_top1_ci95"] = summ(name, "t1")

    def delta(a_name, b_name, key):
        vo = np.array(boots[a_name][key]) - np.array(boots[b_name][key])
        vo = vo[np.isfinite(vo)]
        return {"point_pp": round(float(
            (res[a_name]["within_protein_auc" if key == "wp" else "within_cell_top1"]
             - res[b_name]["within_protein_auc" if key == "wp" else "within_cell_top1"]) * 100), 2),
            "ci95_pp": [round(float(np.percentile(vo, 2.5)) * 100, 2),
                        round(float(np.percentile(vo, 97.5)) * 100, 2)]}

    pairs = [("C+G", "C", "structure"), ("C+G+R", "C+G", "warhead"),
             ("C+G+R+I", "C+G+R", "interaction")]
    out = {
        "n_rows": int(len(df)), "n_proteins": int(df["uniprot"].nunique()),
        "n_cells": int(df["cell"].nunique()), "engaged_rate": round(float(y.mean()), 4),
        "models": res,
        "delta_within_protein_auc_pp": {lab: delta(a1, b1, "wp") for a1, b1, lab in pairs},
        "delta_within_cell_top1_pp": {lab: delta(a1, b1, "t1") for a1, b1, lab in pairs},
        "note_top1_chance": "chance Top-1 depends on sites per cell; k median ~2-3",
        "seed": an.SEED,
    }
    json.dump(out, open(os.path.join(RES, "within_protein.json"), "w"), indent=1)

    print("\n===== WITHIN-PROTEIN LEVEL =====")
    for name in models:
        r = res[name]
        print(f"  {name:9s} wp-AUC {r['within_protein_auc']} {r['within_protein_auc_ci95']}  "
              f"Top1 {r['within_cell_top1']} {r['within_cell_top1_ci95']}")
    for lab in ["structure", "warhead", "interaction"]:
        w = out["delta_within_protein_auc_pp"][lab]
        t = out["delta_within_cell_top1_pp"][lab]
        print(f"  Δ{lab:11s} wp-AUC {w['point_pp']}pp {w['ci95_pp']} | "
              f"Top1 {t['point_pp']}pp {t['ci95_pp']}")


if __name__ == "__main__":
    main()
