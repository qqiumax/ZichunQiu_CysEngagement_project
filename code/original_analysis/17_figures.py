"""17_figures.py — 出图（以 implications 为主）。

四张图各承载一条含义：
  F1  可学性分解：仅探测量 AUC 0.637；加全部结构特征 +0.05pp（无增量）；弹头 +2.23pp；交互 -0.09pp
  F2  两级零结果：类别×SASA 斜率（**混杂校正后**，联合 p=0.813）+ 蛋白层级置换零分布（p=0.393）
  F3  指标盲区：注入模拟显示 ΔAUC 饱和于 ~0.8pp，够不到 1.0pp 门槛
  F4  精度是硬约束：可靠性与样本量如何决定交互项置信区间的宽度

输出：06-figures/F1..F4.{png,pdf}
运行：python 05-analysis/17_figures.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")
FIG = os.path.join(ROOT, "06-figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.constrained_layout.use": True,
})
C_MAIN, C_ACC, C_MUT = "#2b6cb0", "#c05621", "#718096"


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{stem}.{ext}"))
    plt.close(fig)
    print(f"  -> 06-figures/{stem}.png / .pdf")


def load(name):
    with open(os.path.join(RES, name)) as f:
        return json.load(f)


# ---------------------------------------------------------------- F1
def fig1():
    d = load("decomposition_auc.json")
    order = ["C", "C+G", "C+G+R", "C+G+R+I"]
    labels = ["Measurement\nonly", "+ all structural\nfeatures", "+ warhead\nclass", "+ warhead x\ngeometry"]
    aucs = [d["models"][k]["auc"] for k in order]
    cis = [d["models"][k]["auc_ci95"] for k in order]
    err = [[a - c[0] for a, c in zip(aucs, cis)], [c[1] - a for a, c in zip(aucs, cis)]]

    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    x = np.arange(len(order))
    ax.bar(x, aucs, color=[C_MUT, C_MUT, C_MAIN, C_MAIN], width=0.62,
           yerr=err, capsize=3, ecolor="#2d3748", error_kw={"lw": 0.9})
    ax.axhline(0.5, ls=":", lw=0.9, color="#4a5568")
    ax.text(-0.45, 0.503, "chance", fontsize=6.5, color="#4a5568", ha="left")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("Out-of-fold AUC (protein-grouped CV)")
    ax.set_ylim(0.5, 0.72)
    ax.set_xlim(-0.6, len(order) - 0.4)

    dd = d["delta"]
    ax.annotate(f"{dd['CtoCG']['point_pp']:+.2f}pp\nCI {dd['CtoCG']['ci95_pp']}",
                xy=(0.5, 0.700), ha="center", fontsize=7)
    ax.annotate(f"{dd['CGtoCGR']['point_pp']:+.2f}pp\nCI {dd['CGtoCGR']['ci95_pp']}",
                xy=(1.5, 0.700), ha="center", fontsize=7)
    ax.annotate(f"{dd['CGRtoCGRI']['point_pp']:+.2f}pp",
                xy=(2.5, 0.700), ha="center", fontsize=7)
    ax.set_title("Where does site-level learnability come from?\n"
                 "All structural features add 0.05pp over measurement covariates", fontsize=8, loc="left")
    save(fig, "F1_learnability_decomposition")


# ---------------------------------------------------------------- F2
def fig2():
    ca = load("confounder_adjusted.json")["full"]["class_sasa"]
    pl = load("protein_level.json")

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.9), gridspec_kw={"width_ratios": [1.2, 1]})
    ax = axes[0]
    slopes = {k: v for k, v in ca["per_class_sasa_slopes"].items() if "unresolved" not in k}
    names = list(slopes)
    ors = np.array([slopes[k]["OR"] for k in names])
    lo = np.array([slopes[k]["OR_lo"] for k in names])
    hi = np.array([slopes[k]["OR_hi"] for k in names])
    y = np.arange(len(names))
    ax.errorbar(ors, y, xerr=[ors - lo, hi - ors], fmt="o", ms=3.5, lw=0.9,
                color=C_MAIN, capsize=2)
    ax.axvline(1.0, ls="--", lw=0.8, color=C_ACC)
    ax.set_yticks(y)
    ax.set_yticklabels([n.replace("cls_", "").replace("_x_sasa", "") for n in names], fontsize=7)
    ax.set_xlabel("SASA slope vs Michael acceptors (OR)")
    ax.set_xlim(0.45, 1.9)
    rx = load("residual_excluded_interaction.json")["tests"]["drop_residuals"]["compound_clustered"]
    k = rx["n_terms"]
    ax.set_title(f"Class-specific accessibility rule\n"
                 f"(joint F({k},53)={rx[f'F_{k}_53']}, p={rx['p']})",
                 fontsize=8, loc="left")

    ax2 = axes[1]
    nm, p95 = pl["global_null_mean"], pl["global_null_p95"]
    obs = pl["global_between_class_ss"]
    xs = np.linspace(nm - 0.35, nm + 0.35, 250)
    sd = (p95 - nm) / 1.645
    ax2.fill_between(xs, 0, np.exp(-0.5 * ((xs - nm) / sd) ** 2), color=C_MUT, alpha=0.35, lw=0)
    ax2.plot(xs, np.exp(-0.5 * ((xs - nm) / sd) ** 2), lw=1.0, color=C_MUT)
    ax2.axvline(obs, color=C_ACC, lw=1.4)
    ax2.text(obs + 0.02, 0.55, f"observed = {obs:.3f}\nperm p = {pl['global_perm_p']}",
             fontsize=7, color=C_ACC, va="bottom")
    ax2.set_xlabel("Between-class variance (protein level)")
    ax2.set_yticks([])
    ax2.set_xlim(nm - 0.35, obs + 0.28)
    ax2.set_title("Protein-level warhead-class preference\n(no signal above permutation null)",
                  fontsize=8, loc="left")
    fig.suptitle("No warhead x site and no warhead x protein matching rule", fontsize=8.5, x=0.01, ha="left")
    save(fig, "F2_two_level_null")


# ---------------------------------------------------------------- F3
def fig3():
    inj = pd.read_csv(os.path.join(RES, "interaction_injection.csv"))
    x = inj["pos_rate_soft_hi_after"] * 100
    yv = inj["delta_auc"] * 100
    fig, ax = plt.subplots(figsize=(4.3, 2.9))
    ax.plot(x, yv, "o-", ms=4, lw=1.2, color=C_MAIN)
    ax.axhline(1.0, ls="--", lw=0.9, color=C_ACC)
    ax.text(x.max(), 1.06, "pre-registered threshold (1.0pp)", fontsize=6.5,
            color=C_ACC, ha="right", va="bottom")
    ax.axhline(yv.max(), ls=":", lw=0.8, color=C_MUT)
    ax.text(x.min(), yv.max() + 0.05, f"max reachable ≈ {yv.max():.2f}pp",
            fontsize=6.5, color=C_MUT, va="bottom")
    ax.set_ylim(-0.1, 1.25)
    ax.set_xlabel("Injected interaction strength\n(positive rate at soft-warhead / high-thiolate sites, %)")
    ax.set_ylabel(r"$\Delta$AUC (pp)")
    ax.set_title("AUC difference cannot detect this interaction", fontsize=8, loc="left")
    save(fig, "F3_metric_blind_spot")


# ---------------------------------------------------------------- F4
def fig4():
    d = load("confounder_adjusted.json")
    hs = d["full"]["hsab"]["f_x_soft"]
    hw = (np.log(hs["OR_hi"]) - np.log(hs["OR_lo"])) / 2.0
    n_now = d["full_n"]
    rho_now = 0.348
    # 两个目标：(i) 未校正区间减半 -> 半宽 hw/2；(ii) 校正后收到 [0.8,1.25] -> 半宽 0.2231*rho
    target_half = hw / 2.0
    target_corr = np.log(1.25) * rho_now

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax = axes[0]
    rho = np.linspace(0.3, 1.0, 140)
    ax.plot(rho, hw / rho, lw=1.3, color=C_MAIN)
    ax.axvline(0.348, ls="--", lw=0.9, color=C_ACC)
    ax.annotate("this dataset\n" + r"($\rho$=0.348)", xy=(0.348, hw / 0.348),
                xytext=(0.52, hw / 0.348 * 0.72), fontsize=7, color=C_ACC,
                arrowprops=dict(arrowstyle="->", lw=0.8, color=C_ACC))
    ax.set_xlabel(r"Measurement reliability $\rho$")
    ax.set_ylabel("CI half-width (log OR)")
    ax.set_title("Reliability sets bound width", fontsize=8, loc="left")

    ax2 = axes[1]
    scale = np.logspace(0, 1.8, 200)
    ns = n_now * scale
    ax2.plot(ns, hw / np.sqrt(scale), lw=1.3, color=C_MAIN)
    ax2.axhline(target_half, ls="--", lw=0.9, color=C_MUT)
    ax2.axhline(target_corr, ls="--", lw=0.9, color=C_ACC)
    n_half = n_now * (hw / target_half) ** 2
    n_corr = n_now * (hw / target_corr) ** 2
    ax2.plot([n_half], [target_half], "o", ms=4, color=C_MUT)
    ax2.plot([n_corr], [target_corr], "o", ms=4, color=C_ACC)
    ax2.text(n_half * 1.15, target_half * 1.35, f"halve raw\\(\\approx\\){int(n_half/1000)}k obs",
             fontsize=6.2, color=C_MUT)
    ax2.text(n_corr * 1.1, target_corr * 1.35,
             f"corrected OR 0.8-1.25\n\\(\\approx\\){n_corr/1e6:.1f}M obs",
             fontsize=6.2, color=C_ACC)
    ax2.set_xscale("log")
    from matplotlib.ticker import NullFormatter
    ticks = [2e5, 5e5, 1e6, 2e6, 5e6]
    ax2.set_xticks(ticks)
    ax2.set_xticklabels([f"{t/1e6:.1f}M" if t >= 1e6 else f"{int(t/1000)}k" for t in ticks], fontsize=6.6)
    ax2.xaxis.set_minor_formatter(NullFormatter())
    ax2.set_xlabel("Observations")
    ax2.set_ylabel("CI half-width (log OR)")
    ax2.set_title("Two sample-size targets", fontsize=8, loc="left")
    save(fig, "F4_precision_constraint")


if __name__ == "__main__":
    print("[fig] rendering")
    fig1(); fig2(); fig3(); fig4()
    print("[fig] done")
