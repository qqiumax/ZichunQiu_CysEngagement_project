"""21_figures_extra.py — 补充可视化（graphical abstract、数据概览、类别一致性）。

产出：
  GA_schematic.pdf       graphical abstract：三层数据 -> 四层分解 -> 结论
  F5_data_landscape.pdf  数据概览：比值分布 / 弹头类别构成 / 数据漏斗
  F6_class_concordance.pdf  同类别 vs 跨类别药物位点谱相关性

运行：python 05-analysis/21_figures_extra.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy.stats import gaussian_kde

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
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
CB, CA, CM = "#2b6cb0", "#c05621", "#718096"


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{stem}.{ext}"))
    plt.close(fig)
    print(f"  -> 06-figures/{stem}.png / .pdf")


def box(ax, x, y, w, h, title, body, fc, ec, tc="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02",
                                fc=fc, ec=ec, lw=1.1))
    ax.text(x + w / 2, y + h - 0.055, title, ha="center", va="top",
            fontsize=7.4, fontweight="bold", color=tc)
    ax.text(x + w / 2, y + h - 0.115, body, ha="center", va="top",
            fontsize=6.4, color=tc, linespacing=1.45)


def ga():
    fig, ax = plt.subplots(figsize=(6.6, 3.3))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    box(ax, 0.02, 0.60, 0.28, 0.33, "Engagement data",
        "54 compounds x 18,111 cysteines\n338,828 measurements\n(HEK293T lysate, 5 uM)",
        "#2b6cb0", "#1e4e82")
    box(ax, 0.02, 0.14, 0.28, 0.33, "Structure",
        "1,092 AlphaFold models\n20,176 cysteine sites\nSASA / pKa / pLDDT / depth",
        "#4a7fb5", "#2b6cb0")
    box(ax, 0.36, 0.60, 0.28, 0.33, "Electrophile identity",
        "70 compounds, 120 SMARTS\n7 mechanism classes\n34 DFT fragments",
        "#c05621", "#94401a")
    box(ax, 0.36, 0.14, 0.28, 0.33, "Measurement covariates",
        "spectral count, protein signal\ncysteine count, missing pKa\n(detectability baseline)",
        "#718096", "#4a5568")

    ax.add_patch(FancyBboxPatch((0.69, 0.14), 0.29, 0.79,
                                boxstyle="round,pad=0.012,rounding_size=0.02",
                                fc="#f7fafc", ec="#2d3748", lw=1.2))
    ax.text(0.835, 0.895, "Four-level decomposition", ha="center", va="top",
            fontsize=7.6, fontweight="bold", color="#1a202c")
    lines = [
        ("measurement only", "AUC 0.637", CM),
        ("+ structure", "+0.05 pp (n.s.)", CM),
        ("+ warhead class", "+2.23 pp", CB),
        ("+ interaction", "-0.09 pp", CM),
    ]
    for i, (lab, val, c) in enumerate(lines):
        yy = 0.80 - i * 0.105
        ax.text(0.715, yy, lab, fontsize=6.6, color="#2d3748", va="center")
        ax.text(0.965, yy, val, fontsize=6.6, color=c, va="center", ha="right",
                fontweight="bold" if "+2.23" in val else "normal")

    ax.text(0.835, 0.345, "warhead acts as a global\nscale factor, not a\nsite selector",
            ha="center", va="center", fontsize=7.2, color="#94401a",
            fontweight="bold", linespacing=1.45)
    ax.text(0.835, 0.195, "no detectable interaction\nat site or protein level",
            ha="center", va="center", fontsize=6.5, color="#4a5568", linespacing=1.4)

    for (x0, y0, x1, y1) in [(0.30, 0.765, 0.36, 0.765), (0.30, 0.305, 0.36, 0.305),
                             (0.64, 0.765, 0.69, 0.765), (0.64, 0.305, 0.69, 0.305)]:
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                     mutation_scale=8, lw=1.0, color="#4a5568"))
    ax.text(0.5, 0.035, "A decomposition and detection-limit analysis of proteome-wide "
                        "cysteine engagement",
            ha="center", fontsize=7.0, color="#4a5568", style="italic")
    save(fig, "GA_schematic")


def data_landscape():
    long = pd.read_csv(os.path.join(DER, "tian_site_drug_long.csv.gz"))
    wc = pd.read_csv(os.path.join(DER, "warhead_class.csv"))
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.5),
                             gridspec_kw={"width_ratios": [1.15, 1, 1]})

    ax = axes[0]
    v = np.log1p(long["ratio"].values)
    ax.hist(v, bins=60, color=CB, alpha=0.85, lw=0)
    ax.axvline(np.log1p(4), color=CA, ls="--", lw=1.0)
    ax.text(np.log1p(4) + 0.08, ax.get_ylim()[1] * 0.92, "engaged\n(ratio >= 4)",
            fontsize=6.2, color=CA, va="top")
    ax.set_xlabel("log(1 + competition ratio)")
    ax.set_ylabel("observations")
    ax.set_title("Engagement distribution", fontsize=7.6, loc="left")

    ax = axes[1]
    counts = wc["primary_class"].value_counts()
    order = ["michael_acceptor", "disulfide", "epoxide_like", "nitroaromatic",
             "nitrosourea", "aldehyde", "none", "unresolved"]
    counts = counts.reindex([o for o in order if o in counts.index])
    ax.barh(np.arange(len(counts))[::-1], counts.values, color=CB, height=0.68)
    ax.set_yticks(np.arange(len(counts))[::-1])
    ax.set_yticklabels([c.replace("_", " ") for c in counts.index], fontsize=6.4)
    for i, (yy, val) in enumerate(zip(np.arange(len(counts))[::-1], counts.values)):
        ax.text(val + 0.6, yy, str(val), fontsize=6.2, va="center")
    ax.set_xlabel("compounds")
    ax.set_xlim(0, counts.max() * 1.22)
    ax.set_title("Warhead classes (n = 70)", fontsize=7.6, loc="left")

    ax = axes[2]
    steps = ["sites", "measurements", "with structure", "engaged"]
    vals = [18111, 338828, 127241, 8165]
    ax.bar(np.arange(4), vals, color=[CM, CM, CB, CA], width=0.62)
    ax.set_yscale("log")
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels(["sites", "meas.", "struct.", "engaged"], fontsize=6.4)
    for i, val in enumerate(vals):
        ax.text(i, val * 1.25, f"{val:,}", fontsize=6.0, ha="center")
    ax.set_ylim(2e3, 2e6)
    ax.set_ylabel("count (log scale)")
    ax.set_title("Data retained at each stage", fontsize=7.6, loc="left")
    save(fig, "F5_data_landscape")


def concordance():
    pc = pd.read_csv(os.path.join(RES, "class_concordance.csv"))
    with open(os.path.join(RES, "class_concordance.json")) as f:
        summ = json.load(f)
    fig, ax = plt.subplots(figsize=(3.9, 2.7))
    bins = np.linspace(-0.6, 0.8, 46)
    for flag, lab, col in [(0, "different class", CM), (1, "same class", CB)]:
        v = pc.loc[pc.same_class == flag, "rho"].values
        ax.hist(v, bins=bins, density=True, histtype="step", lw=1.3, color=col,
                label=f"{lab} (n={len(v)})")
        if len(v) > 5:
            xs = np.linspace(-0.6, 0.8, 200)
            ax.plot(xs, gaussian_kde(v)(xs), lw=0.9, ls=":", color=col)
    ax.axvline(0, color="#4a5568", lw=0.7, ls=":")
    ax.set_xlabel(r"Spearman $\rho$ between site-engagement profiles")
    ax.set_ylabel("density")
    ax.legend(frameon=False, fontsize=6.4, loc="upper left")
    ax.set_title("Same warhead class does not imply shared sites\n"
                 f"(difference {summ['delta']:+.4f}, permutation p = {summ['perm_p']})",
                 fontsize=7.4, loc="left")
    save(fig, "F6_class_concordance")


if __name__ == "__main__":
    print("[fig-extra] rendering")
    ga(); data_landscape(); concordance()
    print("[fig-extra] done")
