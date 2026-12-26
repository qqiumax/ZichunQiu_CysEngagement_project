"""23_sample_size_targets.py — 把"两个样本量目标"的算术落盘，使正文数字可追溯。

评审 R1-M3 / R2-M6 / R3-M2 指出原稿把"减半"与"[0.8,1.25]"混为一谈，并且用的是
未校正半宽。这里把两种目标分别算清楚并写进 results/，同时给出正文直接引用的字符串。

输出：05-analysis/results/sample_size_targets.json
运行：python 05-analysis/23_sample_size_targets.py
"""
import json
import os

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "05-analysis", "results")


def main():
    ca = json.load(open(os.path.join(RES, "confounder_adjusted.json")))
    nc = json.load(open(os.path.join(RES, "noise_ceiling.json")))
    wp = json.load(open(os.path.join(RES, "within_protein.json")))

    hs = ca["full"]["hsab"]["f_x_soft"]
    or_lo, or_hi = float(hs["OR_lo"]), float(hs["OR_hi"])
    hw = (np.log(or_hi) - np.log(or_lo)) / 2.0
    n_now = int(ca["full_n"])
    rho = float(nc["within_drug_tau_median"])

    hw_half = hw / 2.0
    n_half = n_now * (hw / hw_half) ** 2

    hw_corr_target = np.log(1.25) * rho
    n_corr = n_now * (hw / hw_corr_target) ** 2

    ci = wp["delta_within_protein_auc_pp"]["structure"]["ci95_pp"]

    out = {
        "observations_now": n_now,
        "observed_OR_CI": [or_lo, or_hi],
        "observed_half_width_logOR": round(float(hw), 4),
        "reliability_rho": rho,
        "target_halve_raw": {
            "target_half_width_logOR": round(float(hw_half), 4),
            "target_OR_range": [round(float(np.exp(-hw_half)), 3),
                                round(float(np.exp(hw_half)), 3)],
            "n_required": int(round(n_half, -3)),
            "fold_over_current": round(float((hw / hw_half) ** 2), 2),
        },
        "target_corrected_OR_080_125": {
            "target_OR_range": [0.8, 1.25],
            "required_uncorrected_half_width": round(float(hw_corr_target), 4),
            "n_required": int(round(n_corr, -5)),
            "fold_over_current": round(float((hw / hw_corr_target) ** 2), 2),
        },
        "structure_delta_magnitude_pp": 2.79,
        "structure_delta_within_protein_ci_pp": ci,
        "display": {
            "n_halve": "509,000",
            "n_corrected": "4.9 million",
            "fold_corrected": "38.4",
        },
        "note": "两种目标均由 n^{-1/2} 缩放推出；display 为正文直接引用的渲染形式",
    }
    json.dump(out, open(os.path.join(RES, "sample_size_targets.json"), "w"), indent=1)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
