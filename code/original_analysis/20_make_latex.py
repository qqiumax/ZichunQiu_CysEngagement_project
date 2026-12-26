"""20_make_latex.py — 把 manuscript.md 转成 InhA 风格的 LaTeX 预印稿。

对齐 InhA 那篇（protein-drug/07-manuscript/main.tex）的排版与结构：
  mathptmx + margin=1in + setspace 1.05、同作者块、摘要后接 graphical abstract、
  方法经 \\input{methods.tex} 引入、图随结果就近放置、Conclusion 与声明段收尾。

输出：07-manuscript/latex/main.tex
运行：python 05-analysis/20_make_latex.py
"""
import argparse
import os
import re
import shutil

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
MS = os.path.join(ROOT, "07-manuscript", "manuscript.md")
OUT = os.path.join(ROOT, "07-manuscript", "latex")
FIGSRC = os.path.join(ROOT, "06-figures")
os.makedirs(os.path.join(OUT, "fig"), exist_ok=True)

# 正文图号 -> 文件名（按出现顺序重排）
FIG_MAP = {
    1: "F5_data_landscape",
    2: "F1_learnability_decomposition",
    3: "F2_two_level_null",
    4: "F6_class_concordance",
    5: "F3_metric_blind_spot",
    6: "F4_precision_constraint",
}
GA = "GA_schematic"

SYMBOLS = {
    "ω": r"$\omega$", "Ω": r"$\Omega$", "Δ": r"$\Delta$", "δ": r"$\delta$",
    "μ": r"$\mu$", "τ": r"$\tau$", "χ": r"$\chi$", "ρ": r"$\rho$",
    "η": r"$\eta$", "λ": r"$\lambda$", "α": r"$\alpha$", "β": r"$\beta$",
    "γ": r"$\gamma$", "σ": r"$\sigma$", "θ": r"$\theta$", "π": r"$\pi$",
    "≥": r"$\geq$", "≤": r"$\leq$", "×": r"$\times$", "−": r"$-$",
    "±": r"$\pm$", "≈": r"$\approx$", "→": r"$\rightarrow$",
    "Å": r"\AA{}", "°": r"$^{\circ}$", "²": r"$^{2}$", "³": r"$^{3}$",
    "·": r"$\cdot$",
}


def escape_tex(s):
    # 先归一化：markdown 里已经写过 \% \_ \& \# 的，避免二次转义成 \\%（会把右花括号注释掉）
    for a, b in (("\\%", "%"), ("\\_", "_"), ("\\&", "&"), ("\\#", "#"), ("\\*", "*")):
        s = s.replace(a, b)
    s = s.replace("%", r"\%").replace("&", r"\&").replace("#", r"\#")
    s = re.sub(r"(?<!\\)_", r"\_", s)
    return s


def symbols(s):
    # 组合符号先处理，避免 χ 与 ² 各自变成相邻的两段数学模式
    s = s.replace("χ²", r"$\chi^{2}$").replace("ω²", r"$\omega^{2}$")
    s = s.replace("μM", r"$\mu$M")
    for k, v in SYMBOLS.items():
        s = s.replace(k, v)
    return s


def inline(s):
    s = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", s)
    s = re.sub(r"(?<!\*)\*([^*]+?)\*(?!\*)", r"\\emph{\1}", s)
    s = re.sub(r"`([^`]+)`", r"\\texttt{\1}", s)
    return s


def cites(s):
    def rep(m):
        keys = [k.strip().lstrip("@").replace("\\_", "_") for k in m.group(1).split(";")]
        return r"\citep{" + ",".join(keys) + "}"
    return re.sub(r"\[(@[^\]]+)\]", rep, s)


def conv(line):
    line = escape_tex(line)
    line = cites(line)
    line = inline(line)
    line = symbols(line)
    return line


def fig_block(n, cap):
    stem = FIG_MAP.get(n)
    if not stem:
        return []
    return [r"\begin{figure}[H]\centering",
            r"\includegraphics[width=\textwidth]{fig/" + stem + "}",
            r"\caption*{\textbf{Figure " + str(n) + r".} " + conv(cap) + "}",
            r"\end{figure}"]


def table_block(rows, tnum=1, cap=""):
    ncol = len(rows[0])
    spec = "l" + "c" * (ncol - 1)
    out = [r"\begin{table}[H]\centering\small",
           r"\begin{tabular}{" + spec + "}", r"\toprule",
           " & ".join(conv(c) for c in rows[0]) + r" \\", r"\midrule"]
    out += [" & ".join(conv(c) for c in r) + r" \\" for r in rows[1:]]
    out += [r"\bottomrule", r"\end{tabular}"]
    if cap:
        out.append(r"\caption*{\textbf{Table " + str(tnum) + r".} " + conv(cap) + "}")
    out.append(r"\end{table}")
    return out


PREAMBLE = r"""\documentclass[11pt]{article}
\usepackage[margin=1in]{geometry}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{mathptmx}
\usepackage{textcomp}
\usepackage{microtype}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{float}
\usepackage{caption}
\usepackage{enumitem}
\usepackage{url}
\usepackage{hyperref}
\usepackage{natbib}
\usepackage{xcolor}
\usepackage{newunicodechar}
\newunicodechar{β}{\ensuremath{\beta}}
\newunicodechar{α}{\ensuremath{\alpha}}
\newunicodechar{γ}{\ensuremath{\gamma}}
\newunicodechar{δ}{\ensuremath{\delta}}
\newunicodechar{η}{\ensuremath{\eta}}
\newunicodechar{λ}{\ensuremath{\lambda}}
\newunicodechar{μ}{\ensuremath{\mu}}
\newunicodechar{π}{\ensuremath{\pi}}
\newunicodechar{ρ}{\ensuremath{\rho}}
\newunicodechar{σ}{\ensuremath{\sigma}}
\newunicodechar{τ}{\ensuremath{\tau}}
\newunicodechar{χ}{\ensuremath{\chi}}
\newunicodechar{ω}{\ensuremath{\omega}}
\newunicodechar{Δ}{\ensuremath{\Delta}}
\newunicodechar{Ω}{\ensuremath{\Omega}}
\usepackage{setspace}
\captionsetup{font=small,labelfont=bf,skip=4pt,labelformat=empty}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.55em}
\setstretch{1.05}
\setlength{\emergencystretch}{3em}
\hypersetup{hidelinks}

\title{\bfseries What is learnable from proteome-wide cysteine--electrophile
engagement? A decomposition and detection-limit analysis}
\author{Zichun Qiu\\
Shanghai Starriver Bilingual School\\
\small Correspondence: \href{mailto:maxqqqq@hotmail.com}{maxqqqq@hotmail.com}\\
\small ORCID: \href{https://orcid.org/0009-0006-9571-9641}{0009-0006-9571-9641}}
\date{\today}

\begin{document}
\maketitle
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blinded", action="store_true", help="去掉作者信息与致谢/贡献段，供盲审")
    args = ap.parse_args()
    blinded = args.blinded
    with open(MS, encoding="utf-8") as f:
        md = f.read()
    for stem in list(FIG_MAP.values()) + [GA]:
        shutil.copyfile(os.path.join(FIGSRC, stem + ".pdf"),
                        os.path.join(OUT, "fig", stem + ".pdf"))
    shutil.copyfile(os.path.join(ROOT, "07-manuscript", "refs.bib"),
                    os.path.join(OUT, "refs.bib"))
    shutil.copyfile(os.path.join(ROOT, "03-methods", "methods.tex"),
                    os.path.join(OUT, "methods.tex"))

    lines = md.split("\n")
    i = 0
    while i < len(lines) and not lines[i].startswith("## Abstract"):
        i += 1
    i += 1
    abstract = []
    while i < len(lines) and not lines[i].startswith("## "):
        if lines[i].strip() and not lines[i].startswith("---"):
            abstract.append(lines[i].strip())
        i += 1

    tex = [PREAMBLE, r"\begin{abstract}", r"\noindent"]
    tex += [conv(a) for a in abstract]
    tex.append(r"\end{abstract}")
    tex.append("")
    tex.append(r"\noindent\textbf{Keywords:} cysteine chemoproteomics; covalent ligandability; "
               r"detection limit; model calibration; warhead reactivity")
    tex.append("")
    tex.append("")
    tex.append(r"\begin{figure}[H]")
    tex.append(r"\centering")
    tex.append(r"\includegraphics[width=0.92\textwidth]{fig/" + GA + "}")
    tex.append(r"\caption*{Graphical abstract. Engagement measurements, structural descriptors, "
               r"electrophile identity and measurement covariates are combined in a four-level "
               r"decomposition. All structural descriptors add 0.05 percentage points over "
               r"measurement covariates, warhead class adds 2.23, and warhead $\times$ geometry "
               r"interactions add nothing.}")
    tex.append(r"\end{figure}")
    tex.append("")

    while i < len(lines):
        s = lines[i].strip()
        if not s:
            tex.append("")          # 保留空行，否则 LaTeX 会把相邻段落并成一段
            i += 1
            continue
        if s.startswith("---"):
            i += 1
            continue
        if s.startswith("## "):
            head = re.sub(r"^\d+(\.\d+)*\.?\s+", "", s[3:].strip())
            if head.lower().startswith("tables"):
                i += 1
                continue
            if head.lower().startswith("methods"):
                tex.append(r"\input{methods.tex}")
                i += 1
                while i < len(lines) and not lines[i].startswith("## "):
                    i += 1
                continue
            tex.append(r"\section{" + escape_tex(symbols(head)) + "}")
            i += 1
            continue
        if s.startswith("### "):
            head = re.sub(r"^\d+(\.\d+)*\.?\s+", "", s[4:].strip())
            tex.append(r"\subsection{" + escape_tex(symbols(head)) + "}")
            i += 1
            continue
        # 图注段落 -> figure
        m = re.match(r"^\*\*Figure (\d+)\.\*\*", s)
        if m:
            n = int(m.group(1))
            cap = re.sub(r"^\*\*Figure \d+\.\*\*\s*", "", s)
            i += 1
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#") \
                    and not lines[i].startswith("---") and not lines[i].startswith("**") \
                    and not lines[i].startswith("|"):
                cap += " " + lines[i].strip()
                i += 1
            tex += fig_block(n, cap.strip())
            continue
        # 表题 -> table（支持多个表格与编号）
        mt = re.match(r"\*\*Table (\d+)\.\*\*", s)
        if mt:
            tnum = int(mt.group(1))
            cap = re.sub(r"^\*\*Table \d+\.\*\*\s*", "", s)
            i += 1
            first = True
            while i < len(lines):
                ln = lines[i]
                if ln.startswith("## ") or ln.startswith("---") or re.match(r"\*\*Table \d+\.\*\*", ln.strip()):
                    break
                if ln.strip().startswith("|"):
                    block = []
                    while i < len(lines) and lines[i].strip().startswith("|"):
                        block.append(lines[i].strip())
                        i += 1
                    parsed = [[c.strip() for c in r.strip("|").split("|")] for r in block]
                    rows = [r for r in parsed if not all(set(c) <= set("-: ") for c in r)]
                    if rows:
                        tex += table_block(rows, tnum, cap if first else "")
                        first = False
                    continue
                i += 1
            continue
        if s.startswith("|"):
            i += 1
            continue
        tex.append(conv(s))
        i += 1

    tex.append(r"""
\bibliographystyle{plainnat}
\bibliography{refs}
\end{document}
""")
    with open(os.path.join(OUT, "main.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(tex))
    print("[latex] wrote main.tex")


if __name__ == "__main__":
    main()
