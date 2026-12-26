"""30_make_cas.py — 生成 Elsevier CAS（cas-sc 单栏）格式的投稿文件。

产出（全部落在 08-submission/els-cas/）：
  manuscript.tex        盲审正文，图内嵌，扁平引用 fig1.pdf ... fig6.pdf
  title_page.tex        独立标题页（题名/作者/单位/通讯/致谢/CRediT）
  以及编译好的 PDF 与扁平 zip

复用 20_make_latex.py 的文本转换函数，保证符号与引用格式一致。
运行：python 05-analysis/30_make_cas.py
"""
import importlib.util
import os
import re
import shutil
import subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
MS = os.path.join(ROOT, "07-manuscript", "manuscript.md")
SRC = os.path.join(ROOT, "08-submission", "_cas_template", "els-cas-templates")
OUT = os.path.join(ROOT, "08-submission", "els-cas")
FIGSRC = os.path.join(ROOT, "06-figures")

FIG_MAP = {
    1: "F5_data_landscape",
    2: "F1_learnability_decomposition",
    3: "F2_two_level_null",
    4: "F6_class_concordance",
    5: "F3_metric_blind_spot",
    6: "F4_precision_constraint",
}
GA = "GA_schematic"


def load_mod():
    spec = importlib.util.spec_from_file_location(
        "mk", os.path.join(ROOT, "05-analysis", "20_make_latex.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


mk = load_mod()
conv, escape_tex, symbols = mk.conv, mk.escape_tex, mk.symbols


def author_block(full):
    if not full:
        return ""
    return (
        r"\author[1]{Zichun Qiu}[orcid=0009-0006-9571-9641]" + "\n" +
        r"\cormark[1]" + "\n" +
        r"\ead{maxqqqq@hotmail.com}" + "\n" +
        r"\credit{Conceptualization, Methodology, Software, Formal analysis, "
        r"Investigation, Data curation, Visualization, Writing -- original draft, "
        r"Writing -- review and editing}" + "\n" +
        r"\affiliation[1]{organization={Shanghai Starriver Bilingual School},"
        " city={Shanghai}, country={China}}" + "\n" +
        r"\cortext[1]{Corresponding author}")


def preamble(full, title, highlights, keywords, abstract, ga=True):
    a = author_block(full)
    sh = "Z. Qiu" if full else "Anonymous"
    hl = "\n".join(r"\item " + conv(h) for h in highlights)
    kw = r" \sep ".join(escape_tex(symbols(k)) for k in keywords)
    ab = "\n".join(conv(p) for p in abstract)
    ga_env = (r"\begin{graphicalabstract}" + "\n" +
              r"\includegraphics[width=0.9\linewidth]{ga.pdf}" + "\n" +
              r"\end{graphicalabstract}" + "\n") if ga else ""
    return rf"""\documentclass[a4paper,fleqn]{{cas-sc}}
\usepackage[authoryear,longnamesfirst]{{natbib}}
\usepackage{{graphicx}}
\usepackage{{booktabs}}
\usepackage{{amsmath,amssymb}}
\usepackage{{url}}
\usepackage{{float}}
\usepackage{{newunicodechar}}
\newunicodechar{{β}}{{\ensuremath{{\beta}}}}
\newunicodechar{{α}}{{\ensuremath{{\alpha}}}}
\newunicodechar{{γ}}{{\ensuremath{{\gamma}}}}
\newunicodechar{{δ}}{{\ensuremath{{\delta}}}}
\newunicodechar{{η}}{{\ensuremath{{\eta}}}}
\newunicodechar{{λ}}{{\ensuremath{{\lambda}}}}
\newunicodechar{{μ}}{{\ensuremath{{\mu}}}}
\newunicodechar{{π}}{{\ensuremath{{\pi}}}}
\newunicodechar{{ρ}}{{\ensuremath{{\rho}}}}
\newunicodechar{{σ}}{{\ensuremath{{\sigma}}}}
\newunicodechar{{τ}}{{\ensuremath{{\tau}}}}
\newunicodechar{{χ}}{{\ensuremath{{\chi}}}}
\newunicodechar{{ω}}{{\ensuremath{{\omega}}}}
\newunicodechar{{Δ}}{{\ensuremath{{\Delta}}}}
\newunicodechar{{Ω}}{{\ensuremath{{\Omega}}}}

\shorttitle{{What is learnable from cysteine--electrophile engagement?}}
\shortauthors{{{sh}}}

\begin{{document}}
\let\WriteBookmarks\relax
\def\floatpagepagefraction{{1}}
\def\textpagefraction{{.001}}

\title[mode=title]{{{title}}}

{a}

\begin{{abstract}}
{ab}
\end{{abstract}}

{ga_env}
\begin{{keywords}}
{kw}
\end{{keywords}}

\maketitle
"""


TITLE_PAGE = r"""\documentclass[a4paper,11pt]{article}
\usepackage[margin=1in]{geometry}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{mathptmx}
\usepackage{hyperref}
\usepackage{setspace}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.7em}
\setstretch{1.05}
\pagestyle{empty}
\hypersetup{hidelinks}
\begin{document}
\begin{center}
{\Large\bfseries What is learnable from proteome-wide cysteine--electrophile
engagement? A decomposition and detection-limit analysis\par}
\vspace{1.0em}
{\large Zichun Qiu\par}
\vspace{0.3em}
Shanghai Starriver Bilingual School, Shanghai, China\par
\vspace{0.5em}
Corresponding author. E-mail: \href{mailto:maxqqqq@hotmail.com}{maxqqqq@hotmail.com}\par
ORCID: \href{https://orcid.org/0009-0006-9571-9641}{0009-0006-9571-9641}\par
\vspace{0.8em}
Article type: Research article\quad|\quad Prepared for \emph{Computational Biology and Chemistry}
\end{center}

\textbf{Acknowledgements.}
The author thanks the developers of AlphaFold, CovPDB, RDKit, pyscf, PROPKA and
freesasa for open software, and the authors of the source dataset for making their
measurements openly available.

\textbf{CRediT author statement.}
\textbf{Zichun Qiu}: Conceptualization, Methodology, Software, Formal analysis,
Investigation, Data curation, Visualization, Writing -- original draft,
Writing -- review and editing.

\textbf{Declaration of competing interest.}
The author declares that he has no known competing financial interests or personal
relationships that could have appeared to influence the work reported in this paper.

\textbf{Funding.}
This research did not receive any specific grant from funding agencies in the public,
commercial, or not-for-profit sectors.

\textbf{Declaration of generative AI use.}
During the preparation of this work the author used DeepSeek for code generation,
language curation, and generation of data visualization figures from real, original
data. The author reviewed and verified all generated code, all figures, all numerical
outputs and all edited text, and takes full responsibility for the content of the
publication.

\textbf{Data availability.}
Public sources: Tian et al., \emph{Nature Communications} 2025 (PMCID 12106687);
CovPDB 2.0; AlphaFold DB; PubChem. Derived artefacts and code:
\href{https://doi.org/10.6084/m9.figshare.35082664}{doi:10.6084/m9.figshare.35082664}.
\end{document}
"""


def fig_block(n, cap):
    """确定性图页：不做浮动，强制单页输出，保证图一定出现在 PDF 里。"""
    return [r"\clearpage",
            r"\noindent\includegraphics[width=\linewidth]{fig" + str(n) + r".pdf}",
            r"\par\medskip\noindent\textbf{Fig. " + str(n) + r".} " + conv(cap),
            r"\clearpage"]


def table_block(rows, tnum, cap):
    ncol = len(rows[0])
    spec = "l" + "c" * (ncol - 1)
    out = [r"\begin{table}[htbp]\centering\small",
           r"\begin{tabular}{" + spec + "}", r"\toprule",
           " & ".join(conv(c) for c in rows[0]) + r" \\", r"\midrule"]
    out += [" & ".join(conv(c) for c in r) + r" \\" for r in rows[1:]]
    out += [r"\bottomrule", r"\end{tabular}"]
    if cap:
        out.append(r"\caption{" + conv(cap) + "}")
    out.append(r"\end{table}")
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    # 只清理本脚本自己的构建产物，不要删掉同目录下的其他投稿文件
    for f in os.listdir(OUT):
        p = os.path.join(OUT, f)
        if not os.path.isfile(p):
            continue
        if os.path.splitext(f)[1] in (".aux", ".log", ".out", ".fls",
                                      ".fdb_latexmk", ".abs", ".blg", ".spl",
                                      ".bbl", ".tex"):
            os.remove(p)
        elif f in ("manuscript.pdf", "title_page.pdf"):
            os.remove(p)

    # 扁平图件：fig1..fig6 + ga
    for n, stem in FIG_MAP.items():
        shutil.copyfile(os.path.join(FIGSRC, stem + ".pdf"),
                        os.path.join(OUT, "fig%d.pdf" % n))
    shutil.copyfile(os.path.join(FIGSRC, GA + ".pdf"), os.path.join(OUT, "ga.pdf"))
    for f in ("cas-sc.cls", "cas-common.sty", "cas-model2-names.bst"):
        shutil.copyfile(os.path.join(SRC, f), os.path.join(OUT, f))
    shutil.copyfile(os.path.join(ROOT, "07-manuscript", "refs.bib"),
                    os.path.join(OUT, "refs.bib"))
    shutil.copyfile(os.path.join(ROOT, "03-methods", "methods.tex"),
                    os.path.join(OUT, "methods.tex"))

    md = open(MS, encoding="utf-8").read()
    lines = md.split("\n")

    title = "What is learnable from proteome-wide cysteine--electrophile engagement? A decomposition and detection-limit analysis"

    i = 0
    while i < len(lines) and not lines[i].startswith("## Abstract"):
        i += 1
    i += 1
    abstract = []
    while i < len(lines) and not lines[i].startswith("## "):
        if lines[i].strip() and not lines[i].startswith("---"):
            abstract.append(lines[i].strip())
        i += 1

    highlights = [
        "Adding cysteine structure does not improve which sites a predictor gets right.",
        "The apparent gain from structure is an artifact of scoring by top-1 accuracy.",
        "How strongly a compound reacts matters more than its warhead class.",
        "We find no evidence that the electrophile changes which sites a protein prefers.",
        "A precise answer needs about 4.9 million measurements, 38 times present data.",
    ]
    keywords = ["cysteine chemoproteomics", "covalent ligandability",
                "electrophile selectivity", "detection limit", "model calibration"]

    figs = []
    body = [preamble(True, title, highlights, keywords, abstract, ga=False)]
    while i < len(lines):
        s = lines[i].strip()
        if not s or s.startswith("---"):
            i += 1
            continue
        if s.startswith("## "):
            head = re.sub(r"^\d+(\.\d+)*\.?\s+", "", s[3:].strip())
            if head.lower().startswith("tables"):
                i += 1
                continue
            if head.lower().startswith("methods"):
                _mtex = open(os.path.join(ROOT, "03-methods", "methods.tex"),
                             encoding="utf-8").read()
                body.append("\n".join(ln for ln in _mtex.split("\n")
                                    if not (ln.strip().startswith("%") and any(ord(ch) > 127 for ch in ln))))
                i += 1
                while i < len(lines) and not lines[i].startswith("## "):
                    i += 1
                continue
            body.append(r"\section{" + escape_tex(symbols(head)) + "}")
            i += 1
            continue
        if s.startswith("### "):
            head = re.sub(r"^\d+(\.\d+)*\.?\s+", "", s[4:].strip())
            body.append(r"\subsection{" + escape_tex(symbols(head)) + "}")
            i += 1
            continue
        m = re.match(r"^\*\*Figure (\d+)\.\*\*", s)
        if m:
            n = int(m.group(1))
            cap = re.sub(r"^\*\*Figure \d+\.\*\*\s*", "", s)
            i += 1
            while (i < len(lines) and lines[i].strip()
                   and not lines[i].startswith(("#", "---", "**", "|"))):
                cap += " " + lines[i].strip()
                i += 1
            figs.append((n, cap.strip()))
            continue
        mt = re.match(r"\*\*Table (\d+)\.\*\*", s)
        if mt:
            tnum = int(mt.group(1))
            cap = re.sub(r"^\*\*Table \d+\.\*\*\s*", "", s)
            i += 1
            # 预览：只有紧跟表格行时才当作真表格；否则按普通段落输出
            _k = i
            while _k < len(lines) and not lines[_k].strip():
                _k += 1
            if _k >= len(lines) or not lines[_k].strip().startswith("|"):
                body.append(conv(s))
                continue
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
                        body += table_block(rows, tnum, cap if first else "")
                        first = False
                    continue
                i += 1
            continue
        if s.startswith("|"):
            i += 1
            continue
        body.append(conv(s))
        i += 1

    body.append(r"\printcredits")
    body.append(r"\bibliographystyle{cas-model2-names}")
    body.append(r"\bibliography{refs}")
    body.append(r"\clearpage")
    body.append(r"\section*{Figures}")
    for _n, _cap in sorted(figs):
        body += fig_block(_n, _cap)
    body.append(r"\end{document}")

    open(os.path.join(OUT, "manuscript.tex"), "w", encoding="utf-8").write("\n".join(body))
    open(os.path.join(OUT, "title_page.tex"), "w", encoding="utf-8").write(TITLE_PAGE)
    print("[cas] wrote manuscript.tex, title_page.tex, figures, cls, bib")

    for job in ("manuscript", "title_page"):
        for ext in (".aux", ".log", ".out", ".pdf", ".bbl", ".blg",
                    ".fls", ".fdb_latexmk", ".spl"):
            p = os.path.join(OUT, job + ext)
            if os.path.exists(p):
                os.remove(p)
        r = subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", job + ".tex"],
                           cwd=OUT, capture_output=True, text=True)
        log = os.path.join(OUT, job + ".log")
        errs = 0
        if os.path.exists(log):
            txt = open(log, encoding="utf-8", errors="ignore").read()
            errs = sum(1 for ln in txt.split("\n") if ln.startswith("!"))
            undef = txt.count("Citation") and txt.count("undefined")
        print(f"[cas] {job}: rc={r.returncode} errors={errs}")


if __name__ == "__main__":
    main()
