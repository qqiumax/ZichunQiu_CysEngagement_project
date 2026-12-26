"""29_make_submission.py — 生成 Elsevier 投稿包所需的两份 PDF。

1. manuscript_blinded.pdf : 盲审正文，去掉作者信息、作者贡献与致谢段
2. title_page.pdf         : 标题页，含题名、作者、单位、通讯邮箱、致谢、CRediT

做法：先调用 20_make_latex.py 的 main() 生成带作者的 main.tex，
      再对生成的 tex 文本做后处理得到盲审版（比改生成器更稳）。

输出：08-submission/manuscript_CBC.pdf, 08-submission/title_page.pdf
运行：python 05-analysis/29_make_submission.py
"""
import importlib.util
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
LATEX = os.path.join(ROOT, "07-manuscript", "latex")
SUB = os.path.join(ROOT, "08-submission")
os.makedirs(SUB, exist_ok=True)


def run(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, shell=False)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


def strip_braced(s, start):
    """从 s[start] 处的 '{' 起，返回到配对 '}' 的结束下标 +1。"""
    assert s[start] == "{"
    depth = 0
    i = start
    while i < len(s):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    raise ValueError("unbalanced braces")


def blinded(tex):
    out = tex
    # 去掉 \author{...}
    m = re.search(r"\\author\{", out)
    if m:
        end = strip_braced(out, m.end() - 1)
        out = out[:m.start()] + out[end:]
    # 去掉作者贡献与致谢两节
    for title in ("Author contributions", "Acknowledgements"):
        pat = re.compile(r"\\section\{" + title + r"\}.*?(?=\\section\{|\\bibliographystyle)", re.S)
        out = pat.sub("", out)
    return out


TITLE_PAGE = r"""\documentclass[11pt]{article}
\usepackage[margin=1in]{geometry}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{mathptmx}
\usepackage{hyperref}
\usepackage{setspace}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.7em}
\setstretch{1.1}
\hypersetup{hidelinks}

\begin{document}

{\centering
{\Large\bfseries What is learnable from proteome-wide cysteine--electrophile
engagement? A decomposition and detection-limit analysis\par}
\vspace{1.2em}
{\large Zichun Qiu\par}
\vspace{0.4em}
Shanghai Starriver Bilingual School, Shanghai, China\par
\vspace{0.6em}
Corresponding author: Zichun Qiu\par
E-mail: \href{mailto:maxqqqq@hotmail.com}{maxqqqq@hotmail.com}\par
ORCID: \href{https://orcid.org/0009-0006-9571-9641}{0009-0006-9571-9641}\par
\vspace{1.0em}
}

\noindent\textbf{Article type:} Research article

\noindent\textbf{Manuscript prepared for:} \emph{Computational Biology and Chemistry}

\bigskip
\noindent\textbf{Acknowledgements}

The author thanks the developers of AlphaFold, CovPDB, RDKit, pyscf, PROPKA and
freesasa for open software, and the authors of the source dataset for making
their measurements openly available.

\bigskip
\noindent\textbf{Author contributions (CRediT)}

\textbf{Zichun Qiu}: Conceptualization, Methodology, Software, Formal analysis,
Investigation, Data curation, Visualization, Writing -- original draft,
Writing -- review and editing.

\bigskip
\noindent\textbf{Declaration of competing interest}

The author declares that he has no known competing financial interests or personal
relationships that could have appeared to influence the work reported in this paper.

\bigskip
\noindent\textbf{Funding}

This research did not receive any specific grant from funding agencies in the public,
commercial, or not-for-profit sectors.

\end{document}
"""


def main():
    spec = importlib.util.spec_from_file_location(
        "mk", os.path.join(ROOT, "05-analysis", "20_make_latex.py"))
    mk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mk)

    old_argv = sys.argv
    sys.argv = ["20_make_latex.py"]
    try:
        mk.main()
    finally:
        sys.argv = old_argv

    src = open(os.path.join(LATEX, "main.tex"), encoding="utf-8").read()
    open(os.path.join(LATEX, "main_blinded.tex"), "w", encoding="utf-8").write(blinded(src))
    open(os.path.join(LATEX, "title_page.tex"), "w", encoding="utf-8").write(TITLE_PAGE)
    print("[submission] wrote main_blinded.tex and title_page.tex")

    for job in ("main_blinded", "title_page"):
        for ext in (".aux", ".log", ".out", ".pdf", ".fls", ".fdb_latexmk"):
            p = os.path.join(LATEX, job + ext)
            if os.path.exists(p):
                os.remove(p)
        code, out = run(["latexmk", "-pdf", "-interaction=nonstopmode", job + ".tex"], LATEX)
        log = os.path.join(LATEX, job + ".log")
        errs = 0
        if os.path.exists(log):
            errs = open(log, encoding="utf-8", errors="ignore").read().count("\n!")
        print(f"[submission] {job}: exit={code} errors={errs}")

    shutil.copyfile(os.path.join(LATEX, "main_blinded.pdf"),
                    os.path.join(SUB, "manuscript_CBC.pdf"))
    shutil.copyfile(os.path.join(LATEX, "title_page.pdf"),
                    os.path.join(SUB, "title_page.pdf"))
    print("[submission] copied to 08-submission/")


if __name__ == "__main__":
    main()
