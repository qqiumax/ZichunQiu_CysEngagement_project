"""32_package_all.py — 把稿件全部内容打成一个 zip，并做干净环境编译测试。

zip 内容（全部同层或简单子目录）：
  manuscript.tex        正文，Methods 已内联（不依赖 \input）
  manuscript.pdf        编译好的参考版
  refs.bib / manuscript.bbl
  cas-sc.cls / cas-common.sty / cas-model2-names.bst
  fig1.pdf ... fig6.pdf
  title_page.tex / title_page.pdf
  highlights.docx
  cover_letter.pdf
  graphical_abstract.pdf
  figures/              每张图的 pdf + png
  tables/               table1..4.docx
  README.txt

运行：python 05-analysis/32_package_all.py
"""
import os
import shutil
import subprocess
import tempfile
import zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SUB = os.path.join(ROOT, "08-submission")
CAS = os.path.join(SUB, "els-cas")
ZIP = os.path.join(SUB, "manuscript_complete.zip")

FLAT = ["manuscript.tex", "manuscript.pdf", "refs.bib", "manuscript.bbl",
        "cas-sc.cls", "cas-common.sty", "cas-model2-names.bst",
        "fig1.pdf", "fig2.pdf", "fig3.pdf", "fig4.pdf", "fig5.pdf", "fig6.pdf",
        "title_page.tex", "title_page.pdf", "highlights.docx",
        "cover_letter.pdf", "graphical_abstract.pdf"]

README = """This archive contains everything needed to compile the manuscript and to
submit it to Computational and Biological Chemistry (Elsevier, CAS class).

Main file
---------
manuscript.tex      The complete manuscript. The Methods section is INLINE, so this
                    file has no \\input dependencies other than the figure PDFs.
                    Compile with:  latexmk -pdf manuscript.tex
                    (or pdflatex + bibtex + pdflatex x2)

manuscript.pdf      A compiled reference copy (21 pages).

Style files
-----------
cas-sc.cls, cas-common.sty, cas-model2-names.bst
                    Elsevier CAS bundle. Keep them in the same directory.

Figures
-------
fig1.pdf ... fig6.pdf   Referenced by manuscript.tex. Each is typeset on its own
                        page after the references, with a numbered caption.
graphical_abstract.pdf  Submitted separately; not referenced by manuscript.tex.
figures/                Each figure as PDF and PNG, for the submission system.

Other files
-----------
refs.bib, manuscript.bbl   Bibliography source and compiled bibliography.
title_page.tex / .pdf      Title page with author details, acknowledgements and
                           CRediT statement (the manuscript itself is anonymised).
highlights.docx            3-5 highlights, each at most 85 characters.
cover_letter.pdf           Cover letter.
tables/table1..4.docx      The four tables as editable files.

Notes
-----
- The manuscript is anonymised for review. Author details are on the title page.
- Data and code: doi:10.6084/m9.figshare.35082664
- The manuscript declares use of DeepSeek for code generation, language curation
  and generation of data-visualisation figures from the author's original data.
"""


def build_zip():
    if os.path.exists(ZIP):
        os.remove(ZIP)
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for f in FLAT:
            p = os.path.join(CAS, f)
            if os.path.exists(p):
                z.write(p, arcname=f)
            else:
                print(f"  [warn] 缺少 {f}")
        for sub in ("figures", "tables"):
            d = os.path.join(CAS, sub)
            for f in sorted(os.listdir(d)):
                p = os.path.join(d, f)
                if os.path.isfile(p):
                    z.write(p, arcname=f"{sub}/{f}")
        z.writestr("README.txt", README)
    print(f"[zip] {ZIP}  {os.path.getsize(ZIP)/1024/1024:.2f} MB")


def clean_room_test():
    tmp = tempfile.mkdtemp(prefix="cas_verify_")
    try:
        with zipfile.ZipFile(ZIP) as z:
            z.extractall(tmp)
        r = subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode",
                            "manuscript.tex"],
                           cwd=tmp, capture_output=True, text=True,
                           errors="replace")
        log = os.path.join(tmp, "manuscript.log")
        errs = undef = 0
        pages = 0
        if os.path.exists(log):
            txt = open(log, encoding="utf-8", errors="ignore").read()
            errs = sum(1 for ln in txt.split("\n") if ln.startswith("!"))
            undef = txt.count("undefined")
        pdf = os.path.join(tmp, "manuscript.pdf")
        if os.path.exists(pdf):
            import pymupdf
            d = pymupdf.open(pdf)
            pages = len(d)
            body = "".join(p.get_text() for p in d)
            has_methods = "Data sources and scope" in body
            has_figs = all(f"Fig. {n}." in body for n in range(1, 7))
            has_tables = all(f"Table {n}" in body for n in (1, 2, 3, 4))
        else:
            has_methods = has_figs = has_tables = False
        print(f"[clean-room] rc={r.returncode} pages={pages} errors={errs} "
              f"undefined={undef} methods={has_methods} figures={has_figs} "
              f"tables={has_tables}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    build_zip()
    clean_room_test()
