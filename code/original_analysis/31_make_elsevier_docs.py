"""31_make_elsevier_docs.py — 按 Elsevier CAS 清单补齐可编辑文件与扁平包。

产出（08-submission/els-cas/）：
  highlights.docx      可编辑 Highlights（3–5 条，≤85 字符）
  tables/table1..4.docx 每个表一个可编辑文件
  figures/             全部图件
  manuscript_latex.zip 扁平 LaTeX 包（tex/bib/bbl/cls/sty/bst/图，全部同层）

运行：python 05-analysis/31_make_elsevier_docs.py
"""
import os
import re
import shutil
import zipfile

from docx import Document
from docx.shared import Pt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
MS = os.path.join(ROOT, "07-manuscript", "manuscript.md")
OUT = os.path.join(ROOT, "08-submission", "els-cas")
FIGSRC = os.path.join(ROOT, "06-figures")

HIGHLIGHTS = [
    "Adding cysteine structure does not improve which sites a predictor gets right.",
    "The apparent gain from structure is an artifact of scoring by top-1 accuracy.",
    "How strongly a compound reacts matters more than its warhead class.",
    "We find no evidence that the electrophile changes which sites a protein prefers.",
    "A precise answer needs about 4.9 million measurements, 38 times present data.",
]

FIG_FILES = {
    "Figure 1": "F5_data_landscape",
    "Figure 2": "F1_learnability_decomposition",
    "Figure 3": "F2_two_level_null",
    "Figure 4": "F6_class_concordance",
    "Figure 5": "F3_metric_blind_spot",
    "Figure 6": "F4_precision_constraint",
    "Graphical abstract": "GA_schematic",
}


def parse_tables(md):
    """返回 [(num, caption, [[cell,...],...]), ...]"""
    lines = md.split("\n")
    out, i = [], 0
    while i < len(lines):
        s = lines[i].strip()
        m = re.match(r"\*\*Table (\d+)\.\*\*(.*)", s)
        if not m:
            i += 1
            continue
        num, cap = int(m.group(1)), m.group(2).strip()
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
                if rows and first:
                    out.append((num, cap, rows))
                    first = False
                continue
            i += 1
    return out


def write_highlights(path):
    doc = Document()
    doc.add_heading("Highlights", level=1)
    t = doc.add_paragraph()
    t.add_run("What is learnable from proteome-wide cysteine–electrophile engagement? "
              "A decomposition and detection-limit analysis").italic = True
    doc.add_paragraph("Zichun Qiu, Shanghai Starriver Bilingual School")
    for h in HIGHLIGHTS:
        p = doc.add_paragraph(h, style="List Bullet")
        for r in p.runs:
            r.font.size = Pt(11)
    doc.save(path)


def write_table_docx(path, num, cap, rows):
    doc = Document()
    doc.add_heading(f"Table {num}. {cap}", level=2)
    ncol = len(rows[0])
    table = doc.add_table(rows=len(rows), cols=ncol)
    table.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, cell in enumerate(row):
            c = table.cell(i, j)
            c.text = cell
            if i == 0:
                for p in c.paragraphs:
                    for r in p.runs:
                        r.bold = True
    doc.save(path)


def main():
    os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)
    os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)

    write_highlights(os.path.join(OUT, "highlights.docx"))
    print("[docs] highlights.docx")

    md = open(MS, encoding="utf-8").read()
    tabs = parse_tables(md)
    for num, cap, rows in tabs:
        write_table_docx(os.path.join(OUT, "tables", f"table{num}.docx"), num, cap, rows)
        print(f"[docs] tables/table{num}.docx  ({len(rows)}x{len(rows[0])})")

    for label, stem in FIG_FILES.items():
        for ext in (".pdf", ".png"):
            src = os.path.join(FIGSRC, stem + ext)
            if os.path.exists(src):
                shutil.copyfile(src, os.path.join(OUT, "figures", stem + ext))
    print("[docs] figures/")

    # 扁平 LaTeX 包
    flat = ["manuscript.tex", "title_page.tex", "refs.bib", "manuscript.bbl",
            "cas-sc.cls", "cas-common.sty", "cas-model2-names.bst"]
    for n in range(1, 7):
        flat.append(f"fig{n}.pdf")
    flat.append("ga.pdf")
    zp = os.path.join(OUT, "manuscript_latex.zip")
    if os.path.exists(zp):
        os.remove(zp)
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in flat:
            p = os.path.join(OUT, f)
            if os.path.exists(p):
                z.write(p, arcname=f)
    print(f"[docs] manuscript_latex.zip ({len(flat)} 个文件)")


if __name__ == "__main__":
    main()
