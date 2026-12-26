# Cysteine manuscript for preprint posting

Status. Final author-voice manuscript and source files, prepared 26 December 2026. Not uploaded by the assistant.

## Files

| File | Contents |
|---|---|
| `main.pdf` | Compiled 30-page preprint, including post hoc exploratory analyses |
| `main.tex` | Self-contained plain article LaTeX source |
| `main.bbl` | Compiled bibliography used for the PDF |
| `refs.bib` | Bibliography database, including the verified ENSEMBITS arXiv citation |
| `figures/` | Six vector figure files |

The source archive beside this directory contains the same files needed to recompile the PDF with pdfLaTeX and BibTeX.

## What changed since the tightened submission draft

The primary analysis and its numbers are unchanged. The manuscript now includes two post hoc exploratory extensions, both marked as exploratory in the abstract, Results, Discussion and Conclusion.

1. A seven-descriptor residue-composition block in an 8 Å Cα shell around each cysteine. It did not improve global AUC and lowered within-protein AUC.
2. ENSEMBITS applied as static P=1 tokens to the frozen AlphaFold models. All 1,092 models and 20,176 sites mapped. The token block lowered AUC. No eligible token class survived BH correction. Three nominal negative buried-code associations did not aggregate into a codebook-family effect and were not supported by soft membership. These results are not a conformational ensemble test.

The abstract has two added sentences at the end. Results includes the new post hoc subsection and Tables 5 and 6. Discussion includes a subsection on what the extensions add and what they do not. The Conclusion states the bounded negative extension results.

The plain article layout matches the final InhA preprint: letter-size one-column body, title and author block, date without a "Preprint. Not peer reviewed" line, small table captions and figures placed after the references. There is no Elsevier footer or journal-specific class file.

## Checks completed

- pdfLaTeX and BibTeX completed with exit code 0.
- The final PDF is 30 pages and 320,769 bytes.
- No undefined citations or references were reported in the final compile pass.
- Rendered pages were inspected for the title, abstract, new Results and Discussion text, Tables 5 and 6, references and figure pages.
- The final extracted PDF text contains the exploratory abstract sentences, the new results and limitations, and the live GitHub repository URL in Data and code availability. It does not contain "Preprint submitted to Elsevier".
- The AI-use declaration remains present and unchanged in substance from the tightened draft.
- Public provenance records are in the GitHub release tree. Data availability in the manuscript points to the original Figshare deposit and the reproducibility archive; the GitHub URL is deliberately omitted until the repository is actually created online.

## Before posting

1. Read the final PDF once in full and decide whether every exploratory sentence reads as you want it. In particular, the three nominal adverse token classes are reported only as exploratory and are not a claim of protective microenvironments.
2. Choose the licence offered by the preprint server. Code in the release is MIT and derived data are CC BY 4.0. The earlier Figshare material used those terms.
3. Check the target server's policy on previous public versions. The original derived artefacts have a Figshare DOI. If you post a revision on a server that already hosts the earlier version, use its version mechanism rather than a separate record.
4. The public GitHub repository is https://github.com/qqiumax/ZichunQiu_CysEngagement_project. The manuscript's Data and code availability statement now cites it because it is live. The release includes its own copy of the final manuscript.
