# What is learnable from proteome-wide cysteine–electrophile engagement?

This repository accompanies the manuscript:

**What is learnable from proteome-wide cysteine–electrophile engagement? A decomposition and detection-limit analysis**  
Zichun Qiu, Shanghai Starriver Bilingual School  
ORCID: [0009-0006-9571-9641](https://orcid.org/0009-0006-9571-9641)  
Preprint manuscript dated 26 December 2026.

The compiled manuscript is [manuscript/main.pdf](manuscript/main.pdf). The LaTeX source and vector figures are in the same directory.

## What the paper asks

Covalent chemoproteomics measures compound–cysteine pairs. Many site-level predictors pool compounds with different electrophiles. We asked whether the structural rule that links a cysteine to engagement depends on the warhead, and how much discrimination the available structure actually adds beyond the measurement process itself.

The primary analysis combines 338,828 site–compound measurements for 54 cysteine-reactive compounds with structural descriptors for 20,176 cysteine sites from 1,092 AlphaFold models. The main results are:

- Measurement covariates alone reached a global out-of-fold AUC of 0.637. The available structural descriptors added 0.05 percentage points (95% CI −0.38 to +0.51) and did not improve discrimination at any of three analysis levels.
- The same predictions scored by top-1 accuracy attributed 2.11 points to structure, while AUC gave 0.18. The top-1 gain reversed on a strict quality-filtered subset.
- The warhead contribution was mostly compound-level reactivity. Reactivity alone added 6.57 points within a protein; adding class labels as well gave 6.73.
- We found no evidence for a site-by-electrophile interaction in three parameterisations, at the protein level or between compounds of the same mechanism class. The corrected hard–soft interval still permits a class-structured effect up to about fourfold.
- Under the stated scaling model, narrowing the corrected interval to OR 0.8–1.25 would require about 4.9 million observations and roughly four times as many compounds.

These are bounded negative results about the available descriptors and the precision of this dataset. They do not show that structure or electrophile chemistry is irrelevant in every setting.

## Post hoc exploratory extensions

The manuscript also reports two post hoc exploratory analyses, clearly separated from the primary tests. Neither changes the main conclusions.

1. **Coarse local microenvironment.** Seven residue-composition descriptors in an 8 Å Cα shell did not improve prediction. Adding this block to measurement covariates changed global AUC by −0.183 percentage points (95% cluster-bootstrap interval −0.431 to +0.083) and lowered within-protein AUC by 2.476 points (−3.576 to −1.497).
2. **Static ENSEMBITS tokens.** The official reported checkpoint was applied to one AlphaFold frame per protein. All 20,176 cysteine sites mapped successfully. The token block lowered global AUC by 1.090 points relative to measurement covariates (−1.927 to −0.305). Among 51 eligible token classes, none survived false-discovery correction. Three buried, high-confidence codes had nominal negative associations, but the pattern did not persist as a codebook-family effect or as a soft-membership gradient. Because there is only one static frame per protein, this is not a test of ENSEMBITS as a conformational ensemble method.

The full analysis plan, results, limitations and negative archival decision are in [code/exploratory/ensembits/RESULTS.md](code/exploratory/ensembits/RESULTS.md) and [code/exploratory/microenv/PILOT_STATUS.md](code/exploratory/microenv/PILOT_STATUS.md).

## Repository layout

| Path | Contents |
|---|---|
| `manuscript/` | Final preprint PDF, LaTeX source, compiled bibliography and six vector figures |
| `code/original_analysis/` | Original analysis, figure and submission-generation scripts, numbered by stage |
| `code/exploratory/microenv/` | Code, analysis record and result summary for the post hoc composition block |
| `code/exploratory/ensembits/` | Plan, results and code for tokenization, hard-token testing, codebook-family grouping and soft sensitivity |
| `data/original/` | Original derived tables, numerical results and figure source outputs packaged for the study |
| `data/exploratory/microenv/` | Site-level composition features and the model result |
| `data/exploratory/ensembits/` | Static token assignments, tokenizer provenance, class and family tables, soft memberships, codebook vectors and latent coordinates |
| `environment/requirements.txt` | Core software versions and external ENSEMBITS provenance |
| `MANIFEST.csv` | Size and SHA-256 of every released file except the manifest itself |

The manuscript Make target is ordinary pdfLaTeX plus BibTeX. In `manuscript/` run `pdflatex main`, `bibtex main`, then `pdflatex main` twice. The author-side build used pdfLaTeX from a current TeX Live installation.

## Data provenance and what is not included

- Primary engagement data: Tian et al., *Nature Communications* 2025, DOI [10.1038/s41467-025-60068-x](https://doi.org/10.1038/s41467-025-60068-x), Europe PMC PMCID 12106687.
- Other public inputs: CovPDB 2.0, AlphaFold DB, PubChem.
- The original derived artefacts are deposited on Figshare under DOI [10.6084/m9.figshare.35082664](https://doi.org/10.6084/m9.figshare.35082664). This repository repeats the derived material needed to inspect the results and adds the post hoc extension outputs.
- The raw AlphaFold model cache, raw source workbooks and raw trajectories are not duplicated here. The MSAs and models are public through their original providers. The released descriptors and predictions are sufficient to inspect the reported summaries without those large inputs.
- ENSEMBITS code and checkpoint are external works by Shi and Oliver, arXiv:2605.13789. The checkpoint was used unchanged. Its hashes and the code commit are recorded in `data/exploratory/ensembits/tokenization_provenance.json`. No ENSEMBITS code or weights are redistributed here.

## Reproducibility status

The numerical outputs in `data/` are the files generated by the scripts during this study and used for the manuscript tables and claims. The original scripts retain the author-side Windows paths and expect their raw-data environment. They are archived for audit and are not a single-command installation. The post hoc scripts were executed in this workspace and their outputs, nested prediction splits, cluster-bootstrap intervals and failure checks are recorded. The soft-assignment analysis is a broad tokenizer-space sensitivity check, not a posterior probability. No wet-lab experiments were performed for this study.

## Licence and citation

Code is released under the MIT License. Derived data and manuscript figures are released under CC BY 4.0. Source datasets and third-party software retain their own terms. Citation metadata are in [CITATION.cff](CITATION.cff).
