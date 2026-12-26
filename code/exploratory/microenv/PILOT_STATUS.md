# Post hoc microenvironment pilot, 2026-12-26

This is an exploratory extension only. It does not change the submission manuscript or its claims.

## Descriptors

For each of the 20,176 cysteine sites in the 1,092 cached AlphaFold models we computed seven residue-composition descriptors in an 8 Å C-alpha shell: fraction positive, fraction negative, net charge per residue, fraction aromatic, fraction polar, mean Kyte-Doolittle hydropathy and fraction Gly/Pro. Coverage matches the frozen feature table exactly (20,176 sites).

## Triage result

Same rows and same five-fold protein-grouped out-of-fold logistic specification as the manuscript decomposition (127,241 observations, 8,165 engaged, 1,076 proteins). C is the measurement-covariate model. G is the original structural block. M is the new microenvironment block.

| Model | Global AUC | Global AUPRC | Within-protein AUC |
|---|---:|---:|---:|
| C | 0.63724 | 0.11032 | 0.55448 |
| C+G | 0.63770 | 0.11011 | not computed for this pilot |
| C+M | 0.63541 | 0.10918 | 0.52972 |
| C+G+M | 0.63614 | 0.10939 | not computed for this pilot |

Paired 95% intervals use 1,000 protein-cluster bootstrap resamples of the fixed out-of-fold predictions.

| Contrast | Global AUC difference (percentage points) | 95% interval |
|---|---:|---:|
| M minus C | −0.183 | −0.431 to +0.083 |
| G minus C | +0.046 | −0.440 to +0.516 |
| G+M minus G | −0.155 | −0.424 to +0.116 |

The within-protein AUC change from adding M to C was −2.476 points with a 95% interval of −3.576 to −1.497. Because per-protein AUC values are fixed for a given out-of-fold prediction, the optimized bootstrap computes them once and reweights them by cluster-draw counts. All 1,000 resamples for global AUC completed normally.

The microenvironment block therefore does not add detectable global discrimination. Its point estimate is slightly negative, the global interval includes zero, and the within-protein estimate is clearly worse. One mechanistic reason is that the block also absorbs protein-level composition that is already represented by measurement covariates, and the positive charge, negative charge and net charge descriptors are linearly dependent.

## Interpretation and next step

This coarse residue-composition block does not rescue structural prediction. It should not be added to the manuscript. A richer microenvironment representation is still possible, but the next planned exploratory direction is an ensemble conformational representation with ENSEMBITS. That work needs an explicit site-mapping and leakage-control plan before any engagement model is fitted.

Scripts: `compute_microenv.py`, `evaluate_microenv.py`. Raw log: `run.log`. Environment: Python 3.12 with numpy, scipy, pandas, scikit-learn and biopython.
