# ENSEMBITS static-token exploratory pilot: results

Status: post hoc exploratory analysis only. The submission manuscript and its confirmatory conclusions were not changed.

## Coverage and provenance

- Official ENSEMBITS code and reported `bioemu_cath_misato_lam10` checkpoint, unchanged, on the local GPU.
- 1,092 of 1,092 frozen AlphaFold models tokenized successfully as single frames (P=1). No missing backbone atoms, no site-mapping failures.
- 20,176 of 20,176 frozen cysteine sites mapped one-to-one to a token. Output rows: 20,176.
- 1,504 distinct level-0 tokens were observed across the 20,176 cysteine sites. Only 160 tokens occurred once. The 32 most common covered 5,350 sites (26.5%).
- Token IDs are arbitrary categorical codes. This is not conformational ensemble inference and does not measure conformational diversity.

## Secondary check: does the token block improve prediction?

Same frozen rows, five-fold protein-grouped splits, regularized logistic model and measurement covariates as the manuscript decomposition. T is 32 frequency-filtered L0 one-hot indicators plus a pooled remainder. Paired intervals are from 1,000 protein-cluster bootstrap resamples.

| Model | Global AUC | AUPRC | Within-protein AUC |
|---|---:|---:|---:|
| C, measurement only | 0.63724 | 0.11032 | 0.55448 |
| C+G, original structural block | 0.63770 | 0.11014 | not computed |
| C+T | 0.62634 | 0.10192 | 0.54105 |
| C+G+T | 0.62592 | 0.10220 | not computed |

| Contrast | Global AUC change (percentage points) | 95% interval |
|---|---:|---:|
| T minus C | −1.090 | −1.927 to −0.305 |
| G minus C | +0.046 | −0.440 to +0.516 |
| G+T minus G | −1.178 | −1.876 to −0.513 |

Within-protein AUC changed by −1.343 points when T was added to C (95% interval −2.262 to −0.442). The prespecified token block therefore fails the incremental-prediction triage and lowers discrimination. That does not rule out a signal in particular token classes.

## Primary author-steered question: which token classes are associated with engagement?

Eligibility was fixed before outcomes: at least 50 frozen cysteine sites and at least 10 proteins. This retained 51 of 1,504 tokens, covering 6,409 sites. In the structured outcome rows these classes covered 30.1%. The outcome model was an unweighted binomial GLM with the original measurement covariates plus class indicators, protein-cluster robust intervals, and Benjamini-Hochberg correction across estimable classes.

Two eligible classes had no engaged observations in the structured rows and no finite logistic odds ratio: token 1229 had only 2 observed rows and token 833 had 54. Their fitted boundary Wald statistics are numerical artifacts and are excluded from inference and FDR. This leaves 49 estimable classes.

No class survives FDR at 5%. Three classes have nominal adverse associations with engagement. Their identity is only interpretable through label-free structural summaries, not token numbers.

| L0 token | Cysteine sites / proteins | Observed rows / engaged | Raw engaged % | Adjusted OR (95% CI) | p | q | Mean relative SASA | Mean pLDDT | Mean shell neighbours | Within-protein risk difference (pp) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1119 | 87 / 73 | 700 / 11 | 1.57 | 0.342 (0.155–0.753) | 0.0077 | 0.188 | 0.012 | 94.0 | 13.75 | −2.39 |
| 699 | 58 / 53 | 309 / 6 | 1.94 | 0.420 (0.231–0.765) | 0.0045 | 0.188 | 0.034 | 89.9 | 10.81 | −0.99 |
| 1654 | 106 / 89 | 680 / 15 | 2.21 | 0.373 (0.170–0.818) | 0.0139 | 0.227 | 0.011 | 92.9 | 12.65 | −3.13 |

Overall row-level engagement is 6.42%. The three nominal lower classes describe very buried, high-confidence, neighbour-dense local environments. They are hypotheses about a microenvironment pattern, not validated protective classes. Their intervals are wide, only three of 49 have nominal p < 0.05, none passes FDR, and the other 46 include the most frequent classes with adjusted OR intervals spanning one.

The positive raw outliers are less stable. Token 2035 had a raw engaged rate of 11.21% and adjusted OR 1.54 (0.967–2.453), p = 0.069, q = 0.590. Token 399 had raw 18.12% but only 68 sites in 11 proteins and adjusted OR 2.51 (0.335–18.88), q = 0.868. Token 74, the most frequent class with 749 sites in 318 proteins, had raw 7.92% and adjusted OR 1.12 (0.856–1.467), q = 0.868. These do not establish engaged microenvironment families.

Adjustment for the original structural block G changed little in the three nominal adverse classes: OR 0.328 (p = 0.0064) for 1119, 0.447 (p = 0.0077) for 699 and 0.370 (p = 0.0153) for 1654, with q = 0.188, 0.188 and 0.250. Thus the nominal contrasts are not simply removed by linear adjustment for the existing SASA/pLDDT/depth etc. They remain fragile to multiplicity and are not causal effects. The within-protein sensitivity estimates use row-level weighted risk differences with only 200 cluster bootstrap replicates and are descriptive.

## Interpretation

The hard static-token representation is not a useful global predictor here and yields no FDR-robust class association. The pattern worth following is narrow: three very buried, well-ordered backbone environments show fewer engaged observations than expected under the measurement-adjusted model. This is exactly a hypothesis to test with a representation that preserves similarity between codes. Whether those three token IDs sit near one another in codebook space, whether neighboring tokens show a graded pattern, and whether soft assignments reproduce it are the next checks. Higher raw-rate classes are not convincing.

## Outputs

- `tokenization_provenance.json`, `ensembits_af_static_tokens.csv`, `tokenization_qc.csv`
- `token_pilot_result.json`, `evaluate.log`
- `token_class_summary.json`, `token_class_associations.csv`, `classes.log`
- `token_class_beyond_G_summary.json`, `token_class_sensitivity_adjusted_G.csv`
- `codebook_L0_vectors.npy`, `codebook_L1_vectors.npy`, `codebook_L2_vectors.npy`, `codebook_embedding_provenance.json`

## Follow-up: grouping similar tokens in codebook space

The author asked whether hard token IDs split similar microenvironments and requested grouping similar ones. L0 codebook vectors have norm about 40–49 and a large common offset. Raw cosine similarities among observed tokens are all above 0.85, with median 0.950. Distances were therefore computed after centering on the mean vector of the 1,504 observed tokens. This is a tokenizer-latent diagnostic, not a validated physical distance.

Unsupervised k-means on centered L0 vectors, with no engagement labels, selected K=2 as the largest silhouette over K=2 through 12. K=3 and K=4 were specified as sensitivity checks. The three nominal adverse hard tokens are related in this space but not identical: tokens 1119 and 1654 are mutual close neighbours (Euclidean distance 3.38, rank 8 of 1,503 other observed tokens). Token 699 is at distance 4.73 from 1654 (rank 63) and 7.04 from 1119 (rank 168). Thus two of the three form a tight pair, while the third is separate.

All three adverse hard tokens fall into one codebook family. That family is not associated with lower engagement once similar tokens are grouped.

| Grouping | Family containing 1119/699/1654 | Other nonreference families | Reference family |
|---|---|---|---|
| K=2 | OR 0.940 (0.824–1.073), p = 0.358, q = 0.358; raw 5.81% | none | raw 6.74% |
| K=3 | OR 0.948 (0.821–1.093), p = 0.461, q = 0.733; raw 5.76% | OR 1.030 (0.869–1.221), p = 0.733 | raw 6.77% |
| K=4 | OR 0.904 (0.756–1.080), p = 0.264, q = 0.793; raw 5.68% | OR 0.980 (0.821–1.171), p = 0.830; OR 1.014 (0.854–1.203), p = 0.877 | raw 6.83% |

Models use measurement covariates C and protein-cluster robust intervals. None of the family contrasts approaches FDR significance. The largest family at K=2 contains 1,847 frozen sites, 44,026 observed rows and 2,558 engaged rows; all families are adequately populated, so this is not a small-sample artifact.

The family containing the three nominal adverse tokens has lower mean exposure than the reference (mean relative SASA 0.17 versus 0.41 at K=2) and higher mean pLDDT (87.4 versus 68.7). This is consistent with a broad buried, well-ordered structural axis. Yet the grouped contrast is much weaker than the isolated token coefficients. The parsimonious reading is that the nominal hard-token associations do not generalize to a stable microenvironment-family effect. They may reflect a few fine codes, residual confounding, or chance among 49 tested codes. The parsimonious reading should guide the next decision.

Files: `token_family_assignments.csv`, `token_family_results_K2.csv`, `token_family_results_K3.csv`, `token_family_results_K4.csv`, `token_family_summary.json`.

## Final boundary sensitivity: soft codebook membership

To test whether the family null is only a hard-Voronoi-boundary artifact, we re-ran the frozen encoder on all 1,092 models without labels and saved the pre-quantization 128-dimensional L0 latents for all 20,176 sites. The nearest observed code reproduces the frozen hard token for 20,175 sites. One site is an exact distance tie between two codes. Nearest-code distances have median 3.589 latent units, 5th–95th percentile 0.696–8.758. The second-nearest code is typically only 0.412 units farther (median gap).

Soft weights were defined as a radial basis over the 1,504 observed code centers, with bandwidth sigma fixed from the label-free latent distribution at the median nearest-code distance. This is a tokenizer-space kernel sensitivity, not a posterior probability or physical Boltzmann weight. It is broad: the median site has an effective 374 contributing codes (5th–95th percentile 169–524). Bandwidths 0.75x and 1.5x sigma were also tested. This breadth is a limitation: the kernel checks coarse family gradients, not sharp individual-token assignments.

For K=2,3,4 families, soft family membership was entered continuously together with measurement covariates C. Odds ratios are per 0.10 absolute increase in family membership.

| Bandwidth | K | Family | OR per 0.10 membership (95% CI) | p | q within bandwidth and K |
|---|---:|---:|---:|---:|---:|
| 0.75x | 2 | 0 | 0.994 (0.980–1.007) | 0.368 | 0.368 |
| 0.75x | 3 | 0 | 0.996 (0.980–1.012) | 0.580 | 0.580 |
| 0.75x | 3 | 1 | 1.009 (0.987–1.031) | 0.434 | 0.580 |
| 0.75x | 4 | 0 | 1.002 (0.980–1.023) | 0.892 | 0.892 |
| 0.75x | 4 | 1 | 0.991 (0.972–1.011) | 0.367 | 0.652 |
| 0.75x | 4 | 3 | 1.009 (0.987–1.031) | 0.435 | 0.652 |
| 1.0x | 2 | 0 | 0.993 (0.979–1.007) | 0.321 | 0.321 |
| 1.0x | 3 | 0 | 0.996 (0.979–1.014) | 0.669 | 0.669 |
| 1.0x | 3 | 1 | 1.011 (0.984–1.038) | 0.440 | 0.669 |
| 1.0x | 4 | 0 | 1.004 (0.978–1.031) | 0.782 | 0.782 |
| 1.0x | 4 | 1 | 0.992 (0.970–1.013) | 0.443 | 0.665 |
| 1.0x | 4 | 3 | 1.011 (0.984–1.039) | 0.420 | 0.665 |
| 1.5x | 2 | 0 | 0.991 (0.975–1.007) | 0.267 | 0.267 |
| 1.5x | 3 | 0 | 0.998 (0.972–1.025) | 0.884 | 0.884 |
| 1.5x | 3 | 1 | 1.018 (0.972–1.065) | 0.455 | 0.884 |
| 1.5x | 4 | 0 | 1.015 (0.964–1.069) | 0.565 | 0.565 |
| 1.5x | 4 | 1 | 0.992 (0.960–1.025) | 0.626 | 0.626 |
| 1.5x | 4 | 3 | 1.023 (0.974–1.074) | 0.360 | 0.360 |

Every estimate is close to one, with no evidence of a graded association. The adverse hard-token sites sit almost entirely inside the broad buried K=2 family (mean soft mass 0.996 for 1119, 0.9998 for 699, 0.9991 for 1654). Individual soft weights are diffuse: mean self-weight 0.0046, 0.0052 and 0.0047, with all three below 0.5 and a median 263–354 effective codes. Thus hard assignments for these tokens are far from isolated islands in latent space. Soft membership is not a sharp replication, but it adds no support for a family-level engagement gradient.

Files: `ensembits_L0_cys_latents.npy`, `latent_provenance.json`, `soft_memberships_primary.csv`, `soft_assignment_associations.csv`, `soft_properties_notable_tokens.csv`, `soft_assignment_summary.json`.

## Archival decision

This exploratory line is closed as negative. Coarse 8 Å residue-composition microenvironment descriptors did not improve AUC and reduced within-protein AUC. Static ENSEMBITS hard tokens did not improve AUC. Individual nominal hard-token associations did not survive multiplicity correction, did not aggregate into a codebook family effect, and were not supported by a soft-membership gradient. The active manuscript and its conclusions remain unchanged. No conformational-ensemble claim is supported because the frozen dataset has only one static AlphaFold frame per protein. Any future ensemble analysis would need genuine multi-conformation inputs and is a separate project, not a missing analysis of this one.
