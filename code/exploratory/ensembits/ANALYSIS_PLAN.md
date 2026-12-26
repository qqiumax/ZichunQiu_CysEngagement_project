# ENSEMBITS static-token exploratory pilot: analysis plan

Date fixed before token inference and before any outcome model was fitted: 2026-12-26.
Status: post hoc exploratory extension of the submitted cysteine manuscript. It does not alter the confirmatory hypotheses or the submission.

## Author steering and amendment before any outcome analysis

The author clarified before any token-engagement association was computed that the intended use is to group similar local microenvironments with ENSEMBITS and ask which microenvironment groups matter for engagement in this project. The primary question is therefore changed to class-level association. The original incremental-AUC plan is retained as a secondary global sanity check. No outcome model, association, or token-engagement summary had been computed at the time of this amendment. Token inference was still running.

Primary added question: among cysteine sites assigned by the frozen ENSEMBITS codebook to different static local-geometry classes, which classes have different engagement odds?

- Unit of association: cysteine site, with engagement measured across compound conditions. A site's raw engagement proportion is descriptive; its number of available conditions and measurement covariates differ.
- Class definition: primary L0 codebook token. Only classes with at least 50 cysteine sites and at least 10 proteins are eligible for class-level reporting, so a class cannot be driven by one protein or a handful of sites. This rule uses features only and is fixed before outcomes.
- Descriptive: for each eligible class, number of sites, proteins, observed site-compound rows, engaged rows, raw row-level engagement percentage, and raw per-site engaged-rate distribution. Raw rates do not establish class effects.
- Adjusted association: logistic model with the original measurement covariates C plus indicators for eligible classes, no structural G block. Each class coefficient estimates its adjusted log odds relative to the reference defined by omitted classes, with 95% intervals clustered by protein and Benjamini-Hochberg FDR across tested classes. Report odds ratios, intervals and q values for every eligible class, not only significant ones.
- Within-protein sensitivity: a conditional/fixed-effect or protein-stratified analysis comparing sites carrying a class against other sites in the same protein, to check whether class differences survive removal of between-protein composition. This is a sensitivity check and must state its estimand and any separation issues.
- Interpretation audit: describe each class using pre-existing label-free features (site count, SASA, pLDDT, relative position, pKa coverage, predicted thiolate fraction) and, if feasible from the model, what local backbone geometry distinguishes it. Token numbers themselves carry no chemical meaning.
- Multiplicity and scope: all eligible classes are tested and q values reported. Differences are associations with engagement in this untargeted dataset. They do not show that the microenvironment causes engagement, nor that a warhead changes the class effect. Any warhead-by-token interaction is a separate post hoc question requiring its own plan.
- The original secondary AUC contrasts for T remain as written below. They do not decide which individual classes are reported.

## Addendum: codebook-space microenvironment families before inspecting their outcomes

The author asked whether similar environments are split by hard token IDs and requested grouping similar microenvironments. This follow-up uses the frozen L0 codebook vectors already exported, with no labels.

Method fixed before any family-level outcome was computed: take the 1,504 L0 tokens observed across the 20,176 cysteine sites, subtract the mean vector across those observed tokens, and run k-means in the centered 128-dimensional codebook space. Tokenizer vectors share a large common offset (raw cosine similarities are all above 0.85), so raw cosine is not a useful distance here. Select K over 2 to 12 by silhouette on the token vectors. This is clustering in tokenizer latent space, not a claim about a validated physical metric. Report sensitivity to neighboring K values. K was selected without engagement outcomes; only after fixing the clustering are token IDs mapped to engagement rows.

Primary family association model: C measurement covariates plus K−1 family indicators, unweighted binomial GLM, protein-cluster robust covariance, BH across family contrasts. Summarize each family by site count, observed rows, raw engagement, adjusted OR, and label-free structural feature means. To avoid overinterpretation of tiny families, do not interpret a family with fewer than 10 observed engaged rows or fewer than 50 observed site-compound rows; such a family is listed descriptively only.

This family analysis is exploratory and does not replace the prespecified hard-token tests. It asks whether a pattern is graded across nearby codes and whether the three nominal adverse tokens belong to a broader structural family.

## Final boundary-sensitivity addendum, before soft-assignment outcomes

Hard nearest-code assignment can split similar local geometries at Voronoi boundaries. To test whether the family null is only a hard-binning artifact, we computed pre-quantization L0 encoder latents for all 20,176 sites in a separate pass without labels. One site is an exact distance tie between two observed codes; all other hard tokens equal the nearest observed codebook vector.

Soft membership is a radial-basis weighting over the 1,504 observed code centers: weight_k is proportional to exp(-d_k^2/(2 sigma^2)). Sigma is fixed from the label-free distribution as the median distance from a site latent to its nearest observed center (about 3.589 latent units). Soft family membership is the sum of weights for tokens assigned to that family; weights are normalized over the 1,504 centers. This is a tokenizer-space kernel sensitivity check, not a probabilistic posterior or a physical partition function. Smaller and larger bandwidths 0.75x and 1.5x sigma are sensitivity checks.

For each fixed K=2,3,4 family partition, fit C covariates plus continuous soft memberships (one omitted reference family) in an unweighted binomial GLM with protein-cluster robust intervals. Report the odds ratio per 0.10 increase in family membership. The K=2 soft contrast is the primary boundary check; K=3 and K=4 are secondary. No new token selection or outcome-based threshold is allowed. For the three hard tokens with nominal adverse associations, report descriptive soft properties: mean weight on the hard token among sites assigned to it, fraction with self-weight below 0.5, effective number of contributing codes, and how much mass lies in the broad K=2 family. Because those three tokens were selected after seeing outcomes, soft weights on those tokens are not assigned inferential p values.

## The limited question this pilot can answer

Does adding a learned local backbone-geometry token at each cysteine improve out-of-fold engagement discrimination beyond the frozen measurement covariates and beyond the original structural block?

This is not a test of ENSEMBITS as an ensemble representation. The frozen project has one AlphaFold model per protein. Feeding it with one frame (`P=1`) asks only whether the tokenizer's learned single-structure local geometry is a useful categorical descriptor. It cannot measure conformational diversity, conformational entropy, or changes across states. Earlier ENSEMBITS work on InhA showed that token turnover between crystal or MD frames does not isolate ligand binding. No such biological interpretation is planned here.

## Model and provenance

- Official local code: `D:\workspace\research\.dsh-verify\Ensembits_release`, tag `v1.0-camera-ready`, commit `138702d66f3791a62c848a0955d82704459e639b`.
- Checkpoint: `ckpt/bioemu_cath_misato_lam10`, the reported checkpoint trained on BioEmu-CATH and MISATO mixtures.
- No fine-tuning, no re-fitting of tokenizer, no use of engagement labels during tokenization.
- Input for each protein: backbone N, CA, C coordinates in Å from the frozen AlphaFold model in `04-data/raw/alphafold`.

## Site mapping and completeness rules

- Token position is mapped to PDB chain and residue number. The mapping must be one-to-one with the frozen cysteine feature table: 20,176 sites from 1,092 proteins.
- Any protein with missing N/CA/C atoms, non-contiguous chain parsing, duplicate residue keys, or mismatched cysteine sites is excluded from the token analysis and listed in a failure log. No imputation of tokens.
- The coverage and failure log are written before outcomes are merged.

## Frozen outcome analysis

- Same rows and preprocessing as the original decomposition: 127,241 structured observations, 8,165 engaged, 1,076 proteins.
- Same five-fold protein-grouped split, logistic regression with class-balanced weights, L2 `C=0.5`, lbfgs, 2,000 iterations, and out-of-fold predictions.
- C: measurement covariates only, exactly as in the manuscript decomposition.
- G: original structural feature block.
- T: level-0 ENSEMBITS token represented as unsupervised frequency-filtered one-hot indicators. The primary cutoff is fixed at the 32 most frequent L0 tokens across the 20,176 cysteine sites, with rarer categories pooled as the reference. Token frequencies use site features only, never engagement labels. Sensitivity to the frequency cutoff is exploratory and multiplicity must be reported; it is not part of the primary decision.
- Primary triage contrasts: C+T minus C, and C+G+T minus C+G, global out-of-fold AUC with 1,000 protein-cluster bootstrap resamples.
- Secondary: within-protein AUC for C and C+T, AUPRC reported descriptively, and token marginal association with engagement without covariate adjustment is not inferential evidence.

## Stop and interpretation rule

A token block advances only if its prespecified global AUC increment has a cluster-bootstrap interval that excludes zero and its within-protein direction is not adverse. Otherwise archive it as no evidence of added value. Even a positive exploratory increment would not establish an electrophile interaction or a conformational mechanism. Any interaction test with warheads requires a separate plan and multiplicity control, and would remain post hoc.
