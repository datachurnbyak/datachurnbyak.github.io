# Blog topic backlog: multi-omics data analysis

Goal: show real understanding of multi-omics analysis through problems practitioners actually get stuck on, not
standard workflows. Every post follows the house pattern (see `.claude/skills/ak-blog-writer/`): simulate data where
the truth is known, show the common approach failing, show why with a little math, fix it, confirm on public data,
and print every result from a script that was really run.

Status: `idea` → `drafting` → `published`. Suggested order: 1, 2, 8, 6, 3, then the rest.

---

## 1. Why concatenated PCA on multi-omics is just PCA on your biggest dataset
**Status:** drafting (`_rmd/concatenated-pca-multiomics.Rmd`; real-data section waits on mixOmics) · **Builds on:** the PCA post

- **The struggle:** people paste RNA-seq (20,000 genes), proteomics (5,000) and metabolomics (300) side by side
  and run PCA or clustering. The block with the most features (and the most variance) decides the result, and the
  metabolites contribute almost nothing.
- **Experiment:** simulate three blocks that share one hidden factor, but give it to the smallest block most
  strongly. Show that concatenated PCA misses it. Then derive and apply block weighting: scale each block by its
  first singular value (Multiple Factor Analysis) or by 1/√(number of features), and recover the factor.
  Compare variance explained per block before and after.
- **Real data:** `breast.TCGA` in mixOmics (mRNA, miRNA, protein) or the CLL data in MOFAdata.
- **Tools:** base R `svd()`, `prcomp()`, FactoMineR `MFA()`.

## 2. Missing values in proteomics and metabolomics are not random, and your imputation decides your result
**Status:** drafted, ready for your review (`_rmd/missing-values-proteomics-imputation.Rmd`; simulation and CPTAC
spike-in sections done; data cached in `_rmd/data/`)

- **The struggle:** values are missing because they're below the detection limit (missing not at random), but
  people impute with means or kNN as if they were random. That shifts fold changes and fakes correlations.
- **Experiment:** simulate log-intensities, delete values with a detection-limit (left-censoring) mechanism and
  with a random one. Impute with zero, half-minimum, kNN, MinProb and QRILC. Score each against the known truth:
  bias in group differences, false positives, and correlation distortion (the draft covers bias, sensitivity and
  FDR; correlation distortion is left for later). Also found: `impute.knn` silently fills proteins with >50%
  missing with the *sample* mean.
- **Real data:** CPTAC study 6 spike-in (UPS1 in yeast, MaxQuant `peptides.txt`, 7.1 MB, statOmics GitHub), where
  the truly changed proteins are known.
- **Tools:** MinProb and QRILC written by hand (following `imputeLCMD`), `impute`, limma.

## 3. Signal drift in untargeted metabolomics: correcting injection order with pooled QCs
**Status:** idea

- **The struggle:** intensity drifts across a run of hundreds of injections. Uncorrected, run order looks like
  biology; over-corrected with a too-flexible curve, real signal is removed.
- **Experiment:** simulate features with run-order drift and a batch step, plus a pooled QC every 10 injections.
  Fit LOESS on QCs (QC-RLSC). Show what span does (under- versus over-fitting). Judge by QC RSD and by recovery of a
  known group difference.
- **Real data:** a Metabolomics Workbench study that reports injection order and pooled QCs.
- **Tools:** base R `loess()`, optionally `statTarget`.

## 4. Metabolite pathway enrichment is only as good as your background list
**Status:** idea

- **The struggle:** over-representation analysis against "all metabolites in KEGG" in place of "metabolites the
  platform can actually measure" inflates significance. Pathways with many detectable metabolites dominate.
- **Experiment:** simulate a platform that detects only part of each pathway. Draw random "significant" lists with
  no real signal. Show how many pathways come out significant with the wrong background versus the measured one.
  Explain the hypergeometric test with a small worked example first.
- **Real data:** a public metabolomics study with its full measured-feature list.
- **Tools:** base R `phyper()`, KEGG via `KEGGREST`.

## 5. Microbiome meets metabolome: spurious correlations from compositional data
**Status:** idea · **Builds on:** your microbiology background

- **The struggle:** relative abundances sum to one, so taxa look correlated (often negatively) even when they're
  independent. Correlating them with metabolites inherits the problem.
- **Experiment:** simulate independent absolute abundances, close them to proportions, and show the correlations
  that appear. Fix with centred log-ratio (CLR) and proportionality (rho). Then correlate CLR taxa with metabolites.
- **Real data:** the IBD microbiome–metabolome data from Franzosa et al. 2019 (public supplementary tables).
- **Tools:** `compositions` or a few lines of base R, `propr`.

## 6. Is this the same patient? Catching sample swaps across omics layers
**Status:** idea

- **The struggle:** a label swap between the RNA and protein (or genotype) data silently weakens every
  integrative result. Few pipelines check for it.
- **Experiment:** use features that should agree across layers (mRNA and protein of the same gene; sex genes such
  as XIST and Y-chromosome genes). Build a sample-by-sample matching score, plant swaps and show that they stand
  out. Discuss how many features you need.
- **Real data:** CPTAC proteogenomics (matched RNA and protein), e.g. via the `cptac` Python package or LinkedOmics.
- **Tools:** base R `cor()`, heatmaps, Hungarian matching (`clue::solve_LSAP`).

## 7. Why mRNA and protein barely correlate (and how much of that is just noise)
**Status:** idea · **Builds on:** the simple linear regression post

- **The struggle:** "mRNA explains only 40% of protein" gets quoted as biology, but measurement error alone pulls
  correlations towards zero (regression dilution).
- **Experiment:** simulate a true mRNA–protein relationship plus measurement error in each layer. Show the drop in
  correlation, then recover it with Spearman's correction for attenuation using replicate-based reliability.
  Separate across-gene from across-sample correlation; they answer different questions.
- **Real data:** CPTAC matched RNA and protein.
- **Tools:** base R.

## 8. Your multi-omics biomarker signature is probably overfit: a demonstration on pure noise
**Status:** idea · **Builds on:** the principle of inference post

- **The struggle:** with thousands of features and a few dozen samples, integrative classifiers (sPLS-DA, DIABLO)
  separate groups perfectly, even on random data, when features are chosen on the full dataset before
  cross-validation.
- **Experiment:** generate pure noise blocks with random labels. Show perfect separation and an excellent "CV
  error" when selection leaks. Then show the honest answer with nested cross-validation and a permutation test.
- **Real data:** `breast.TCGA` with real versus permuted labels.
- **Tools:** mixOmics (`block.splsda`, `perf`), a hand-written nested CV loop.

## 9. Differential co-expression: when correlations change but means don't
**Status:** idea · **Builds on:** your DGCA / MEGENA project

- **The struggle:** gene pairs can rewire between conditions with no change in expression level, and differential
  expression never sees it. Testing a difference in correlation needs far more samples than people expect.
- **Experiment:** simulate pairs whose correlation changes between groups. Test with Fisher's z, show power curves
  by sample size, and show what happens to false discoveries across many pairs. Extend to a pair across layers
  (mRNA vs protein, or gene vs metabolite).
- **Real data:** a public RNA-seq set with two conditions; optionally run DGCA.
- **Tools:** base R, `DGCA`.

## 10. Lost in translation: how many features survive mapping genes, proteins and metabolites to each other
**Status:** idea

- **The struggle:** integrating layers means mapping IDs (Ensembl ↔ gene symbol ↔ UniProt ↔ KEGG/HMDB/ChEBI).
  One-to-many and many-to-one mappings quietly drop or duplicate features, and the choice changes pathway results.
- **Experiment:** take a real feature list from each layer and map them step by step. Count what's kept,
  duplicated and lost at each step in a flow table. Show two reasonable collapse rules giving different pathway
  results.
- **Real data:** feature lists from any public study used in the posts above.
- **Tools:** `biomaRt` / `org.Hs.eg.db`, `KEGGREST`, UniProt REST.

---

### Spare ideas
- Confounded batch and biology when each omics layer was run in different batches.
- Power and sample size for multi-omics integration studies.
- Normalizing metabolomics: PQN versus total-ion versus internal standards, judged on known dilutions.
