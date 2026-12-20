# Blog topic backlog: multi-omics data analysis

Goal: show real understanding of multi-omics analysis through problems practitioners actually get stuck on, not
standard workflows. Every post follows the house pattern (see `.claude/skills/ak-blog-writer/`): simulate data where
the truth is known, show the common approach failing, show why with a little math, fix it, confirm on public data,
and print every result from a script that was really run.

Status: `idea` → `drafting` → `published`. Topic 2 is dated at publication (2026). The other nine fill 2022–2025:
each has a **planned date**, and everything a post uses (data, package functions, references) must have existed on
that date. See "Posts with a past publication date" in the skill. Dates were drawn at random, one in each of nine
equal slices from April 2022 to December 2025. Topics 16–25 have planned dates chosen to close the remaining
gaps (2020–2026); topics 11–15 are dated at publication.

---

## 1. Why concatenated PCA on multi-omics is just PCA on your biggest dataset
**Planned date:** 2022-08-03 · **Status:** drafted, ready for review (`_rmd/concatenated-pca-multiomics.Rmd`) · **Builds on:** the PCA post

- **The struggle:** people paste RNA-seq (20,000 genes), proteomics (5,000) and metabolomics (300) side by side
  and run PCA or clustering. The block with the most features (and the most variance) decides the result, and the
  metabolites contribute almost nothing.
- **Experiment:** simulate three blocks that share one hidden factor, but give it to the smallest block most
  strongly. Show that concatenated PCA misses it. Then derive and apply block weighting: scale each block by its
  first singular value (Multiple Factor Analysis) or by 1/√(number of features), and recover the factor.
  Compare variance explained per block before and after.
- **Real data:** `breast.TCGA` from mixOmics (in the package since 2017), file `data/breast.TCGA.rda` from the
  mixOmicsTeam/mixOmics GitHub repo, cached in `_rmd/data/`.
- **Tools:** base R `svd()`, `prcomp()`, FactoMineR `MFA()`.
- **Added 2026-12-12:** a text-only "Beyond MFA" section after the conclusion. It is a table matching each question
  to a method (MOFA/MOFA+, MCIA, JIVE/AJIVE, RGCCA/sGCCA, DIABLO, SNF) plus general advice. It cites only work
  published before 2022-08-03; all DOIs were checked on Crossref, and the Cantini 2021 claim against its abstract.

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
**Planned date:** 2022-09-10 · **Status:** drafted, ready for review (`_rmd/metabolomics-signal-drift-qc-correction.Rmd`)

- **The struggle:** intensity drifts across a run of hundreds of injections. Uncorrected, run order looks like
  biology; over-corrected with a too-flexible curve, real signal is removed.
- **Experiment:** simulate features with run-order drift and a batch step, plus a pooled QC every 10 injections.
  Fit LOESS on QCs (QC-RLSC). Show what span does (under- versus over-fitting). Judge by QC RSD and by recovery of a
  known group difference.
- **Real data:** MTBLS79 (MetaboLights, Kirwan et al. 2014 Sci Data): DIMS of 20 cow and sheep serum samples run
  repeatedly in 8 batches over 7 days with pooled QCs. File `data/MTBLS79.rda` from the
  computational-metabolomics/pmp GitHub repo (in pmp since 2019), cached in `_rmd/data/`.
- **Tools:** base R `loess()` (QC-RLSC written by hand).

## 4. Metabolite pathway enrichment is only as good as your background list
**Planned date:** 2023-03-19 · **Status:** drafted, ready for review (`_rmd/metabolite-enrichment-background.Rmd`)

- **The struggle:** over-representation analysis against "all metabolites in KEGG" in place of "metabolites the
  platform can actually measure" inflates significance. Pathways with many detectable metabolites dominate.
- **Experiment:** simulate a platform that detects only part of each pathway. Draw random "significant" lists with
  no real signal. Show how many pathways come out significant with the wrong background versus the measured one.
  Explain the hypergeometric test with a small worked example first.
- **Real data:** Yachida et al. 2019 colorectal cancer stool metabolomics and a KEGG human pathway–compound table,
  both from the cwieder/metabolomics-ORA repo (Wieder et al. 2021), pinned to commits `61dfc7b` (2021-04-07) and
  `2985058` (2021-03-18). Cached in `_rmd/data/`. No live KEGG queries (they would return today's KEGG).
- **Tools:** base R `phyper()`.
- **Forum evidence:** enrichment questions rose from 4.4% to 6.9% of Bioconductor support questions (2021 vs
  2023–26), the fastest-growing analysis theme there (`~/blog-research/qa-forums`).

## 5. Microbiome meets metabolome: spurious correlations from compositional data
**Planned date:** 2023-09-25 · **Status:** drafted, ready for review (`_rmd/compositional-microbiome-metabolome.Rmd`) · **Builds on:** your microbiology background

- **The struggle:** relative abundances sum to one, so taxa look correlated (often negatively) even when they're
  independent. Correlating them with metabolites inherits the problem.
- **Experiment:** 40 independent taxa closed to proportions: 14% false-positive pairs, 64% on log proportions, 6.5%
  with CLR. A metabolite made by the dominant taxon correlates with 32 of 39 unrelated taxa as proportions, 2 with
  CLR. Proportionality (log-ratio variance, rho) by hand. Then CLR's limit: when a guild of 10 of 40 taxa moves
  together, CLR calls 89% of unrelated taxa associated.
- **Real data:** Franzosa et al. 2019 IBD stool metagenomes and metabolomes (220 samples), curated by Muller et al.
  2022, from borenstein-lab/microbiome-metabolome-curated-data pinned to commit `c0a50b9` (2023-02-07); genera,
  metabolites, metadata and metabolite map cached in `_rmd/data/franzosa_*`. Both tables are closed (metabolites to
  1e6 per LC-MS method). Proportion and CLR disagree on 14,629 of 49,910 genus–metabolite pairs, driven by diversity (the
  CLR's reference tracks Shannon diversity, r = 0.94). Drop-one-genus test: 430–1,107 calls change with proportions,
  135–442 with CLR.
- **Tools:** base R only (CLR, log-ratio variance and rho written by hand; `propr` cited, not used).

## 6. Is this the same patient? Catching sample swaps across omics layers
**Planned date:** 2024-02-19 · **Status:** drafted, ready for review (`_rmd/sample-swaps-multiomics.Rmd`)

- **The struggle:** a label swap between the RNA and protein (or genotype) data silently weakens every
  integrative result. Few pipelines check for it.
- **Experiment:** 60 simulated patients, two planted swaps and one sample from outside the study. Raw
  sample–sample correlation finds the own partner for 58% (the cleanest sample wins); gene-centred correlation
  finds all 55 correct ones and flags exactly the 5 planted problems. `clue::solve_LSAP` puts both swaps back and
  leaves the outside sample alone. Genes needed: about 100 of the most concordant, or about 500 random.
- **Real data:** CPTAC colon (Vasaikar et al. 2019), from cBioPortal datahub `coad_cptac_2019` pinned to commit
  `2277f47` (2023-12-11); RNA, protein and clinical tables cached in `_rmd/data/coad_cptac_*`. 96 tumours, 4,230
  genes. Own partner best for 41% raw, 92% centred, 98% with the 200 most concordant genes. Two tumours (05CO002,
  09CO019) have RNA that does not match their own protein and has no partner in the data; described cautiously,
  not called mislabelled. XIST disagrees with recorded sex for two other tumours. Planted swaps: the 100–200 most
  concordant genes flag and fix all of them with no false flags.
- **Tools:** base R, `clue::solve_LSAP()`.

## 7. Why mRNA and protein barely correlate (and how much of that is just noise)
**Planned date:** 2024-05-09 · **Status:** drafted, ready for review (`_rmd/mrna-protein-correlation-noise.Rmd`) · **Builds on:** the simple linear regression post

- **The struggle:** "mRNA explains only 40% of protein" gets quoted as biology, but measurement error alone pulls
  correlations towards zero (regression dilution).
- **Experiment:** 300 simulated genes, 74 samples, two measurements per layer. True median 0.80 observed as 0.52;
  Spearman's correction with replicate reliabilities gives 0.83, but 7% of genes come out above 1. Replicates that
  share half the mRNA error under-correct (0.78). Across-gene vs across-sample correlation explained in the
  Background (TMT/RPPA ratios cannot give the across-gene version).
- **Real data:** TCGA breast, 74 tumours with RNA-seq, Agilent microarray, CPTAC mass spectrometry (Mertins 2016)
  and RPPA, from cBioPortal datahub `brca_tcga` pinned to commit `407b2a4` (2024-01-13); full files kept in
  `_rmd/data/brca_tcga_*` (about 300 MB, git-ignored). Genome-wide (5,929 genes): RNA-seq vs MS median 0.45, mRNA
  reliability 0.81, mRNA-corrected 0.52. 107 genes measured four ways: raw 0.57, corrected 0.82 (bootstrap 95% CI
  0.78–0.88); caveats on RPPA panel choice, antibody specificity, separate labs, shared RNA extract.
- **Tools:** base R.

## 8. Your multi-omics biomarker signature is probably overfit: a demonstration on pure noise
**Planned date:** 2024-10-11 · **Status:** drafted, ready for review (`_rmd/overfit-multiomics-signature.Rmd`) · **Builds on:** the principle of inference post

- **The struggle:** with thousands of features and a few dozen samples, integrative classifiers separate groups
  perfectly, even on random data, when features are chosen on the full dataset before cross-validation.
- **Experiment:** 40 samples, three noise blocks (2,000 / 500 / 200), top-k |t| per block plus nearest centroid,
  all written by hand. 200 noise datasets: leaky CV median 100%, honest CV 47.5%. Leak grows with block size.
  Tuning k and reporting the best: 57.5% vs nested CV 50%. Permutation test of the whole pipeline exposes the leak.
- **Real data:** `breast.TCGA` (mixOmics, pinned to commit `6d8fe21`, 2024-08-30; file unchanged since 2018). Real
  subtypes: leaky 95.6% vs honest 94.8% (strong signal hides the leak); honest CV 87.6% vs independent test set
  88.6%. Shuffled labels: leaky 52.7% vs honest 36.0% (chance 33%).
- **Tools:** base R only (mixOmics/DIABLO cited, not installed).

## 9. Differential co-expression: when correlations change but means don't
**Planned date:** 2025-02-17 · **Status:** drafted, ready for review (`_rmd/differential-coexpression.Rmd`)

- **The struggle:** gene pairs can rewire between conditions with no change in expression level, and differential
  expression never sees it. Testing a difference in correlation needs far more samples than people expect, and a
  change in correlation is not proof of rewiring.
- **Experiment:** Fisher's z test by hand; null check (type I error 5.3% at n = 30). Closed-form power and sample
  size, checked by simulation: 0.6 vs 0 needs 36 per group for one pair, 205 for all pairs among 10,000 genes
  (0.3 vs 0: 167 and 1,012). Three ways to change r without rewiring: hidden subpopulation, different spread (same
  slope), different measurement noise (links to topic 7).
- **Real data:** TCGA breast RNA-seq, ER-positive (812) vs ER-negative (238) by IHC, 500 most variable genes, from
  cBioPortal datahub `brca_tcga` pinned to commit `407b2a4` (2024-01-13; same files as topic 7 plus
  `data_clinical_patient.txt`). 40,039 of 124,750 pairs at q < 0.05 (32%). Top pairs are basal genes (KRT5,
  COL17A1, DSC3, GABRP), coupled in ER+ only; KRT5–COL17A1 0.87 vs 0.35, adjusting for adipocyte and myoepithelial
  scores only lowers ER+ to 0.77 (written as an open question, not as composition). Subsampling recovers 1.1% of the
  3,656 strong pairs at 20 per group, 22% at 50, 71% at 100, 99.7% at 200.
- **Tools:** base R (DGCA cited, not installed).

## 10. Lost in translation: how many features survive mapping genes, proteins and metabolites
**Planned date:** 2025-11-08 · **Status:** drafted, ready for review (`_rmd/id-mapping-multiomics.Rmd`)

- **The struggle:** integrating layers means mapping IDs (Ensembl ↔ gene symbol ↔ UniProt ↔ KEGG/HMDB/ChEBI).
  One-to-many and many-to-one mappings quietly drop or duplicate features, and the choice changes pathway results.
- **Experiment:** duplicated peaks per compound in a hypergeometric pathway test, no real enrichment: false positive
  rate 3.2% at one peak per compound, 11.2% at two, 20.8% at four when every peak is counted; collapsing to one
  value per compound stays near 3%.
- **Real data (genes):** TCGA breast RNA-seq symbols + Entrez IDs (20,531 rows) and CPTAC protein symbols (10,600
  proteins, 74 tumours), cBioPortal datahub `brca_tcga` commit `407b2a4` (2024-01-13), against the HGNC complete
  set of 2025-10-07 (monthly archive, published 2025-10-14; `_rmd/data/hgnc_complete_set_2025-10-07.txt`). Exact
  symbol match 88.6%, Entrez then symbol history 99.2%. RNA–protein matches 9,730 by raw symbol vs 10,494 by HGNC
  ID. **That HGNC snapshot has 53 approved symbols damaged spreadsheet-style** ("ARL 1.00" with a non-breaking
  space, CYP2E1 → "CYP 20.00"); Entrez/HGNC IDs intact; 43 TCGA symbols not found because of it, and ARL1, NPR2,
  SIT1 map to the wrong gene through aliases. Checked 2026-12-04: the live HGNC records (REST) are correct.
- **Real data (metabolites):** Franzosa 2019 via the Borenstein curated collection, commit `c0a50b9` (as topic 5),
  and the KEGG pathway table from topic 4 (`2985058`, 2021). 8,848 features → 466 named → 237 with KEGG ID → 174
  compounds → 131 in a pathway. CD vs control ORA: 7 pathways at p < 0.05 counting every feature, 2 after
  collapsing (most abundant feature or any feature); cholate (8 features), arachidonic acid (5), sphingosine (4).
- **Tools:** base R + data.table (no org.Hs.eg.db/biomaRt/UniProt queries, which would return today's mappings).
- **Forum evidence:** ID mapping and annotation are 7.7% of Bioconductor support questions (2023–26), one of
  the largest themes; well-viewed unsolved examples: clusterProfiler "No gene can be mapped" (2,000 views),
  AnnotationDbi "None of the keys entered are valid keys" (3,000 views).


---

### Forum-backed topics: bulk and single-cell expression

Added 2026-12-04 from the Q&A forum study (`~/blog-research/qa-forums`, see its README): these are method questions
with thousands of views on Bioconductor support, Bioinformatics SE, Stack Overflow and scverse that often have no
accepted answer. They are not multi-omics, but they are where most readers are stuck, and they show the same skills.
No planned date: dated at publication. View counts are from the forum on 2026-12-04.

## 11. limma, edgeR and DESeq2 gave me different gene lists: which one is wrong?
**Planned date:** none (dated at publication) · **Status:** drafted, ready for review (`_rmd/limma-edger-deseq2-different-lists.Rmd`)

- **The struggle:** the same counts through three standard tools give overlapping but different DE lists, and people
  conclude one tool is broken or pick the list they like. "Limma vs deseq2 results" (12,000 views, unsolved),
  "Choosing between voomLmFit() and dream() when they identify very different sets of DEGs", "limma moderated t test
  vs stat_compare_means: why do the values differ?".
- **Experiment:** simulate negative-binomial counts with known DE genes, varying library size, dispersion and sample
  size. Run DESeq2, edgeR quasi-likelihood, limma-voom and a plain t-test on log-CPM. Score each against the truth
  (FDR, power). Show that the tools rank genes almost the same and disagree mainly near the cutoff, for low counts and
  with outlier samples; explain with the mean–variance model and with variance moderation (borrowing strength across
  genes), which is also why the plain t-test differs.
- **Real data:** `airway` (Bioconductor, 2014) for agreement between tools; ERCC spike-ins with known ratios (e.g.
  SEQC/MAQC-III) for truth.
- **Tools:** DESeq2, edgeR, limma.

## 12. What DESeq2's log2 fold change is (and why it can disagree with your normalized counts)
**Planned date:** none (dated at publication) · **Status:** drafted, ready for review (`_rmd/deseq2-log2-fold-change.Rmd`)

- **The struggle:** "how to interpret log fold change (log2FC)" (13,600 views on Stack Overflow), "Interpretation of
  Log 2 fold change" (9,100), "Why does DESeq2 give negative log2 fold change ... when normalized counts are
  higher" (4,700), "Dispersion plot interpretation" (11,000), "how to shrink LFC for pairwise comparisons having
  multiple groups".
- **Experiment:** simulate counts with known fold changes and covariates. Compare the ratio of mean normalized counts
  with the model's coefficient (they differ once the design has other terms), show huge unstable LFCs for low counts,
  then shrinkage (apeglm, ashr, normal) against the truth. Read the dispersion plot on data where the truth is known.
- **Real data:** `airway` (treatment plus cell line in the design).
- **Tools:** DESeq2, apeglm, ashr.

## 13. Batch in the design or batch removed from the data? Why your PCA didn't change
**Planned date:** none (dated at publication) · **Status:** drafted, ready for review (`_rmd/batch-design-vs-removebatcheffect.Rmd`) · **Replaces the spare idea** on confounded batch

- **The struggle:** "Why did PCA plots look exactly the same after adjusting for batch covariate in DESeq2 design?"
  (3,600 views, unsolved), "Best way to do RNA-seq analysis for a small number of samples from 2 batches" (7,400),
  "Should I perform batch correction of normalized RNA-seq counts prior to GSVA?" (4,600). Batch questions rose from
  2.5% to 3.7% of Bioconductor support questions.
- **Experiment:** simulate batch plus condition, balanced, partly confounded and fully confounded. Compare batch in
  the design, `removeBatchEffect()` then testing (falsely confident: the lost degrees of freedom are ignored) and
  ComBat-seq. Show that a design term changes the test, not the data, so PCA is unchanged by design; correct data
  only for plots; and that full confounding cannot be fixed by any method.
- **Real data:** a public RNA-seq set with two batches (e.g. `bladderbatch` for microarray, or a GEO series run in
  two batches).
- **Tools:** limma, DESeq2, sva `ComBat_seq()`.

## 14. Replicates are not all equal: technical replicates, paired samples and pseudobulk
**Planned date:** none (dated at publication) · **Status:** drafted, ready for review (`_rmd/pseudoreplication-pseudobulk-replicates.Rmd`)

- **The struggle:** "limma duplicateCorrelation appropriate where some blocks cross condition" (7,500 views),
  "Blocking vs duplicateCorrelation for unbalanced designs", "Best practices for handling technical replicates"
  (3,100), "Right way to pseudobulk donors across replicates in edgeR" (6,400), "Pseudobulk DE gene analysis in
  scverse" (3,600), "Differential expression using Scanpy" (3,400). Pseudobulk is a rising theme.
- **Experiment:** simulate cells nested in donors nested in conditions, with donor-to-donor variation and no true
  effect. Test per cell (Wilcoxon, as `rank_genes_groups` does), per donor (pseudobulk) and with a mixed model or
  `duplicateCorrelation()`. Show the per-cell false-positive rate exploding (pseudoreplication) and pseudobulk
  holding it. Then the bulk case: technical replicates summed versus treated as independent samples.
- **Real data:** Kang et al. 2018 PBMC interferon-β data (`muscData`, Bioconductor ExperimentHub).
- **Tools:** edgeR, limma `duplicateCorrelation()`, base R `wilcox.test()`.

## 15. GSEA, GSVA and ssGSEA answer three different questions
**Planned date:** none (dated at publication) · **Status:** drafted, ready for review (`_rmd/gsea-gsva-ssgsea.Rmd`) · **Builds on:** topic 4

- **The struggle:** "GSVA and ssGSEA output differences" (15,000 views, unsolved), "GSVA ssGSEA vs. Broad
  implementation of ssGSEA" (6,100), "GSEA vs GSVA: pros and cons" (1,900, no answer), "How should I run ssGSEA
  Hallmark enrichment analysis?" (10,000).
- **Experiment:** simulate expression with gene sets that change in different ways: all genes a little, a few genes
  a lot, and correlated but unchanged. Run over-representation, pre-ranked GSEA (fgsea), GSVA and ssGSEA followed by
  limma on the scores. Show competitive versus self-contained nulls, that GSVA scores depend on which other samples
  are in the run while ssGSEA's do not, and what normalization does to each.
- **Real data:** `airway` or a TCGA subset with MSigDB Hallmark sets (`msigdbr`).
- **Tools:** fgsea, GSVA, msigdbr, limma.

---

### Gap-filling topics 16–25 (added 2026-12-08)

Ten more posts, each with a planned date chosen to fill the gaps between published posts and the drafts above (the
largest were Feb 2020 → Jun 2021 and Nov 2025 → Nov 2026). With these in place no gap from 2020 on is longer than
about five months. The rules in "Posts with a past publication date" apply to every one: data, packages and
references must predate the planned date. Forum counts are from `~/blog-research/qa-forums` (fetched 2026-12-04).
Real-data sources marked "to confirm" still need a pinned version dated before the post.

## 16. Survival analysis in R: censoring, Kaplan–Meier by hand, and the "best cutpoint" trap
**Planned date:** 2020-08-19 · **Status:** drafted, ready for review (`_rmd/survival-analysis-r-cutpoint.Rmd`) · **Builds on:** the expected value and chi-square posts

- **The struggle:** "KM plot for gene of interest (e.g. TP53) using TCGA", "I need to calculate the survival rate of
  TCGA databases", "Which is the best type of data for correlation or survival analysis" (38 survival questions,
  35,000 views). People drop censored patients or count them as deaths, then split a gene at the cutpoint with the
  smallest log-rank p-value.
- **Experiment:** two simulated groups of 150, exponential survival, true median 23.1 months, HR 2, censoring 30%
  and 50%. Over 1,000 studies, dropping censored patients gives medians of 12.6 / 8.5 months and counting them as
  deaths 17.4 / 11.6, with the HR shrunk to 1.28–1.64; KM (23.3 / 23.2) and Cox (2.01 / 2.00) stay on target. KM,
  log-rank (O−E, hypergeometric variance) and the Cox partial likelihood by hand match `survfit` / `survdiff` /
  `coxph(ties = "breslow")`. Null gene, best of 81 cutpoints (10th–90th percentile) via a matrix-product log-rank:
  41.4% "significant" over 2,000 studies vs 5.9% median split and 5.0% continuous Cox; Altman/Lausen–Schumacher
  correction 4.1% (raw min-p must be below 0.0028 for a 5% error rate).
- **Real data:** TCGA BRCA from cBioPortal datahub `brca_tcga` pinned to commit `a9a814d` (2020-06-06, "Migrate
  survival data"): `data_bcr_clinical_data_patient.txt` and `data_RNA_Seq_v2_expression_median.txt`, cached as
  `_rmd/data/brca_tcga_2020_*` (RNA 192 MB) plus `survival-analysis-r-cutpoint_scan.rds`. 1,094 patients, 151 deaths,
  86% censored; naive medians 27.9 (all as deaths) and 41.8 (deaths only) vs KM 129.5 months; reverse-KM follow-up
  31.3 months. Stage IV HR 12.1 vs stage I (age-adjusted; `cox.zph` p = 0.007 for stage). ER: HR 0.73, p = 0.10, but
  `cox.zph` p = 0.012 and the curves cross near 115 months. 15,046 genes (cumulative-sum log-rank, vectorised Cox
  score test, one 999-permutation null): shuffled survival, best cutpoint flags 42.4% vs 5.7% continuous Cox, 5.8%
  median split, 4.9% permutation-adjusted; real survival 52.7% vs 12.9%. TP53 continuous p = 0.23, best cut 0.014,
  adjusted 0.15. Gene symbols in this 2020 file are partly wrong (Entrez 7157 TP53 labelled "LOC146749", FOXM1
  "MPP-2", CCND1 "LOC88572"), so genes are indexed by Entrez ID (possible link to topic 10). TCGA-CDR (Liu et al.
  2018) cited: for BRCA OS needs longer follow-up, PFI/DFI recommended.
- **Open questions:** the example seeds were chosen (the null-gene example says so in the post; the single-study
  example seed 2021 was picked so the true HR falls inside the CI, which the post does not say). Comment on FOXM1
  (median split p = 0.018, continuous 0.46)? Use PFI from the TCGA-CDR table (another download)?
- **Tools:** survival (`Surv`, `survfit`, `survdiff`, `coxph`, `cox.zph`), data.table, matrixStats, base R plots.

## 17. CPM, TPM, TMM or DESeq2 size factors: what each normalization removes and when to use which
**Planned date:** 2020-12-09 · **Status:** drafted, ready for review (`_rmd/rnaseq-normalization-cpm-tpm-tmm.Rmd`)

- **The struggle:** the largest theme on the forums (505 questions, 1.16 million views): "Confused about the CPM and
  TMM normalization in edgeR" (36,000 views), "Difference between CPM and TPM and which one for downstream analysis?"
  (27,000), "Is it possible to use TPM in DESeq2?" (15,000).
- **Experiment:** 10,000 genes, 3 vs 3; the 20 biggest genes go up 5-fold, nothing else changes. CPM shifts every
  unchanged gene by −0.55 log2 and TPM by −0.37 (predicted −0.56 / −0.37 from the totals); edgeR with library size
  only calls 3,214 false DE genes, TMM 2; DESeq2 with library-size factors 3,384, median of ratios 10 (all 20 real
  genes found every time). TMM and median-of-ratios by hand = `calcNormFactors()` / `estimateSizeFactors()`
  (`all.equal` TRUE). TPM is CPM with another per-sample divisor; Poisson demo of why neither goes into a count model.
- **Real data:** SEQC/MAQC-III BGI gene counts from Bioconductor `seqc` 1.24.0 (BioC 3.12, Date/Publication
  2020-10-29; A–D × 5 libraries, 16 lanes summed, RefSeq lengths, 92 ERCCs) plus the ERCC92 concentration table
  (Thermo `cms_095046.txt`, published with the kit). Cached: `_rmd/data/seqc_1.24.0.tar.gz` (**188 MB**),
  `_rmd/data/seqc/data/ILM_refseq_gene_BGI.rda`, `_rmd/data/ercc92_cms_095046.txt`. GSE49712 was not usable (only A
  and B). B vs A zero lines: TMM −0.31, DESeq2 −0.30, TPM −0.28 (brain reads come from longer genes: harmonic mean
  length 2,741 vs 2,252 nt), ERCC +0.42. Mixtures give A/B mRNA content 1.26 (C) and 1.24 (D); spike-ins 1.34. C vs D
  against the mixture truth: same spread for all (MAD 0.051–0.053), median error CPM −0.16 (predicted −0.16), TPM
  −0.30, TMM −0.31, DESeq2 −0.29, ERCC +0.05. ERCC reads grow with length^0.26, not length^1 (TPM over-corrects
  here). Dropping the top 10–1,000 genes barely moves the CPM–TMM gap: real composition differences are spread
  across many genes.
- **Open questions:** keep the 188 MB tarball (only one 6 MB file is extracted)? The Thermo ERCC URL may move.
  TaqMan qPCR (1,044 genes, A–D, same package) left out for length.
- **Tools:** base R; edgeR and DESeq2 for the checks and DE runs.

## 18. Interaction terms: testing a difference of differences (not comparing two gene lists)
**Planned date:** 2021-10-06 · **Status:** drafted, ready for review (`_rmd/interaction-terms-difference-of-differences.Rmd`) · **Builds on:** the one-way ANOVA post

- **The struggle:** 214 design/contrast questions, 420,000 views: "Understanding DESeq2 design, contrast and
  results" (12,600), "DESeq2 how to specify contrast to test difference of differences" (6,900), "Making contrasts
  for multiple treatment groups" (6,500). The common shortcut is to run DE in each genotype and call genes
  "significant in one but not the other" genotype-specific. (Forum titles left out of the post: their dates could
  not be confirmed as earlier than 2021-10.)
- **Experiment:** 2 × 2 genotype × stress, 3 replicates per cell, 6,000 simulated NB genes (1,500 same response in
  both genotypes, 300 different: wt only, mutant only, opposite). Two lists (DESeq2 in each genotype) call 625 genes
  specific, 71% wrong (351 same-response, 91 non-responders), and catch 6 of 100 opposite responders. Interaction
  test: 242/300 (DESeq2) and 239/300 (limma), 5.5% and 3.6% false calls. Wrong "specific" calls follow 2p(1−p),
  peaking at 53%. Design matrix by hand (treatment vs cell-means coding), β3 = difference of cell-mean differences,
  interaction SE √2 larger, interaction F = t² (link to the ANOVA post). Gelman & Stern one-gene z-test.
- **Real data:** `fission` 1.12.0 source tarball, Bioconductor 3.13 (RELEASE_3_13 commit 30ac716, 2021-05-19;
  Leong et al. 2014, GEO GSE56761), cached as `_rmd/data/fission_1.12.0.tar.gz`, `_rmd/data/fission/` and two
  `interaction-terms-difference-of-differences_*.rds`. 36 samples, wt vs atf21Δ, 0–180 min sorbitol. Each time
  point vs 0 min: 363–1,137 genes "significant in one strain only" vs 0–7 (DESeq2) and 0 (limma) interaction genes.
  At 30 min: 1,131 vs 0; 95% move the same way in both strains, fold changes r = 0.70. Time-course LRT: 8 genes
  (atf21, urg1–3, …); limma F test 1 (urg3).
- **Open questions:** limma-voom and DESeq2 disagree on the real interaction genes (atf21 padj 0.44 vs 7.6e-16;
  its time-0 counts are 4, 1, 4); reported neutrally. The atf21Δ strain still has many reads on the atf21 locus
  (672, 509, 899 at 30 min); the post only says the deletion "does not remove everything that is counted there".
- **Tools:** DESeq2 (`results(name=)`, contrasts, LRT), limma-voom (`makeContrasts`, F test), edgeR
  `calcNormFactors`, base R `model.matrix`/`lm`/`anova`.

## 19. Why is my adjusted p-value NA (or 1)? Filtering, outliers and reading the p-value histogram
**Planned date:** 2022-12-07 · **Status:** drafted, ready for review (`_rmd/padj-na-independent-filtering.Rmd`)

- **The struggle:** 99 filtering and FDR questions, 230,000 views: "What does an FDR value of 1 in RNA-seq mean?"
  (16,000), "Question about the filterByExpr function inputs" (12,000), "DESeq2: some genes have empty pvalue and
  padj" (5,800), "Pre-filtering, adjusting independent filtering, or lfcThreshold()?" (8,600).
- **Experiment:** 12,000 simulated genes (3 vs 3, 600 DE, wide log-normal means, 6 planted outliers). DESeq2 NAs:
  445 all-zero, 6 Cook's, 2,012 filtered below a mean of 2.02 (threshold reproduced by hand: lowess/RMSE rule,
  `all.equal` TRUE). edgeR exactTest: FDR = 1 for 88% of genes (p = 1 for only 13%); BH by hand (reversed cummin)
  equals `p.adjust`. Over 20 replicates, mean-count filters raise power with FDR 0.075–0.083 (none 0.061;
  DESeq2 automatic 0.076, more calls in 20/20; `filterByExpr` 0.083). Filters that are not independent break it:
  |LFC| > 1 0.116, mean > 5 & |LFC| > 1 0.277, |Wald| > 1 0.206. Histogram shapes: flat; spike at 0; a hill from
  low-count genes (not a wrong-model sign); a paired design fitted without subject rises towards 1 (43 vs 742 DE of
  800).
- **Real data:** pasilla 1.26.0 (Bioconductor 3.16 source tarball, Date/Publication 2022-11-03; Brooks et al. 2011),
  `inst/extdata/pasilla_gene_counts.tsv` and `pasilla_sample_annotation.csv`, cached as
  `_rmd/data/pasilla_1.26.0.tar.gz`, `_rmd/data/pasilla_1.26.0/` and `padj-na-independent-filtering_replicates.rds`.
  DESeq2 `~ type + condition`: 2,240 all-zero, 0 Cook's, 3,560 filtered (threshold 3.9); 1,330 DE vs 1,186
  unfiltered. edgeR exact FDR = 1 for 74%. `filterByExpr()` keeps 7,919 genes and calls 1,353 (1,318 shared with
  DESeq2). Dropping library type from the design costs 269 DE genes.
- **Caveats:** the filter rule was checked in the installed DESeq2 1.46, not in 1.38 (the release at the post date);
  the rule is believed older. Law et al. (F1000Research) is cited in its 2018 v3.
- **Tools:** DESeq2 (`results`, `cooksCutoff`, `independentFiltering`, `metadata()$filterThreshold`), edgeR
  (`exactTest`, `filterByExpr`), base R `p.adjust`, `lowess`, ggplot2 (`size`).

## 20. Beta values or M-values? Statistics on a bounded methylation scale
**Planned date:** 2023-06-14 · **Status:** drafted, ready for review (`_rmd/methylation-beta-vs-m-values.Rmd`)

- **The struggle:** methylation is one of the larger Bioconductor themes (212 questions; minfi, EPIC arrays, DMRs).
  People run t-tests on beta values (0 to 1), whose variance depends on the mean, or report M-values that nobody can
  read.
- **Experiment:** methylated/unmethylated intensities simulated from a logit-scale truth (sd 0.25; background ~400,
  brightness ~10,000). The sd of beta falls from 0.064 in the middle to 0.020 near the edges while the sd of M stays
  0.37–0.44; the delta-method prediction ln2·β(1−β)·sd(M) fits at r = 0.998. 30,000 CpGs, 10% shifted by 0.8
  logits: an ordinary t-test is fine on either scale; the problem is limma's shared prior variance. limma on beta,
  3 vs 3: false positive rate 1.7% near 0 and 9.4% in the middle; power near 0 1.4% vs 17% for limma on M (10 vs
  10: 59% vs 76%). Moderated variance by hand equals `s2.post` (d0 3.5 on beta vs 150 on M); limma-trend on beta
  fixes most of it. Conclusion narrows Du et al. 2010: "test on M, report and filter on delta-beta".
- **Real data:** minfiData 0.46.0 (Bioconductor 3.17 source tarball, Date/Publication 2023-04-27), cached as
  `_rmd/data/minfiData_0.46.0.tar.gz` (78 MB) and `_rmd/data/minfiData_0.46.0/` (118 MB): `getBeta(offset = 100)`
  and `getM` match by hand; X islands median beta 0.09 in men vs 0.56 in women. GEO GSE85311 (38 PBMC 450k, 27 M /
  11 F; submitted 2016-08-08, public 2020-10-01; raw methylated/unmethylated intensities), cached as
  `_rmd/data/GSE85311_Unmethylated_and_methylated_signal_intensities.csv.gz` (102 MB), `GSE85311_samples.txt` and
  `methylation-beta-vs-m-values_gse85311.rds` (30 MB). Same mean–variance shape (sd of beta 0.012–0.051, of M
  0.24–0.33). Random 4 vs 4 splits of the men: false positive rate near 0 2.1% (beta) vs 4.9% (M), middle 7.6% vs
  6.1%. X chromosome, 3 women vs 3 men, moderate differences (delta-beta 0.05–0.2): power 65% vs 81% near 0, 40%
  vs 58% near 1.
- **Open questions:** real data are messier (all methods slightly above 5% mid-range; limma-trend on beta 6.4% near
  1); GSE85311 has no linked paper, cited as the GEO series (Martens CR et al. 2016); the unpacked minfiData folder
  could be trimmed to `RGsetEx.rda`. Zhuang 2012 dropped as unconfirmed.
- **Tools:** minfi (`preprocessRaw`, `getBeta`, `getM`), limma (`eBayes`, `trend = TRUE`), data.table, base R,
  ggplot2.

## 21. WGCNA's soft threshold: what the power does, and whether your modules are real
**Planned date:** 2023-12-13 · **Status:** drafted, ready for review (`_rmd/wgcna-soft-threshold.Rmd`) · **Builds on:** the DGCA / MEGENA project

- **The struggle:** 162 WGCNA questions, 255,000 views: "DESeq2 normalization for WGCNA" (7,900), "Is it proper to
  compare two WGCNA matrices if they were raised to different power (soft threshold)?" (6,000), plus many on picking
  the power when the scale-free fit never reaches 0.8.
- **Experiment:** adjacency |r|^β by hand vs `adjacency()`, scale-free R² by hand vs `pickSoftThreshold` (identical;
  WGCNA's `SFT.R.sq` is unsigned). Pure noise passes R² > 0.85 in 73% of 60 matrices (power 16 recommended on one,
  mean k 0.022), but `blockwiseModules` finds 0 modules: the tree cut protects you, not the fit. Simulated counts with
  5 modules + 1,200 free genes: ARI on vst 0.19 / 0.69 / 0.99 at n = 20 / 50 / 150; raw counts give 8 modules and
  ARI ≤ 0.54 (library size, median r 0.52). At n = 20, 54% of free genes absorbed (67% expected from the chance of
  kME ≥ 0.3). The power only trades leaking free genes against modules going grey; no power rescues n = 20 (best ARI
  0.37). 80% resampling keeps 88% of true members and 14% of hitchhikers at a 90% stability cut (`blockwiseModules`
  calls `set.seed(54321)` internally, so subsets must be drawn first).
- **Real data:** TCGA BRCA RSEM from cBioPortal datahub `brca_tcga`, commit `2277f47` (2023-12-11); its LFS sha256
  equals that of the cached `_rmd/data/brca_tcga_data_mrna_seq_v2_rsem.txt` (from `407b2a4`), so the same file is
  reused; working set cached as `_rmd/data/wgcna-soft-threshold_brca_top2000.rds` (15 MB). 1,093 primary tumours,
  2,000 most variable genes, log2(x+1) (RSEM values, so no vst/raw comparison on real data). Power 4 (slope −1.3);
  a shuffled copy reaches max R² 0.56. Modules: basal, ER, adipose/stroma, T cell, fibroblast. Subsets of 20 / 50 /
  150 tumours: ARI 0.12 / 0.33 / 0.54; 30 top hubs kept (median ≥ 93%) from about 50 tumours, but gene-list Jaccard
  only 0.61–0.76 at 150. Power 4 vs 6 on random halves: connectivity differs by a factor of 6.3, ranking Spearman
  0.96.
- **Open questions:** first knit without caches takes ~10 min (15 s cached); is "keep genes stable in ≥ 90% of
  resamples" a default to recommend? The WGCNA FAQ (power-by-sample-size table) was unreachable, so not quoted.
- **Tools:** WGCNA (`pickSoftThreshold`, `blockwiseModules`, `adjacency`, `moduleEigengenes`), DESeq2 `vst()`,
  edgeR `cpm()`, mclust `adjustedRandIndex()`.

## 22. Is it the genes or the cells? Estimating cell-type proportions from bulk RNA
**Planned date:** 2024-07-17 · **Status:** drafted, ready for review (`_rmd/bulk-deconvolution-cell-proportions.Rmd`) · Topic 9 (later) can link back here

- **The struggle:** "Best deconvolution method", "CibersortX running error", "Scaling and normalization by
  deconvolution" (26 questions). The bigger problem is unasked: a bulk "DE gene" is often a change in cell-type mix.
- **Experiment:** 5 simulated cell types (NK made similar to T), 1,000 genes, 40 bulk samples mixed on the linear
  scale. Projected-gradient NNLS by hand equals `nnls::nnls`; RMSE 0.012–0.029 per cell type. Fitting on log2: RMSE
  0.020 → 0.060 (T −0.083, NK +0.074). NK left out of the reference: T absorbs 42% of the NK share, and 39 of the 40
  worst-fitted genes are NK markers. Composition-only DE (monocytes 22% → 46%, 50 truly changed genes): limma
  `~ group` gives 300 false positives; adding estimated proportions (minus one) gives 3 and keeps 43 of 50; with
  monocytes missing from the reference, 235 remain.
- **Real data:** Abbas et al. 2009, GEO GSE11058 series matrix (GPL570, 24 arrays; public 2009-07-07, sample values
  the original 2009 MAS5 submission; GEO regenerates the matrix file, so there is no pinned version), cached as
  `_rmd/data/GSE11058_series_matrix.txt.gz`. NNLS on all probes: RMSE 0.075, THP-1 +0.119 in every mixture, Jurkat
  ≤ 5% estimated as 0. Estimates are RNA shares, not cell shares: fitted RNA per cell relative to Jurkat IM-9 0.90,
  Raji 0.87, THP-1 1.55; corrected RMSE 0.031 (paper 0.028; this calibration is in-sample and the post says so).
  log2 fit 0.064. The two B-cell lines absorb each other's share when one is dropped. MixA vs MixB: 4,546 DE probes
  at 5% FDR; the mixing recipe predicts their fold changes at r = 0.94. The design adjustment cannot be shown on these
  data (proportions are constant within a mixture).
- **Open questions:** keep the in-sample RNA-per-cell calibration? The "THP-1 cells are larger" explanation is the
  agent's reasoning, not from the paper.
- **Tools:** base R (projected gradient), `nnls`, limma.

## 23. Choosing a clustering resolution, and why DE between your clusters is always significant
**Planned date:** 2025-06-11 · **Status:** drafted, ready for review (`_rmd/clustering-resolution-double-dipping.Rmd`)

- **The struggle:** "Finding the optimal resolution parameter in Seurat's FindClusters function" (17,800 views),
  "How to decide number of neighbors and resolution for Louvain clustering" (4,100), "Choosing a clustering
  resolution" (scverse, no answer).
- **Experiment:** 1,000 negative binomial cells (5 types in 3 lineages, depth sd 0.4), pipeline by hand in base R:
  SNN graph and `igraph::cluster_louvain` over resolutions 0.05–3. ARI vs the 5 types peaks at 0.914 (0.8–1.2), vs
  the lineages 1.0 at 0.05–0.2. Silhouette picks 3 clusters; stability > 0.95 only for 3–4 clusters, so both lean
  coarse. One-type data: 6 clusters at 0.8 and 1,012 of 1,959 genes as Wilcoxon "markers". Count splitting by hand
  (NB covariance between halves checked against ε(1−ε)μ²/b) plus Wilcoxon still gives 957, because the clusters
  follow depth (PC1 vs log depth r = 0.94); count splitting plus a quasi-Poisson score test with a depth offset
  (by hand, checked against glm's Rao test) gives 4.8% of p < 0.05 and 1 marker (same-data score test 6.8%).
  Cost of splitting on real types: the training half merged A1/A2 (ARI 0.616), 78% vs 90% of true markers found;
  with well-separated real types double dipping does little harm (5.5% vs 4.7% of null p < 0.05). Leiden not run
  (its resolution argument name changed across igraph versions).
- **Real data:** 10x PBMC 3k filtered matrix (cf.10xgenomics.com, Last-Modified 2016-05-27; Zheng et al. 2017),
  `_rmd/data/pbmc3k_filtered_gene_bc_matrices.tar.gz` extracted to `_rmd/data/pbmc3k/`, plus small
  `clustering-resolution-double-dipping_*.rds` caches. 2,638 cells × 13,656 genes after the Seurat-tutorial QC;
  9 clusters at resolution 0.5 (labels by marker scores + `clue::solve_LSAP`). Silhouette and stability prefer 5
  clusters (0.2); 0.5 is the most stable 9–12-cluster solution (0.91). Subclustering 712 naive CD4 T cells: 301
  markers the usual way, 172 double dipping on half the counts, 69 after count splitting, mostly memory-like genes
  (CCL5, S100A4, NKG7, GZMA).
- **Open questions:** the naive CD4 subset was chosen on all counts before splitting (argued fine for an obvious
  lineage); prose is ~3,950 words, so the Gao–Bien–Witten paragraph or the one-variable t-test demo could go.
- **Tools:** base R, Matrix, igraph (`cluster_louvain`, `compare`), cluster (`silhouette`), clue; count splitting,
  ARI, Wilcoxon and the depth-offset score test by hand (`countsplit` cited, not used; Neufeld et al. 2024 and Gao,
  Bien & Witten 2024, both online in 2022).

## 24. Normalizing metabolomics: total-ion, PQN or internal standards, judged on known dilutions
**Planned date:** 2026-03-18 · **Status:** drafted, ready for review (`_rmd/metabolomics-normalization-pqn.Rmd`) · **Promotes the spare idea** below

- **The struggle:** urine and other biofluids differ in dilution; total-ion-current normalization is the default,
  and it fails as soon as a few abundant metabolites truly change.
- **Experiment:** 40 samples × 100 metabolites, log-normal dilution factors (6.9-fold range), the 5 most abundant
  (50% of signal) up 2.5× in group B. Total normalization shifts all 95 unchanged metabolites by −0.87 log2
  (predicted −0.81 from log2(1+s(f−1))): 95/95 false positives, true log2FC 1.32 estimated as 0.51. PQN by hand
  (Dieterle 2006; shortcut form equal by `all.equal`): factor error SD 0.067 log2, 0 false positives, log2FC 1.30.
  Median 0.095 and a single internal standard with 15% error 0.175, both unbiased. Breakdown: with a growing share
  changing all upwards PQN's bias is 0.11 at 10%, 0.37 at 30%, 0.68 at 50%; balanced up/down stays within 0.03 up
  to 60%.
- **Real data:** Eisner et al. 2011 urine NMR cachexia (77 × 63 µM concentrations, 47 cachexic / 30 control; the
  MetaboAnalyst tutorial file), from GitHub metabolomicsworkbench/MetENP `inst/extdata/human_cachexia.csv` at commit
  `0766bfe` (2020-11-05), cached as `_rmd/data/human_cachexia.csv`. Creatinine, total and PQN factors correlate
  ≥ 0.95; 53/62 metabolites differ unnormalized (cachexic urine 2.9× more concentrated), 0–2 after normalization;
  creatinine not biased by group (p = 0.96). Planted on the 30 controls (200 splits, known dilutions): tripling
  hippurate, citrate and glycine gives total normalization a bias of 0.58 and 12.4/59 false positives; halving
  creatinine gives creatinine normalization −1.00 and 43/62; PQN ≤ 0.10 false positives in both. A pure dilution
  is recovered exactly by every method, so a dilution series alone cannot rank them.
- **Open questions:** confirm the wording that the cachexia concentrations "were already computed against a
  reference compound added to each NMR tube"; add PQN with a QC-sample reference or VSN variants?
- **Tools:** base R only (PQN, median and total by hand), ggplot2.

## 25. Where are my counts? AnnData's .X, .raw and layers, and what scanpy does to each (Python)
**Planned date:** 2026-07-15 · **Status:** drafted, ready for review (`_rmd/anndata-x-raw-layers.Rmd`) · **Builds on:** the Python data structures post

- **The struggle:** scverse questions on "All genes or highly variable genes?" (4,900), `.X` vs `.raw`, and
  `rank_genes_groups` after `regress_out` or scaling; the forum summary lists `.X` vs `.raw` as a recurring
  confusion.
- **Experiment:** 800 simulated cells (2 types), 2,000 genes, 100 DE genes with known log2 fold changes; a `where()`
  helper prints `.X`, `.raw` and layers after each scanpy step. Scaled X: 498 of 500 fold changes NaN (after
  centring the two group means have opposite signs, worked through by hand); scaling alone leaves t statistics
  unchanged (2e-6). `adata.raw = adata` shares the array in anndata ≥ 0.9 (issue #1139; 0.8 copied): `.raw` set
  first ends up holding log1p data, and scaling a dense unsubsetted object also scales `.raw` (1,989 of 2,000 NaN
  "on .raw"); a layer assigned without `.copy()` is changed in place by `normalize_total`. DE on the 500 HVGs finds
  69 of 100 vs 88 on all genes. Pearson-residual HVGs on log1p catch 26 DE genes vs 52 on counts; `seurat` on counts
  overflows (`seurat_v3` needs scikit-misc, not installed). Safe pattern (layers with `.copy()`, `layer=`
  arguments, scaled layer only for PCA): 88 of 100 found, fold changes r = 0.99 with the truth.
- **Real data:** PBMC 3k via `sc.datasets.pbmc3k()` (falexwolf.de `pbmc3k_raw.h5ad`, file dated 2019-01-21; the
  2016 10x data), cached as `_rmd/data/scanpy_datasets/pbmc3k_raw.h5ad`. 2,638 cells after QC, Leiden 0.8 gives 7
  clusters. 76% of cluster-vs-rest fold changes on scaled X are NaN; B cells vs CD14 monocytes: 1,068 NaN (incl.
  MS4A1, CD79A, LYZ, S100A9), 705 of the other 932 with the wrong sign, r = −0.21. Pearson HVGs on log1p share 322
  of 2,000 genes with the counts-based call (markers 10 vs 12 of 13).
- **Knitting note:** Python chunks through reticulate (`SC_scanpy` conda env: scanpy 1.11.5, anndata 0.12.6).
  reticulate's matplotlib capture writes a relative `<img>` tag, so figures are saved by a hidden helper and linked
  with Markdown image lines; the knit script counts 0 "r" chunks (42 python blocks).
- **Open questions:** link forward to topic 17 (composition bias: type B has 25% more counts, so a few non-DE genes
  come out significant)? Leiden 0.8 merges T cells and puts NK with cytotoxic T; fine as is?
- **Tools:** Python (scanpy 1.11, anndata 0.12) knitted through reticulate.

### Other posts (not multi-omics)

#### Ten famous plots from 1821 to 2020, rebuilt in ggplot2 from easiest to hardest
**Planned date:** none (dated at publication, drafted 2026-12-04) · **Status:** drafting (`_rmd/famous-plots-ggplot2.Rmd`)

- Warming stripes, Keeling curve, Anscombe, Galton, Playfair, COVID log-scale trajectories, Nightingale, Snow,
  Minard, Du Bois plate 25, ordered by how far each goes beyond ggplot2 defaults.
- **Data:** HistData, datasauRus, HadCRUT5 (Met Office, v5.0.2.0), NOAA GML Mauna Loa monthly CO2, JHU CSSE
  COVID deaths time series (archived March 2023), Du Bois challenge data (ajstarks/dubois-data-portraits,
  `challenge/challenge07/data.csv`, commit bf71fdb of 2021-02-09). Sources and decisions in
  `~/blog-research/famous-plots-ggplot2/README.md`.

#### Feature selection for gene-expression biomarkers: does it make the model better, or just cheaper? (Python)
**Planned date:** none (dated at publication) · **Status:** drafted, ready for review (`_rmd/feature-selection-biomarker-ml.Rmd`) · **Builds on:** topic 8 (overfit signature)

- **The struggle:** 20,000 genes and a few hundred samples; people select genes to speed up the model and get a
  short biomarker list, then report accuracy from selection done on all samples. Dimension reduction (PCA) is ruled
  out because a component still needs every gene measured.
- **Experiment:** simulate 200 × 5,000 with 20 informative genes in correlated blocks; L2 logistic, random forest
  and kNN on all genes vs top-k (10–1,000); accuracy, AUC, fit/predict time, memory, true genes recovered. Label
  permutation to show selection before CV inflates accuracy; `Pipeline` + nested CV as the fix; fold-to-fold
  stability (Jaccard) of the selected list.
- **Real data:** TCGA BRCA RNA-seq (cBioPortal `brca_tcga`, cached), Luminal A vs Luminal B from PanCancer Atlas
  PAM50 labels; filter (F), L1 logistic, RF importance and RFE; overlap with the PAM50 genes (Parker et al. 2009),
  noting the circularity.
- **Tools:** scikit-learn 1.7 in the `SC_env` conda environment, via reticulate.

---

### Spare ideas
- Confounded batch and biology when each omics layer was run in different batches (the single-layer case is
  topic 13).
- Power and sample size for multi-omics integration studies.
- ~~Normalizing metabolomics: PQN versus total-ion versus internal standards, judged on known dilutions.~~ Now
  topic 24.
