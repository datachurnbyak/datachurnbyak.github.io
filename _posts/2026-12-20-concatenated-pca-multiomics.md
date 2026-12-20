---
lng_pair: id_concatenated_pca_multiomics
title: "Concatenated PCA on multi-omics data is mostly PCA on your biggest dataset"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "PCA", "data integration", "r"]
img: ":concatenated-pca-multiomics/block-contrib-1.png"
date: 2026-12-20 09:03:00 -0600
meta_modify_date: 2026-12-20 09:03:00 -0600
meta_description: "Why pasting RNA, protein and metabolite matrices side by side lets the largest block decide your PCA, and how block scaling fixes it."
---

### Introduction

<!-- outline-start -->When we have transcriptomics, proteomics and metabolomics on the same samples, the quickest way to "integrate" them is to paste the three matrices side by side and run PCA. The trouble is that PCA maximises total variance, so the block with the most features decides what the components look like, and a signal that lives mainly in a small block can disappear.<!-- outline-end --> In this post we simulate three omics blocks where we know which hidden factor drives which block, run concatenated PCA, and see which factor it finds. Then we fix it with block scaling, the idea behind Multiple Factor Analysis (MFA).

> If the metabolites carry the clearest biology but there are 100 times more genes, whose story does PC1 tell?

### Background

For one block $$X$$ with $$n$$ samples (rows) and $$p$$ centred features (columns), PCA finds the direction $$v$$ that maximises the variance of the scores $$Xv$$:

$$
\lambda_1 = \max_{\|v\|=1} \frac{1}{n-1} v^T X^T X v
$$

When we concatenate $$K$$ blocks, $$X = [X_1 \mid X_2 \mid \dots \mid X_K]$$, the total variance is the sum of the block variances, $$\mathrm{tr}(X^TX) = \sum_k \mathrm{tr}(X_k^TX_k)$$.

#### Intuitive explanation of block dominance

Each standardised feature brings one unit of variance. A block with 2,000 genes brings 2,000 units and a block with 20 metabolites brings 20. PCA spends its first component where most of the variance is, so the gene block wins unless the metabolite signal is enormous. MFA divides every block by its own first singular value, $$X_k / d_{k,1}$$, so that the strongest direction in every block has the same weight (1) before they are combined.

### Simulating data where we know the answer

Three blocks on the same 60 samples. Factor A (say, a treatment effect) drives a few features in every block but is strongest in the small metabolite block. Factor B (say, a technical or tissue effect) drives many genes and nothing else.

{% capture text-capture %}

``` r
set.seed(2022)
n <- 60
A <- rep(c(-1, 1), each = n / 2)  # factor A: two groups
B <- rnorm(n)                     # factor B: continuous

make_block <- function(p, n_A, w_A, n_B, w_B) {
  X <- matrix(rnorm(n * p), n, p)
  if (n_A > 0) X[, 1:n_A] <- X[, 1:n_A] + w_A * A
  if (n_B > 0) X[, n_A + 1:n_B] <- X[, n_A + 1:n_B] + w_B * B
  X
}
rna  <- make_block(p = 2000, n_A = 40, w_A = 0.6, n_B = 400, w_B = 1.0)
prot <- make_block(p = 200,  n_A = 20, w_A = 0.8, n_B = 0,   w_B = 0)
met  <- make_block(p = 20,   n_A = 15, w_A = 1.5, n_B = 0,   w_B = 0)
blocks <- list(rna = rna, protein = prot, metabolite = met)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-simulate" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
sapply(blocks, dim)
```

    ##       rna protein metabolite
    ## [1,]   60      60         60
    ## [2,] 2000     200         20

Lets standardise each feature, as we would with real data, and paste the blocks together.

``` r
blocks <- lapply(blocks, scale)
X <- do.call(cbind, blocks)
block_id <- rep(names(blocks), sapply(blocks, ncol))
dim(X)
```

    ## [1]   60 2220

### Concatenated PCA on the simulated blocks

``` r
pca <- prcomp(X, center = FALSE)
pve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
round(pve[1:4], 2)
```

    ## [1] 9.53 2.97 2.03 2.01

Which hidden factor does each component follow? We know the truth, so we can just correlate the scores with A and B.

``` r
round(cor(pca$x[, 1:3], cbind(A, B)), 2)
```

    ##         A     B
    ## PC1 -0.16 -1.00
    ## PC2  0.96 -0.03
    ## PC3 -0.07  0.00

PC1 tracks factor B (correlation 1.00), the gene-only effect. Factor A, which is the clearest signal in the metabolites, has a correlation of only 0.16 with PC1.

How much of PC1 comes from each block? The squared loadings of PC1 sum to 1, so we can add them up by block.

``` r
contrib_naive <- tapply(pca$rotation[, 1]^2, block_id, sum)
round(100 * contrib_naive[names(blocks)], 2)
```

    ##        rna    protein metabolite 
    ##      98.09       1.72       0.19

### Why it happens: total variance per block

The variance PCA can work with is the sum of the column variances. After standardising, that is just the number of features.

``` r
total_var <- sapply(blocks, function(b) sum(apply(b, 2, var)))
total_var
```

    ##        rna    protein metabolite 
    ##       2000        200         20

``` r
round(100 * total_var / sum(total_var), 2)
```

    ##        rna    protein metabolite 
    ##      90.09       9.01       0.90

The metabolite block holds 0.9% of the total variance, so whatever it says, it can barely move PC1.

### A better approach: block scaling (MFA)

#### Steps:

##### 1. Find the first singular value of each block

``` r
d1 <- sapply(blocks, function(b) svd(b, nu = 0, nv = 0)$d[1])
round(d1, 2)
```

    ##        rna    protein metabolite 
    ##     110.68      26.59      25.46

##### 2. Divide each block by its first singular value and concatenate

``` r
X_mfa <- do.call(cbind, Map(function(b, d) b / d, blocks, d1))
# by hand: the largest singular value of every scaled block is now 1
sapply(Map(function(b, d) b / d, blocks, d1), function(b) round(svd(b)$d[1], 6))
```

    ##        rna    protein metabolite 
    ##          1          1          1

##### 3. Run PCA on the scaled matrix

``` r
pca_mfa <- prcomp(X_mfa, center = FALSE)
round(cor(pca_mfa$x[, 1:3], cbind(A, B)), 2)
```

    ##         A     B
    ## PC1 -0.98 -0.28
    ## PC2  0.16 -0.94
    ## PC3 -0.02 -0.01

``` r
contrib_mfa <- tapply(pca_mfa$rotation[, 1]^2, block_id, sum)
round(100 * contrib_mfa[names(blocks)], 2)
```

    ##        rna    protein metabolite 
    ##      12.45      43.78      43.77

After scaling, factor A is shared by all three blocks, so it wins PC1: correlation 0.98 with A.

![fig 1: share of PC1 from each block, before and after block scaling](:concatenated-pca-multiomics/block-contrib-1.png)

*fig 1: share of PC1 from each block, before and after block scaling*

### Does it hold on real data?

The `breast.TCGA` data that ship with the mixOmics package are a convenient test: 150 breast tumours from TCGA with mRNA, miRNA and protein (RPPA) measured on the same samples, and the PAM50 subtype (Basal, Her2, LumA) of each. The mixOmics team already filtered the blocks to similar sizes, so here the imbalance comes from somewhere else.

``` r
f <- "data/breast.TCGA.rda"
if (!file.exists(f)) download.file(
  "https://raw.githubusercontent.com/mixOmicsTeam/mixOmics/0ff2d1671615bb32ac26f634b80833d4ab1bf0fb/data/breast.TCGA.rda", f)
load(f)
tcga <- breast.TCGA$data.train[c("mrna", "mirna", "protein")]
subtype <- breast.TCGA$data.train$subtype
sapply(tcga, dim)
```

    ##      mrna mirna protein
    ## [1,]  150   150     150
    ## [2,]  200   184     142

``` r
table(subtype)
```

    ## subtype
    ## Basal  Her2  LumA 
    ##    45    30    75

``` r
sapply(tcga, function(b) round(c(mean = mean(b), total_variance = sum(apply(b, 2, var))), 1))
```

    ##                 mrna mirna protein
    ## mean             5.3   8.2     0.0
    ## total_variance 248.5 217.5    55.3

The blocks have similar numbers of features but very different scales: the miRNA values are large and spread out, the protein values are small. Without scaling, total variance decides again. Lets compare three ways to combine them: centred only, every feature standardised (the usual default), and MFA on standardised features.

``` r
std <- lapply(tcga, scale)
versions <- list(
  centred      = do.call(cbind, lapply(tcga, scale, scale = FALSE)),
  standardised = do.call(cbind, std),
  MFA          = do.call(cbind, lapply(std, function(b) b / svd(b, nu = 0, nv = 0)$d[1])))
id_tcga <- rep(names(tcga), sapply(tcga, ncol))
tcga_res <- t(sapply(versions, function(m) {
  p <- prcomp(m, center = FALSE)
  share <- tapply(p$rotation[, 1]^2, id_tcga, sum)[names(tcga)]
  c(round(100 * share, 1),
    subtype_R2_PC1 = round(summary(lm(p$x[, 1] ~ subtype))$r.squared, 2),
    subtype_R2_PC2 = round(summary(lm(p$x[, 2] ~ subtype))$r.squared, 2))
}))
tcga_res
```

    ##              mrna mirna protein subtype_R2_PC1 subtype_R2_PC2
    ## centred      48.5  41.5     9.9           0.86           0.02
    ## standardised 41.1  41.8    17.1           0.83           0.02
    ## MFA          37.5  33.7    28.8           0.85           0.03

The first three columns are the share of PC1 coming from each block (%); the last two are how much of PC1 and PC2 the subtype explains.

The protein block is the small one here. It contributes 9.9% of PC1 when the blocks are only centred, 17.1% after standardising (it has the fewest features) and 28.8% with MFA, the closest to an equal say. The subtype dominates PC1 in all three versions (R² 0.83 to 0.86), because the basal and luminal tumours differ strongly in every block. When the shared signal is that strong, weighting changes how much each block contributes, not what PC1 finds. The simulation was the harder case, where the signal lives mostly in the small block; that is the situation block weighting is for. Either way the check is cheap: look at the block contributions to the first components before reading biology into them.

### Conclusion

Concatenated PCA weights every block by its number of features, so a signal that lives in a small block is easily lost behind a large block's own structure. Dividing each block by its first singular value gives every block an equal say, and here it turned PC1 from the gene-only factor to the factor shared across all layers.

| Approach | Weight of a block | Use when |
|------------------------|------------------------|------------------------|
| Concatenated PCA | proportional to its total variance (number of features) | one block, or blocks of similar size |
| Block scaling by $$1/\sqrt{p_k}$$ | equal total variance per block | quick fix, blocks with diffuse signal |
| MFA ($$1/d_{k,1}$$) | equal first-component variance per block | the default for multi-block PCA |

### Beyond MFA: which integration method for which question

MFA is a good first look, but it is still one PCA on one weighted matrix: every component is shared by all blocks, and a sample missing one layer has to be dropped. Most dedicated integration methods start from the same idea, putting the blocks on an equal footing, and then add one thing. Which one you need depends on the question more than on the data.

| Question | Methods | What they add over MFA |
|------------------------|------------------------|------------------------|
| What are the main axes of variation across layers? | MOFA / MOFA+, MCIA | factors that can be active in some blocks and silent in others; MOFA also keeps samples that miss a whole layer |
| What is shared, and what is specific to one layer? | JIVE, AJIVE | split every block into a joint part and an individual part |
| Which features co-vary across layers? | RGCCA / sGCCA | components chosen to correlate between blocks, with optional sparse feature selection |
| Which features predict a known outcome? | DIABLO (mixOmics) | supervised components; needs cross-validation like any classifier |
| Are there sample subgroups? | SNF | fuses one sample-similarity network per layer before clustering |

A few things hold whichever method you pick:

- Prepare each layer on its own first. Normalise, transform and filter RNA, protein and metabolites with the methods made for that data type; no integration method rescues a badly normalised block.
- Look at the block weights. MFA and RGCCA set them, MOFA learns them; either way check how much each block contributes to each factor, as in fig 1 above.
- Compare with each layer alone. If the integrated factor 1 is just RNA PC1 again, integration added little.
- More complex is not reliably better. Cantini et al. (2021) compared nine joint dimensionality reduction methods on simulated data and TCGA cancers and found no method best at every task: intNMF did best at clustering, and MCIA was consistently good across tasks. Rappoport and Shamir (2018) benchmarked multi-omics clustering on ten TCGA cancer types and listed single- versus multi-omics among the key open issues, which is one more reason to check that every extra layer earns its place.

### References:

- Rohart F, Gautier B, Singh A, Lê Cao KA. 2017. mixOmics: an R package for 'omics feature selection and multiple data integration. PLOS Computational Biology 13:e1005752. <https://doi.org/10.1371/journal.pcbi.1005752>
- The Cancer Genome Atlas Network. 2012. Comprehensive molecular portraits of human breast tumours. Nature 490:61–70. <https://doi.org/10.1038/nature11412>
- Abdi H, Williams LJ, Valentin D. 2013. Multiple factor analysis: principal component analysis for multitable and multiblock data sets. WIREs Computational Statistics. <https://doi.org/10.1002/wics.1246>
- Lock EF, Hoadley KA, Marron JS, Nobel AB. 2013. Joint and individual variation explained (JIVE) for integrated analysis of multiple data types. Annals of Applied Statistics 7:523–542. <https://doi.org/10.1214/12-AOAS597>
- Meng C, Kuster B, Culhane AC, Gholami AM. 2014. A multivariate approach to the integration of multi-omics datasets. BMC Bioinformatics 15:162. <https://doi.org/10.1186/1471-2105-15-162>
- Wang B, Mezlini AM, Demir F, Fiume M, Tu Z, Brudno M, Haibe-Kains B, Goldenberg A. 2014. Similarity network fusion for aggregating data types on a genomic scale. Nature Methods 11:333–337. <https://doi.org/10.1038/nmeth.2810>
- Tenenhaus A, Tenenhaus M. 2011. Regularized generalized canonical correlation analysis. Psychometrika 76:257–284. <https://doi.org/10.1007/s11336-011-9206-8>
- Argelaguet R, Velten B, Arnol D, et al. 2018. Multi-Omics Factor Analysis: a framework for unsupervised integration of multi-omics data sets. Molecular Systems Biology 14:e8124. <https://doi.org/10.15252/msb.20178124>
- Argelaguet R, Arnol D, Bredikhin D, et al. 2020. MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. Genome Biology 21:111. <https://doi.org/10.1186/s13059-020-02015-1>
- Feng Q, Jiang M, Hannig J, Marron JS. 2018. Angle-based joint and individual variation explained. Journal of Multivariate Analysis 166:241–265. <https://doi.org/10.1016/j.jmva.2018.03.008>
- Singh A, Shannon CP, Gautier B, et al. 2019. DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays. Bioinformatics 35:3055–3062. <https://doi.org/10.1093/bioinformatics/bty1054>
- Rappoport N, Shamir R. 2018. Multi-omic and multi-view clustering algorithms: review and cancer benchmark. Nucleic Acids Research 46:10546–10562. <https://doi.org/10.1093/nar/gky889>
- Cantini L, Zakeri P, Hernandez C, et al. 2021. Benchmarking joint multi-omics dimensionality reduction approaches for the study of cancer. Nature Communications 12:124. <https://doi.org/10.1038/s41467-020-20430-7>
