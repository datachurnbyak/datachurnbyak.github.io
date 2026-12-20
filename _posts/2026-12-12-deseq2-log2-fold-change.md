---
lng_pair: id_deseq2_log2_fold_change
title: "What DESeq2's log2 fold change is (and why it can disagree with your normalized counts)"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["rna-seq", "differential expression", "DESeq2", "fold change shrinkage", "apeglm", "r"]
img: ":deseq2-log2-fold-change/ratio-vs-coef-fig-1.png"
date: 2026-12-12 09:00:00 -0600
meta_modify_date: 2026-12-12 09:00:00 -0600
meta_description: "DESeq2's log2 fold change is a model coefficient, not a ratio of mean normalized counts. When they disagree, why low counts give wild LFCs, and which shrinkage to use."
---

### Introduction

<!-- outline-start -->The `log2FoldChange` column of a DESeq2 results table is a coefficient of a negative binomial model, not the log ratio of the mean normalized counts of two groups. Most of the time the two agree, which is why it is a surprise when they do not: a gene with higher normalized counts in the treated group can get a negative fold change, and a gene with a handful of reads can get the largest fold change in the table.<!-- outline-end --> These questions come up again and again on Biostars, Stack Overflow and the Bioconductor support site:

> How do I interpret log2 fold change? Why does DESeq2 give a negative log2 fold change when the normalized counts are higher? Why are the biggest fold changes all genes with almost no reads? Should I use apeglm, ashr or normal shrinkage? How do I shrink a pairwise comparison when I have three groups? And how do I read the dispersion plot?

In this post we simulate counts where we know the true fold change of every gene, and an unbalanced batch effect on top. We compare the ratio of mean normalized counts with DESeq2's coefficient, fit the same model by hand with `glm()` to see what the coefficient is, look at the fold changes of low-count genes, and score the three shrinkage estimators against the truth. We read the dispersion plot on data where the true dispersions are known, and go through the coef-versus-contrast question for designs with more than two groups. Then we check it on the `airway` RNA-seq data.

### Background

DESeq2 (Love, Huber and Anders 2014) models the count $$K_{ij}$$ of gene $$i$$ in sample $$j$$ as negative binomial with mean $$\mu_{ij}$$ and dispersion $$\alpha_i$$:

$$
K_{ij} \sim \mathrm{NB}(\mu_{ij}, \alpha_i), \qquad \mathrm{Var}(K_{ij}) = \mu_{ij} + \alpha_i \mu_{ij}^2 ,
$$

$$
\mu_{ij} = s_j \, q_{ij}, \qquad \log_2 q_{ij} = \sum_r x_{jr} \, \beta_{ir} .
$$

$$s_j$$ is the size factor of sample $$j$$ (what `counts(dds, normalized = TRUE)` divides by), $$q_{ij}$$ is the expected normalized count, $$x_{jr}$$ is row $$j$$ of the design matrix built from the design formula, and $$\beta_{ir}$$ are the coefficients. With the design `~ batch + cond`, the coefficient `cond_B_vs_A` is the $$\beta$$ that multiplies the column "sample is in group B". This $$\beta$$ is the `log2FoldChange`: by default (since DESeq2 1.16) it is the maximum likelihood estimate (MLE), without any shrinkage.

The number people compute by hand from the normalized counts is something else:

$$
\mathrm{ratio}_i = \log_2 \frac{\bar{q}_{iB}}{\bar{q}_{iA}}, \qquad \bar{q}_{ig} = \text{mean of } K_{ij}/s_j \text{ over the samples in group } g .
$$

**Shrinkage.** `lfcShrink()` replaces the MLE $$\hat\beta_i$$ by the mode or mean of a posterior, $$p(\beta_i \mid \text{data}) \propto L(\beta_i) \, p(\beta_i)$$, where the prior $$p(\beta_i)$$ is estimated from all genes. `normal` uses a normal prior (the original DESeq2 estimator), `apeglm` (Zhu, Ibrahim and Love 2019) a heavy-tailed Cauchy prior, and `ashr` (Stephens 2017) a mixture of normals centred at 0, fitted to the MLEs and their standard errors.

#### Intuitive explanation of the log2 fold change

A coefficient in a model with several terms is a comparison **with the other terms held fixed**. In `~ batch + cond` the `cond` coefficient compares B with A within a batch, and averages that comparison over the batches. The ratio of means pools all B samples and all A samples, whatever batch they came from. When every batch has the same mix of A and B, the batch effect falls out of both. When batch 2 has mostly B samples, the B mean is mostly batch 2, the A mean is mostly batch 1, and the ratio of means is the condition effect plus most of the batch effect. The coefficient is not.

The second thing to keep in mind is that $$\hat\beta$$ is an estimate with a standard error. For a gene with five reads the standard error is huge, so the estimate can be anywhere; the p-value knows this, the fold change column does not. Shrinkage puts that uncertainty back into the fold change.

### Simulating counts where we know the answer

8,000 genes and 12 samples in two batches. The design is unbalanced on purpose: batch 1 has five A samples and one B sample, batch 2 has one A and five B. Every gene has its own batch effect (normal, sd 1 on the log2 scale), 20% of the genes are DE with a true log2 fold change drawn from a normal with sd 1.5, and the rest have a true fold change of exactly 0. Mean counts come from a wide log-normal, so there are many genes with a handful of reads. The dispersion of each gene scatters around a trend that falls with the mean, the shape DESeq2 assumes.

``` r
set.seed(2026)
m <- 8000
genes <- sprintf("g%04d", 1:m)
mu0 <- setNames(exp(rnorm(m, log(40), 2)), genes)            # baseline mean count
de <- setNames(runif(m) < 0.2, genes)
lfc_true <- setNames(ifelse(de, rnorm(m, 0, 1.5), 0), genes)  # B vs A, log2
batch_true <- setNames(rnorm(m, 0, 1), genes)                 # batch 2 vs batch 1, log2
disp_true <- setNames((0.04 + 1.5 / mu0) * exp(rnorm(m, 0, 0.5)), genes)
cd <- data.frame(batch = factor(rep(c("b1", "b2"), each = 6)),
                 cond  = factor(rep(c("A", "B", "A", "B"), c(5, 1, 1, 5))),
                 row.names = sprintf("s%02d", 1:12))
sf <- exp(rnorm(12, 0, 0.25))                                 # library sizes differ
log2_mu <- outer(lfc_true, as.numeric(cd$cond == "B")) + outer(batch_true, as.numeric(cd$batch == "b2"))
counts <- matrix(rnbinom(m * 12, mu = outer(mu0, sf) * 2^log2_mu, size = 1 / disp_true), m,
                 dimnames = list(genes, rownames(cd)))
table(cd$batch, cd$cond)
```

    ##     
    ##      A B
    ##   b1 5 1
    ##   b2 1 5

``` r
summary(rowMeans(counts))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ##     0.00    11.00    42.58   377.70   170.17 80234.75

Half the genes have a mean count below 42.6, and 1,161 have a raw mean count below 5.

### The coefficient and the ratio of mean normalized counts

We fit the right model, with the batch in the design:

``` r
library(DESeq2)
dds <- DESeqDataSetFromMatrix(counts, cd, ~ batch + cond)
dds <- DESeq(dds, quiet = TRUE)
resultsNames(dds)
```

    ## [1] "Intercept"      "batch_b2_vs_b1" "cond_B_vs_A"

``` r
res <- results(dds, name = "cond_B_vs_A")
mcols(res)$description[2]
```

    ## [1] "log2 fold change (MLE): cond B vs A"

The description line says what the column is: the MLE of the log2 fold change of B over A. Now the number from the normalized counts, and both against the truth for the genes with a mean count above 20 (so that low counts do not muddy this part):

``` r
nc <- counts(dds, normalized = TRUE)
isB <- dds$cond == "B"
ratio <- log2(rowMeans(nc[, isB]) / rowMeans(nc[, !isB]))
expressed <- res$baseMean > 20 & is.finite(ratio)
rmse <- function(est, keep) sqrt(mean((est - lfc_true)[keep]^2, na.rm = TRUE))
sum(expressed)
```

    ## [1] 5110

``` r
round(c(RMSE_ratio_of_means = rmse(ratio, expressed), RMSE_DESeq2_coefficient = rmse(res$log2FoldChange, expressed)), 3)
```

    ##     RMSE_ratio_of_means RMSE_DESeq2_coefficient 
    ##                   0.687                   0.349

``` r
opp <- expressed & sign(ratio) != sign(res$log2FoldChange) &
  abs(ratio) > 0.5 & abs(res$log2FoldChange) > 0.5
closer <- abs(res$log2FoldChange - lfc_true) < abs(ratio - lfc_true)
c(opposite_signs = sum(opp), coefficient_closer_to_truth = sum(opp & closer),
  truly_DE = sum(opp & de), significant = sum(opp & res$padj < 0.1, na.rm = TRUE))
```

    ##              opposite_signs coefficient_closer_to_truth 
    ##                          71                          46 
    ##                    truly_DE                 significant 
    ##                           8                           5

The ratio of means is off from the truth by 0.69 on the log2 scale (root mean squared error), the coefficient by 0.35. In 71 genes the two have opposite signs and both are larger than 0.5 in size. The coefficient is the closer of the two to the truth in 46 of them. Most of these genes (63) are not DE at all: the batch effect alone gives them a ratio of means beyond $$\pm 0.5$$, and the coefficient, which is noisy with a single B sample in batch 1 and a single A sample in batch 2, lands on the other side of 0. 5 of them are significant at 10% FDR. Fig 1 shows where the error of the ratio comes from: it moves with the gene's batch effect.

![fig 1: ratio of mean normalized counts (left) and DESeq2's coefficient (right) against the true log2 fold change, genes with mean count above 20 (simulation); colour is the gene's batch effect](:deseq2-log2-fold-change/ratio-vs-coef-fig-1.png)

*fig 1: ratio of mean normalized counts (left) and DESeq2's coefficient (right) against the true log2 fold change, genes with mean count above 20 (simulation); colour is the gene's batch effect*

The most useful genes to look at are the ones where the coefficient gets it right and the ratio of means does not: truly DE, called at padj below 0.05, with the true sign in the coefficient and the wrong sign in the ratio of means. Of those, here is the one with the largest ratio of means among those whose coefficient is within 0.25 of the truth:

``` r
cand <- which(de & expressed & res$padj < 0.05 & sign(ratio) != sign(lfc_true) &
                sign(res$log2FoldChange) == sign(lfc_true))
length(cand)
```

    ## [1] 13

``` r
near <- cand[abs(res$log2FoldChange[cand] - lfc_true[cand]) < 0.25]
g <- names(near)[which.max(abs(ratio[near]))]
round(nc[g, ])
```

    ## s01 s02 s03 s04 s05 s06 s07 s08 s09 s10 s11 s12 
    ## 261 371 291 344 245 149 947 658 661 524 834 671

``` r
round(tapply(nc[g, ], list(cd$batch, cd$cond), mean))      # mean normalized count, batch x condition
```

    ##      A   B
    ## b1 302 149
    ## b2 947 670

``` r
round(c(truth = lfc_true[[g]], DESeq2 = res[g, "log2FoldChange"], ratio_of_means = ratio[[g]],
        batch_effect = batch_true[[g]]), 2)
```

    ##          truth         DESeq2 ratio_of_means   batch_effect 
    ##          -0.94          -0.73           0.51           2.04

This is the forum question in one gene. The mean normalized count of B is higher than that of A, but within each batch B is lower than A. The B mean is made almost entirely of batch 2 samples, and this gene has 4.1 times as many reads in batch 2. DESeq2 reports the within-batch answer, -0.73, close to the true -0.94. There are 13 truly DE genes like this, called by DESeq2 in the right direction while their normalized counts point the other way.

### Why it happens: the coefficient by hand

The coefficient is nothing more than a negative binomial GLM with the size factors as an offset, so `glm()` with `MASS::negative.binomial()` gives the same number, if we fix the dispersion at DESeq2's final estimate. We fit the gene above with the full design and with the condition alone (for the second fit, DESeq2 is also run with `~ cond`):

``` r
library(MASS)
dds_cond <- DESeq(DESeqDataSetFromMatrix(counts, cd, ~ cond), quiet = TRUE)
res_cond <- results(dds_cond, name = "cond_B_vs_A")
y <- counts[g, ]
off <- log(sizeFactors(dds))                                 # same size factors in both fits
fit_full <- glm(y ~ batch + cond + offset(off), data = cd,
                family = negative.binomial(1 / dispersions(dds)[match(g, rownames(dds))]))
fit_cond <- glm(y ~ cond + offset(off), data = cd,
                family = negative.binomial(1 / dispersions(dds_cond)[match(g, rownames(dds))]))
round(rbind(`~ batch + cond` = c(glm = coef(fit_full)[["condB"]] / log(2), DESeq2 = res[g, "log2FoldChange"]),
            `~ cond`         = c(glm = coef(fit_cond)[["condB"]] / log(2), DESeq2 = res_cond[g, "log2FoldChange"])), 4)
```

    ##                    glm  DESeq2
    ## ~ batch + cond -0.7316 -0.7317
    ## ~ cond          0.5104  0.5104

`glm()` works on the natural log scale, so dividing by $$\log 2$$ turns its coefficient into DESeq2's. The two agree to the fourth decimal (DESeq2 adds a tiny ridge penalty to keep the fit stable). And with `~ cond` alone the coefficient is the ratio of means: for a single two-level factor the maximum likelihood equations make the fitted group mean equal to the mean of the normalized counts when the size factors are equal, and close to it when they are not. Over all expressed genes:

``` r
d_cond <- (res_cond$log2FoldChange - ratio)[expressed]
round(c(correlation = cor(res_cond$log2FoldChange[expressed], ratio[expressed]),
        median_abs_difference = median(abs(d_cond)), max_abs_difference = max(abs(d_cond))), 4)
```

    ##           correlation median_abs_difference    max_abs_difference 
    ##                0.9999                0.0060                0.1653

So "DESeq2's fold change disagrees with my normalized counts" almost always means "my design has more than one term". How big is the disagreement? In expectation the mean of group B is $$\frac{1}{6} q 2^{\beta} + \frac{5}{6} q 2^{\beta + \gamma}$$, where $$\gamma$$ is the batch effect, and the mean of group A is $$\frac{5}{6} q + \frac{1}{6} q 2^{\gamma}$$. Their log ratio is

$$
\mathrm{ratio} \approx \beta + \log_2 \frac{1 + 5 \cdot 2^{\gamma}}{5 + 2^{\gamma}} .
$$

The second term is the bias: about $$\pm 0.65$$ for a batch effect of $$\pm 1$$. We can check it gene by gene:

``` r
bias_pred <- log2((1 + 5 * 2^batch_true) / (5 + 2^batch_true))
fit_bias <- lm(I(ratio - lfc_true) ~ bias_pred, subset = expressed)
round(c(coef(fit_bias), R2 = summary(fit_bias)$r.squared,
        cor_coefficient_error = cor((res$log2FoldChange - lfc_true)[expressed], bias_pred[expressed])), 3)
```

    ##           (Intercept)             bias_pred                    R2 
    ##                -0.064                 1.013                 0.859 
    ## cor_coefficient_error 
    ##                 0.011

The formula explains 86% of the variance of the ratio's error, with a slope of 1.01. The error of the coefficient is not related to the batch effect at all (correlation 0.01).

### Low counts: big fold changes that mean nothing

Now all genes, including those with almost no reads. The error of the MLE by mean count:

``` r
bin <- cut(res$baseMean, c(0, 5, 20, 100, Inf), include.lowest = TRUE,
           labels = c("below 5", "5-20", "20-100", "over 100"))
data.frame(genes = as.vector(table(bin)),
           RMSE = round(tapply((res$log2FoldChange - lfc_true)^2, bin, function(v) sqrt(mean(v, na.rm = TRUE))), 2),
           median_lfcSE = round(tapply(res$lfcSE, bin, median, na.rm = TRUE), 2),
           max_abs_LFC = round(tapply(abs(res$log2FoldChange), bin, max, na.rm = TRUE), 1))
```

    ##          genes RMSE median_lfcSE max_abs_LFC
    ## below 5   1200 1.62         1.54        21.1
    ## 5-20      1690 0.72         0.69         5.6
    ## 20-100    2490 0.41         0.39         6.1
    ## over 100  2620 0.28         0.26         5.7

``` r
top100 <- order(-abs(res$log2FoldChange))[1:100]
c(top_100_by_abs_LFC_with_mean_below_5 = sum(res$baseMean[top100] < 5), not_DE = sum(!de[top100]))
```

    ## top_100_by_abs_LFC_with_mean_below_5                               not_DE 
    ##                                   24                                   18

The error of the MLE is 1.62 log2 units for genes with a mean count below 5 and 0.28 above 100. Ranking genes by fold change, as people do for a "top genes" list or a heatmap, favours the low-count genes: 24 of the 100 largest fold changes belong to genes with a mean count below 5, though they are only 15% of all genes, and 18 of the 100 are not DE at all. Here is the largest fold change among the null genes with a mean below 5, leaving aside three genes with fold changes near $$\pm 20$$ that we come back to below:

``` r
lg_all <- !de & res$baseMean < 5 & abs(res$log2FoldChange) < 10
lg <- rownames(res)[which.max(abs(res$log2FoldChange) * lg_all)]
counts[lg, ]
```

    ## s01 s02 s03 s04 s05 s06 s07 s08 s09 s10 s11 s12 
    ##   0   0   0   0   2   0  13   2   0   0   0   0

``` r
round(c(baseMean = res[lg, "baseMean"], LFC = res[lg, "log2FoldChange"], lfcSE = res[lg, "lfcSE"],
        pvalue = res[lg, "pvalue"], truth = lfc_true[[lg]]), 3)
```

    ## baseMean      LFC    lfcSE   pvalue    truth 
    ##    1.464   -5.467    3.898    0.161    0.000

A log2 fold change of -5.47 (a 44-fold change) from 17 reads in total. The standard error, 3.90, says it all, and the p-value is 0.16. The fold change column on its own does not carry that warning. Fig 2 shows the error of the MLE against the mean count: a funnel that opens towards the low counts, for DE and null genes alike.

![fig 2: error of DESeq2's unshrunken log2 fold change (estimate minus truth) against the mean count (simulation); orange genes are truly DE, triangles are errors beyond 6 drawn at the edge](:deseq2-log2-fold-change/ma-mle-fig-1.png)

*fig 2: error of DESeq2's unshrunken log2 fold change (estimate minus truth) against the mean count (simulation); orange genes are truly DE, triangles are errors beyond 6 drawn at the edge*

### Shrinkage, scored against the truth

#### Steps:

##### 1. Shrink with each of the three estimators

All three take the fitted `dds` and the name of the coefficient. They change only the fold change and its standard error:

``` r
library(apeglm)
library(ashr)
shr <- list(normal = lfcShrink(dds, coef = "cond_B_vs_A", type = "normal", quiet = TRUE),
            apeglm = lfcShrink(dds, coef = "cond_B_vs_A", type = "apeglm", quiet = TRUE),
            ashr   = lfcShrink(dds, coef = "cond_B_vs_A", type = "ashr", quiet = TRUE))
est <- cbind(MLE = res$log2FoldChange, sapply(shr, function(r) r$log2FoldChange))
all.equal(shr$apeglm$pvalue, res$pvalue)
```

    ## [1] TRUE

The p-values are those of `results()`: shrinkage is for the size of the effect, not for the test.

##### 2. Score each estimate

Error by mean count, the bias for genes with a large true effect (where shrinkage can go too far), how many of the 100 largest fold changes are truly DE, and how many genes that are not DE pass a common $$\lvert \mathrm{LFC} \rvert > 1$$ cut:

``` r
big <- abs(lfc_true) > 2 & res$baseMean > 20
score <- t(apply(est, 2, function(e) c(
  RMSE_below_5 = sqrt(mean((e - lfc_true)[bin == "below 5"]^2, na.rm = TRUE)),
  RMSE_5_100   = sqrt(mean((e - lfc_true)[bin %in% c("5-20", "20-100")]^2, na.rm = TRUE)),
  RMSE_over_100 = sqrt(mean((e - lfc_true)[bin == "over 100"]^2, na.rm = TRUE)),
  bias_true_LFC_above_2 = mean(abs(e[big]) - abs(lfc_true[big])),
  DE_in_top_100 = sum(de[order(-abs(e))[1:100]]),
  not_DE_with_abs_LFC_above_1 = sum(!de & abs(e) > 1, na.rm = TRUE))))
round(score, 2)
```

    ##        RMSE_below_5 RMSE_5_100 RMSE_over_100 bias_true_LFC_above_2
    ## MLE            1.62       0.56          0.28                  0.05
    ## normal         0.61       0.41          0.27                 -0.30
    ## apeglm         0.61       0.36          0.24                 -0.06
    ## ashr           1.00       0.32          0.18                 -0.16
    ##        DE_in_top_100 not_DE_with_abs_LFC_above_1
    ## MLE               82                         629
    ## normal           100                          67
    ## apeglm            99                          26
    ## ashr              97                          21

![fig 3: error of the three shrunken estimates against the mean count, same scale as fig 2 (simulation); triangles are errors beyond 6 drawn at the edge](:deseq2-log2-fold-change/shrink-ma-fig-1.png)

*fig 3: error of the three shrunken estimates against the mean count, same scale as fig 2 (simulation); triangles are errors beyond 6 drawn at the edge*

All three close most of the funnel (fig 3), and the number of null genes with $$\lvert \mathrm{LFC} \rvert > 1$$ drops from 629 to 67, 26, 21 (normal, apeglm, ashr). Most of what is left in fig 3 is truly DE genes with few reads, pulled towards 0: shrinkage gives up their fold change for stability, which is the right call when the counts cannot tell a real change from noise. The three differ in two places.

**Large real effects.** The normal prior has light tails, so it pulls real large fold changes towards 0: the genes with a true $$\lvert \mathrm{LFC} \rvert$$ above 2 lose 0.30 log2 units on average, against 0.06 for apeglm and 0.16 for ashr. This over-shrinking of large effects is what apeglm was designed to avoid, and it is why `normal` is no longer the default.

**Genes with zeros in a whole group.** ashr has the lowest error above a mean count of 5, but its error below 5 (1.00) is worse than apeglm's (0.61). The difference is the three genes with an MLE near $$\pm 20$$:

``` r
inf_g <- which(abs(res$log2FoldChange) > 10)
counts[inf_g, ]
```

    ##       s01 s02 s03 s04 s05 s06 s07 s08 s09 s10 s11 s12
    ## g1971   0   0   1   0   0   0  11   0   0   0   0   0
    ## g4052   0   0   0   0   0   3   0   0   0   0   0   0
    ## g5234   0   0   0   0   0   0   3   0   0   0   0   0

``` r
data.frame(round(est[inf_g, ], 2), lfcSE = round(res$lfcSE[inf_g], 2), pvalue = signif(res$pvalue[inf_g], 2),
           padj = res$padj[inf_g], truth = lfc_true[inf_g])
```

    ##          MLE normal apeglm   ashr lfcSE  pvalue padj truth
    ## g1971 -21.12  -0.30  -0.07 -18.81  4.05 1.9e-07   NA     0
    ## g4052  19.13   0.18   0.07  16.65  3.76 3.7e-07   NA     0
    ## g5234 -19.03  -0.13  -0.06 -12.56  4.07 2.9e-06   NA     0

``` r
no_inf <- bin == "below 5" & abs(res$log2FoldChange) <= 10
round(apply(est, 2, function(e) sqrt(mean((e - lfc_true)[no_inf]^2, na.rm = TRUE))), 2)
```

    ##    MLE normal apeglm   ashr 
    ##   1.28   0.61   0.61   0.59

Each has a few reads in one or two samples and zeros everywhere else, and most of the reads sit in a sample that is alone in its batch-by-condition cell (s06 is the only B sample in batch 1, s07 the only A sample in batch 2). The model can only fit those zeros with an infinite coefficient, so the true MLE is infinite and DESeq2 stops its fit near 20. At that point the Wald standard error is about 4, which makes a fold change of 20 look very significant (p-values below $$10^{-5}$$; independent filtering happens to remove them before the adjustment, so their padj is NA). ashr only sees the estimate and its standard error, believes them, and keeps the fold changes near $$\pm 20$$. apeglm works with the likelihood itself, which barely changes once the fold change is past a few units, so its prior wins and puts them near 0. Leave these three genes out and ashr's error below a mean of 5 is 0.59, against 0.61 for apeglm. The truth here (most genes exactly 0, the rest normal) is close to the mixture that ashr assumes, so the rest of the table is a setting that suits it; I would not read much into the small gap between the two.

### Reading the dispersion plot where we know the truth

`plotDispEsts(dds)` shows three things DESeq2 estimated. The black points are the gene-wise estimates, each from one gene's counts alone. The red line is the trend fitted through them against the mean. The blue points are the final estimates: each gene-wise value pulled towards the trend, more so when the gene has little information. Genes whose gene-wise value is far above the trend are not pulled (they keep their own value, drawn with a circle), so a gene with real extra variance is not treated as more reliable than it is. In the simulation we know the true dispersion of every gene, so we can see how well each layer recovers it (fig 4):

``` r
dm <- data.frame(mean = mcols(dds)$baseMean, gene_wise = mcols(dds)$dispGeneEst,
                 trend = mcols(dds)$dispFit, final = mcols(dds)$dispersion,
                 outlier = mcols(dds)$dispOutlier, truth = disp_true[rownames(dds)])
dm <- dm[dm$mean > 0, ]
log2_err <- function(x) median(abs(log2(x / dm$truth)))
dbin <- cut(dm$mean, c(0, 5, 100, Inf), labels = c("below_5", "5_100", "over_100"))
round(sapply(dm[c("gene_wise", "trend", "final")], function(x) c(
  median_abs_log2_error = median(abs(log2(x / dm$truth))),
  setNames(tapply(log2(x / dm$truth), dbin, median), paste0("median_log2_ratio_", levels(dbin))))), 2)
```

    ##                            gene_wise trend final
    ## median_abs_log2_error           0.68  0.65  0.46
    ## median_log2_ratio_below_5      -0.58  1.05  0.77
    ## median_log2_ratio_5_100        -0.17  0.51  0.28
    ## median_log2_ratio_over_100     -0.13  0.13  0.03

``` r
sum(dm$outlier)                                              # dispersion outliers
```

    ## [1] 52

``` r
mean(dm$gene_wise[dbin == "below_5"] <= 100 * 1e-8)          # share of low-count genes left out of the trend fit
```

    ## [1] 0.4020443

``` r
round(attr(dispersionFunction(dds), "coefficients"), 3)
```

    ## asymptDisp  extraPois 
    ##      0.043      2.502

![fig 4: true dispersions, DESeq2's gene-wise estimates and its final estimates against the mean count (simulation); the red line is DESeq2's fitted trend, circles are dispersion outliers; values below 1e-4 are drawn at 1e-4](:deseq2-log2-fold-change/dispersion-fig-1.png)

*fig 4: true dispersions, DESeq2's gene-wise estimates and its final estimates against the mean count (simulation); the red line is DESeq2's fitted trend, circles are dispersion outliers; values below 1e-4 are drawn at 1e-4*

The fitted trend is `asymptDisp + extraPois / mean`, and its asymptote, 0.043, is close to the 0.04 in the simulation (a biological coefficient of variation of $$\sqrt{0.04} = 20\%$$ for highly expressed genes). The gene-wise estimates scatter much more widely than the true values, especially at low counts, where many sit at the lower bound; their median error is 0.68 on the log2 scale. The final estimates are closer to the truth (0.46), and they are a narrower cloud than the truth: shrinkage trades the gene's own information for the trend.

The table also shows something I did not expect. Above a mean count of 100 the final estimates are right on (a median log2 ratio to the truth of 0.03), but below 5 the trend is 2.1 times the true dispersion and the final estimates 1.7 times. The trend is fitted only to genes whose gene-wise estimate is above 100 times the lower bound, and 40% of the genes below a mean of 5 are not, so at low counts the trend is fitted mostly to the genes that happened to look variable. The cost is small: these genes get conservative tests, and they had little power anyway.

Reading a real dispersion plot, look for a trend that falls and levels off, final estimates that hug the trend, and no cloud far above it. A cloud above the trend, or an asymptote much higher than in similar experiments, is a sign of a missing factor or of outlier samples.

The missing factor case is easy to show. The fit with `~ cond` that we ran earlier has the batch effect in its residuals:

``` r
round(rbind(`~ batch + cond` = attr(dispersionFunction(dds), "coefficients"),
            `~ cond`         = attr(dispersionFunction(dds_cond), "coefficients")), 3)
```

    ##                asymptDisp extraPois
    ## ~ batch + cond      0.043     2.502
    ## ~ cond              0.119     2.261

``` r
round(median(dispersions(dds_cond) / dispersions(dds), na.rm = TRUE), 2)   # median ratio, ~ cond over ~ batch + cond
```

    ## [1] 1.33

Leaving the batch out raised the asymptotic dispersion from 0.043 to 0.119. Every test gets wider error bars, which is the conservative p-value histogram I showed in the [post on NA and 1 in padj](/posts/2026-12-20-padj-na-independent-filtering).

### More than two groups: coef or contrast?

With three groups A, B and C and A as the reference level, `resultsNames()` holds `B_vs_A` and `C_vs_A`. B versus C is not a coefficient; it is a contrast, the difference of two coefficients. `results()` takes it directly. `lfcShrink()` takes it only for some types. A smaller simulation, 5,000 genes and four samples per group, with the true B versus C fold change known:

{% capture text-capture %}

``` r
set.seed(31)
m3 <- 5000
mu3 <- exp(rnorm(m3, log(40), 2))
lB <- ifelse(runif(m3) < 0.2, rnorm(m3, 0, 1.5), 0)          # B vs A
lC <- ifelse(runif(m3) < 0.2, rnorm(m3, 0, 1.5), 0)          # C vs A
disp3 <- (0.04 + 1.5 / mu3) * exp(rnorm(m3, 0, 0.5))
grp <- factor(rep(c("A", "B", "C"), each = 4))
sf3 <- exp(rnorm(12, 0, 0.25))
mu_g <- outer(mu3, sf3) * 2^(outer(lB, as.numeric(grp == "B")) + outer(lC, as.numeric(grp == "C")))
counts3 <- matrix(rnbinom(m3 * 12, mu = mu_g, size = 1 / disp3), m3)
truth_BC <- lB - lC
dds3 <- DESeq(DESeqDataSetFromMatrix(counts3, data.frame(grp), ~ grp), quiet = TRUE)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-sim-groups" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
resultsNames(dds3)
```

    ## [1] "Intercept"  "grp_B_vs_A" "grp_C_vs_A"

``` r
tryCatch(lfcShrink(dds3, contrast = c("grp", "B", "C"), type = "apeglm"),
         error = function(e) conditionMessage(e))
```

    ## [1] "type='apeglm' shrinkage only for use with 'coef'"

apeglm only shrinks a coefficient, because its prior is placed on one coefficient of the model. ashr only needs an estimate and a standard error, so it can shrink any contrast, and `normal` refits the model with its prior and accepts a contrast too. For apeglm the fix is to make C the reference level, so that B versus C becomes a coefficient. That only needs the Wald step again, not the dispersions:

``` r
mle_BC  <- results(dds3, contrast = c("grp", "B", "C"))$log2FoldChange
ashr_BC <- lfcShrink(dds3, contrast = c("grp", "B", "C"), type = "ashr", quiet = TRUE)$log2FoldChange
norm_BC <- lfcShrink(dds3, contrast = c("grp", "B", "C"), type = "normal", quiet = TRUE)$log2FoldChange
dds3c <- dds3
dds3c$grp <- relevel(dds3c$grp, ref = "C")
dds3c <- nbinomWaldTest(dds3c, quiet = TRUE)
resultsNames(dds3c)
```

    ## [1] "Intercept"  "grp_A_vs_C" "grp_B_vs_C"

``` r
ape_BC <- lfcShrink(dds3c, coef = "grp_B_vs_C", type = "apeglm", quiet = TRUE)$log2FoldChange
ape_BA <- lfcShrink(dds3, coef = "grp_B_vs_A", type = "apeglm", quiet = TRUE)$log2FoldChange   # the wrong one
all.equal(mle_BC, results(dds3c, name = "grp_B_vs_C")$log2FoldChange, tolerance = 0.01)
```

    ## [1] TRUE

``` r
rmse3 <- function(x) sqrt(mean((x - truth_BC)^2, na.rm = TRUE))
round(c(MLE_contrast = rmse3(mle_BC), ashr_contrast = rmse3(ashr_BC), normal_contrast = rmse3(norm_BC),
        apeglm_relevel = rmse3(ape_BC), apeglm_B_vs_A_by_mistake = rmse3(ape_BA)), 3)
```

    ##             MLE_contrast            ashr_contrast          normal_contrast 
    ##                    0.638                    0.408                    0.473 
    ##           apeglm_relevel apeglm_B_vs_A_by_mistake 
    ##                    0.445                    0.773

The releveled model gives the same MLE for B versus C as the contrast (up to the fitting tolerance), and all three shrinkage routes beat the MLE. The trap is the last line: shrinking `B_vs_A` and calling it B versus C is worse than no shrinkage at all. So: ashr or normal with `contrast`, or apeglm after `relevel()` and `nbinomWaldTest()`. With an interaction in the design, `normal` is not allowed, so it is ashr with a contrast or apeglm on a coefficient.

### Does it hold on real data?

The `airway` data (Himes et al. 2014) are RNA-seq counts from primary human airway smooth muscle cells of four donors (cell lines), each treated with dexamethasone and left untreated, with counts for Ensembl genes. They come as a `RangedSummarizedExperiment` in the Bioconductor package airway. The design is `~ cell + dex`. First, the reference level:

``` r
library(airway)
data(airway)
dim(airway)
```

    ## [1] 63677     8

``` r
levels(airway$dex)
```

    ## [1] "trt"   "untrt"

``` r
dds_a <- DESeqDataSet(airway, design = ~ cell + dex)
dds_a <- dds_a[rowSums(counts(dds_a)) > 0, ]
dds_a <- DESeq(dds_a, quiet = TRUE)
resultsNames(dds_a)
```

    ## [1] "Intercept"               "cell_N061011_vs_N052611"
    ## [3] "cell_N080611_vs_N052611" "cell_N61311_vs_N052611" 
    ## [5] "dex_untrt_vs_trt"

That is 8 samples and 63,677 genes. The levels of `dex` are in alphabetical order, so "trt" is the reference and the default coefficient is untreated versus treated: every fold change has the opposite sign of what we want. This is the other common source of "DESeq2 says down but my counts go up". Relevel and rerun the Wald step:

``` r
dds_a$dex <- relevel(dds_a$dex, ref = "untrt")
dds_a <- nbinomWaldTest(dds_a, quiet = TRUE)
res_a <- results(dds_a, name = "dex_trt_vs_untrt")
nc_a <- counts(dds_a, normalized = TRUE)
trt <- dds_a$dex == "trt"
ratio_a <- log2(rowMeans(nc_a[, trt]) / rowMeans(nc_a[, !trt]))
expr_a <- res_a$baseMean > 20 & is.finite(ratio_a)
diff_a <- (res_a$log2FoldChange - ratio_a)[expr_a]
sum(expr_a)
```

    ## [1] 14465

``` r
round(cor(res_a$log2FoldChange[expr_a], ratio_a[expr_a]), 3)
```

    ## [1] 0.996

``` r
c(opposite_signs_above_0.5 = sum(sign(res_a$log2FoldChange[expr_a]) != sign(ratio_a[expr_a]) &
                                   abs(res_a$log2FoldChange[expr_a]) > 0.5 & abs(ratio_a[expr_a]) > 0.5),
  differ_by_more_than_0.5 = sum(abs(diff_a) > 0.5))
```

    ## opposite_signs_above_0.5  differ_by_more_than_0.5 
    ##                        0                       13

Here the real data do not follow the simulation. `airway` is balanced, one treated and one untreated sample per cell line, so the cell line cannot leak into the ratio of means the way the batch did, and no gene has opposite signs at this size; for nearly all genes the two numbers agree closely (correlation 0.996). But 13 genes differ in size by more than 0.5 log2 units. The reason is different: the ratio of arithmetic means is dominated by the sample with the most reads, while the coefficient of `~ cell + dex` is close to the average of the four within-pair log ratios. CCL11 (eotaxin) is a clear case:

``` r
sym <- rowData(dds_a)$gene_name
ga <- which(sym == "CCL11")
pairs_a <- data.frame(untreated = nc_a[ga, !trt], treated = nc_a[ga, trt],
                      row.names = as.character(dds_a$cell[!trt]))
stopifnot(all(dds_a$cell[!trt] == dds_a$cell[trt]))
pairs_a$log2_ratio <- log2(pairs_a$treated / pairs_a$untreated)
round(pairs_a, 2)
```

    ##         untreated treated log2_ratio
    ## N61311     341.91  116.05      -1.56
    ## N052611    402.72   67.16      -2.58
    ## N080611   1347.57 1579.66       0.23
    ## N061011    293.23   68.82      -2.09

``` r
round(c(DESeq2 = res_a$log2FoldChange[ga], ratio_of_means = ratio_a[[ga]],
        mean_of_pair_ratios = mean(pairs_a$log2_ratio), padj = res_a$padj[ga]), 3)
```

    ##              DESeq2      ratio_of_means mean_of_pair_ratios                padj 
    ##              -1.523              -0.381              -1.501               0.036

![fig 5: normalized counts of CCL11 in airway, one line per cell line; the ratio of the group means is set by the one cell line with high counts](:deseq2-log2-fold-change/ccl11-fig-1.png)

*fig 5: normalized counts of CCL11 in airway, one line per cell line; the ratio of the group means is set by the one cell line with high counts*

Three of the four cell lines go down by 1.56 to 2.58 log2 units; N080611 has 3.9 times the untreated count of the others and changes by 0.23, so the ratio of means is only -0.38. DESeq2's coefficient, -1.52, is close to the average of the pair ratios, -1.50, because the model gives each cell line its own baseline and compares within it (fig 5).

To see the sign flip on real data, the design has to be unbalanced. Drop the treated sample of one cell line and the untreated sample of another, a situation that happens when a library fails:

``` r
drop <- c(which(dds_a$cell == "N052611" & trt), which(dds_a$cell == "N061011" & !trt))
dds_u <- DESeq(dds_a[, -drop], quiet = TRUE)
res_u <- results(dds_u, name = "dex_trt_vs_untrt")
nc_u <- counts(dds_u, normalized = TRUE)
trt_u <- dds_u$dex == "trt"
ratio_u <- log2(rowMeans(nc_u[, trt_u]) / rowMeans(nc_u[, !trt_u]))
flip_u <- which(res_u$baseMean > 20 & is.finite(ratio_u) & sign(ratio_u) != sign(res_u$log2FoldChange) &
                  res_u$padj < 0.1)
data.frame(gene = rowData(dds_u)$gene_name[flip_u], baseMean = round(res_u$baseMean[flip_u]),
           DESeq2 = round(res_u$log2FoldChange[flip_u], 2), ratio_of_means = round(ratio_u[flip_u], 2),
           padj = signif(res_u$padj[flip_u], 2))
```

    ##                     gene baseMean DESeq2 ratio_of_means    padj
    ## ENSG00000007237     GAS7      316  -1.41           0.17 0.00021
    ## ENSG00000235750 KIAA0040       50   2.90          -0.92 0.05000
    ## ENSG00000272060  RNA18S5    24723  -0.80           0.03 0.04000

``` r
gu <- flip_u[which.min(res_u$padj[flip_u])]
setNames(round(nc_u[gu, ]), paste(dds_u$cell, dds_u$dex))
```

    ##  N61311 untrt    N61311 trt N052611 untrt N080611 untrt   N080611 trt 
    ##           395           127           262           235           103 
    ##   N061011 trt 
    ##           773

3 genes are significant with a sign opposite to the ratio of means. For GAS7 the treated samples have the higher mean normalized count, but in both cell lines that still have a pair the treated sample is lower, and the two unpaired samples only inform their own cell line's baseline. DESeq2 reports -1.41 with padj 0.00021; the ratio of means says 0.17.

Last, shrinkage on the low-count genes of the full `airway` fit:

``` r
shr_a <- list(apeglm = lfcShrink(dds_a, coef = "dex_trt_vs_untrt", type = "apeglm", quiet = TRUE),
              ashr   = lfcShrink(dds_a, coef = "dex_trt_vs_untrt", type = "ashr", quiet = TRUE),
              normal = lfcShrink(dds_a, coef = "dex_trt_vs_untrt", type = "normal", quiet = TRUE))
est_a <- cbind(MLE = res_a$log2FoldChange, sapply(shr_a, function(r) r$log2FoldChange))
low_a <- res_a$baseMean < 5; high_a <- res_a$baseMean > 100
round(t(apply(est_a, 2, function(e) c(sd_mean_below_5 = sd(e[low_a], na.rm = TRUE),
  sd_mean_above_100 = sd(e[high_a], na.rm = TRUE), abs_LFC_above_2_mean_below_5 = sum(abs(e[low_a]) > 2, na.rm = TRUE)))), 2)
```

    ##        sd_mean_below_5 sd_mean_above_100 abs_LFC_above_2_mean_below_5
    ## MLE               1.01              0.49                          748
    ## apeglm            0.06              0.47                            5
    ## ashr              0.06              0.44                            0
    ## normal            0.08              0.43                            0

![fig 6: MA plots of the dexamethasone log2 fold change in airway, unshrunken (MLE) and apeglm; orange genes have padj &lt; 0.1](:deseq2-log2-fold-change/airway-ma-fig-1.png)

*fig 6: MA plots of the dexamethasone log2 fold change in airway, unshrunken (MLE) and apeglm; orange genes have padj &lt; 0.1*

As in the simulation, the low-count fan is gone after shrinkage (fig 6): 748 genes with a mean count below 5 have an MLE beyond $$\pm 2$$, and 5 after apeglm. The well-measured genes keep their spread. One gene shows the limit of the MLE itself:

``` r
gx <- which(sym == "ALOX15B")
setNames(counts(dds_a)[gx, ], paste(dds_a$cell, dds_a$dex))
```

    ##  N61311 untrt    N61311 trt N052611 untrt   N052611 trt N080611 untrt 
    ##             0            81             0            87             0 
    ##   N080611 trt N061011 untrt   N061011 trt 
    ##           129             0           213

``` r
round(est_a[gx, ], 2)
```

    ##    MLE apeglm   ashr normal 
    ##   9.51  10.98   8.96   3.80

``` r
c(padj = signif(res_a$padj[gx], 2))
```

    ##    padj 
    ## 1.2e-17

ALOX15B has no reads in any untreated sample and 81 to 213 in every treated one, so the true MLE is infinite. DESeq2 stops its fit at 9.51, apeglm reports 10.98, ashr 8.96, and the normal prior cuts it to 3.80. This is a real, strong induction, and the light-tailed normal prior is the one that gets it most wrong. For genes like this the honest summary is "from nothing to something", whichever number the table holds.

### Conclusion

DESeq2's `log2FoldChange` is the coefficient of the model in your design formula. With a single two-level factor it matches the log ratio of the mean normalized counts; with other terms it is the comparison within their levels. In the simulation with an unbalanced batch, the ratio of means was off by 0.69 log2 units against 0.35 for the coefficient, and 71 genes had opposite signs. In the balanced `airway` design no sign flipped, but the ratio of means followed the cell line with the most reads, as for CCL11; dropping two samples produced 3 significant genes whose sign disagrees with their normalized counts. The MLE is unstable for low counts, and all three shrinkage estimators fix that; the normal prior also shrinks real large effects. apeglm was the most robust here: ashr did as well or better for most genes, but it kept the absurd fold changes of genes whose MLE is infinite. Before trusting a fold change, check which level is the reference, which coefficient you asked for, and how many reads are behind it.

| Situation | What to use | Why |
|------------------------|------------------------|------------------------|
| reporting or plotting a fold change | `lfcShrink(type = "apeglm")` (or `"ashr"`) | removes the low-count noise without shrinking large real effects much |
| a fold change near 20, or zeros in every sample of one group | treat it as on/off; prefer apeglm to ashr | the MLE is infinite and its standard error means nothing |
| the ratio of mean normalized counts disagrees with `log2FoldChange` | trust the coefficient if the design is right | the ratio ignores the other terms (batch, donor) |
| fold changes have the opposite sign to what you expect | `resultsNames(dds)`, `relevel()` the factor | the reference level is alphabetical by default |
| pairwise comparison among three or more groups | `contrast` with `type = "ashr"` or `"normal"`; or `relevel()`, `nbinomWaldTest()` and `apeglm` with `coef` | apeglm shrinks coefficients only |
| design with an interaction | apeglm on a coefficient, or ashr | `normal` is not allowed |
| filtering on a minimum fold change | `results(dds, lfcThreshold = 1)` | a cut on the estimate does not control the FDR |
| dispersion plot with a high asymptote or many points above the trend | look for a missing factor or outlier samples | extra variation inflates every dispersion |
| testing | p-values from `results()` | shrinkage does not change them |

### References:

- Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. <https://doi.org/10.1186/s13059-014-0550-8>
- Zhu A, Ibrahim JG, Love MI. 2019. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics 35:2084–2092. <https://doi.org/10.1093/bioinformatics/bty895>
- Stephens M. 2017. False discovery rates: a new deal. Biostatistics 18:275–294. <https://doi.org/10.1093/biostatistics/kxw041>
- Anders S, Huber W. 2010. Differential expression analysis for sequence count data. Genome Biology 11:R106. <https://doi.org/10.1186/gb-2010-11-10-r106>
- Himes BE, Jiang X, Wagner P, et al. 2014. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. PLoS ONE 9:e99625. <https://doi.org/10.1371/journal.pone.0099625>
- McCarthy DJ, Smyth GK. 2009. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics 25:765–771. <https://doi.org/10.1093/bioinformatics/btp053>
