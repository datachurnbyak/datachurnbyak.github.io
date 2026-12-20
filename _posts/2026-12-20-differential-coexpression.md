---
lng_pair: id_differential_coexpression
title: "Differential co-expression: when correlations change but means don't"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "co-expression", "correlation", "rna-seq", "power", "r"]
img: ":differential-coexpression/power-fig-1.png"
date: 2026-12-20 09:14:00 -0600
meta_modify_date: 2026-12-20 09:14:00 -0600
meta_description: "Two genes can be tightly coupled in one condition and unrelated in another with no change in their means. Fisher's z test by hand, the sample sizes it needs, three ways to fake it, and ER-positive versus ER-negative breast tumours."
---

### Introduction

<!-- outline-start -->Differential expression asks whether a gene's level changes between conditions. It cannot see a different kind of change: two genes that rise and fall together in healthy tissue and have nothing to do with each other in disease, with the same average levels in both. Differential co-expression looks for exactly that, a change in correlation, and it is attractive because it hints at regulation that was gained or lost.<!-- outline-end --> It is also much harder to detect than a change in means, and a difference in correlation can appear without any change in regulation.

> How many samples does it take to see a correlation drop from 0.6 to 0? And when we do see it, does it mean the wiring changed?

In this post we write Fisher's z test by hand and check it, work out the power and sample sizes it needs, build three examples where the correlation changes but nothing was rewired, and then run it on ER-positive and ER-negative breast tumours from TCGA.

### Background

For two genes measured in $$n_A$$ samples of condition A and $$n_B$$ samples of condition B, let $$r_A$$ and $$r_B$$ be their Pearson correlations. The sampling distribution of $$r$$ is skewed near ±1, so Fisher (1915) transformed it:

$$
z = \operatorname{atanh}(r) = \frac{1}{2}\log\frac{1 + r}{1 - r}, \qquad z \;\dot\sim\; N\!\left(\operatorname{atanh}(\rho),\ \frac{1}{n - 3}\right) .
$$

The variance does not depend on the true correlation $$\rho$$, which is what makes the test simple. The difference between two independent groups is

$$
Z = \frac{\operatorname{atanh}(r_A) - \operatorname{atanh}(r_B)}{\sqrt{\frac{1}{n_A - 3} + \frac{1}{n_B - 3}}} \;\dot\sim\; N(0, 1) \quad \text{if } \rho_A = \rho_B .
$$

#### Intuitive explanation of the power problem

A mean is estimated from $$n$$ values, and so is a correlation, but a correlation is a much noisier statistic. With 30 samples, the standard error of $$z$$ is $$1/\sqrt{27} \approx 0.19$$, so a 95% interval for a correlation of 0.5 runs from about 0.17 to 0.73. To tell two such correlations apart we need the *difference* of two noisy numbers to stand out, and then we usually test thousands or millions of pairs at once.

### Simulating a pair that rewires

Two genes, 60 samples per condition. In condition A they are correlated at 0.6; in B they are independent. Means and variances are the same in both.

``` r
set.seed(2025)
rpair <- function(n, rho, mean = 0, sd = 1) {
  x <- rnorm(n); y <- rho * x + sqrt(1 - rho^2) * rnorm(n)
  cbind(g1 = mean + sd * x, g2 = mean + sd * y)
}
A <- rpair(60, 0.6); B <- rpair(60, 0)
c(t_g1 = t.test(A[, 1], B[, 1])$p.value, t_g2 = t.test(A[, 2], B[, 2])$p.value)
```

    ##      t_g1      t_g2 
    ## 0.2316546 0.4770763

``` r
c(r_A = cor(A)[1, 2], r_B = cor(B)[1, 2])
```

    ##         r_A         r_B 
    ##  0.60552160 -0.01552093

Neither gene is differentially expressed. The Fisher z test, written out:

``` r
fisher_z <- function(rA, nA, rB, nB) (atanh(rA) - atanh(rB)) / sqrt(1 / (nA - 3) + 1 / (nB - 3))
Z <- fisher_z(cor(A)[1, 2], 60, cor(B)[1, 2], 60)
c(Z = Z, p = 2 * pnorm(-abs(Z)))
```

    ##            Z            p 
    ## 3.8295581694 0.0001283735

Is the normal approximation right? Under the null, with the same correlation in both groups, $$Z$$ should be standard normal and 5% of tests should reject at 0.05:

``` r
set.seed(1)
null_Z <- replicate(5000, {
  a <- rpair(30, 0.5); b <- rpair(30, 0.5)
  fisher_z(cor(a)[1, 2], 30, cor(b)[1, 2], 30)
})
c(mean = mean(null_Z), sd = sd(null_Z), type_I_error = mean(abs(null_Z) > qnorm(0.975)))
```

    ##         mean           sd type_I_error 
    ##   0.00690364   1.00395308   0.05260000

Mean near 0, standard deviation near 1 and a type I error close to 5%, even with only 30 samples per group.

### How many samples?

Because the variance of $$z$$ is known, power has a closed form. For a true difference $$\Delta = \operatorname{atanh}(\rho_A) - \operatorname{atanh}(\rho_B)$$ and equal groups of $$n$$:

$$
\text{power} \approx \Phi\!\left(\frac{|\Delta|}{\sqrt{2/(n-3)}} - z_{1-\alpha/2}\right), \qquad
n \approx 3 + 2\left(\frac{z_{1-\alpha/2} + z_{1-\beta}}{\Delta}\right)^2 .
$$

``` r
power_dc <- function(rhoA, rhoB, n, alpha = 0.05) {
  d <- abs(atanh(rhoA) - atanh(rhoB)) / sqrt(2 / (n - 3))
  pnorm(d - qnorm(1 - alpha / 2)) + pnorm(-d - qnorm(1 - alpha / 2))
}
n_needed <- function(rhoA, rhoB, alpha = 0.05, power = 0.8)
  ceiling(3 + 2 * ((qnorm(1 - alpha / 2) + qnorm(power)) / (atanh(rhoA) - atanh(rhoB)))^2)
set.seed(2)
simulated <- mean(replicate(4000, {
  a <- rpair(40, 0.6); b <- rpair(40, 0.2)
  abs(fisher_z(cor(a)[1, 2], 40, cor(b)[1, 2], 40)) > qnorm(0.975)
}))
c(formula = power_dc(0.6, 0.2, 40), simulation = simulated)
```

    ##    formula simulation 
    ##  0.5594003  0.5782500

The formula agrees with simulation. Now the sample sizes per group for 80% power, for three changes in correlation, at a single test ($$\alpha$$ = 0.05) and at a threshold for testing every pair among 10,000 genes (about 50 million pairs, Bonferroni $$\alpha = 0.05 / 5 \times 10^7$$):

``` r
changes <- data.frame(rhoA = c(0.8, 0.6, 0.3), rhoB = c(0.4, 0, 0))
pairs_10k <- choose(10000, 2)
changes$n_single_test <- mapply(n_needed, changes$rhoA, changes$rhoB)
changes$n_all_pairs <- mapply(n_needed, changes$rhoA, changes$rhoB, MoreArgs = list(alpha = 0.05 / pairs_10k))
changes
```

    ##   rhoA rhoB n_single_test n_all_pairs
    ## 1  0.8  0.4            38         216
    ## 2  0.6  0.0            36         205
    ## 3  0.3  0.0           167        1012

![fig 1: power to detect a change in correlation, by samples per group, for one pre-chosen pair (solid) and for all pairs among 10,000 genes (dashed, Bonferroni)](:differential-coexpression/power-fig-1.png)

*fig 1: power to detect a change in correlation, by samples per group, for one pre-chosen pair (solid) and for all pairs among 10,000 genes (dashed, Bonferroni)*

A strong change, 0.6 to 0, needs 36 samples per group if we test one pair chosen in advance, and 205 per group if we test all pairs among 10,000 genes (fig 1). A modest change, 0.3 to 0, needs 167 and 1012. For comparison, a two-group t-test for a one-standard-deviation change in a single gene's mean needs about 17 per group. Most transcriptome studies have far fewer than a hundred samples per condition, so a genome-wide search for rewired pairs is mostly a search for the very strongest changes, or for false positives.

### Three ways to change a correlation without rewiring

A correlation describes how two genes vary together *in the samples we have*. It changes whenever the samples change, not only when the regulation does. Three examples, each with 200 samples per group and the same relationship between the genes in both groups.

**1. A hidden subpopulation.** In both groups the genes are independent within cells of one type. Group B also contains, in 20% of its samples, a second cell type that expresses both genes more highly. The correlation in B comes from the mixture, not from either cell type.

**2. Different spread.** In both groups $$g_2 = 0.5\, g_1 + \varepsilon$$ with the same noise, so the regulation is identical. But $$g_1$$ varies less in group B (sd 0.4 instead of 1), for example because the condition clamps its range.

**3. Different measurement noise.** The true correlation is 0.6 in both groups, but group B was measured with noisier technology or in a worse batch, which attenuates its correlation (the subject of [an earlier post](/posts/2026-12-20-mrna-protein-correlation-noise)).

``` r
set.seed(3)
n <- 200
# 1. hidden subpopulation
mixA <- rpair(n, 0); mixB <- rpair(n, 0)
sub <- sample(n, 0.2 * n); mixB[sub, ] <- mixB[sub, ] + 2
# 2. same slope, smaller range of g1 in B
spread <- function(sd_g1) { g1 <- rnorm(n, sd = sd_g1); cbind(g1, g2 = 0.5 * g1 + rnorm(n, sd = 0.5)) }
sprA <- spread(1); sprB <- spread(0.4)
# 3. same truth, more measurement noise in B
truthA <- rpair(n, 0.6); truthB <- rpair(n, 0.6)
noisy <- function(x, noise_sd) x + matrix(rnorm(length(x), sd = noise_sd), nrow(x))
noiA <- noisy(truthA, 0.3); noiB <- noisy(truthB, 1.2)
art <- list(subpopulation = list(mixA, mixB), spread = list(sprA, sprB), measurement_noise = list(noiA, noiB))
t(sapply(art, function(p) {
  rA <- cor(p[[1]])[1, 2]; rB <- cor(p[[2]])[1, 2]
  c(r_A = rA, r_B = rB, slope_A = unname(coef(lm(p[[1]][, 2] ~ p[[1]][, 1]))[2]),
    slope_B = unname(coef(lm(p[[2]][, 2] ~ p[[2]][, 1]))[2]), p_fisher_z = 2 * pnorm(-abs(fisher_z(rA, n, rB, n))))
}))
```

    ##                           r_A       r_B     slope_A   slope_B   p_fisher_z
    ## subpopulation     -0.06109723 0.2991476 -0.06420163 0.2792464 2.428076e-04
    ## spread             0.71905144 0.3208201  0.50420841 0.4542331 1.285166e-08
    ## measurement_noise  0.51952735 0.2847871  0.49911520 0.2696195 5.003777e-03

![fig 2: three pairs of genes whose correlation differs between groups although their relationship is the same in both](:differential-coexpression/artifacts-fig-1.png)

*fig 2: three pairs of genes whose correlation differs between groups although their relationship is the same in both*

All three are significant differences in correlation (fig 2), and in none of them does one gene respond differently to the other. In the spread case the slope is the same in both groups and only the correlation differs: correlation measures how much of $$g_2$$'s variation $$g_1$$ explains *in these samples*, not how strongly $$g_1$$ drives $$g_2$$. Comparing slopes catches that case, but not the other two: the mixture creates a slope where there is none, and measurement noise in $$g_1$$ flattens the slope as well as the correlation. In bulk tissue the first case is the dangerous one, because conditions almost always differ in cell composition (Farahbod and Pavlidis 2020).

### Does it hold on real data?

ER-positive and ER-negative breast cancers are very different diseases, which makes them a good place to look for differential co-expression, and a hard one to interpret. I use the TCGA breast RNA-seq (RSEM, logged) and the ER status by immunohistochemistry from the clinical table, both from the cBioPortal datahub at a commit from January 2024.

{% capture text-capture %}

``` r
library(data.table)
repo <- paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/",
               "407b2a42eea676dc19d09a5e3c5dc4e1ce6d6e30/public/brca_tcga/")
for (f in c("data_mrna_seq_v2_rsem.txt", "data_clinical_patient.txt")) {
  dest <- file.path("data", paste0("brca_tcga_", f))
  if (!file.exists(dest)) download.file(paste0(repo, f), dest)
}
rsem <- fread("data/brca_tcga_data_mrna_seq_v2_rsem.txt")
clin <- fread("data/brca_tcga_data_clinical_patient.txt", skip = 4)
X <- log2(as.matrix(rsem[, -(1:2)]) + 1); rownames(X) <- rsem$Hugo_Symbol
X <- X[!duplicated(rownames(X)) & rownames(X) != "", ]
er <- clin$ER_STATUS_BY_IHC[match(substr(colnames(X), 1, 12), clin$PATIENT_ID)]
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
table(er, useNA = "ifany")
```

    ## er
    ##   Indeterminate        Negative        Positive [Not Available] 
    ##               2             238             812              48

``` r
keep <- er %in% c("Positive", "Negative")
X <- X[, keep]; er <- factor(er[keep])
expressed <- rowMeans(X) > 6
genes <- names(sort(apply(X[expressed, ], 1, var), decreasing = TRUE))[1:500]   # 500 most variable
pos <- t(X[genes, er == "Positive"]); neg <- t(X[genes, er == "Negative"])
c(ER_positive = nrow(pos), ER_negative = nrow(neg), genes = length(genes), pairs = choose(length(genes), 2))
```

    ## ER_positive ER_negative       genes       pairs 
    ##         812         238         500      124750

#### Testing every pair

``` r
r_pos <- cor(pos); r_neg <- cor(neg)
up <- upper.tri(r_pos)
Z_all <- fisher_z(r_pos[up], nrow(pos), r_neg[up], nrow(neg))
q_all <- p.adjust(2 * pnorm(-abs(Z_all)), "BH")
de_q <- p.adjust(apply(X[genes, ], 1, function(x) t.test(x ~ er)$p.value), "BH")
c(pairs_q05 = sum(q_all < 0.05), share = mean(q_all < 0.05), genes_DE_q05 = sum(de_q < 0.05))
```

    ##    pairs_q05        share genes_DE_q05 
    ## 4.003900e+04 3.209539e-01 4.460000e+02

``` r
idx <- which(up, arr.ind = TRUE)[order(-abs(Z_all))[1:8], ]
data.frame(gene1 = genes[idx[, 1]], gene2 = genes[idx[, 2]],
           r_ER_pos = round(r_pos[idx], 2), r_ER_neg = round(r_neg[idx], 2), Z = round(Z_all[order(-abs(Z_all))[1:8]], 1))
```

    ##     gene1   gene2 r_ER_pos r_ER_neg    Z
    ## 1    DSC3 COL17A1     0.84     0.18 13.9
    ## 2 COL17A1    FAT2     0.87     0.32 13.7
    ## 3    DSC3     KET     0.82     0.16 13.3
    ## 4  TFAP2B   GABRP     0.25    -0.62 13.2
    ## 5    KRT5 COL17A1     0.87     0.35 12.9
    ## 6   GABRP     KET     0.69    -0.09 12.7
    ## 7   GABRP COL17A1     0.74     0.01 12.6
    ## 8 CYP4Z2P   IRID1    -0.07    -0.76 12.5

With 812 ER-positive and 238 ER-negative tumours, 40,039 of the 124,750 pairs (32%) differ significantly in correlation, and 446 of the 500 genes also differ in mean. With this many samples and two groups this different, "differentially co-expressed" describes a third of all pairs and is no longer a useful filter on its own.

Most of the strongest pairs are basal-cell genes: keratin 5, collagen XVII, desmocollin 3, GABRP, and KET (an old symbol for TP63). They are tightly coupled in ER-positive tumours and much less so in ER-negative ones. A few pairs go the other way, such as TFAP2B and GABRP, which are strongly anti-correlated only in ER-negative tumours.

![fig 3: KRT5 against COL17A1 in ER-positive and ER-negative tumours](:differential-coexpression/real-scatter-1.png)

*fig 3: KRT5 against COL17A1 in ER-positive and ER-negative tumours*

Fig 3 shows the pattern. In ER-negative tumours, many of which are basal-like, most tumours express both genes, but how much of one says little about how much of the other. In ER-positive tumours both genes run from nearly absent to as high as in ER-negative tumours, and they rise and fall together along one line. That looks like the hidden-subpopulation case above: something present in different amounts in different ER-positive samples expresses both genes. It could be a basal-like population of tumour cells, or normal breast tissue (myoepithelial cells express these genes) included in the sample. Can we adjust it away with scores for normal tissue?

``` r
partial_r <- function(a, b, Z) cor(resid(lm(a ~ Z)), resid(lm(b ~ Z)))
fat <- colMeans(X[c("ADIPOQ", "PLIN1", "LEP", "CIDEA"), ])      # adipocytes: normal breast fat
myo <- colMeans(X[c("OXTR", "MYH11", "CNN1"), ])                 # myoepithelial and smooth muscle
adj <- sapply(levels(er), function(g) {
  i <- er == g
  round(c(r = cor(X["KRT5", i], X["COL17A1", i]),
          partial_fat_myo = partial_r(X["KRT5", i], X["COL17A1", i], cbind(fat[i], myo[i]))), 2)
})
adj
```

    ##                 Negative Positive
    ## r                   0.35     0.87
    ## partial_fat_myo     0.34     0.77

Adjusting for adipocyte and myoepithelial scores lowers the ER-positive correlation from 0.87 to 0.77 and leaves the ER-negative one at 0.34. So normal tissue may explain a small part of the coupling, but most of the gap remains, and bulk data cannot tell us which cells express these genes together in ER-positive tumours. That is the honest status of most differential co-expression results from bulk tissue: a hypothesis about cells that needs single-cell or spatial data, or a deconvolution, to test.

#### How many samples would we have needed?

The full data give us a reference: 3,656 pairs whose correlation differs by more than 0.4 with q &lt; 0.05. Now we pretend we had a typical study size, draw that many tumours from each group, rerun the test, and see how many of the reference pairs we find.

``` r
reference <- q_all < 0.05 & abs(r_pos[up] - r_neg[up]) > 0.4
set.seed(4)
sizes <- c(20, 50, 100, 200)
sub_res <- do.call(rbind, lapply(sizes, function(m) {
  res <- replicate(10, {
    a <- pos[sample(nrow(pos), m), ]; b <- neg[sample(nrow(neg), m), ]
    q <- p.adjust(2 * pnorm(-abs(fisher_z(cor(a)[up], m, cor(b)[up], m))), "BH")
    c(found = sum(q < 0.05), recovered = mean(q[reference] < 0.05),
      not_in_full = sum(q < 0.05 & q_all >= 0.05))
  })
  data.frame(per_group = m, found = mean(res["found", ]), reference_recovered = mean(res["recovered", ]),
             not_in_full_data = sum(res["not_in_full", ]) / max(sum(res["found", ]), 1))
}))
sub_res
```

    ##   per_group   found reference_recovered not_in_full_data
    ## 1        20   106.7          0.01118709       0.14901593
    ## 2        50  2064.1          0.22147155       0.09592559
    ## 3       100  9073.2          0.71162473       0.08301371
    ## 4       200 24247.8          0.99707330       0.07822565

![fig 4: share of the strong differentially co-expressed pairs in the full TCGA data that a smaller study would find (q &lt; 0.05), 10 draws per size](:differential-coexpression/subsample-fig-1.png)

*fig 4: share of the strong differentially co-expressed pairs in the full TCGA data that a smaller study would find (q &lt; 0.05), 10 draws per size*

With 20 tumours per group a study finds 1.1% of the strong pairs; with 50, 22%; it takes 100 to 200 per group to find most of them (fig 4). And 10% of the hits at 50 per group (8% at 100) are not significant in the full data at all.

### Conclusion

Differential co-expression finds a kind of change that differential expression cannot see, and Fisher's z test for it is simple and well calibrated. Its problem is power: a correlation dropping from 0.6 to 0 needs about 36 samples per group for one pre-chosen pair and about 205 when every pair among 10,000 genes is tested, and in the TCGA breast data a 50-per-group study recovered 22% of the strongest pairs. Its other problem is interpretation: a different mix of cells, a different range of expression or different measurement noise all change a correlation without any change in regulation, and the strongest ER-positive versus ER-negative differences looked like the mixture case, which our normal-tissue scores could not explain away.

In practice: decide on the pairs, or a small set of genes, in advance when you can; calculate the sample size before running a genome-wide search; compare slopes as well as correlations; and check whether cell composition, expression range or batch differ between the groups before reading a change in correlation as rewiring. Packages such as DGCA (McKenzie et al. 2016) wrap the same test with permutation-based FDR and pair classification, but they cannot add power or remove composition effects.

| Change in correlation | Means rewiring? | How to check |
|------------------------|------------------------|------------------------|
| a pair's regulation differs between conditions | yes | the slope also differs; holds within a cell type |
| a subpopulation present in one group only | no | composition scores, deconvolution, single-cell data |
| expression range differs (same slope) | no | compare slopes and variances, not only r |
| measurement noise differs (batch, platform) | no | replicate reliability per group; balanced batches |

### References:

- Fisher RA. 1915. Frequency distribution of the values of the correlation coefficient in samples from an indefinitely large population. Biometrika 10:507–521. <https://doi.org/10.2307/2331838>
- de la Fuente A. 2010. From 'differential expression' to 'differential networking': identification of dysfunctional regulatory networks in diseases. Trends in Genetics 26:326–333. <https://doi.org/10.1016/j.tig.2010.05.001>
- McKenzie AT, Katsyv I, Song WM, Wang M, Zhang B. 2016. DGCA: a comprehensive R package for differential gene correlation analysis. BMC Systems Biology 10:106. <https://doi.org/10.1186/s12918-016-0349-1>
- Bhuva DD, Cursons J, Smyth GK, Davis MJ. 2019. Differential co-expression-based detection of conditional relationships in transcriptional data: comparative analysis and application to breast cancer. Genome Biology 20:236. <https://doi.org/10.1186/s13059-019-1851-8>
- Farahbod M, Pavlidis P. 2020. Untangling the effects of cellular composition on coexpression analysis. Genome Research 30:849–859. <https://doi.org/10.1101/gr.256735.119>
- Cancer Genome Atlas Network. 2012. Comprehensive molecular portraits of human breast tumours. Nature 490:61–70. <https://doi.org/10.1038/nature11412>
- Cerami E, Gao J, Dogrusoz U, et al. 2012. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discovery 2:401–404. <https://doi.org/10.1158/2159-8290.CD-12-0095> (data: <https://github.com/cBioPortal/datahub>)
