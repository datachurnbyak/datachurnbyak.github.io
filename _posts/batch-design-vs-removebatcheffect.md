---
lng_pair: id_batch_design_vs_removebatcheffect
title: "Batch in the design or batch removed from the data? Why your PCA didn't change"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["rna-seq", "batch effects", "differential expression", "DESeq2", "limma", "ComBat-seq", "r"]
img: ":batch-design-vs-removebatcheffect/typeI-fig-1.png"
date: 2026-12-12 09:00:00 -0600
meta_modify_date: 2026-12-12 09:00:00 -0600
meta_description: "Putting batch in the DESeq2 design changes the test, not the data, so the PCA stays the same. Why removeBatchEffect() or ComBat-seq before testing gives too many false positives, and why full confounding cannot be fixed."
---

### Introduction

<!-- outline-start -->When samples were processed in batches, there are two ways to deal with it: put batch in the model (`~ batch + condition`) or remove it from the data (`removeBatchEffect()`, ComBat-seq) and analyse the corrected data. They are not the same thing. A design term changes the test and leaves the data alone, which is why a PCA does not move when batch is added to the DESeq2 design. Correcting the data moves the PCA, but testing the corrected data gives p-values that are too small.<!-- outline-end --> These questions come up on the Bioconductor support site again and again:

> Why did my PCA look exactly the same after I added batch to the DESeq2 design? Should I run `removeBatchEffect()` or ComBat-seq first and then DESeq2? My samples were run in two batches, and all the controls were in the first one: can batch correction fix that?

In this post we simulate counts with a known batch effect and known differentially expressed (DE) genes, in three layouts: batch and condition balanced, partly confounded and fully confounded. We check what the design formula does to the data (nothing), do `removeBatchEffect()` by hand, work out how much testing the corrected data overstates the evidence, and count the false positives of each approach. Then we repeat it on real RNA-seq from the SEQC project, where the same RNA was sequenced in six labs.

### Background

Take one gene and let $$y_i$$ be its log expression in sample $$i$$, $$c_i = 1$$ if the sample is treated and 0 if not, and $$b_i = 1$$ if it was processed in the second batch. The model with batch in the design is

$$
y_i = \beta_0 + \beta_1 c_i + \gamma b_i + \varepsilon_i , \qquad \varepsilon_i \sim N(0, \sigma^2) ,
$$

and the test is about $$\beta_1$$, the treatment effect. With $$n$$ samples and three coefficients the standard error of $$\hat\beta_1$$ is

$$
\mathrm{SE}(\hat\beta_1) = \sqrt{\frac{\hat\sigma^2}{S_{cc} \, (1 - R^2_{cb})}} , \qquad \hat\sigma^2 = \frac{\mathrm{RSS}}{n - 3} ,
$$

where $$S_{cc} = \sum_i (c_i - \bar c)^2$$, RSS is the residual sum of squares, and $$R^2_{cb}$$ is the $$R^2$$ of a regression of $$c$$ on $$b$$: 0 when every batch has the same share of treated samples, 1 when batch and treatment are the same thing.

The other route removes the batch from the data first, $$y^*_i = y_i - \hat\gamma b_i$$, and then fits $$y^*_i = \beta_0 + \beta_1 c_i + \varepsilon_i$$. If $$\hat\gamma$$ came from the full model (this is what `removeBatchEffect(..., design = )` does), the second fit gives the same $$\hat\beta_1$$ and the same RSS, but it does not know that $$\hat\gamma$$ was estimated:

$$
\mathrm{SE}^*(\hat\beta_1) = \sqrt{\frac{\mathrm{RSS} / (n - 2)}{S_{cc}}} , \qquad
\frac{t^*}{t} = \frac{\mathrm{SE}(\hat\beta_1)}{\mathrm{SE}^*(\hat\beta_1)} = \sqrt{\frac{n - 2}{n - 3} \cdot \frac{1}{1 - R^2_{cb}}} .
$$

The ratio is the same for every gene and is always above 1: every t-statistic is inflated by the same factor.

#### Intuitive explanation of why the corrected data look more certain than they are

The batch effect $$\hat\gamma$$ is an estimate, with an error of its own. When treatment and batch are mixed unevenly, part of that error ends up in $$\hat\beta_1$$: if more treated samples sit in batch 2, any mistake in the batch-2 shift looks like a treatment effect. The full model knows this, and the $$1 - R^2_{cb}$$ term widens the standard error. After correction the second model sees numbers that look like plain measurements and counts one more residual degree of freedom per batch removed. In a balanced design only the degrees of freedom are lost and the damage is small. The more confounded the design, the larger the inflation, until at full confounding $$R^2_{cb} = 1$$ and the true standard error is infinite: the data hold no information about $$\beta_1$$ at all.

A design formula, on the other hand, is an instruction for the test. DESeq2's `vst()` and `plotPCA()` work on the data, so adding batch to the design cannot change the picture.

### Simulating data where we know the answer

12 samples in two batches of 6, 5,000 genes. The first 500 genes are DE between treated and control, with a log2 fold change between 0.5 and 1.5 in either direction. Every gene gets a batch effect, a log2 shift drawn from $$N(0, 0.7^2)$$, so the batch effect is larger than most treatment effects, as it often is. Counts are negative binomial. Only the layout changes between the three scenarios.

``` r
sim_batch <- function(layout, m = 5000, n_de = 500) {
  batch <- factor(rep(c("b1", "b2"), each = 6))
  cond <- factor(layout, levels = c("ctrl", "trt"))
  mu0 <- exp(rnorm(m, log(150), 1.3))                      # baseline mean count per gene
  de <- seq_len(m) <= n_de
  lfc <- ifelse(de, sample(c(-1, 1), m, TRUE) * runif(m, 0.5, 1.5), 0)
  blfc <- rnorm(m, 0, 0.7)                                 # batch shift (log2) for every gene
  mu <- mu0 * 2^(outer(lfc, cond == "trt") + outer(blfc, batch == "b2"))
  counts <- matrix(rnbinom(length(mu), mu = mu, size = 1 / 0.08), m,
                   dimnames = list(sprintf("g%04d", 1:m), paste0(batch, "_", cond, 1:12)))
  list(counts = counts, de = de, lfc = lfc, blfc = blfc, info = data.frame(batch, cond))
}
layouts <- list(
  balanced = rep(rep(c("ctrl", "trt"), each = 3), 2),
  partial  = c(rep("ctrl", 5), "trt", "ctrl", rep("trt", 5)),
  full     = rep(c("ctrl", "trt"), each = 6))
sapply(layouts, function(l) table(batch = rep(c("b1", "b2"), each = 6), cond = l))
```

    ##      balanced partial full
    ## [1,]        3       5    6
    ## [2,]        3       1    0
    ## [3,]        3       1    0
    ## [4,]        3       5    6

Each column is a layout; the four numbers are the batch 1 controls, batch 2 controls, batch 1 treated and batch 2 treated. In the partly confounded layout one treated sample sits in batch 1 and one control in batch 2, which is the situation people often end up in after a failed library or a late sample.

``` r
set.seed(13)
s <- sim_batch(layouts$partial)
info <- s$info
X_cb <- model.matrix(~ batch, info)
R2_cb <- summary(lm(as.numeric(cond == "trt") ~ batch, info))$r.squared
c(R2_cond_on_batch = R2_cb)
```

    ## R2_cond_on_batch 
    ##        0.4444444

``` r
head(s$counts[, c(1:2, 6:7, 11:12)])
```

    ##       b1_ctrl1 b1_ctrl2 b1_trt6 b2_ctrl7 b2_trt11 b2_trt12
    ## g0001      328      342     163      139       68       61
    ## g0002      164       79     194      217      401      382
    ## g0003     1373     2063     558     1242      255      522
    ## g0004      152      258     174      204      239      131
    ## g0005      514      627     307      507      124      288
    ## g0006      218      294     127      313      138      165

We start with the partly confounded data, where $$R^2_{cb}$$ = 0.44.

### The PCA question: does batch in the design change the data?

The DESeq2 workflow: build the dataset with a design, transform with `vst()`, run `plotPCA()`. Here it is with and without batch in the design.

``` r
library(DESeq2)
dds_c  <- DESeqDataSetFromMatrix(s$counts, info, ~ cond)
dds_bc <- DESeqDataSetFromMatrix(s$counts, info, ~ batch + cond)
vsd_c  <- vst(dds_c)                  # blind = TRUE is the default
vsd_bc <- vst(dds_bc)
identical(assay(vsd_c), assay(vsd_bc))
```

    ## [1] TRUE

Identical to the last digit. With the default `blind = TRUE`, `vst()` replaces the design with `~ 1` to estimate the dispersion trend, so the design is not used at all. With `blind = FALSE` the design is used, but only to fit that trend. To compare the PCA, here is the one `plotPCA()` does, on the 500 genes with the largest variance:

``` r
pca_df <- function(mat, info, panel = "", ntop = 500) {
  top <- order(-matrixStats::rowVars(mat))[seq_len(ntop)]
  p <- prcomp(t(mat[top, ]))
  pve <- round(100 * p$sdev^2 / sum(p$sdev^2))
  data.frame(info, PC1 = p$x[, 1], PC2 = p$x[, 2],
             panel = sprintf("%s\nPC1 %d%%, PC2 %d%%", panel, pve[1], pve[2]))
}
```

``` r
vsf_c  <- vst(dds_c, blind = FALSE)
vsf_bc <- vst(dds_bc, blind = FALSE)
d <- abs(assay(vsf_c) - assay(vsf_bc))
c(max_abs_difference = max(d), mean_count_of_that_gene = mean(s$counts[which.max(apply(d, 1, max)), ]))
```

    ##      max_abs_difference mean_count_of_that_gene 
    ##               0.7247672               2.6666667

``` r
p_c <- pca_df(assay(vsf_c), info); p_bc <- pca_df(assay(vsf_bc), info)
round(c(cor_PC1 = abs(cor(p_c$PC1, p_bc$PC1)), cor_PC2 = abs(cor(p_c$PC2, p_bc$PC2))), 4)
```

    ## cor_PC1 cor_PC2 
    ##  1.0000  0.9995

Some values do move, by up to 0.72 log2 units, but the largest changes are in genes with a handful of reads (2.7 on average for the gene that moved most), where the dispersion trend matters most for the transformation. Those genes are not among the 500 most variable, and the sample scores on the first two components correlate at 1.000 and 0.999 between the two designs. The design was used, a little, and the PCA cannot see it. To make the batch disappear from a picture, it has to be removed from the data. limma's `removeBatchEffect()` does this, and it takes a `design` argument for the effects that must be kept:

``` r
library(limma)
v <- assay(vsd_c)
v_rbe  <- removeBatchEffect(v, batch = info$batch, design = model.matrix(~ cond, info))
v_rbe0 <- removeBatchEffect(v, batch = info$batch)          # no design: nothing is protected
round(v[1:3, 1:6] - v_rbe[1:3, 1:6], 3)
```

    ##       b1_ctrl1 b1_ctrl2 b1_ctrl3 b1_ctrl4 b1_ctrl5 b1_trt6
    ## g0001    0.665    0.665    0.665    0.665    0.665   0.665
    ## g0002   -0.493   -0.493   -0.493   -0.493   -0.493  -0.493
    ## g0003    0.311    0.311    0.311    0.311    0.311   0.311

The correction is one number per gene, added to batch 1 and subtracted from batch 2 (half the batch difference each way, as limma codes batch with sum-to-zero contrasts).

![fig 1: PCA of the simulated, partly confounded data (top 500 genes by variance); colour is the treatment, shape the batch](:batch-design-vs-removebatcheffect/pca-fig-1.png)

*fig 1: PCA of the simulated, partly confounded data (top 500 genes by variance); colour is the treatment, shape the batch*

Panels (a) and (b) of fig 1 are the same plot. Because batch and treatment are mostly aligned, the first component carries both, and the two samples in the "wrong" batch, the treated sample in batch 1 and the control in batch 2, sit on the side of their batch; the second component pulls them apart. After `removeBatchEffect()` with the treatment protected (c), the samples split cleanly by treatment. Without `design` (d), the function assumes there is no treatment, so the batch difference it removes is partly treatment: with five treated samples in batch 2, the batch-2 mean is mostly a treated mean. The two groups move towards each other, the first component drops to a third of the variance, and the two odd samples are thrown to the far ends, because what was subtracted from them was mostly the other group's treatment effect. Here is how much of the true treatment effect is left in each version, as the slope of the estimated against the true log2 fold change of the 500 DE genes:

``` r
de <- s$de
lfc_est <- function(mat) rowMeans(mat[, info$cond == "trt"]) - rowMeans(mat[, info$cond == "ctrl"])
slope <- function(mat) unname(coef(lm(lfc_est(mat)[de] ~ s$lfc[de]))[2])
round(c(vst = slope(v), removeBatchEffect = slope(v_rbe), removeBatchEffect_no_design = slope(v_rbe0)), 2)
```

    ##                         vst           removeBatchEffect 
    ##                        0.96                        0.96 
    ## removeBatchEffect_no_design 
    ##                        0.53

Protecting the treatment keeps all of it (the slope is below 1 only because of noise and the shrinkage of low counts in `vst()`, the same in both); without `design`, the slope drops to 0.53 and almost half of the treatment effect is gone from the data.

### removeBatchEffect() by hand

The function is a linear model per gene. Fit the treatment and the batch together, then subtract only the batch part:

``` r
Xb <- model.matrix(~ batch, info, contrasts.arg = list(batch = "contr.sum"))[, -1, drop = FALSE]
X  <- cbind(model.matrix(~ cond, info), Xb)
beta <- t(solve(crossprod(X), crossprod(X, t(v))))    # least squares, one row per gene
v_hand <- v - beta[, colnames(Xb), drop = FALSE] %*% t(Xb)
all.equal(v_hand, v_rbe, check.attributes = FALSE)
```

    ## [1] TRUE

``` r
head(round(beta, 3), 3)
```

    ##       (Intercept) condtrt batch1
    ## g0001       7.739  -1.121  0.665
    ## g0002       7.173   0.811 -0.493
    ## g0003      10.370  -1.787  0.311

The coefficient `batch1` is half the batch-1 minus batch-2 difference, estimated with the treatment in the model. That is all there is to it, which also means the corrected matrix carries no record that 5,000 batch coefficients were estimated from it.

### Testing the corrected data: the common shortcut

The shortcut is to correct the log counts per million (logCPM) and then test the treatment on the corrected values as if they were the data. To see the formula from the Background at work, first fit both models by ordinary least squares, without limma's moderation:

``` r
library(edgeR)
lc <- cpm(calcNormFactors(DGEList(s$counts)), log = TRUE, prior.count = 2)
lc_rbe <- removeBatchEffect(lc, batch = info$batch, design = model.matrix(~ cond, info))
f_full <- lmFit(lc, model.matrix(~ batch + cond, info))
f_rbe  <- lmFit(lc_rbe, model.matrix(~ cond, info))
t_ols <- function(f) f$coefficients[, "condtrt"] / f$stdev.unscaled[, "condtrt"] / f$sigma
all.equal(f_full$coefficients[, "condtrt"], f_rbe$coefficients[, "condtrt"])
```

    ## [1] TRUE

``` r
n <- nrow(info)
c(predicted = sqrt((n - 2) / (n - 3) / (1 - R2_cb)), summary(t_ols(f_rbe) / t_ols(f_full)))
```

    ## predicted      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ##  1.414214  1.414214  1.414214  1.414214  1.414214  1.414214  1.414214

The treatment estimates are the same for every gene, and every t-statistic is 1.41 times larger after correction, exactly as predicted from $$n$$ = 12 and $$R^2_{cb}$$ = 0.44. Of that, a factor of 1.05 comes from the lost degree of freedom and 1.34 from the confounding.

limma's moderated t-test (`eBayes()`) borrows strength across genes, which changes the numbers but not the bias. The scorecard below counts, among the 4,500 genes that are not DE, the share with a p-value below 0.05 (the type I error rate, which should be 0.05), and, among the genes called at a 5% FDR, the share that are false (the false discovery proportion, FDP) and the share of the 500 DE genes found (power).

``` r
score <- function(p, padj, de, alpha = 0.05) {
  called <- which(padj < alpha)
  c(typeI = mean(p[!de] < 0.05, na.rm = TRUE), called = length(called),
    FDP = if (length(called)) mean(!de[called]) else 0, power = sum(de[called]) / sum(de))
}
limma_p <- function(y, X) {
  p <- eBayes(lmFit(y, X), trend = TRUE)$p.value[, ncol(X)]   # treatment is the last column
  data.frame(p = p, padj = p.adjust(p, "BH"))
}
lp_full <- limma_p(lc, model.matrix(~ batch + cond, info))
lp_rbe  <- limma_p(lc_rbe, model.matrix(~ cond, info))
round(rbind(batch_in_design = score(lp_full$p, lp_full$padj, de),
            removeBatchEffect_then_test = score(lp_rbe$p, lp_rbe$padj, de)), 3)
```

    ##                             typeI called   FDP power
    ## batch_in_design             0.049    238 0.063 0.446
    ## removeBatchEffect_then_test 0.163    578 0.362 0.738

With batch in the design 4.9% of the null genes have p &lt; 0.05; after correction it is 16.3%. The extra discoveries come with extra false ones: the share of false genes among those called goes from 6.3% to 36.2% at a nominal 5%.

### ComBat-seq: correcting the counts

ComBat-seq (Zhang, Parmigiani and Johnson 2020) works on the counts, so its output can go into DESeq2 or edgeR. For each gene it fits a negative binomial model with a mean and a dispersion per batch, then moves every count to the same quantile of the batch-free distribution, so the result is still a matrix of integers. Like `removeBatchEffect()`, it has an argument for the biology to keep, `group`. ComBat-seq prints its progress with `cat()`, which I hide here.

``` r
library(sva)
cs_g <- ComBat_seq(s$counts, batch = info$batch, group = info$cond)
cs_0 <- ComBat_seq(s$counts, batch = info$batch)
```

Now all the approaches on the same data, with DESeq2 for the count-based ones:

``` r
deseq_p <- function(counts, coldata, design) {
  r <- results(DESeq(DESeqDataSetFromMatrix(counts, coldata, design), quiet = TRUE), alpha = 0.05)
  data.frame(p = r$pvalue, padj = r$padj)
}
lc_rbe0 <- removeBatchEffect(lc, batch = info$batch)
res1 <- list(
  `ignore batch: DESeq2 ~ cond`              = deseq_p(s$counts, info, ~ cond),
  `batch in design: DESeq2 ~ batch + cond`   = deseq_p(s$counts, info, ~ batch + cond),
  `batch in design: limma ~ batch + cond`    = lp_full,
  `removeBatchEffect(), then limma ~ cond`   = lp_rbe,
  `removeBatchEffect() no design, then limma` = limma_p(lc_rbe0, model.matrix(~ cond, info)),
  `ComBat-seq with group, then DESeq2 ~ cond` = deseq_p(cs_g, info, ~ cond),
  `ComBat-seq no group, then DESeq2 ~ cond`  = deseq_p(cs_0, info, ~ cond))
sc1 <- t(sapply(res1, function(r) score(r$p, r$padj, de)))
round(sc1, 3)
```

    ##                                           typeI called   FDP power
    ## ignore batch: DESeq2 ~ cond               0.262    850 0.607 0.668
    ## batch in design: DESeq2 ~ batch + cond    0.055    272 0.110 0.484
    ## batch in design: limma ~ batch + cond     0.049    238 0.063 0.446
    ## removeBatchEffect(), then limma ~ cond    0.163    578 0.362 0.738
    ## removeBatchEffect() no design, then limma 0.009      0 0.000 0.000
    ## ComBat-seq with group, then DESeq2 ~ cond 0.197    751 0.487 0.770
    ## ComBat-seq no group, then DESeq2 ~ cond   0.011      0 0.000 0.000

![fig 2: p-values of the 4,500 genes that are not DE (simulated, partly confounded); the dashed line is the uniform density they should follow](:batch-design-vs-removebatcheffect/null-hist-1.png)

*fig 2: p-values of the 4,500 genes that are not DE (simulated, partly confounded); the dashed line is the uniform density they should follow*

Fig 2 shows the null p-values of each approach. Only the two models with batch in the design have the flat histogram that a correct test gives. Ignoring batch is the worst here: with 10 of the 12 samples having batch and treatment aligned, a null gene with a large batch shift looks like a treatment effect, and the histogram has a tall spike at 0. Correcting first, with `removeBatchEffect()` or ComBat-seq, piles extra null p-values near 0. Correcting without protecting the treatment does the opposite: it removes part of the treatment, the null p-values are too large, and power drops to 0% for ComBat-seq without `group`.

One dataset can be lucky, so let us repeat the simulation 10 times for the balanced and the partly confounded layout.

{% capture text-capture %}

``` r
run_all <- function(s) {
  info <- s$info
  lc <- cpm(calcNormFactors(DGEList(s$counts)), log = TRUE, prior.count = 2)
  X1 <- model.matrix(~ cond, info)
  quiet_combat <- function(...) { capture.output(out <- ComBat_seq(...)); out }
  res <- list(
    `ignore batch: DESeq2 ~ cond`              = deseq_p(s$counts, info, ~ cond),
    `batch in design: DESeq2 ~ batch + cond`   = deseq_p(s$counts, info, ~ batch + cond),
    `batch in design: limma ~ batch + cond`    = limma_p(lc, model.matrix(~ batch + cond, info)),
    `removeBatchEffect(), then limma ~ cond`   = limma_p(removeBatchEffect(lc, batch = info$batch, design = X1), X1),
    `removeBatchEffect() no design, then limma` = limma_p(removeBatchEffect(lc, batch = info$batch), X1),
    `ComBat-seq with group, then DESeq2 ~ cond` = deseq_p(quiet_combat(s$counts, batch = info$batch, group = info$cond), info, ~ cond),
    `ComBat-seq no group, then DESeq2 ~ cond`  = deseq_p(quiet_combat(s$counts, batch = info$batch), info, ~ cond))
  t(sapply(res, function(r) score(r$p, r$padj, s$de)))
}
f_rep <- "data/batch-design-vs-removebatcheffect_sim_reps.rds"
if (!file.exists(f_rep)) {
  reps <- list()
  for (lay in c("balanced", "partial")) for (i in 1:10) {
    set.seed(100 + i)
    reps[[paste(lay, i)]] <- data.frame(layout = lay, rep = i, method = names(res1),
                                        run_all(sim_batch(layouts[[lay]])), row.names = NULL)
  }
  saveRDS(do.call(rbind, reps), f_rep)
}
reps <- readRDS(f_rep)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-replicate" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
reps$method <- factor(reps$method, levels = names(res1))
avg <- aggregate(cbind(typeI, FDP, power) ~ method + layout, reps, mean)
tab <- reshape(avg, idvar = "method", timevar = "layout", direction = "wide")
rownames(tab) <- NULL
tab[, -1] <- round(tab[, -1], 3)
tab
```

    ##                                      method typeI.balanced FDP.balanced
    ## 1               ignore batch: DESeq2 ~ cond          0.019        0.011
    ## 2    batch in design: DESeq2 ~ batch + cond          0.058        0.071
    ## 3     batch in design: limma ~ batch + cond          0.050        0.040
    ## 4    removeBatchEffect(), then limma ~ cond          0.063        0.055
    ## 5 removeBatchEffect() no design, then limma          0.063        0.055
    ## 6 ComBat-seq with group, then DESeq2 ~ cond          0.078        0.120
    ## 7   ComBat-seq no group, then DESeq2 ~ cond          0.072        0.116
    ##   power.balanced typeI.partial FDP.partial power.partial
    ## 1          0.536         0.257       0.606         0.647
    ## 2          0.738         0.058       0.074         0.479
    ## 3          0.722         0.051       0.054         0.438
    ## 4          0.747         0.165       0.368         0.750
    ## 5          0.747         0.009       0.000         0.003
    ## 6          0.766         0.195       0.481         0.771
    ## 7          0.762         0.010       0.000         0.003

![fig 3: share of null genes with p &lt; 0.05 in 10 simulated datasets per layout (small points) and their mean (large points); a correct test sits on the dashed line at 0.05](:batch-design-vs-removebatcheffect/typeI-fig-1.png)

*fig 3: share of null genes with p &lt; 0.05 in 10 simulated datasets per layout (small points) and their mean (large points); a correct test sits on the dashed line at 0.05*

Over the 20 datasets (fig 3) the pattern holds. Batch in the design keeps the type I error close to 5% whatever the layout (0.058 for DESeq2 and 0.051 for limma when partly confounded; DESeq2 is a little liberal with six samples per batch in both layouts, with an FDR of 0.074). In the balanced layout, correcting first costs little, and with or without `design` it is the same correction, because the treatment is spread evenly over the batches: 0.063 for `removeBatchEffect()` and 0.078 for ComBat-seq. In the partly confounded layout they reach 0.165 and 0.195, and the FDR at a nominal 5% becomes 0.368 and 0.481. This is the effect Nygaard, Rødland and Hovig (2016) described for ComBat: keeping the group in the correction model and then forgetting it was there makes group differences look more certain than they are, and the more unbalanced the design, the worse it gets.

Ignoring batch is not safe either. In the balanced layout it only loses power (0.536 against 0.738 with batch in the design), because the batch variance ends up in the dispersion. In the partly confounded one it also calls false genes, with an FDR of 0.606. And correcting without protecting the treatment found almost nothing in the partly confounded layout: power 0.003 for ComBat-seq without `group` and 0.003 for `removeBatchEffect()` without `design`.

### Full confounding: nothing can fix it

Now the layout where all controls were in batch 1 and all treated samples in batch 2. In the design matrix the batch column and the treatment column are the same column:

``` r
set.seed(13)
sf <- sim_batch(layouts$full)
info_f <- sf$info
X_f <- model.matrix(~ batch + cond, info_f)
c(columns = ncol(X_f), rank = qr(X_f)$rank)
```

    ## columns    rank 
    ##       3       2

``` r
msg <- tryCatch(DESeqDataSetFromMatrix(sf$counts, info_f, ~ batch + cond), error = conditionMessage)
cat(strwrap(msg)[1:3], sep = "\n")
```

    ## the model matrix is not full rank, so the model cannot be fit as
    ## specified.  One or more variables or interaction terms in the design
    ## formula are linear combinations of the others and must be removed.

DESeq2 refuses to fit it. ComBat-seq refuses to protect the treatment:

``` r
tryCatch({ capture.output(ComBat_seq(sf$counts, batch = info_f$batch, group = info_f$cond)); "ran" },
         error = conditionMessage)
```

    ## [1] "The covariate is confounded with batch! Remove the covariate and rerun ComBat-Seq"

`removeBatchEffect()` with the treatment protected cannot estimate the batch coefficient, says so, and returns the data unchanged; without `design` it removes everything that differs between the batches, treatment included:

``` r
lc_f <- cpm(calcNormFactors(DGEList(sf$counts)), log = TRUE, prior.count = 2)
lc_f1 <- removeBatchEffect(lc_f, batch = info_f$batch, design = model.matrix(~ cond, info_f))
```

    ## Coefficients not estimable: batch1

    ## Warning: Partial NA coefficients for 5000 probe(s)

``` r
lc_f0 <- removeBatchEffect(lc_f, batch = info_f$batch)
```

    ## design matrix of interest not specified. Assuming a one-group experiment.

``` r
c(max_change_with_design = max(abs(lc_f1 - lc_f)),
  max_treatment_difference_left_without_design = max(abs(lfc_est(lc_f0))))
```

    ##                       max_change_with_design 
    ##                                    0.0000000 
    ## max_treatment_difference_left_without_design 
    ##                                    0.6699718

The only analysis that runs is the one that ignores batch, and it tests the sum of the two effects:

``` r
r_f <- results(DESeq(DESeqDataSetFromMatrix(sf$counts, info_f, ~ cond), quiet = TRUE), alpha = 0.05)
round(score(r_f$pvalue, r_f$padj, sf$de), 3)
```

    ##    typeI   called      FDP    power 
    ##    0.513 2417.000    0.845    0.748

``` r
round(c(cor_with_treatment_lfc = cor(r_f$log2FoldChange, sf$lfc),
        cor_with_treatment_plus_batch = cor(r_f$log2FoldChange, sf$lfc + sf$blfc)), 2)
```

    ##        cor_with_treatment_lfc cor_with_treatment_plus_batch 
    ##                          0.40                          0.95

![fig 4: fully confounded simulation; the estimated log2 fold change of each gene against the true treatment effect (left) and against the true treatment plus batch effect (right)](:batch-design-vs-removebatcheffect/full-fig-1.png)

*fig 4: fully confounded simulation; the estimated log2 fold change of each gene against the true treatment effect (left) and against the true treatment plus batch effect (right)*

2,417 genes are called, and 85% of them are not DE. Fig 4 shows why: the estimates sit on the diagonal of the treatment-plus-batch effect, not of the treatment alone. For each gene the data contain one difference between the two groups of samples, and any split of it into a batch part and a treatment part fits equally well. No algorithm can recover what the experiment did not measure. The fix is in the lab: run each batch with samples from every group, or add a few reference samples to both batches so that the batch effect can be estimated.

### Does it hold on real data?

The SEQC project (SEQC/MAQC-III Consortium 2014) sequenced the same reference RNAs at several sites. Sample A is Universal Human Reference RNA, a pool of cell lines, and six Illumina HiSeq sites (AGR, BGI, CNL, COH, MAY, NVS) each sequenced replicate libraries of it. Every library of sample A is the same RNA, so there is no biology to find: any difference between sites is batch, and any gene called "DE" between two groups of these libraries is a false positive. The gene counts come with the Bioconductor data package `seqc` (version 1.24.0, Bioconductor 3.12); as for other data packages, I download the source tarball and load the `.rda` files without installing it. I use libraries 1 to 4 of sample A from every site, each summed over its lanes.

{% capture text-capture %}

``` r
f_tar <- "data/seqc_1.24.0.tar.gz"   # Bioconductor 3.12 source package, 188 MB
if (!file.exists(f_tar))
  download.file("https://bioconductor.org/packages/3.12/data/experiment/src/contrib/seqc_1.24.0.tar.gz",
                f_tar, mode = "wb")
sites <- c("AGR", "BGI", "CNL", "COH", "MAY", "NVS")
dir_x <- "data/batch-design-vs-removebatcheffect_seqc"
rda <- paste0("seqc/data/ILM_refseq_gene_", sites, ".rda")
if (!all(file.exists(file.path(dir_x, rda)))) untar(f_tar, files = rda, exdir = dir_x)
site_counts <- function(f) {
  e <- new.env(); load(f, envir = e); x <- get(ls(e), envir = e)
  x <- x[!x$IsERCC, ]
  lanes <- grep("^A_[1-4]_", colnames(x), value = TRUE)          # A_1_L01_FlowCellA -> library A_1
  m <- t(rowsum(t(as.matrix(x[, lanes])), sub("_L0.*", "", lanes)))
  rownames(m) <- x$EntrezID
  m
}
seqcA <- do.call(cbind, lapply(file.path(dir_x, rda), site_counts))
site <- factor(rep(sites, each = 4))
colnames(seqcA) <- paste0(site, "_", colnames(seqcA))
seqcA <- seqcA[filterByExpr(DGEList(seqcA), group = site), ]
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-seqc-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
dim(seqcA)
```

    ## [1] 20332    24

``` r
table(site)
```

    ## site
    ## AGR BGI CNL COH MAY NVS 
    ##   4   4   4   4   4   4

``` r
round(colSums(seqcA)[c(1:2, 5:6)] / 1e6, 1)       # millions of reads per library
```

    ## AGR_A_1 AGR_A_2 BGI_A_1 BGI_A_2 
    ##   109.4   115.5    62.3    52.4

First, a pseudo-treatment in the partly confounded layout: in three sites, picked at random, three of the four libraries are "treated"; in the other three sites, one is. Then the PCA with and without site in the design, and after `removeBatchEffect()`:

``` r
make_layout <- function(type, seed) {
  set.seed(seed)
  hi <- sample(sites, 3)
  trt <- unlist(lapply(sites, function(st) {
    if (type == "balanced") sample(c("x", "x", "y", "y"))
    else if (st %in% hi) sample(c("x", "y", "y", "y")) else sample(c("x", "x", "x", "y"))
  }))
  data.frame(site, trt = factor(trt), row.names = colnames(seqcA))
}
info_s <- make_layout("partial", 1)
table(info_s$site, info_s$trt)
```

    ##      
    ##       x y
    ##   AGR 1 3
    ##   BGI 3 1
    ##   CNL 1 3
    ##   COH 1 3
    ##   MAY 3 1
    ##   NVS 3 1

``` r
R2_s <- summary(lm(as.numeric(trt == "y") ~ site, info_s))$r.squared
c(R2_trt_on_site = R2_s, predicted_t_inflation = sqrt((24 - 2) / (24 - 7) / (1 - R2_s)))
```

    ##        R2_trt_on_site predicted_t_inflation 
    ##              0.250000              1.313579

With six sites and this layout, $$R^2_{cb}$$ is 0.25, and the formula from the Background predicts that testing the corrected data inflates every ordinary t-statistic by a factor of 1.31: a smaller $$R^2_{cb}$$ than in the simulation, but five batch coefficients instead of one.

``` r
vs_t  <- vst(DESeqDataSetFromMatrix(seqcA, info_s, ~ trt), blind = FALSE)
vs_st <- vst(DESeqDataSetFromMatrix(seqcA, info_s, ~ site + trt), blind = FALSE)
ps_t <- pca_df(assay(vs_t), info_s); ps_st <- pca_df(assay(vs_st), info_s)
round(c(max_abs_difference = max(abs(assay(vs_t) - assay(vs_st))),
        cor_PC1 = abs(cor(ps_t$PC1, ps_st$PC1)), cor_PC2 = abs(cor(ps_t$PC2, ps_st$PC2))), 4)
```

    ## max_abs_difference            cor_PC1            cor_PC2 
    ##             2.4157             0.9995             0.9968

``` r
vs_rbe <- removeBatchEffect(assay(vs_t), batch = site, design = model.matrix(~ trt, info_s))
```

![fig 5: PCA of 24 SEQC libraries of the same RNA (sample A) from six sites, before and after removeBatchEffect(); shape is the pseudo-treatment](:batch-design-vs-removebatcheffect/seqc-pca-fig-1.png)

*fig 5: PCA of 24 SEQC libraries of the same RNA (sample A) from six sites, before and after removeBatchEffect(); shape is the pseudo-treatment*

With `blind = FALSE`, adding site to the design moves some low-count values by up to 2.42 log2 units, more than in the simulation because ignoring site puts the large site differences into the dispersion trend. The PCA still does not change: the scores correlate at 1.000 and 0.997. Fig 5a is what both designs give: the libraries cluster by site, and CNL is far from the rest. After `removeBatchEffect()` (fig 5b) the sites overlap and there is nothing left but noise, which is the truth for these libraries.

Now the tests. For each layout I draw 6 random pseudo-treatments and run the approaches from the simulation, except the two that are known to remove the treatment. Every gene is null, so the type I error rate should be 0.05 and the number of genes called at a 5% FDR should be close to 0.

{% capture text-capture %}

``` r
f_null <- "data/batch-design-vs-removebatcheffect_seqc_null.rds"
if (!file.exists(f_null)) {
  out <- list()
  for (type in c("balanced", "partial")) for (i in 1:6) {
    inf <- make_layout(type, i)
    lc_s <- cpm(calcNormFactors(DGEList(seqcA)), log = TRUE, prior.count = 2)
    X1 <- model.matrix(~ trt, inf)
    capture.output(cs <- ComBat_seq(seqcA, batch = inf$site, group = inf$trt))
    res <- list(
      `ignore batch: DESeq2 ~ cond`              = deseq_p(seqcA, inf, ~ trt),
      `batch in design: DESeq2 ~ batch + cond`   = deseq_p(seqcA, inf, ~ site + trt),
      `batch in design: limma ~ batch + cond`    = limma_p(lc_s, model.matrix(~ site + trt, inf)),
      `removeBatchEffect(), then limma ~ cond`   = limma_p(removeBatchEffect(lc_s, batch = inf$site, design = X1), X1),
      `ComBat-seq with group, then DESeq2 ~ cond` = deseq_p(cs, inf, ~ trt))
    out[[paste(type, i)]] <- data.frame(layout = type, rep = i, method = names(res),
      typeI = sapply(res, function(r) mean(r$p < 0.05, na.rm = TRUE)),
      called = sapply(res, function(r) sum(r$padj < 0.05, na.rm = TRUE)), row.names = NULL)
  }
  saveRDS(do.call(rbind, out), f_null)
}
null_s <- readRDS(f_null)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-seqc-null" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
null_s$method <- factor(null_s$method, levels = unique(null_s$method))
avg_s <- aggregate(cbind(typeI, called) ~ method + layout, null_s, mean)
tab_s <- reshape(avg_s, idvar = "method", timevar = "layout", direction = "wide")
rownames(tab_s) <- NULL
tab_s[, -1] <- round(tab_s[, -1], 3)
tab_s
```

    ##                                      method typeI.balanced called.balanced
    ## 1               ignore batch: DESeq2 ~ cond          0.009           0.000
    ## 2    batch in design: DESeq2 ~ batch + cond          0.038           0.000
    ## 3     batch in design: limma ~ batch + cond          0.043           0.000
    ## 4    removeBatchEffect(), then limma ~ cond          0.080           0.500
    ## 5 ComBat-seq with group, then DESeq2 ~ cond          0.055           0.333
    ##   typeI.partial called.partial
    ## 1         0.075          0.000
    ## 2         0.069          0.000
    ## 3         0.074          0.000
    ## 4         0.193        250.500
    ## 5         0.125        116.333

``` r
aggregate(called ~ method + layout, null_s, max)[, c("layout", "method", "called")]
```

    ##      layout                                    method called
    ## 1  balanced               ignore batch: DESeq2 ~ cond      0
    ## 2  balanced    batch in design: DESeq2 ~ batch + cond      0
    ## 3  balanced     batch in design: limma ~ batch + cond      0
    ## 4  balanced    removeBatchEffect(), then limma ~ cond      2
    ## 5  balanced ComBat-seq with group, then DESeq2 ~ cond      1
    ## 6   partial               ignore batch: DESeq2 ~ cond      0
    ## 7   partial    batch in design: DESeq2 ~ batch + cond      0
    ## 8   partial     batch in design: limma ~ batch + cond      0
    ## 9   partial    removeBatchEffect(), then limma ~ cond   1380
    ## 10  partial ComBat-seq with group, then DESeq2 ~ cond    337

The count of false discoveries is the clearest result. With site in the design, DESeq2 and limma called no gene at a 5% FDR in any of the 12 pseudo-experiments. After `removeBatchEffect()` the partly confounded layouts gave 250 false DE genes on average and up to 1,380; after ComBat-seq with `group`, 116 on average and up to 337. In the balanced layouts the damage was small: at most 2 and 1 genes.

The type I error rates (fig 6) are noisier than in the simulation, and here the real data differ from it in two ways. First, even the correct models range from 0.026 to 0.139 across the partly confounded pseudo-treatments. In real data the genes are not independent: when a random split happens to line up with a difference between libraries within a site, many genes move together, and the share of small p-values in that one split goes up or down as a block. The FDR control of the correct models held anyway. Second, ignoring site called no gene here, although its share of small p-values was above 5% on average (0.075). The site differences are so much larger than the differences between libraries of the same RNA that, left out of the model, they inflate the dispersion of every gene, and no gene gets a p-value small enough to pass the FDR. The same inflated dispersion would hide a real treatment effect, as it cost power in the balanced simulation. In the simulation's partly confounded layout, where the batch effect was smaller relative to the noise between replicates and more strongly aligned with the treatment, ignoring batch was the worst option of all. Which way it goes depends on the data, which is one more reason to model the batch rather than guess.

![fig 6: SEQC sample A, where no gene is DE: share of genes with p &lt; 0.05 for 6 random pseudo-treatments per layout (small points) and their mean (large points)](:batch-design-vs-removebatcheffect/seqc-null-fig-1.png)

*fig 6: SEQC sample A, where no gene is DE: share of genes with p &lt; 0.05 for 6 random pseudo-treatments per layout (small points) and their mean (large points)*

Last, the fully confounded case on real data: the four libraries of one site against the four of another, which is what an experiment looks like when the controls were sequenced in one lab and the treated samples in another. There are 15 pairs of sites.

{% capture text-capture %}

``` r
f_pairs <- "data/batch-design-vs-removebatcheffect_seqc_pairs.rds"
if (!file.exists(f_pairs)) {
  pairs <- combn(sites, 2)
  called <- apply(pairs, 2, function(pr) {
    keep <- site %in% pr
    inf <- data.frame(trt = droplevels(site[keep]))
    r <- deseq_p(seqcA[, keep], inf, ~ trt)
    c(called = sum(r$padj < 0.05, na.rm = TRUE), typeI = mean(r$p < 0.05, na.rm = TRUE))
  })
  saveRDS(data.frame(pair = paste(pairs[1, ], pairs[2, ], sep = " vs "), t(called)), f_pairs)
}
pairs_s <- readRDS(f_pairs)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-seqc-pairs" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
pairs_s[order(pairs_s$called), ][c(1:3, 13:15), ]
```

    ##          pair called      typeI
    ## 5  AGR vs NVS     72 0.06506984
    ## 4  AGR vs MAY   1149 0.16751918
    ## 15 MAY vs NVS   2132 0.20204604
    ## 9  BGI vs NVS   9504 0.51568955
    ## 8  BGI vs MAY   9663 0.52050954
    ## 6  BGI vs CNL   9718 0.53039544

``` r
c(median_called = median(pairs_s$called), genes_tested = nrow(seqcA))
```

    ## median_called  genes_tested 
    ##          8189         20332

The same RNA, sequenced in two labs, gives a median of 8,189 "DE genes" out of 20,332, and between 72 and 9,718 across the 15 pairs. Had there been a real treatment, it would be buried in this, with no way to tell which genes are which.

### Conclusion

A design term tells the test what to account for; it does not touch the data. That is why `vst()` and `plotPCA()` give the same picture with or without batch in the design (identical values with the default `blind = TRUE`). For a figure, a clustering or a tool that takes a matrix (GSVA, WGCNA), correct the matrix with `removeBatchEffect()` and its `design` argument set to the biology to keep. For the test, put batch in the design and give the model the raw counts. Correcting first and testing the corrected data treats estimated batch effects as known: in the simulation the type I error went from 0.058 to 0.165 with `removeBatchEffect()` and 0.195 with ComBat-seq when batch and treatment were partly confounded, and the damage grows with the imbalance; correcting without protecting the biology removes some of it. On 24 SEQC libraries of one RNA from six sites, where every call is false, site in the design gave no false DE genes in 12 pseudo-experiments, while `removeBatchEffect()` gave up to 1,380 and ComBat-seq up to 337. And when batch and condition are fully confounded, no model and no correction can separate them: on the SEQC data, two labs sequencing the same RNA gave a median of 8,189 false DE genes.

| Situation | What to do | What not to do |
|------------------------|------------------------|------------------------|
| testing for DE, batches known | `~ batch + condition` in DESeq2, edgeR or limma | test `removeBatchEffect()` or ComBat-seq output as if it were raw data |
| PCA, heatmap, clustering | `removeBatchEffect(x, batch, design = model.matrix(~ condition))` on the vst or logCPM | expect a new design formula to change the plot |
| a matrix tool such as GSVA or WGCNA | correct the matrix with the condition protected; test the scores with batch in the model | forget the `design` / `group` argument |
| batch and condition partly confounded | batch in the design; expect less power | correct first: the inflation grows with $$1/(1 - R^2_{cb})$$ |
| batch and condition fully confounded | redesign: every batch needs samples from every group | trust any correction; the batch and the condition cannot be told apart |

### References:

- Leek JT, Scharpf RB, Bravo HC, et al. 2010. Tackling the widespread and critical impact of batch effects in high-throughput data. Nature Reviews Genetics 11:733–739. <https://doi.org/10.1038/nrg2825>
- Johnson WE, Li C, Rabinovic A. 2007. Adjusting batch effects in microarray expression data using empirical Bayes methods. Biostatistics 8:118–127. <https://doi.org/10.1093/biostatistics/kxj037>
- Zhang Y, Parmigiani G, Johnson WE. 2020. ComBat-seq: batch effect adjustment for RNA-seq count data. NAR Genomics and Bioinformatics 2:lqaa078. <https://doi.org/10.1093/nargab/lqaa078>
- Nygaard V, Rødland EA, Hovig E. 2016. Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. Biostatistics 17:29–39. <https://doi.org/10.1093/biostatistics/kxv027>
- Ritchie ME, Phipson B, Wu D, et al. 2015. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47. <https://doi.org/10.1093/nar/gkv007>
- Smyth GK. 2004. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Statistical Applications in Genetics and Molecular Biology 3:3. <https://doi.org/10.2202/1544-6115.1027>
- Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. <https://doi.org/10.1186/s13059-014-0550-8>
- SEQC/MAQC-III Consortium. 2014. A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium. Nature Biotechnology 32:903–914. <https://doi.org/10.1038/nbt.2957>
