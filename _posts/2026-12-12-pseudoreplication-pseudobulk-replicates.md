---
lng_pair: id_pseudoreplication_pseudobulk_replicates
title: "Replicates are not all equal: technical replicates, paired samples and pseudobulk"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["single-cell", "rna-seq", "differential expression", "pseudobulk", "mixed models", "edger", "limma", "r"]
img: ":pseudoreplication-pseudobulk-replicates/fpr-sweep-1.png"
date: 2026-12-12 09:00:00 -0600
meta_modify_date: 2026-12-12 09:00:00 -0600
meta_description: "Testing cells instead of donors finds hundreds of DE genes where there are none. Why, by how much, and how pseudobulk, mixed models and pairing fix it."
---

### Introduction

<!-- outline-start -->A single-cell experiment with four patients and four controls has eight replicates, not 8,000. Testing every cell as if it were an independent sample, which is what the default marker test does when we compare conditions, treats the differences between people as if they were the treatment, and the p-values come out far too small. The same mistake turns up in bulk RNA-seq when technical replicates are counted as samples, and its mirror image, ignoring that samples are paired, throws power away.<!-- outline-end --> The forum questions are all versions of one question: what is my replicate?

> I have 3 donors per condition and 20,000 cells. Wilcoxon gives me 2,000 DE genes and pseudobulk gives me 12. Which one is right?

> Should I sum my technical replicates, or put them in the model as samples?

> My control and treated samples come from the same donors. Do I block on donor, use `duplicateCorrelation()`, or neither?

We will simulate cells nested in donors nested in conditions, with real donor-to-donor variation and no effect of condition at all, and count how many genes each test calls. Then we work out by hand why testing cells fails and predict how badly, fix it three ways (pseudobulk, a mixed model, and limma's `duplicateCorrelation()`), and look at the two bulk cases: technical replicates and paired samples. We finish on the Kang et al. (2018) interferon-beta PBMC data, where splitting the control donors into two made-up groups gives a comparison with no true effect.

### Background

Take one gene, and write $$y_{dk}$$ for its (log-normalized) expression in cell $$k$$ of donor $$d$$. There are $$n$$ donors in each of two conditions and $$m$$ cells per donor. The simplest model that has donors in it is

$$
y_{dk} = \mu + \beta x_d + u_d + \varepsilon_{dk}, \qquad u_d \sim N(0, \sigma_u^2), \qquad \varepsilon_{dk} \sim N(0, \sigma_\varepsilon^2)
$$

where $$x_d$$ is 1 for treated donors and 0 for controls, $$\beta$$ is the effect we want to test, $$u_d$$ is how far donor $$d$$ sits from the average donor (genetics, age, how the sample was handled), and $$\varepsilon_{dk}$$ is the cell-to-cell noise. Two cells from the same donor share $$u_d$$, so they are correlated. The correlation between them is the intraclass correlation

$$
\rho = \frac{\sigma_u^2}{\sigma_u^2 + \sigma_\varepsilon^2}
$$

The difference between the condition means, $$\bar{y}_{1} - \bar{y}_{0}$$, has variance

$$
\mathrm{Var}(\bar{y}_{1} - \bar{y}_{0}) = \frac{2}{n}\left(\sigma_u^2 + \frac{\sigma_\varepsilon^2}{m}\right)
$$

A test that treats all $$nm$$ cells per condition as independent uses $$2(\sigma_u^2 + \sigma_\varepsilon^2)/(nm)$$ instead. The ratio of the two is

$$
\mathrm{DE} = \frac{m\,\sigma_u^2 + \sigma_\varepsilon^2}{\sigma_u^2 + \sigma_\varepsilon^2} = 1 + (m - 1)\rho
$$

the design effect from survey sampling (Kish 1965). The per-cell test statistic is too large by a factor of $$\sqrt{\mathrm{DE}}$$, so under no true effect a test at level $$\alpha$$ rejects with probability

$$
\mathrm{FPR} \approx 2\,\Phi\!\left(-\frac{z_{1-\alpha/2}}{\sqrt{1 + (m-1)\rho}}\right)
$$

with $$\Phi$$ the standard normal distribution function and $$z_{1-\alpha/2} = 1.96$$ for $$\alpha = 0.05$$.

#### Intuitive explanation of the design effect

Each donor is one draw of $$u_d$$. Sequencing more of that donor's cells tells us that donor's mean more precisely, but it does not give us another donor. With $$\rho = 0.02$$, a small correlation, and 250 cells per donor, $$\mathrm{DE} = 1 + 249 \times 0.02 \approx 6$$: the 250 cells carry about as much information about the condition as 42 independent cells would, and the per-cell test acts as if it had all 250. Worse, the design effect grows with $$m$$. A per-cell test gets more wrong the more cells we sequence, while the honest answer stays capped by the number of donors. Hurlbert (1984) called this pseudoreplication; Lazic (2010) showed how common it is in neuroscience, where cells, slices and animals are nested the same way.

### Simulating cells nested in donors

2,000 genes in 8 donors, 4 control and 4 treated, with 250 cells each. Every gene has its own donor-to-donor spread: donor effects on the log scale are normal with a standard deviation that varies by gene around 0.25 (so a typical donor is between 0.78 and 1.28 times the gene's average). On top of that each cell gets a sequencing depth (log-normal, standard deviation 0.4) and the counts are negative binomial with size 10. Condition does nothing.

{% capture text-capture %}

``` r
sim_cells <- function(G = 2000, donors_per_group = 4, cells = 250, donor_sd = 0.25,
                      n_de = 0, lfc = 0.5, seed = 1) {
  set.seed(seed)
  base <- exp(rnorm(G, -1, 1.5))                       # mean count of each gene at typical depth
  nd <- 2 * donors_per_group
  donor <- factor(rep(sprintf("d%d", 1:nd), each = cells))
  cond <- factor(rep(rep(c("ctrl", "trt"), each = donors_per_group), each = cells))
  sd_g <- donor_sd * rgamma(G, shape = 4, rate = 4)    # each gene has its own donor spread
  M <- base * exp(matrix(rnorm(G * nd, 0, sd_g), G, nd))   # gene x donor means
  is_de <- rep(FALSE, G)
  if (n_de > 0) {                                      # optional true effects, up or down
    is_de[sample(G, n_de)] <- TRUE
    trt <- (donors_per_group + 1):nd
    M[is_de, trt] <- M[is_de, trt] * exp(sample(c(-1, 1), n_de, TRUE) * lfc)
  }
  depth <- exp(rnorm(length(donor), 0, 0.4))           # each cell's sequencing depth
  mu <- M[, as.integer(donor)] * rep(depth, each = G)
  X <- matrix(rnbinom(length(mu), mu = mu, size = 10), G)
  dimnames(X) <- list(sprintf("g%04d", 1:G), sprintf("cell%04d", seq_along(donor)))
  list(X = Matrix::Matrix(X, sparse = TRUE), donor = donor, cond = cond, is_de = is_de, sd_g = sd_g)
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-sim-fun" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
library(Matrix)
sim <- sim_cells()
X <- sim$X; donor <- sim$donor; cond <- sim$cond
keep <- rowMeans(X > 0) >= 0.05                        # genes detected in at least 5% of cells
X <- X[keep, ]
list(genes_x_cells = dim(X), cells = table(donor, cond),
     donor_sd_across_genes = round(quantile(sim$sd_g[keep], c(0.1, 0.5, 0.9)), 2))
```

    ## $genes_x_cells
    ## [1] 1822 2000
    ## 
    ## $cells
    ##      cond
    ## donor ctrl trt
    ##    d1  250   0
    ##    d2  250   0
    ##    d3  250   0
    ##    d4  250   0
    ##    d5    0 250
    ##    d6    0 250
    ##    d7    0 250
    ##    d8    0 250
    ## 
    ## $donor_sd_across_genes
    ##  10%  50%  90% 
    ## 0.12 0.23 0.42

We keep the 1,822 genes seen in at least 5% of cells. The same log-normalization as Seurat and scanpy (counts per 10,000, then `log1p`):

``` r
lognorm <- function(X) {
  L <- X %*% Diagonal(x = 1e4 / colSums(X))
  L@x <- log1p(L@x)
  dimnames(L) <- dimnames(X)
  L
}
L <- as.matrix(lognorm(X))
round(L[1:4, 1:6], 2)
```

    ##       cell0001 cell0002 cell0003 cell0004 cell0005 cell0006
    ## g0001     0.00     0.00     0.00     0.00     0.00     0.00
    ## g0002     2.09     1.91     1.39     0.00     0.00     2.01
    ## g0003     0.00     0.00     0.00     0.00     2.21     0.00
    ## g0004     2.09     3.18     2.57     2.97     2.85     2.63

![fig 1: one simulated gene with no condition effect; each column is a donor's 250 cells, the black diamond is the donor mean](:pseudoreplication-pseudobulk-replicates/donor-fig-1.png)

*fig 1: one simulated gene with no condition effect; each column is a donor's 250 cells, the black diamond is the donor mean*

Fig 1 shows one gene. The cells of a donor spread widely, and the donor means differ from each other by more than the noise in 250 cells would explain. That extra spread is $$\sigma_u^2$$. It is the same in both conditions, so any difference between the conditions comes from which donors happened to be in which group.

### The common approach: test every cell

Comparing conditions within a cell type is often done with the same tool used for markers: a Wilcoxon rank-sum test per gene with every cell as an observation (Seurat's `FindMarkers` default, scanpy's `rank_genes_groups(method = "wilcoxon")`). The function below does all genes at once with the normal approximation and tie correction; it is the one from the [clustering post](/posts/2026-12-20-clustering-resolution-double-dipping), split in two so the ranks can be reused later. First the check against `wilcox.test()`:

``` r
rank_rows <- function(L) {                             # ranks once per gene, plus the tie term
  R <- matrixStats::rowRanks(L, ties.method = "average")
  list(R = R, ties = apply(R, 1, function(r) { t <- tabulate(match(r, unique(r))); sum(t^3 - t) }))
}
wilcox_from_ranks <- function(rk, grp) {               # grp: TRUE for the cells of one group
  n <- length(grp); n1 <- sum(grp); n2 <- n - n1
  W <- rowSums(rk$R[, grp, drop = FALSE]) - n1 * (n1 + 1) / 2
  sigma <- sqrt(n1 * n2 / 12 * ((n + 1) - rk$ties / (n * (n - 1))))
  z <- (W - n1 * n2 / 2 - sign(W - n1 * n2 / 2) * 0.5) / sigma
  2 * pnorm(-abs(z))
}
rk <- rank_rows(L)
p_cell <- wilcox_from_ranks(rk, cond == "trt")
builtin <- sapply(1:3, function(i) wilcox.test(L[i, cond == "trt"], L[i, cond == "ctrl"], exact = FALSE)$p.value)
all.equal(unname(p_cell[1:3]), builtin)
```

    ## [1] TRUE

``` r
calls <- function(p) c(p_below_0.05 = round(mean(p < 0.05), 3), DE_at_5pct_FDR = sum(p.adjust(p, "BH") < 0.05))
calls(p_cell)
```

    ##   p_below_0.05 DE_at_5pct_FDR 
    ##          0.429        664.000

No gene has a condition effect, and 43% of them have p &lt; 0.05 instead of 5%. After Benjamini-Hochberg correction 664 genes are "differentially expressed" at 5% FDR, every one of them a false discovery.

### Why it happens: the design effect, by hand

The formula says the per-cell statistic is inflated by $$\sqrt{1 + (m-1)\rho}$$, with a different $$\rho$$ for every gene. We can estimate $$\rho$$ per gene from a one-way ANOVA of cells on donors (within condition), as in the [one-way ANOVA post](/posts/2021-06-14-OneWay-ANOVA). With $$m$$ cells per donor the expected mean squares are $$E[\mathrm{MS}_{\text{donor}}] = \sigma_\varepsilon^2 + m\,\sigma_u^2$$ and $$E[\mathrm{MS}_{\text{within}}] = \sigma_\varepsilon^2$$, so

$$
\hat\sigma_u^2 = \frac{\mathrm{MS}_{\text{donor}} - \mathrm{MS}_{\text{within}}}{m}, \qquad \hat\rho = \frac{\hat\sigma_u^2}{\hat\sigma_u^2 + \mathrm{MS}_{\text{within}}}
$$

``` r
m <- 250
icc_one <- function(v) {
  a <- anova(lm(v ~ cond + donor))                     # donors nested in condition
  s2u <- max(0, (a["donor", "Mean Sq"] - a["Residuals", "Mean Sq"]) / m)
  s2u / (s2u + a["Residuals", "Mean Sq"])
}
icc <- apply(L, 1, icc_one)
design_effect <- 1 + (m - 1) * icc
round(rbind(icc = quantile(icc, c(0.1, 0.25, 0.5, 0.75, 0.9)),
            design_effect = quantile(design_effect, c(0.1, 0.25, 0.5, 0.75, 0.9))), 3)
```

    ##                 10%   25%   50%    75%    90%
    ## icc           0.001 0.005 0.017  0.049  0.113
    ## design_effect 1.190 2.225 5.311 13.231 29.202

The median gene has $$\hat\rho$$ = 0.017, which looks negligible, but with 250 cells it gives a design effect of 5.3. Now the check. For a per-cell t-test, $$E[t^2] \approx \mathrm{DE}$$ under no effect, so the mean of $$t^2$$ over genes should match the mean design effect, and the false positive rate should match the formula:

``` r
t_cell <- apply(L, 1, function(v) t.test(v[cond == "trt"], v[cond == "ctrl"], var.equal = TRUE)$statistic)
c(mean_t_squared = mean(t_cell^2), mean_design_effect = mean(design_effect),
  FPR_predicted = mean(2 * pnorm(-1.96 / sqrt(design_effect))),
  FPR_cell_t_test = mean(2 * pt(-abs(t_cell), df = ncol(L) - 2) < 0.05), FPR_cell_wilcoxon = mean(p_cell < 0.05))
```

    ##     mean_t_squared mean_design_effect      FPR_predicted    FPR_cell_t_test 
    ##         11.7908540         11.4165113          0.3959901          0.4209660 
    ##  FPR_cell_wilcoxon 
    ##          0.4286498

The by-hand prediction, 40%, is close to what the per-cell t-test (42%) and Wilcoxon (43%) actually do. The Wilcoxon test works on ranks, so its design effect is that of the ranks, not of the values, but the idea is the same. Nothing in this is specific to the test: any test whose unit is the cell has this problem.

The formula also says what happens as we sequence more cells: the design effect grows with $$m$$. Lets check by simulating the same 8 donors with 10 to 1,000 cells each, twice per setting, and comparing the per-cell Wilcoxon with a test on donors (the pseudobulk test built in the next section) and with the curve predicted from the $$\hat\rho$$ values above.

{% capture text-capture %}

``` r
library(edgeR)
pseudobulk_ql <- function(X, donor, donor_group) {     # sum counts per donor, then edgeR quasi-likelihood
  pb <- as.matrix(X %*% t(fac2sparse(donor)))
  y <- normLibSizes(DGEList(pb))
  fit <- glmQLFit(y, model.matrix(~ donor_group[colnames(pb)]))
  glmQLFTest(fit, coef = 2)$table$PValue
}
f_sweep <- "data/pseudoreplication-pseudobulk-replicates_sweep.rds"
if (!file.exists(f_sweep)) {
  grid <- expand.grid(cells = c(10, 25, 50, 100, 250, 500, 1000), rep = 1:2)
  sweep <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    s <- sim_cells(G = 1000, cells = grid$cells[i], seed = 100 * grid$rep[i] + grid$cells[i])
    k <- rowMeans(s$X > 0) >= 0.05
    dg <- setNames(rep(c("ctrl", "trt"), each = 4), levels(s$donor))
    p_c <- wilcox_from_ranks(rank_rows(as.matrix(lognorm(s$X[k, ]))), s$cond == "trt")
    p_p <- pseudobulk_ql(s$X[k, ], s$donor, factor(dg))
    data.frame(cells = grid$cells[i], rep = grid$rep[i], genes = sum(k),
               `per-cell Wilcoxon` = mean(p_c < 0.05), `pseudobulk edgeR` = mean(p_p < 0.05), check.names = FALSE)
  }))
  saveRDS(sweep, f_sweep)
}
sweep <- readRDS(f_sweep)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-sweep" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
aggregate(cbind(`per-cell Wilcoxon`, `pseudobulk edgeR`) ~ cells, sweep, function(v) round(mean(v), 3))
```

    ##   cells per-cell Wilcoxon pseudobulk edgeR
    ## 1    10             0.095            0.051
    ## 2    25             0.157            0.056
    ## 3    50             0.212            0.051
    ## 4   100             0.323            0.054
    ## 5   250             0.421            0.060
    ## 6   500             0.512            0.061
    ## 7  1000             0.601            0.059

![fig 2: share of null genes with p &lt; 0.05 as the number of cells per donor grows (8 donors, no true effect); points are simulations, the dashed line is the design-effect prediction](:pseudoreplication-pseudobulk-replicates/fpr-sweep-1.png)

*fig 2: share of null genes with p &lt; 0.05 as the number of cells per donor grows (8 donors, no true effect); points are simulations, the dashed line is the design-effect prediction*

Fig 2 is the whole problem in one picture. With 10 cells per donor the per-cell test is wrong 9% of the time; with 1,000 cells, 60%. The test on donors stays near 5% at every depth (5% to 6%), and the curve computed from nothing but the $$\hat\rho$$ values follows the per-cell points. More cells make the per-cell answer worse, not better.

### Three ways to respect the donor

#### Steps:

##### 1. Pseudobulk: add up the counts of each donor's cells

Summing the raw counts of a donor's cells gives one column per donor that behaves like a bulk RNA-seq sample. In base R it is `rowsum()` over the transposed matrix; a sparse matrix product with a donor indicator does the same without making the matrix dense, and edgeR's `sumTechReps()` is a third way to write it:

``` r
pb_base <- t(rowsum(t(as.matrix(X)), group = donor))
pb <- as.matrix(X %*% t(fac2sparse(donor)))           # cells x donors indicator, stays sparse
all.equal(pb_base, pb)
```

    ## [1] TRUE

``` r
all.equal(pb, sumTechReps(as.matrix(X), ID = donor), check.attributes = FALSE)
```

    ## [1] TRUE

``` r
pb[1:4, ]
```

    ##        d1   d2   d3  d4   d5   d6  d7   d8
    ## g0001  41   36   46  30   51   36  46   29
    ## g0002 151  135  118 206  168   94 123  110
    ## g0003  38   26   22  13   46   56  30   40
    ## g0004 834 1260 1314 799 1108 1577 848 1257

Sum, not average, and not the average of log-normalized values: summed counts keep the mean-variance relationship that edgeR, DESeq2 and limma-voom are built for, and the library sizes take care of donors with more or fewer cells.

##### 2. Test the donors with edgeR

Eight columns, a two-group design, and the quasi-likelihood F-test (Lund et al. 2012; Chen et al. 2025):

``` r
donor_group <- factor(setNames(rep(c("ctrl", "trt"), each = 4), levels(donor)))
y <- normLibSizes(DGEList(pb, group = donor_group))
fit <- glmQLFit(y, model.matrix(~ donor_group))
p_pb <- glmQLFTest(fit, coef = 2)$table$PValue
calls(p_pb)
```

    ##   p_below_0.05 DE_at_5pct_FDR 
    ##          0.052          0.000

5.2% of genes below 0.05 and 0 genes at 5% FDR. That is what a dataset with no effect should give.

##### 3. Or keep the cells and model the donor

A linear mixed model puts $$u_d$$ in as a random effect, exactly the model in the Background. With lme4, on the log-normalized values (`lmer()` gives no p-values; we use the $$t$$ statistic with $$2n - 2 = 6$$ degrees of freedom, the number of donors minus two, which is what `lmerTest`'s Satterthwaite approximation gives for this balanced design). It takes a while for 1,822 genes, so the result is cached:

``` r
library(lme4)
f_lmm <- "data/pseudoreplication-pseudobulk-replicates_lmer.rds"
if (!file.exists(f_lmm)) {
  saveRDS(t(sapply(seq_len(nrow(L)), function(i) {
    f <- suppressMessages(lmer(L[i, ] ~ cond + (1 | donor)))
    c(t = coef(summary(f))[2, "t value"], singular = isSingular(f))
  })), f_lmm)
}
lmm <- readRDS(f_lmm)
p_lmm <- 2 * pt(-abs(lmm[, "t"]), df = 6)
calls(p_lmm)
```

    ##   p_below_0.05 DE_at_5pct_FDR 
    ##          0.039          0.000

In a balanced design the mixed model and a pseudobulk of a different kind are the same test. The $$t$$ statistic of `lmer()` equals that of an ordinary two-sample t-test on the 8 donor means, as long as the donor variance is estimated above zero:

``` r
donor_means <- t(apply(L, 1, function(v) tapply(v, donor, mean)))
t_means <- apply(donor_means, 1, function(v) t.test(v[5:8], v[1:4], var.equal = TRUE)$statistic)
ok <- lmm[, "singular"] == 0
c(genes_with_donor_variance = sum(ok), singular_fits = sum(!ok))
```

    ## genes_with_donor_variance             singular_fits 
    ##                      1687                       135

``` r
all.equal(unname(lmm[ok, "t"]), unname(t_means[ok]), tolerance = 1e-6)
```

    ## [1] TRUE

For the 135 genes where `lmer()` estimates the donor variance as zero (a singular fit), the model falls back to treating cells as independent, but with 6 degrees of freedom instead of 1,998, and their false positive rate is 5.9%.

The last option keeps the cells and the simple linear model, but tells limma that cells of a donor are correlated. `duplicateCorrelation()` (Smyth et al. 2005) estimates one correlation for all genes, the consensus, and `lmFit()` uses it as a block correlation:

``` r
library(limma)
design_cell <- model.matrix(~ cond)
f_dc <- "data/pseudoreplication-pseudobulk-replicates_dupcor.rds"
if (!file.exists(f_dc)) saveRDS(duplicateCorrelation(L, design_cell, block = donor)$consensus.correlation, f_dc)
rho_consensus <- readRDS(f_dc)
fit_dc <- eBayes(lmFit(L, design_cell, block = donor, correlation = rho_consensus))
p_dc <- fit_dc$p.value[, 2]
c(consensus_correlation = round(rho_consensus, 4), calls(p_dc))
```

    ## consensus_correlation          p_below_0.05        DE_at_5pct_FDR 
    ##                0.0244                0.1110               71.0000

``` r
null_p <- list(`per-cell Wilcoxon` = p_cell, `limma duplicateCorrelation` = p_dc,
               `mixed model (lmer)` = p_lmm, `pseudobulk edgeR` = p_pb)
t(sapply(null_p, calls))
```

    ##                            p_below_0.05 DE_at_5pct_FDR
    ## per-cell Wilcoxon                 0.429            664
    ## limma duplicateCorrelation        0.111             71
    ## mixed model (lmer)                0.039              0
    ## pseudobulk edgeR                  0.052              0

![fig 3: p-values of the same null genes under four tests; the dashed line is where a flat histogram, the correct one with no true effect, would sit](:pseudoreplication-pseudobulk-replicates/pval-hist-1.png)

*fig 3: p-values of the same null genes under four tests; the dashed line is where a flat histogram, the correct one with no true effect, would sit*

Fig 3 shows the four. The mixed model and pseudobulk give flat histograms. `duplicateCorrelation()` is much better than ignoring the donors but still has 11% of p-values below 0.05 and 71 false discoveries. The reason is in the name: one consensus correlation (0.024) for all genes, while the per-gene $$\hat\rho$$ ranges from 0.0008 to 0.113 (10th to 90th percentile). Genes whose donors differ more than the consensus are still pseudoreplicated. In a simulation we know each gene's true donor-to-donor standard deviation, so we can group genes by it (grouping by the estimated $$\hat\rho$$ would bias the comparison, because $$\hat\rho$$ and the donor-level tests use the same between-donor mean square):

``` r
sd_true <- sim$sd_g[keep]
sd_group <- cut(sd_true, quantile(sd_true, 0:4 / 4), include.lowest = TRUE,
                labels = c("lowest 25% donor sd", "second", "third", "highest 25% donor sd"))
by_sd <- sapply(null_p, function(p) tapply(p < 0.05, sd_group, mean))
round(by_sd, 3)
```

    ##                      per-cell Wilcoxon limma duplicateCorrelation
    ## lowest 25% donor sd              0.246                      0.024
    ## second                           0.356                      0.081
    ## third                            0.479                      0.105
    ## highest 25% donor sd             0.634                      0.235
    ##                      mixed model (lmer) pseudobulk edgeR
    ## lowest 25% donor sd               0.033            0.015
    ## second                            0.035            0.029
    ## third                             0.048            0.059
    ## highest 25% donor sd              0.039            0.103

``` r
c(edgeR_prior_df = round(median(fit$df.prior), 1))    # how strongly edgeR shrinks each gene's dispersion
```

    ## edgeR_prior_df 
    ##            4.5

In the quarter of genes with the most donor-to-donor variation, `duplicateCorrelation()` gives 23% false positives and the per-cell Wilcoxon 63%. The genes that vary most between people are often the interesting ones (immune, sex-linked, interferon-response genes), so the inflation lands where we least want it.

The table has a second, smaller finding. The mixed model estimates each gene's donor variance on its own and stays between 3.3% and 4.8% in every quarter. Pseudobulk edgeR is right on average but not in every quarter: 1.5% for the least variable genes and 10.3% for the most. That is the price of empirical Bayes moderation. With only 6 residual degrees of freedom per gene, edgeR shrinks every gene's dispersion toward the trend across genes (the prior is worth about 4.5 extra degrees of freedom here), which buys power but pulls the dispersion of the most variable genes down. It is a gene-wise compromise rather than the single number of `duplicateCorrelation()`, so in the worst quarter the rate is 2.1 times the nominal 5% instead of 4.7 times, and it matters less as donors are added, because each gene's own residual degrees of freedom then outweigh the prior. Our simulation, where the donor standard deviation varies more than threefold between genes, is a hard case for it.

#### Does pseudobulk cost power?

The usual worry is that 8 columns cannot find what 2,000 cells can. Same design, but now 10% of the genes really change with condition, by 2-fold up or down:

``` r
sim2 <- sim_cells(n_de = 200, lfc = log(2), seed = 2)
k2 <- rowMeans(sim2$X > 0) >= 0.05
X2 <- sim2$X[k2, ]; truth <- sim2$is_de[k2]
p2 <- list(`per-cell Wilcoxon` = wilcox_from_ranks(rank_rows(as.matrix(lognorm(X2))), sim2$cond == "trt"),
           `pseudobulk edgeR` = pseudobulk_ql(X2, sim2$donor, donor_group))
power_table <- t(sapply(p2, function(p) {
  hit <- p.adjust(p, "BH") < 0.05
  c(true_DE_genes = sum(truth), found = sum(hit & truth), sensitivity = round(mean(hit[truth]), 3),
    false_discoveries = sum(hit & !truth), observed_FDR = round(sum(hit & !truth) / max(1, sum(hit)), 3))
}))
power_table
```

    ##                   true_DE_genes found sensitivity false_discoveries
    ## per-cell Wilcoxon           182   178       0.978               670
    ## pseudobulk edgeR            182   104       0.571                 3
    ##                   observed_FDR
    ## per-cell Wilcoxon        0.790
    ## pseudobulk edgeR         0.028

The per-cell test finds more of the true genes (98% against 57%), but it buys them with 670 false discoveries: 79% of its list is wrong when it promised 5%. Pseudobulk's list is 3% wrong. The honest power with 4 donors per group is what pseudobulk reports; the extra genes of the per-cell test cannot be told apart from the false ones. Squair et al. (2021) reached the same conclusion with real datasets where the truth was known from matched bulk RNA-seq.

### Technical replicates in bulk RNA-seq

The same structure turns up in bulk data whenever a library is sequenced more than once, on several lanes or in several runs. Six biological samples, 3 per group, each sequenced 3 times. Biological variation between samples has a coefficient of variation (BCV) of 0.2, between the typical values the edgeR user's guide gives for genetically identical model organisms (0.1) and for human samples (0.4); the technical replicates differ only by Poisson sampling, which is what repeated sequencing of the same library gives (Marioni et al. 2008). No gene differs between the groups.

``` r
set.seed(5)
G <- 5000
base_b <- exp(rnorm(G, 4, 2))                          # expected counts at typical depth
group_b <- factor(rep(c("A", "B"), each = 3))
bio <- base_b * matrix(rgamma(G * 6, shape = 1 / 0.2^2, scale = 0.2^2), G)   # BCV 0.2
sample_id <- factor(rep(sprintf("s%d", 1:6), each = 3))
lib <- runif(18, 0.7, 1.3)
Y <- matrix(rpois(G * 18, bio[, as.integer(sample_id)] * rep(lib, each = G)), G,
            dimnames = list(NULL, paste0(sample_id, "_lane", rep(1:3, 6))))
Y[1:3, 1:7]
```

    ##      s1_lane1 s1_lane2 s1_lane3 s2_lane1 s2_lane2 s2_lane3 s3_lane1
    ## [1,]       13        5       13       13        6       11       14
    ## [2,]      953      721     1004     1092      912      761     1443
    ## [3,]        4        4        3        6        4        3       10

``` r
ql_calls <- function(counts, group, design = model.matrix(~ group)) {
  y <- DGEList(counts)
  k <- filterByExpr(y, group = group)
  y <- normLibSizes(y[k, , keep.lib.sizes = FALSE])
  p <- glmQLFTest(glmQLFit(y, design), coef = ncol(design))$table$PValue
  c(genes = sum(k), calls(p))
}
lane_group <- rep(group_b, each = 3)
Ysum <- sumTechReps(Y, ID = sample_id)
tech <- rbind(`18 lanes as samples` = ql_calls(Y, lane_group), `lanes summed (6 samples)` = ql_calls(Ysum, group_b))
tech
```

    ##                          genes p_below_0.05 DE_at_5pct_FDR
    ## 18 lanes as samples       4024        0.267            506
    ## lanes summed (6 samples)  4593        0.049              0

Treating lanes as samples gives 27% false positives and 506 "DE genes". Summing the lanes gives the right answer. Here summing is not a compromise: if each lane is Poisson around the same library, the sum is Poisson around the same library with the summed depth, and it carries all the information the lanes had. The lanes tell us about the sequencer, not about biology. DESeq2's `collapseReplicates()` does the same thing.

`duplicateCorrelation()` with the sample as the block is the other common answer to the forum question. With voom weights (Law et al. 2014):

``` r
y <- DGEList(Y); k <- filterByExpr(y, group = lane_group)
y <- normLibSizes(y[k, , keep.lib.sizes = FALSE])
design_lane <- model.matrix(~ lane_group)
v <- voom(y, design_lane)
rho_lane <- duplicateCorrelation(v, design_lane, block = sample_id)$consensus.correlation
v <- voom(y, design_lane, block = sample_id, correlation = rho_lane)        # recompute weights, as the limma guide does
rho_lane <- duplicateCorrelation(v, design_lane, block = sample_id)$consensus.correlation
p_lane <- eBayes(lmFit(v, design_lane, block = sample_id, correlation = rho_lane))$p.value[, 2]
c(consensus_correlation = round(rho_lane, 3), calls(p_lane))
```

    ## consensus_correlation          p_below_0.05        DE_at_5pct_FDR 
    ##                 0.774                 0.106                63.000

``` r
expr_third <- cut(rank(rowMeans(v$E)), 3, labels = c("low counts", "middle", "high counts"))
round(tapply(p_lane < 0.05, expr_third, mean), 3)                    # share p < 0.05 by expression
```

    ##  low counts      middle high counts 
    ##       0.006       0.062       0.251

Better, still 11% below 0.05, and for the same reason as in the cells. For a highly expressed gene, Poisson noise is tiny next to the biological variation, so the three lanes of a sample are almost identical and their true correlation is near 1; for a low-count gene the Poisson noise is a larger share and the correlation is lower. One consensus value is too low for the first kind, and the false positives pile up in the highly expressed third (25%). With technical replicates there is no reason to model them at all. Sum them.

### Paired samples: the replicate that helps

The opposite situation: each donor gives two samples, one untreated and one treated (or tumour and matched normal, before and after). Now donor differences are not a nuisance that inflates the test; they can be subtracted out. Write $$y_{dc}$$ for donor $$d$$ in condition $$c$$:

$$
y_{dc} = \mu + u_d + \beta x_c + \varepsilon_{dc}, \qquad
\mathrm{Var}_{\text{unpaired}}(\hat\beta) = \frac{2(\sigma_u^2 + \sigma_\varepsilon^2)}{n}, \qquad
\mathrm{Var}_{\text{paired}}(\hat\beta) = \frac{2\sigma_\varepsilon^2}{n}
$$

The paired estimate works on the within-donor differences $$y_{d1} - y_{d0}$$, in which $$u_d$$ cancels. In a count model that means adding donor to the design, `~ donor + condition`. A simulation with 5 donors, large donor-to-donor differences (log-scale standard deviation 0.3) and smaller within-donor noise (BCV 0.15), and 500 of 5,000 genes truly changed by 2-fold:

``` r
set.seed(6)
n_d <- 5
donor_b <- factor(rep(sprintf("donor%d", 1:n_d), times = 2))
treat <- factor(rep(c("ctrl", "trt"), each = n_d))
u <- matrix(rnorm(G * n_d, 0, 0.3), G)                 # donor effects, shared by both samples of a donor
de_b <- seq_len(G) %in% sample(G, 500)
beta <- ifelse(de_b, sample(c(-1, 1), G, TRUE) * log(2), 0)
mu_b <- base_b * exp(u[, as.integer(donor_b)] + outer(beta, treat == "trt"))
Yp <- matrix(rnbinom(length(mu_b), mu = mu_b, size = 1 / 0.15^2), G,
             dimnames = list(NULL, paste(donor_b, treat, sep = "_")))
paired_result <- function(design) {
  y <- DGEList(Yp); k <- filterByExpr(y, group = treat)
  y <- normLibSizes(y[k, , keep.lib.sizes = FALSE])
  hit <- p.adjust(glmQLFTest(glmQLFit(y, design), coef = ncol(design))$table$PValue, "BH") < 0.05
  c(BCV = round(sqrt(estimateDisp(y, design)$common.dispersion), 3),
    true_found = sum(hit & de_b[k]), sensitivity = round(mean(hit[de_b[k]]), 3), false_discoveries = sum(hit & !de_b[k]))
}
pr <- rbind(`unpaired: ~ treat` = paired_result(model.matrix(~ treat)),
            `paired: ~ donor + treat` = paired_result(model.matrix(~ donor_b + treat)))
pr
```

    ##                           BCV true_found sensitivity false_discoveries
    ## unpaired: ~ treat       0.332        172       0.433                 0
    ## paired: ~ donor + treat 0.150        373       0.940                16

Both designs are valid (few false discoveries), but the unpaired one leaves the donor differences in the residual, so its estimated biological variation is 0.332 instead of 0.15, and it finds 172 of the true genes against 373 for the paired design. The same holds for pseudobulk: when each donor contributes cells to both conditions, the pseudobulk design should be `~ donor + condition`. (In a cell-level limma model the block would then be the sample, donor by condition, and donor goes in the design; blocking on donor in a paired design is what the "some blocks cross condition" question on the Bioconductor forum is about.) The [interaction-terms post](/posts/2026-12-20-interaction-terms-difference-of-differences) has more on writing these designs.

### Does it hold on real data?

Kang et al. (2018) took peripheral blood mononuclear cells from 8 lupus patients, split each donor's cells in two, stimulated one half with interferon-beta for 6 hours and left the other as control, then pooled the cells and ran 10x Chromium droplet sequencing, telling donors apart by their genotypes. Crowell et al. (2020) packaged the data with cell-type labels and doublet calls as the ExperimentHub record `Kang18_8vs8` (EH2259, from the muscData package; GEO accession GSE96583). We fetch it once with ExperimentHub, keep singlet CD14+ monocytes, a cell type with a strong interferon response, and cache the counts:

``` r
f_kang <- "data/pseudoreplication-pseudobulk-replicates_kang_cd14.rds"
if (!file.exists(f_kang)) {
  eh <- ExperimentHub::ExperimentHub()
  rec <- AnnotationHub::query(eh, "Kang18_8vs8")       # one record: EH2259
  sce <- eh[[names(rec)]]
  sce <- sce[, which(sce$multiplets == "singlet" & sce$cell == "CD14+ Monocytes")]
  Xk <- SummarizedExperiment::assay(sce, "counts")
  saveRDS(list(counts = Xk[Matrix::rowSums(Xk) > 0, ], donor = factor(sce$ind), stim = droplevels(sce$stim)), f_kang)
}
kang <- readRDS(f_kang)
Xk <- kang$counts; kdonor <- kang$donor; stim <- kang$stim
dim(Xk)
```

    ## [1] 14820  5385

``` r
table(donor = kdonor, stim)
```

    ##       stim
    ## donor  ctrl stim
    ##   101   202  253
    ##   107   209  169
    ##   1015  779  671
    ##   1016  369  329
    ##   1039  126  165
    ##   1244  415  290
    ##   1256  390  375
    ##   1488  295  348

5,385 monocytes, from 126 to 779 per donor and condition, so the design is unbalanced, as real data are.

#### A comparison with no true effect: splitting the control donors

Take only the control cells and divide the 8 donors into two groups of 4. No treatment separates the groups, so any gene called DE is a false discovery. There are $$\binom{8}{4}/2 = 35$$ distinct ways to split them; we run all 35 with the per-cell Wilcoxon test, limma with `duplicateCorrelation()`, and pseudobulk edgeR. The ranks for Wilcoxon do not depend on the split, so they are computed once; the consensus correlation is estimated once with an intercept-only design (it takes a minute and a half on these cells, and the split barely moves it).

``` r
ctrl <- stim == "ctrl"
Xc <- Xk[, ctrl]; dctrl <- droplevels(kdonor[ctrl])
Xc <- Xc[rowMeans(Xc > 0) >= 0.05, ]
Lc <- as.matrix(lognorm(Xc))
lv <- levels(dctrl)
splits <- combn(lv[-1], 3, function(x) c(lv[1], x), simplify = FALSE)   # donor 1 always in group 1
f_kdc <- "data/pseudoreplication-pseudobulk-replicates_kang_dupcor.rds"
if (!file.exists(f_kdc)) saveRDS(duplicateCorrelation(Lc, matrix(1, ncol(Lc), 1), block = dctrl)$consensus.correlation, f_kdc)
rho_kang <- readRDS(f_kdc)
c(genes = nrow(Lc), cells = ncol(Lc), splits = length(splits), consensus_correlation = round(rho_kang, 4))
```

    ##                 genes                 cells                splits 
    ##             2810.0000             2785.0000               35.0000 
    ## consensus_correlation 
    ##                0.0091

{% capture text-capture %}

``` r
f_split <- "data/pseudoreplication-pseudobulk-replicates_kang_splits.rds"
if (!file.exists(f_split)) {
  rk_c <- rank_rows(Lc)
  pb_c <- as.matrix(Xc %*% t(fac2sparse(dctrl)))
  split_res <- do.call(rbind, lapply(seq_along(splits), function(j) {
    in1 <- dctrl %in% splits[[j]]
    g_cell <- factor(in1)
    p_w <- wilcox_from_ranks(rk_c, in1)
    p_d <- eBayes(lmFit(Lc, model.matrix(~ g_cell), block = dctrl, correlation = rho_kang))$p.value[, 2]
    g_pb <- factor(colnames(pb_c) %in% splits[[j]])
    y <- normLibSizes(DGEList(pb_c))
    p_p <- glmQLFTest(glmQLFit(y, model.matrix(~ g_pb)), coef = 2)$table$PValue
    rbind(data.frame(split = j, method = "per-cell Wilcoxon", t(calls(p_w))),
          data.frame(split = j, method = "limma duplicateCorrelation", t(calls(p_d))),
          data.frame(split = j, method = "pseudobulk edgeR", t(calls(p_p))))
  }))
  saveRDS(split_res, f_split)
}
split_res <- readRDS(f_split)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-kang-null" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
split_res$method <- factor(split_res$method, levels = c("per-cell Wilcoxon", "limma duplicateCorrelation", "pseudobulk edgeR"))
by_method <- split(split_res, split_res$method)
t(sapply(by_method, function(d) c(median_p_below_0.05 = round(median(d$p_below_0.05), 3),
                                  DE_median = median(d$DE_at_5pct_FDR), DE_min = min(d$DE_at_5pct_FDR),
                                  DE_max = max(d$DE_at_5pct_FDR))))
```

    ##                            median_p_below_0.05 DE_median DE_min DE_max
    ## per-cell Wilcoxon                        0.221       309    156    770
    ## limma duplicateCorrelation               0.048        22      7     89
    ## pseudobulk edgeR                         0.043         0      0      7

![fig 4: Kang et al. control monocytes, 8 donors split into two groups of 4 in all 35 ways; genes called DE at 5% FDR in each split, where every call is false](:pseudoreplication-pseudobulk-replicates/kang-null-fig-1.png)

*fig 4: Kang et al. control monocytes, 8 donors split into two groups of 4 in all 35 ways; genes called DE at 5% FDR in each split, where every call is false*

The real data agree with the simulation (fig 4). In splits of control donors, where nothing separates the groups, the per-cell Wilcoxon test calls a median of 309 genes DE (up to 770), with 22% of p-values below 0.05. Pseudobulk calls a median of 0 (at most 7). `duplicateCorrelation()` sits in between again: its share of p-values below 0.05 is close to 5% (median 4.8%), because the consensus correlation of 0.009 suits the typical gene, but a median of 22 genes still pass the FDR cut, presumably, as in the simulation, genes that differ between donors more than the consensus allows. The per-cell inflation here is milder than in the simulation, as the consensus correlation suggests (0.009 here against 0.024 in the simulation): these donors differ less, gene for gene, than the ones we simulated. But a few hundred false DE genes in a comparison of nothing is still the result.

#### Stimulated versus control, paired and unpaired

Now the real comparison. Each donor has a control and a stimulated sample, so there are 16 pseudobulk samples and the paired design is `~ donor + stim`.

``` r
keep_k <- rowMeans(Xk > 0) >= 0.05
sample_k <- interaction(kdonor, stim, drop = TRUE)
pb_k <- as.matrix(Xk[keep_k, ] %*% t(fac2sparse(sample_k)))
info_k <- data.frame(donor = factor(sub("\\..*", "", colnames(pb_k))), stim = factor(sub(".*\\.", "", colnames(pb_k))))
y_k <- normLibSizes(DGEList(pb_k))
fit_u <- glmQLFit(y_k, model.matrix(~ stim, info_k))
fit_p <- glmQLFit(y_k, model.matrix(~ donor + stim, info_k))
res_u <- glmQLFTest(fit_u, coef = "stimstim")$table
res_p <- glmQLFTest(fit_p, coef = "stimstim")$table
p_cell_k <- wilcox_from_ranks(rank_rows(as.matrix(lognorm(Xk[keep_k, ]))), stim == "stim")
real <- rbind(`per-cell Wilcoxon` = calls(p_cell_k), `pseudobulk unpaired` = calls(res_u$PValue),
              `pseudobulk paired` = calls(res_p$PValue))
bcv_k <- c(unpaired = sqrt(estimateDisp(y_k, model.matrix(~ stim, info_k))$common.dispersion),
           paired = sqrt(estimateDisp(y_k, model.matrix(~ donor + stim, info_k))$common.dispersion))
list(DE_calls = real, common_BCV = round(bcv_k, 3))
```

    ## $DE_calls
    ##                     p_below_0.05 DE_at_5pct_FDR
    ## per-cell Wilcoxon          0.842           2308
    ## pseudobulk unpaired        0.714           1911
    ## pseudobulk paired          0.751           2021
    ## 
    ## $common_BCV
    ## unpaired   paired 
    ##    0.217    0.146

Pairing lowers the common biological coefficient of variation from 0.217 to 0.146 and adds 110 genes (1,911 to 2,021 at 5% FDR). The per-cell Wilcoxon test calls 2,308. Where does the gain from pairing come from? If donors differ in a way that survives stimulation, a donor's control sample and stimulated sample should deviate from the average donor in the same direction. Remove each condition's mean from every gene and correlate what is left:

``` r
lcpm <- cpm(y_k, log = TRUE, prior.count = 2)
dev_k <- lcpm - t(apply(lcpm, 1, function(r) ave(r, info_k$stim)))   # each gene minus its condition mean
r_pair <- cor(dev_k[, info_k$stim == "ctrl"], dev_k[, info_k$stim == "stim"])
dimnames(r_pair) <- list(ctrl = info_k$donor[info_k$stim == "ctrl"], stim = info_k$donor[info_k$stim == "stim"])
c(same_donor = round(mean(diag(r_pair)), 2), different_donors = round(mean(r_pair[row(r_pair) != col(r_pair)]), 2))
```

    ##       same_donor different_donors 
    ##             0.32            -0.05

![fig 5: Kang et al. monocyte pseudobulk; correlation between each donor's control and stimulated sample after removing the condition means, so what is left is the donor's own deviation](:pseudoreplication-pseudobulk-replicates/kang-pair-fig-1.png)

*fig 5: Kang et al. monocyte pseudobulk; correlation between each donor's control and stimulated sample after removing the condition means, so what is left is the donor's own deviation*

The diagonal of fig 5 stands out: a donor's two samples share their deviation from the average (mean correlation 0.32, against -0.05 between different donors). That shared part is $$u_d$$, and the paired design subtracts it. With an effect this strong all three find most of the same genes:

``` r
table(per_cell = p.adjust(p_cell_k, "BH") < 0.05, pseudobulk_paired = p.adjust(res_p$PValue, "BH") < 0.05)
```

    ##         pseudobulk_paired
    ## per_cell FALSE TRUE
    ##    FALSE   298  157
    ##    TRUE    444 1864

``` r
only_cell <- p.adjust(p_cell_k, "BH") < 0.05 & p.adjust(res_p$PValue, "BH") >= 0.05
round(rbind(only_per_cell = quantile(abs(res_p$logFC[only_cell]), c(0.25, 0.5, 0.75)),
            both = quantile(abs(res_p$logFC[p.adjust(p_cell_k, "BH") < 0.05 & !only_cell]), c(0.25, 0.5, 0.75))), 2)
```

    ##                25%  50%  75%
    ## only_per_cell 0.07 0.15 0.24
    ## both          0.58 0.88 1.45

The 444 genes that only the per-cell test calls have a median absolute log2 fold change of 0.15 between the paired pseudobulk samples, against 0.88 for the genes both call. The null splits above showed that the per-cell test produces a few hundred calls from donor differences alone, and small fold changes like these are where such calls would hide. When the effect is as large as interferon in monocytes, the choice of test changes the edges of the list; when the effect is subtle, the edges are most of the list.

### Conclusion

The unit of replication is whatever was independently assigned to a condition or independently sampled from the population: the donor, the animal, the culture. Cells within a donor and lanes within a library are measurements of that unit, and a test that counts them as replicates has a design effect of $$1 + (m - 1)\rho$$, which grows with the number of cells. In our simulation with no true effect, the per-cell Wilcoxon test called 664 genes; the formula predicted its false positive rate from the intraclass correlations alone, and fig 2 showed the rate rising from 9% to 60% as cells per donor went from 10 to 1,000. Summing counts per donor and testing the donors with edgeR held the rate at 5% overall (a little above it for the genes with the most donor variation, because edgeR shares dispersion information between genes), and a mixed model gave the same t statistics as a test on donor means. limma's `duplicateCorrelation()` helped but did not fix it, because one consensus correlation is too small for the genes that vary most between people. On the Kang et al. monocytes, splitting control donors into two groups gave a median of 309 false DE genes per split with the per-cell test and 0 with pseudobulk. Technical replicates should be summed, and paired samples should be paired: `~ donor + condition` found more of the true genes in simulation and 110 more genes in the real data.

What to do on Monday: before any test, write down what the replicate is, and count them; if the count of donors is 3 per group, the test has 3 per group no matter how many cells there are. For condition comparisons in single-cell data, pseudobulk per donor and cell type, then edgeR, DESeq2 or limma-voom, with donor in the design if donors appear in both conditions. Sum technical replicates. And keep a no-effect comparison in the back pocket, such as splitting the control donors, to see how many genes a method finds when there is nothing to find.

| Situation | Common mistake | What it does | Better |
|------------------|------------------|------------------|------------------|
| cells from several donors per condition | test every cell (Wilcoxon, t-test) | false positive rate grows with cells per donor | pseudobulk: sum counts per donor, test donors |
| want to keep cell-level data | limma `duplicateCorrelation()` with donor as block | one correlation for all genes; high-variance genes still inflated | mixed model per gene, or pseudobulk |
| library sequenced on several lanes | lanes as samples | lane-to-lane noise taken for biological variation; many false DE genes | sum lanes (`sumTechReps()`, `collapseReplicates()`) |
| each donor in both conditions | `~ condition` | donor differences left in the residual; lost power | `~ donor + condition` |
| checking any DE workflow | trusting the gene count | no idea how many calls are noise | run it on a no-effect split of the controls |

### References:

- Kang HM, Subramaniam M, Targ S, et al. 2018. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. Nature Biotechnology 36:89–94. <https://doi.org/10.1038/nbt.4042> (data: GEO GSE96583; ExperimentHub record EH2259, `Kang18_8vs8`)
- Crowell HL, Soneson C, Germain PL, et al. 2020. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nature Communications 11:6077. <https://doi.org/10.1038/s41467-020-19894-4>
- Squair JW, Gautier M, Kathe C, et al. 2021. Confronting false discoveries in single-cell differential expression. Nature Communications 12:5692. <https://doi.org/10.1038/s41467-021-25960-2>
- Zimmerman KD, Espeland MA, Langefeld CD. 2021. A practical solution to pseudoreplication bias in single-cell studies. Nature Communications 12:738. <https://doi.org/10.1038/s41467-021-21038-1>
- Hurlbert SH. 1984. Pseudoreplication and the design of ecological field experiments. Ecological Monographs 54(2):187–211. <https://doi.org/10.2307/1942661>
- Lazic SE. 2010. The problem of pseudoreplication in neuroscientific studies: is it affecting your analysis? BMC Neuroscience 11:5. <https://doi.org/10.1186/1471-2202-11-5>
- Kish L. 1965. Survey Sampling. Wiley, New York.
- Smyth GK, Michaud J, Scott HS. 2005. Use of within-array replicate spots for assessing differential expression in microarray experiments. Bioinformatics 21(9):2067–2075. <https://doi.org/10.1093/bioinformatics/bti270>
- Lund SP, Nettleton D, McCarthy DJ, Smyth GK. 2012. Detecting differential expression in RNA-sequence data using quasi-likelihood with shrunken dispersion estimates. Statistical Applications in Genetics and Molecular Biology 11(5). <https://doi.org/10.1515/1544-6115.1826>
- Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. 2025. edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets. Nucleic Acids Research 53(2):gkaf018. <https://doi.org/10.1093/nar/gkaf018>
- Law CW, Chen Y, Shi W, Smyth GK. 2014. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biology 15:R29. <https://doi.org/10.1186/gb-2014-15-2-r29>
- Bates D, Mächler M, Bolker B, Walker S. 2015. Fitting linear mixed-effects models using lme4. Journal of Statistical Software 67(1):1–48. <https://doi.org/10.18637/jss.v067.i01>
- Marioni JC, Mason CE, Mane SM, Stephens M, Gilad Y. 2008. RNA-seq: an assessment of technical reproducibility and comparison with gene expression arrays. Genome Research 18:1509–1517. <https://doi.org/10.1101/gr.079558.108>
