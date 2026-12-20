---
lng_pair: id_wgcna_soft_threshold
title: "WGCNA's soft threshold: what the power does, and whether your modules are real"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "wgcna", "co-expression", "networks", "rna-seq", "r"]
img: ":wgcna-soft-threshold/power-grid-fig-1.png"
date: 2026-12-20 09:09:00 -0600
meta_modify_date: 2026-12-20 09:09:00 -0600
meta_description: "What raising correlations to a power does, why the scale-free fit can pass on pure noise, and how sample size, input and resampling decide whether WGCNA modules are real."
---

### Introduction

<!-- outline-start -->WGCNA (Langfelder and Horvath 2008) turns a gene expression matrix into modules of co-expressed genes, and the first decision it asks for is a number: the soft-thresholding power. Most people pick it from the scale-free fit plot, take the first power whose fit passes 0.8 or 0.85, and move on. That number decides less than the plot suggests, and the plot can pass on data with no structure at all.<!-- outline-end --> Whether the modules are real depends much more on how many samples we have and on what we feed WGCNA than on the power.

> What does raising a correlation to the 6th power do? Why does my scale-free fit never reach 0.8, and what if it does on noise? Can I compare two networks built with different powers?

In this post we build the adjacency matrix and the scale-free fit by hand and check them against WGCNA, run the fit on pure noise, then simulate counts with known modules and see how often WGCNA recovers them at 20, 50 and 150 samples, from raw counts, log-CPM and `vst()`. Last, we check module stability by resampling, on simulated data and on 1,093 TCGA breast tumours.

### Background

For $$n$$ samples and $$p$$ genes, let $$s_{ij}$$ be the Pearson correlation between genes $$i$$ and $$j$$ across samples. An unsigned weighted network uses the adjacency

$$
a_{ij} = \lvert s_{ij} \rvert^{\beta}, \qquad k_i = \sum_{j \neq i} a_{ij},
$$

where $$\beta \ge 1$$ is the soft-thresholding power and $$k_i$$ is the connectivity of gene $$i$$. Zhang and Horvath (2005) proposed choosing $$\beta$$ so the network is approximately scale-free: the fraction of genes with connectivity $$k$$ falls as a power law, $$p(k) \propto k^{-\gamma}$$, so $$\log_{10} p(k)$$ is a straight line in $$\log_{10} k$$. In practice the connectivities are cut into 10 bins, $$\log_{10}$$ of each bin's frequency is regressed on $$\log_{10}$$ of its mean connectivity, and the fit index is the $$R^2$$ of that line. The slope should be negative (the WGCNA tutorial plots $$-\text{sign}(\text{slope}) \times R^2$$ to show that).

Modules come from the topological overlap (TOM) between genes, which rewards pairs that share neighbours,

$$
\text{TOM}_{ij} = \frac{\sum_{u} a_{iu} a_{uj} + a_{ij}}{\min(k_i, k_j) + 1 - a_{ij}},
$$

then hierarchical clustering on $$1 - \text{TOM}$$ and a dynamic tree cut. Genes that fit no module go to "grey" (label 0).

#### Intuitive explanation of the soft threshold

The power is a contrast knob. It never changes the order of the correlations, so it cannot turn a weak link into a strong one. It pushes small correlations towards zero much faster than large ones. Whether that helps depends on where the noise sits: with few samples, chance correlations are large, and a power that suppresses them also suppresses real but moderate links. The scale-free fit says nothing about which correlations are noise.

### What the power does to a correlation

Each row is a correlation, each column a power:

``` r
r <- c(0.1, 0.2, 0.3, 0.5, 0.7, 0.9)
powers <- c(1, 2, 4, 6, 12)
adj <- outer(r, powers, "^")
dimnames(adj) <- list(paste0("r=", r), paste0("beta=", powers))
signif(adj, 2)
```

    ##       beta=1 beta=2 beta=4  beta=6 beta=12
    ## r=0.1    0.1   0.01 0.0001 1.0e-06 1.0e-12
    ## r=0.2    0.2   0.04 0.0016 6.4e-05 4.1e-09
    ## r=0.3    0.3   0.09 0.0081 7.3e-04 5.3e-07
    ## r=0.5    0.5   0.25 0.0620 1.6e-02 2.4e-04
    ## r=0.7    0.7   0.49 0.2400 1.2e-01 1.4e-02
    ## r=0.9    0.9   0.81 0.6600 5.3e-01 2.8e-01

At $$\beta = 6$$ a correlation of 0.7 keeps an adjacency of 0.12 and a correlation of 0.3 keeps 0.00073: the strong link now weighs 161 times the weak one, against 2.3 times before. How large are correlations between unrelated genes? Under independence $$t = r\sqrt{n-2}/\sqrt{1-r^2}$$ follows a t distribution with $$n-2$$ degrees of freedom, so the 95th and 99.9th percentiles of $$\lvert r \rvert$$ are:

``` r
null_abs_r <- function(n, q) { t <- qt(1 - (1 - q) / 2, n - 2); t / sqrt(n - 2 + t^2) }
ns <- c(20, 50, 150)
nr <- round(rbind(q95 = sapply(ns, null_abs_r, q = 0.95), q999 = sapply(ns, null_abs_r, q = 0.999)), 2)
colnames(nr) <- paste0("n=", ns)
nr
```

    ##      n=20 n=50 n=150
    ## q95  0.44 0.28  0.16
    ## q999 0.68 0.45  0.27

With 20 samples, one unrelated pair in twenty has $$\lvert r \rvert$$ above 0.44, and among 2,000 genes (about two million pairs) about two thousand pass 0.68. With 150 samples, noise rarely passes 0.27. Fig 1 puts the curves and these noise bands together.

![fig 1: adjacency as a function of correlation for five powers; shaded areas hold 99.9% of correlations between unrelated genes at 150 samples (dark) and 20 samples (light)](:wgcna-soft-threshold/power-curve-1.png)

*fig 1: adjacency as a function of correlation for five powers; shaded areas hold 99.9% of correlations between unrelated genes at 150 samples (dark) and 20 samples (light)*

At 20 samples the light band reaches far into the range where real but moderate co-expression lives. No power separates the two, because they overlap in the correlations themselves.

### The scale-free fit, by hand

Start with pure noise: 20 samples, 2,000 independent genes. First the adjacency, by hand and with `WGCNA::adjacency()`:

``` r
library(WGCNA)
set.seed(20)
noise20 <- matrix(rnorm(20 * 2000), 20, 2000)
A_hand <- abs(cor(noise20))^6
all.equal(A_hand, adjacency(noise20, power = 6, type = "unsigned"), check.attributes = FALSE)
```

    ## [1] TRUE

``` r
k <- colSums(A_hand) - 1   # drop the diagonal
summary(k)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   2.372   3.029   3.253   3.267   3.478   4.562

Now the fit index. WGCNA's version has one detail worth knowing: an empty bin is not dropped but enters the regression with frequency $$10^{-9}$$, at the bin's midpoint.

``` r
sft_hand <- function(k, n_bins = 10) {
  bins <- cut(k, n_bins)
  mean_k <- tapply(k, bins, mean)
  freq <- as.vector(table(bins)) / length(k)
  mids <- hist(k, breaks = seq(min(k), max(k), length.out = n_bins + 1), plot = FALSE)$mids
  mean_k[is.na(mean_k)] <- mids[is.na(mean_k)]   # empty bins: midpoint, frequency 1e-9
  fit <- lm(log10(freq + 1e-9) ~ log10(mean_k))
  summary(fit)$r.squared
}
# pickSoftThreshold() prints its whole table even with verbose = 0; keep it quiet
pick_power <- function(X, ...) { capture.output(out <- pickSoftThreshold(X, verbose = 0, ...)); out }
pv <- c(1:10, seq(12, 20, 2))
hand <- sapply(pv, function(b) sft_hand(colSums(abs(cor(noise20))^b) - 1))
sft20 <- pick_power(noise20, powerVector = pv)
all.equal(unname(hand), sft20$fitIndices$SFT.R.sq)
```

    ## [1] TRUE

They agree. Here is what `pickSoftThreshold()` reports for this noise:

``` r
round(sft20$fitIndices[, c("Power", "SFT.R.sq", "slope", "mean.k.")], 3)
```

    ##    Power SFT.R.sq  slope mean.k.
    ## 1      1    0.012  5.592 370.778
    ## 2      2    0.022  4.072 105.218
    ## 3      3    0.000 -0.299  37.079
    ## 4      4    0.057 -3.246  15.031
    ## 5      5    0.135 -4.192   6.741
    ## 6      6    0.170 -3.901   3.267
    ## 7      7    0.215 -3.327   1.684
    ## 8      8    0.202 -2.524   0.914
    ## 9      9    0.302 -2.674   0.518
    ## 10    10    0.433 -2.878   0.304
    ## 11    12    0.711 -3.225   0.115
    ## 12    14    0.841 -3.161   0.048
    ## 13    16    0.901 -2.965   0.022
    ## 14    18    0.931 -2.704   0.011
    ## 15    20    0.404 -3.781   0.005

``` r
sft20$powerEstimate
```

    ## [1] 16

### A scale-free fit on pure noise

There are no modules and no hubs in this matrix, yet the fit index passes 0.85 at power 16 and reaches 0.93, and `pickSoftThreshold()` recommends power 16. Is that one unlucky seed? Twenty noise matrices for each sample size:

``` r
# slow results are saved once and read back on later runs
cached <- function(file, expr) {
  if (file.exists(file)) return(readRDS(file))
  out <- expr; saveRDS(out, file); out
}
```

``` r
noise_fits <- cached("data/wgcna-soft-threshold_noise_fits.rds", {
  do.call(rbind, lapply(c(20, 50, 150), function(n) do.call(rbind, lapply(1:20, function(s) {
    set.seed(s)
    fi <- pick_power(matrix(rnorm(n * 2000), n, 2000), powerVector = 1:20)$fitIndices
    data.frame(n = n, seed = s, max_R2 = max(fi$SFT.R.sq), passes_0.8 = any(fi$SFT.R.sq > 0.8),
               passes_0.85 = any(fi$SFT.R.sq > 0.85))
  }))))
})
aggregate(cbind(passes_0.8, passes_0.85, max_R2) ~ n, data = noise_fits, FUN = mean)
```

    ##     n passes_0.8 passes_0.85    max_R2
    ## 1  20       0.80         0.8 0.8503762
    ## 2  50       0.80         0.7 0.8673188
    ## 3 150       0.75         0.7 0.8877338

Between 70% and 80% of pure-noise matrices pass the 0.85 cut at some power from 1 to 20. Why? At a high power each gene's connectivity is dominated by its few largest chance correlations, and the largest of many draws has a long right tail: many genes with tiny $$k$$, a few with larger $$k$$. Over 10 bins that looks like a straight line on a log-log plot. The sudden drop at power 20 in the table above is an empty bin entering the regression at $$10^{-9}$$.

Two columns give it away. The slope is steep (around -3 at the recommended power, where biological networks are usually reported between −1 and −2), and the mean connectivity has collapsed to 0.022: the network is almost empty. Does WGCNA find modules in it?

``` r
detect <- function(X, power) {
  blockwiseModules(X, power = power, networkType = "unsigned", TOMType = "unsigned",
                   minModuleSize = 30, mergeCutHeight = 0.25, numericLabels = TRUE,
                   maxBlockSize = 5000, verbose = 0)$colors
}
table(detect(noise20, sft20$powerEstimate))
```

    ## 
    ##    0 
    ## 2000

No. Every gene is grey: the tree cut, not the fit index, protected us here. The fit index passed, and it would also have passed on data that do have modules, so passing tells us nothing either way.

### Simulating counts with known modules

Now data where some structure is real. Each data set has 2,000 genes: five modules of 300, 200, 150, 100 and 50 genes, and 1,200 free genes that belong to no module. In each module a hidden eigengene drives the genes with loadings between 0.5 and 0.85, so true within-module correlations run from 0.25 to 0.72. Expression is turned into negative binomial counts (dispersion 0.05) with library sizes that differ between samples (size factors with a log-scale sd of 0.5), as in a real RNA-seq run.

{% capture text-capture %}

``` r
sim_counts <- function(n, sizes = c(300, 200, 150, 100, 50), n_free = 1200, seed = 1) {
  set.seed(seed)
  G <- sum(sizes) + n_free
  truth <- c(rep(seq_along(sizes), sizes), rep(0, n_free))   # 0 = free gene
  E <- matrix(rnorm(n * length(sizes)), n)                     # module eigengenes
  load <- runif(G, 0.5, 0.85)
  Z <- matrix(rnorm(n * G), n)
  for (m in seq_along(sizes)) {
    idx <- which(truth == m)
    Z[, idx] <- outer(E[, m], load[idx]) + sweep(Z[, idx], 2, sqrt(1 - load[idx]^2), "*")
  }
  mu <- rnorm(G, log(150), 1.5)                                # gene baselines
  sf <- exp(rnorm(n, 0, 0.5))                                  # library size factors
  lambda <- exp(sweep(sweep(Z * 0.6, 2, mu, "+"), 1, log(sf), "+"))
  counts <- matrix(rnbinom(n * G, mu = lambda, size = 1 / 0.05), n)
  colnames(counts) <- paste0("g", 1:G)
  list(counts = counts, truth = truth, sf = sf)
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-sim-counts" button-text="See code for details" toggle-text=text-capture footer="done!" %}

The three inputs people feed WGCNA, after dropping genes with a mean below 10 counts: raw counts, log-CPM from edgeR and DESeq2's variance-stabilizing transformation (Love et al. 2014):

``` r
make_inputs <- function(counts) {
  keep <- colMeans(counts) >= 10
  ct <- counts[, keep]
  dds <- DESeq2::DESeqDataSetFromMatrix(t(ct), data.frame(x = rep(1, nrow(ct))), ~1)
  list(raw = ct,
       logcpm = t(edgeR::cpm(t(ct), log = TRUE, prior.count = 1)),
       vst = t(SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))),
       keep = keep)
}
sims <- lapply(c(n20 = 20, n50 = 50, n150 = 150), function(n) sim_counts(n, seed = n))
inp <- cached("data/wgcna-soft-threshold_inputs.rds", lapply(sims, function(s) make_inputs(s$counts)))
truth <- lapply(names(sims), function(k) sims[[k]]$truth[inp[[k]]$keep]); names(truth) <- names(sims)
sims$n50$counts[1:4, 1:6]
```

    ##       g1   g2  g3 g4 g5  g6
    ## [1,] 125  415 202 23  7 158
    ## [2,] 253  617 227 30  8 241
    ## [3,] 189  171 142  6  6  92
    ## [4,] 267 1683 307 15 20 470

``` r
sapply(truth, function(tr) table(factor(tr, levels = 0:5)))
```

    ##    n20  n50 n150
    ## 0 1179 1166 1172
    ## 1  294  283  292
    ## 2  197  197  196
    ## 3  146  145  144
    ## 4   98   97   93
    ## 5   49   47   49

Rows are true modules (0 = free genes); a few low-count genes were filtered.

### The common approach, and where it goes wrong

The common recipe: run `pickSoftThreshold()`, take its `powerEstimate` (the first power with a fit above 0.85; if none, the `blockwiseModules()` default of 6), and run `blockwiseModules()` with the tutorial settings. We score the result against the truth with the adjusted Rand index (Hubert and Arabie 1985; ARI: 1 is perfect agreement, 0 is chance), the share of free genes put into a module, and the share of module genes found in some module.

``` r
library(mclust)   # adjustedRandIndex()
score <- function(cl, tr) c(ARI = adjustedRandIndex(cl, tr), free_in_module = mean(cl[tr == 0] != 0),
                            members_found = mean(cl[tr != 0] != 0), modules = length(setdiff(unique(cl), 0)))
common <- cached("data/wgcna-soft-threshold_common.rds", {
  do.call(rbind, lapply(names(sims), function(k) do.call(rbind, lapply(c("raw", "logcpm", "vst"), function(i) {
    X <- inp[[k]][[i]]
    power <- pick_power(X)$powerEstimate
    fit_passed <- !is.na(power)
    if (!fit_passed) power <- 6
    data.frame(n = length(sims[[k]]$sf), input = i, power = power, fit_passed = fit_passed,
               t(score(detect(X, power), truth[[k]])))
  }))))
})
common[, c("ARI", "free_in_module", "members_found")] <- round(common[, c("ARI", "free_in_module", "members_found")], 2)
common
```

    ##     n  input power fit_passed  ARI free_in_module members_found modules
    ## 1  20    raw     6      FALSE 0.04           0.98          0.99       8
    ## 2  20 logcpm     2       TRUE 0.21           0.51          0.92       5
    ## 3  20    vst     3       TRUE 0.19           0.54          0.93       5
    ## 4  50    raw     8       TRUE 0.09           0.73          0.75       8
    ## 5  50 logcpm     2       TRUE 0.71           0.15          0.97       5
    ## 6  50    vst     2       TRUE 0.69           0.17          0.96       5
    ## 7 150    raw     6       TRUE 0.54           0.29          0.96       8
    ## 8 150 logcpm     3       TRUE 1.00           0.00          1.00       5
    ## 9 150    vst     3       TRUE 0.99           0.00          0.99       5

![fig 2: agreement between WGCNA modules and the true modules (adjusted Rand index) by sample size and input, with the power picked by pickSoftThreshold](:wgcna-soft-threshold/common-fig-1.png)

*fig 2: agreement between WGCNA modules and the true modules (adjusted Rand index) by sample size and input, with the power picked by pickSoftThreshold*

Fig 2 has two messages. Raw counts never work: 8 modules at every sample size where there are 5, and even at 150 samples 29% of the free genes sit in a module (ARI 0.54). On log-CPM or vst the result depends on the number of samples: ARI 0.19 at 20, 0.69 at 50 and 0.99 at 150 for vst. At 20 samples the five modules are found, but 54% of the genes that belong to no module have been added to them. The scale-free fit passed 0.85 in 8 of the 9 runs (all but raw counts at 20 samples), so it did not warn us about any of this.

### Why it happens

#### Raw counts: library size is the biggest module

A sample sequenced twice as deeply has about twice the counts for every gene, so on raw counts every gene correlates with the library size, and so with every other gene:

``` r
s <- sims$n150; X <- inp$n150
tr <- truth$n150
sapply(X[c("raw", "logcpm", "vst")], function(x) c(
  median_cor_with_size_factor = median(cor(x[, tr == 0], s$sf)),
  mean_cor_between_free_genes = mean(cor(x[, tr == 0][, 1:300])[upper.tri(diag(300))])))
```

    ##                                   raw     logcpm        vst
    ## median_cor_with_size_factor 0.5211893 0.01981473 0.02487461
    ## mean_cor_between_free_genes 0.2707951 0.01333145 0.01319990

``` r
raw20_fit <- pick_power(inp$n20$raw)$fitIndices
max(raw20_fit$SFT.R.sq)   # best fit on raw counts with 20 samples
```

    ## [1] 0.7976022

On raw counts the free genes correlate with the size factor at a median of 0.52 and with each other at about 0.27; after log-CPM or vst both are close to 0. WGCNA has no way to know that this shared signal is technical. Raw counts also give high-count genes a much larger variance, so a few genes dominate. This is also a common reason why the fit never reaches 0.8: one strong shared driver (library size here; batch or tumour purity in real data) makes many genes highly connected, and the connectivity distribution is no longer a long-tailed one. With 20 samples the raw counts top out at 0.798. The cure is to remove the driver, not to raise the power.

#### Small samples: chance correlation with an eigengene

After the tree cut, `blockwiseModules()` keeps a gene in a module only if its absolute correlation with the module eigengene (its kME) is at least 0.3 (`minKMEtoStay = 0.3`). A free gene is independent of all five eigengenes, so the chance it reaches 0.3 with at least one of them is $$1 - (1 - P(\lvert r \rvert \ge 0.3))^5$$, which we can compute from the t distribution and compare with what WGCNA did:

``` r
p_abs_r <- function(r, n) 2 * pt(r * sqrt((n - 2) / (1 - r^2)), n - 2, lower.tail = FALSE)
data.frame(n = c(20, 50, 150),
           expected_by_chance = round(1 - (1 - p_abs_r(0.3, c(20, 50, 150)))^5, 3),
           observed_vst = common$free_in_module[common$input == "vst"],
           observed_logcpm = common$free_in_module[common$input == "log-CPM"])
```

    ##     n expected_by_chance observed_vst observed_logcpm
    ## 1  20              0.670         0.54            0.51
    ## 2  50              0.160         0.17            0.15
    ## 3 150              0.001         0.00            0.00

The by-hand number explains most of it: with 20 samples a free gene has a 67% chance of correlating at 0.3 or more with one of five eigengenes, and about half of them end up in a module. With 150 samples the chance is 0.1%. This has nothing to do with the power: the kME step uses plain correlations.

#### And the power?

To see what the power itself does, run the same vst data at fixed powers from 1 to 16:

``` r
power_grid <- cached("data/wgcna-soft-threshold_power_grid.rds", {
  do.call(rbind, lapply(names(sims), function(k) do.call(rbind, lapply(c(1, 2, 3, 4, 6, 8, 12, 16), function(b)
    data.frame(n = length(sims[[k]]$sf), power = b, t(score(detect(inp[[k]]$vst, b), truth[[k]])))))))
})
round(reshape(power_grid[, c("n", "power", "ARI")], idvar = "power", timevar = "n", direction = "wide"), 2)
```

    ##   power ARI.20 ARI.50 ARI.150
    ## 1     1   0.24   0.72    0.97
    ## 2     2   0.19   0.69    0.99
    ## 3     3   0.19   0.68    0.99
    ## 4     4   0.19   0.78    0.98
    ## 5     6   0.37   0.68    0.57
    ## 6     8   0.32   0.31    0.14
    ## 7    12   0.13   0.00    0.00
    ## 8    16   0.00   0.00    0.00

![fig 3: module recovery on vst data at fixed powers; low powers let free genes in at small n, high powers send real module genes to grey](:wgcna-soft-threshold/power-grid-fig-1.png)

*fig 3: module recovery on vst data at fixed powers; low powers let free genes in at small n, high powers send real module genes to grey*

Fig 3 shows the trade the power makes. At low powers the free genes ride along; at high powers the adjacencies become so small that the topological overlap is near zero everywhere, every dissimilarity is above the tree cut's height (0.995), and real modules dissolve into grey: at 150 samples, 61% of module genes are found at power 6 and 0% at power 12. ("All my genes are grey" is the same effect.) At 150 samples any power from 1 to 4 gives an ARI above 0.97. At 20 samples no power does better than 0.37. The power picks a point on a trade-off; the sample size sets how good that trade-off can be.

### A better approach

#### Steps:

##### 1. Feed WGCNA log-scale, normalized data

vst or log-CPM, never raw or size-factor-scaled counts without a log. Check that the first principal component does not track library size.

##### 2. Read the whole fit table, not one number

Look at the slope and the mean connectivity next to the $$R^2$$. A fit that only passes where the slope is steeper than about −2 and the mean connectivity is below 1 is fitting a nearly empty network. Run `pickSoftThreshold()` once on a copy of the data with each gene shuffled across samples: if the shuffled copy passes at the same power, the fit is not telling you anything. Pick the lowest power where the real data's curve flattens. Do not chase 0.9 either: real biological networks are rarely strictly scale-free (Broido and Clauset 2019), and the fit is a heuristic for choosing a power, not a property the data must have.

##### 3. Check module membership by resampling samples

Rebuild the modules on random 80% subsets of the samples and record, for each gene, how often it stays with its module. Real members should stay almost every time; genes that joined by chance should move. One trap: `blockwiseModules()` calls `set.seed()` itself (its `randomSeed` argument), so subsets drawn with `sample()` between calls in a loop all come out the same. Draw the subsets first. Here on the 50-sample vst data, with 20 subsets:

``` r
stability <- function(X, power, B = 20, frac = 0.8, seed = 7) {
  set.seed(seed)
  # draw every subset first: blockwiseModules() calls set.seed() itself (randomSeed = 54321)
  subsets <- replicate(B, sample(nrow(X), round(frac * nrow(X))), simplify = FALSE)
  full <- detect(X, power)
  same <- matrix(NA, ncol(X), B)
  for (b in 1:B) {
    cl <- detect(X[subsets[[b]], ], power)
    for (m in setdiff(unique(full), 0)) {
      g <- full == m
      overlap <- table(cl[g & cl != 0])                     # matching module: largest overlap
      best <- if (length(overlap)) as.numeric(names(which.max(overlap))) else -1
      same[g, b] <- cl[g] == best
    }
  }
  list(full = full, gene_stability = rowMeans(same))
}
power50 <- common$power[common$n == 50 & common$input == "vst"]
stab50 <- cached("data/wgcna-soft-threshold_stability50.rds", stability(inp$n50$vst, power50))
in_module <- stab50$full != 0
who <- ifelse(truth$n50[in_module] == 0, "free gene in a module", "true module gene")
cbind(genes = table(who), stable_in_90pct = round(tapply(stab50$gene_stability[in_module] >= 0.9, who, mean), 2))
```

    ##                       genes stable_in_90pct
    ## free gene in a module   193            0.14
    ## true module gene        741            0.88

![fig 4: how often each gene stays in its module across 20 resamples of 80% of the 50 samples; true module genes against free genes that WGCNA put in a module](:wgcna-soft-threshold/stability-fig-1.png)

*fig 4: how often each gene stays in its module across 20 resamples of 80% of the 50 samples; true module genes against free genes that WGCNA put in a module*

88% of the true module genes stay in their module in at least 90% of the resamples, against 14% of the free genes that WGCNA added (fig 4). A 90% cut drops most of the hitchhikers at the cost of 12% of the real members. It does not make 50 samples into 150, but it is cheap compared with following up a module gene that was never in the module.

##### 4. Plan for the sample size

Below about 30 samples, treat modules as hypotheses: the big ones are probably real, their membership is not. WGCNA's own module preservation statistics (Langfelder et al. 2011) answer a related question across data sets.

### Does it hold on real data?

TCGA breast cancer RNA-seq (Cancer Genome Atlas Network 2012; RSEM, upper-quartile normalized expected counts) from the cBioPortal datahub (Cerami et al. 2012), at a commit from December 2023. The file has 20,531 genes and 1,100 samples; we keep the 1,093 primary tumours, genes with a mean of at least 10, and the 2,000 most variable genes on the $$\log_2(x+1)$$ scale. These are normalized values, not raw counts, so `vst()` does not apply and we use the log.

{% capture text-capture %}

``` r
library(data.table)
f <- "data/brca_tcga_data_mrna_seq_v2_rsem.txt"
if (!file.exists(f)) download.file(paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/",
  "2277f47493eb9936ab1184912508d07c2118086a/public/brca_tcga/data_mrna_seq_v2_rsem.txt"), f)
brca <- cached("data/wgcna-soft-threshold_brca_top2000.rds", {
  rsem <- fread(f)
  rsem <- rsem[Hugo_Symbol != "" & !duplicated(Hugo_Symbol)]
  m <- as.matrix(rsem[, -(1:2)]); rownames(m) <- rsem$Hugo_Symbol
  m <- m[, substr(colnames(m), 14, 15) == "01"]              # primary tumours
  m <- m[rowSums(is.na(m)) == 0 & rowMeans(m) >= 10, ]
  lg <- log2(m + 1)
  top <- names(sort(apply(lg, 1, var), decreasing = TRUE))[1:2000]
  t(lg[top, ])
})
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
dim(brca)
```

    ## [1] 1093 2000

``` r
brca[1:3, 1:5]
```

    ##                    CLEC3A      CPB1  SCGB2A2    SCGB1D2     TFF1
    ## TCGA-3C-AAAU-01  2.454334 16.161348 15.96924 12.2314150 6.326816
    ## TCGA-3C-AALI-01 11.768726  4.243707 16.16182 10.5340923 7.546668
    ## TCGA-3C-AALJ-01  0.000000 11.107742  0.00000  0.9310022 7.824946

#### The fit on real and shuffled data

``` r
real_sft <- cached("data/wgcna-soft-threshold_real_sft.rds", {
  set.seed(1)
  sub50 <- brca[sample(nrow(brca), 50), ]
  shuffled <- apply(sub50, 2, sample)                         # same genes, no correlation
  list(all = pick_power(brca, powerVector = 1:20), sub50 = pick_power(sub50, powerVector = 1:20),
       shuffled50 = pick_power(shuffled, powerVector = 1:20))
})
sapply(real_sft, function(s) s$powerEstimate)
```

    ##        all      sub50 shuffled50 
    ##          4          6         NA

``` r
round(real_sft$all$fitIndices[c(1:8, 12, 16, 20), c("Power", "SFT.R.sq", "slope", "mean.k.")], 3)
```

    ##    Power SFT.R.sq  slope mean.k.
    ## 1      1    0.001 -0.055 281.186
    ## 2      2    0.636 -1.354  68.543
    ## 3      3    0.759 -1.534  23.100
    ## 4      4    0.930 -1.317   9.809
    ## 5      5    0.951 -1.407   4.963
    ## 6      6    0.961 -1.425   2.872
    ## 7      7    0.968 -1.390   1.841
    ## 8      8    0.962 -1.338   1.274
    ## 12    12    0.952 -1.203   0.455
    ## 16    16    0.957 -1.160   0.229
    ## 20    20    0.970 -1.131   0.134

![fig 5: scale-free fit index and mean connectivity by power for all 1,093 tumours, a random 50 of them, and the same 50 with each gene shuffled across samples](:wgcna-soft-threshold/real-sft-fig-1.png)

*fig 5: scale-free fit index and mean connectivity by power for all 1,093 tumours, a random 50 of them, and the same 50 with each gene shuffled across samples*

On all tumours the fit passes 0.85 at power 4 and stays above 0.9 from there on, with a slope near -1.3 and a mean connectivity that falls smoothly. That is what a real co-expression structure looks like. A random 50 of the same tumours need power 6, because the recommended power depends on the sample size as well as on the biology. The same 50 tumours shuffled never pass 0.85 (maximum 0.56), with a slope around -5. In our simulations most noise matrices did pass, so a shuffled copy is a comparison to look at, not a guarantee.

#### Modules on all tumours

``` r
power_real <- real_sft$all$powerEstimate
mods <- cached("data/wgcna-soft-threshold_real_modules.rds", detect(brca, power_real))
table(mods)
```

    ## mods
    ##   0   1   2   3   4   5 
    ## 628 459 455 202 155 101

``` r
kME <- cor(brca, moduleEigengenes(brca, mods)$eigengenes)
hubs <- sapply(setdiff(sort(unique(mods)), 0), function(m) {
  g <- names(mods)[mods == m]
  paste(head(names(sort(kME[g, paste0("ME", m)], decreasing = TRUE)), 6), collapse = " ")
})
data.frame(module = setdiff(sort(unique(mods)), 0), genes = as.vector(table(mods)[-1]), top_hubs = hubs)
```

    ##   module genes                                top_hubs
    ## 1      1   459 ROPN1 IRID1 BCL11A GABRP SFRP1 PPP1R14C
    ## 2      2   455     AGR3 ESR1 MLPH FOXA1 TBC1D9 CCDC170
    ## 3      3   202   TMEM132C ABCA8 CD300LG C7 CCL14 ADH1B
    ## 4      4   155        SLAMF6 SLAMF1 LY9 CD3E CD2 SIRPG
    ## 5      5   101   ASPN OMD SLC24A2 LRRC15 SFRP2 COL10A1

The modules read like breast tumour biology: a basal module (GABRP, SFRP1, BCL11A), an oestrogen receptor module (ESR1, FOXA1, AGR3), adipose and stroma (ABCA8, ADH1B, CD300LG), T cells (CD3E, CD2, SLAMF6) and cancer-associated fibroblasts (ASPN, SFRP2, COL10A1). These are the main axes of variation between breast tumours, and with 1,093 samples WGCNA finds them without trouble.

#### How many tumours do we need to find them?

Now the question from the simulation, on real data: draw 20, 50 or 150 tumours five times each and rebuild the modules at the same power. For each all-tumour module, take the subset module that overlaps it best and record the Jaccard index (shared genes over genes in either) and the share of the module's 30 top hub genes (highest kME) that land in it.

``` r
runs <- expand.grid(rep = 1:5, n = c(20, 50, 150))
sub_labels <- cached("data/wgcna-soft-threshold_real_subsample.rds", {
  set.seed(2023)
  subsets <- lapply(runs$n, function(n) sample(nrow(brca), n))   # drawn before any blockwiseModules() call
  lapply(subsets, function(i) detect(brca[i, ], power_real))
})
modules <- setdiff(sort(unique(mods)), 0)
top30 <- lapply(modules, function(m) head(names(sort(kME[mods == m, paste0("ME", m)], decreasing = TRUE)), 30))
real_sub <- do.call(rbind, lapply(seq_along(sub_labels), function(i) {
  cl <- sub_labels[[i]]
  do.call(rbind, lapply(modules, function(m) {
    cands <- setdiff(unique(cl), 0)
    jac <- sapply(cands, function(c2) sum(mods == m & cl == c2) / sum(mods == m | cl == c2))
    best <- if (length(cands)) cands[which.max(jac)] else -1
    data.frame(n = runs$n[i], module = m, jaccard = if (length(cands)) max(jac) else 0,
               hubs_kept = mean(cl[top30[[m]]] == best), ARI = adjustedRandIndex(cl, mods))
  }))
}))
med <- function(v) round(tapply(real_sub[[v]], list(module = real_sub$module, n = real_sub$n), median), 2)
list(jaccard = med("jaccard"), top30_hubs_kept = med("hubs_kept"),
     ARI = round(tapply(real_sub$ARI, real_sub$n, median), 2))
```

    ## $jaccard
    ##       n
    ## module   20   50  150
    ##      1 0.30 0.42 0.61
    ##      2 0.29 0.57 0.67
    ##      3 0.39 0.49 0.61
    ##      4 0.41 0.60 0.76
    ##      5 0.27 0.46 0.61
    ## 
    ## $top30_hubs_kept
    ##       n
    ## module   20   50  150
    ##      1 0.77 0.97 1.00
    ##      2 0.53 1.00 1.00
    ##      3 0.87 0.97 1.00
    ##      4 1.00 1.00 1.00
    ##      5 0.87 0.93 0.97
    ## 
    ## $ARI
    ##   20   50  150 
    ## 0.12 0.33 0.54

![fig 6: recovery of each all-tumour module from random subsets of 20, 50 and 150 tumours, five subsets each: whole-module overlap (Jaccard) and share of the 30 top hub genes kept together; labels give each module's top hub gene](:wgcna-soft-threshold/real-subsample-fig-1.png)

*fig 6: recovery of each all-tumour module from random subsets of 20, 50 and 150 tumours, five subsets each: whole-module overlap (Jaccard) and share of the 30 top hub genes kept together; labels give each module's top hub gene*

The whole-module overlap is modest even at 150 tumours (median Jaccard 0.61 to 0.76, ARI 0.54 against the all-tumour modules), well below the simulation at the same sample size. The hub genes tell a different story (fig 6, right): with 50 tumours, every module keeps a median of at least 93% of its 30 top hubs together (although a single subset can keep as few as 43%), and the T-cell module keeps all 30 even with 20 tumours.

So real modules have a reproducible core and a wide edge of genes with moderate kME, and the edge moves with every subset of samples. In the simulation every module gene had a loading of at least 0.5, so there was no such edge. For real data, "is this module real?" has two answers: the hubs are, from about 50 tumours on; the exact gene list is not, even at 150.

#### Two networks at different powers

A common question is whether two networks built with different powers can be compared. Split the tumours at random into two halves, so the biology is the same in both, and build one at power 4 and the other at power 6:

``` r
set.seed(5)
half <- sample(nrow(brca)) <= nrow(brca) / 2
kA <- colSums(abs(cor(brca[half, ]))^power_real) - 1
kB <- colSums(abs(cor(brca[!half, ]))^(power_real + 2)) - 1
c(median_k_ratio_A_over_B = median(kA / kB), spearman_kA_kB = cor(kA, kB, method = "spearman"),
  genes_with_kA_above_kB = mean(kA > kB))
```

    ## median_k_ratio_A_over_B          spearman_kA_kB  genes_with_kA_above_kB 
    ##               6.2630147               0.9642902               1.0000000

Every gene "loses connectivity" in the second network, by a median factor of 6.3, from the power alone; the ranking of genes by connectivity is nearly the same (Spearman 0.96). Absolute adjacencies and connectivities are only comparable at the same power. Use one power for both networks, or compare ranks, scaled connectivity ($$k_i / \max k$$) or module preservation statistics.

### Conclusion

The soft-thresholding power is a contrast setting, not a test. It cannot separate real from chance correlations when they overlap, and with few samples they do. The scale-free fit index passed 0.85 on 73% of our pure-noise matrices, so passing proves nothing; the slope and mean connectivity next to it say more. What decided whether the simulated modules were real was the sample size (ARI 0.19 at 20 samples, 0.99 at 150 on vst) and the input (raw counts were wrong at every sample size). The power trades free genes leaking into modules at low values against real modules dissolving into grey at high values. Resampling samples is a cheap check that flags most of the genes that joined a module by chance. On 1,093 TCGA breast tumours the modules are clear and biological; subsets of 50 tumours find their hub genes, but even with 150 tumours the gene lists overlap the full-data modules with a Jaccard index of only 0.61 to 0.76.

| Question               | What to check                                                  | Rule of thumb                                                                              |
|------------------------|----------------------------------------------------------------|--------------------------------------------------------------------------------------------|
| What input?            | first PC against library size                                  | vst or log-CPM; never raw counts                                                           |
| Which power?           | $$R^2$$, slope and mean connectivity together; a shuffled copy | lowest power where the curve flattens; distrust slopes steeper than −2 with mean k below 1 |
| Fit never reaches 0.8? | a dominant driver (batch, purity, library size)                | fix the driver; a near-plateau is fine                                                     |
| Are the modules real?  | gene stability over 80% resamples                              | keep genes that stay in 90% of resamples                                                   |
| How many samples?      | recovery in subsets of your own data                           | under ~30, treat modules as hypotheses                                                     |
| Compare two networks?  | the power used for each                                        | same power, or compare ranks and preservation                                              |

### References:

-   Zhang B, Horvath S. 2005. A general framework for weighted gene co-expression network analysis. Statistical Applications in Genetics and Molecular Biology 4:17. <https://doi.org/10.2202/1544-6115.1128>
-   Langfelder P, Horvath S. 2008. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics 9:559. <https://doi.org/10.1186/1471-2105-9-559>
-   Langfelder P, Zhang B, Horvath S. 2008. Defining clusters from a hierarchical cluster tree: the Dynamic Tree Cut package for R. Bioinformatics 24:719–720. <https://doi.org/10.1093/bioinformatics/btm563>
-   Langfelder P, Luo R, Oldham MC, Horvath S. 2011. Is my network module preserved and reproducible? PLoS Computational Biology 7:e1001057. <https://doi.org/10.1371/journal.pcbi.1001057>
-   Broido AD, Clauset A. 2019. Scale-free networks are rare. Nature Communications 10:1017. <https://doi.org/10.1038/s41467-019-08746-5>
-   Hubert L, Arabie P. 1985. Comparing partitions. Journal of Classification 2:193–218. <https://doi.org/10.1007/BF01908075>
-   Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. <https://doi.org/10.1186/s13059-014-0550-8>
-   The Cancer Genome Atlas Network. 2012. Comprehensive molecular portraits of human breast tumours. Nature 490:61–70. <https://doi.org/10.1038/nature11412>
-   Cerami E et al. 2012. The cBio cancer genomics portal. Cancer Discovery 2:401–404. <https://doi.org/10.1158/2159-8290.CD-12-0095>
