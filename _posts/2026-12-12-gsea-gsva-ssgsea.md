---
lng_pair: id_gsea_gsva_ssgsea
title: "GSEA, GSVA and ssGSEA answer three different questions"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "pathway analysis", "GSEA", "GSVA", "ssGSEA", "limma", "r"]
img: ":gsea-gsva-ssgsea/reps-fig-1.png"
date: 2026-12-12 09:00:00 -0600
meta_modify_date: 2026-12-12 09:00:00 -0600
meta_description: "Over-representation, pre-ranked GSEA, camera, fry, GSVA and ssGSEA run on the same simulated gene sets and on airway: what each tests, where each fails, and why GSVA scores change with the samples."
---

### Introduction

<!-- outline-start -->Over-representation analysis, GSEA, GSVA and ssGSEA all take a gene set and return a number per pathway, so they look interchangeable. They are not: each one tests a different null hypothesis, uses a different unit of replication, and reacts differently to a set where all genes move a little, a set where a few genes move a lot, and a set whose genes are simply correlated. GSVA scores also change when we add or remove samples, while ssGSEA's do not.<!-- outline-end --> The questions on the forums show the confusion:

> Why do GSVA and ssGSEA give such different scores for the same samples? GSEA or GSVA, which one should I use? Why did my score for sample 1 change when I added ten more samples? Should I normalize the ssGSEA scores?

We simulate expression data with four kinds of gene sets, run six gene set methods on them, compute an ssGSEA score by hand, and repeat the simulation 100 times to see how often each method calls each kind of set. Then we look at what the scores depend on (the other samples, the normalization, the kernel) and repeat it on the `airway` RNA-seq data with the MSigDB Hallmark sets.

### Background

We have $$p$$ genes measured in $$n$$ samples from two groups, and a gene set $$S$$ with $$k$$ genes. Gene set methods differ first in **which null hypothesis they test** (Goeman and Bühlmann 2007):

- **Competitive**: the genes in $$S$$ are no more associated with the groups than the genes outside $$S$$.
- **Self-contained**: no gene in $$S$$ is associated with the groups.

If a treatment changes 30% of all genes, nearly every set of 50 genes contains changed genes, so a self-contained test rejects nearly every set, while a competitive test rejects only the sets that change more than the rest.

They also differ in **what is resampled** to get a p-value. Over-representation analysis (ORA) and pre-ranked GSEA treat genes as the random units: the p-value asks how unusual the set is compared with random sets of $$k$$ genes. That is only right if genes are independent. Methods that test across samples (rotation tests, or limma on per-sample scores) keep the correlation between genes intact.

The methods in this post:

1.  **ORA**: a hypergeometric test of the overlap between the list of differentially expressed (DE) genes and $$S$$. Competitive, genes. The [metabolite enrichment post](/posts/2026-12-20-metabolite-enrichment-background) covers it and why its background matters.
2.  **Pre-ranked GSEA** (Subramanian et al. 2005), with fgsea (Korotkevich et al. 2021): rank all genes by the limma moderated $$t_i$$, walk down the list, step up at genes in $$S$$ and down at the others; the enrichment score (ES) is the largest deviation of the walk from zero. Competitive, genes.
3.  **camera** (Wu and Smyth 2012): the mean $$t$$ of the set against the others, with a variance inflation factor for the correlation between genes. Competitive, genes, correlation-aware.
4.  **fry**, a fast version of roast (Wu et al. 2010): rotates the residuals of the samples. Self-contained, samples.
5.  **GSVA** (Hänzelmann, Castelo and Guinney 2013) and 6. **ssGSEA** (Barbie et al. 2009), each followed by limma on the scores. They do not test anything themselves: they turn a $$p \times n$$ expression matrix into a sets $$\times$$ samples score matrix, which we test like any other variable.

**ssGSEA** works one sample at a time. Rank the genes of sample $$j$$ by expression, $$r_i = 1$$ for the lowest and $$r_i = p$$ for the highest, and walk down from the highest. At position $$\ell$$ of the walk,

$$
P^{\text{hit}}(\ell) = \frac{\sum_{i \in S,\ \text{pos}(i) \le \ell} r_i^{\alpha}}{\sum_{i \in S} r_i^{\alpha}}, \qquad
P^{\text{miss}}(\ell) = \frac{\#\{i \notin S : \text{pos}(i) \le \ell\}}{p - k},
$$

and the score is the sum of the difference over the whole walk,

$$
\text{ES}_j = \sum_{\ell = 1}^{p} \left[ P^{\text{hit}}(\ell) - P^{\text{miss}}(\ell) \right],
$$

with $$\alpha = 0.25$$ by default. With `normalize = TRUE` all scores of the run are divided by $$\max(\text{ES}) - \min(\text{ES})$$, the range over all samples and all sets.

**GSVA** first looks across samples. For each gene $$i$$ it estimates the cumulative distribution of its expression over the $$n$$ samples with a kernel (Gaussian for continuous data such as log-CPM, Poisson for counts, or the plain empirical CDF), and replaces $$x_{ij}$$ by where it falls in that distribution. Only then are genes ranked within each sample, and a GSEA-like walk gives the score, by default as the largest positive minus the largest negative deviation.

#### Intuitive explanation of the four questions

- ORA asks: *among the genes I called DE, are there more from this set than chance would give?*
- Pre-ranked GSEA asks: *do the genes of this set sit nearer the top (or bottom) of the ranked list than random genes do?*
- ssGSEA asks, for each sample: *are this set's genes among the most highly expressed genes of this sample?*
- GSVA asks, for each sample: *are this set's genes higher in this sample than in the other samples of the run, more so than the other genes?*

The last two are about one sample, not about the groups; the limma step after them makes the comparison, with samples as the units. And the GSVA question has "the other samples of the run" built into it.

### Simulating data where we know the answer

4,000 genes, 10 samples in each of two groups, expression on a log scale with standard deviation 1. Three gene sets of 50 genes are built with a known pattern:

- `small_all`: all 50 genes go up by 0.5 SD in group B. No single gene is easy to call.
- `few_large`: 5 of the 50 genes go up by 2.5 SD; the other 45 do not change.
- `correlated`: the 50 genes share a factor unrelated to the groups, so they are correlated (about 0.5) but do not change.

Outside these sets the treatment switches on 10% of the other genes (up by 1 SD), so the competitive tests have a background that moves. 20 `random` sets of 50 genes are drawn from those other genes: they are as DE as the genome, no more, no less.

``` r
sim_expr <- function(G = 4000, n = 10, k = 50, n_random = 20, rho = 0.5) {
  grp <- factor(rep(c("A", "B"), each = n))
  x <- matrix(rnorm(G * 2 * n), G, dimnames = list(sprintf("g%04d", 1:G), paste0(grp, rep(1:n, 2))))
  b <- grp == "B"
  small <- 1:k; few <- k + 1:k; corr <- 2 * k + 1:k; rest <- (3 * k + 1):G
  x[small, b] <- x[small, b] + 0.5                         # every gene up by half an SD
  x[few[1:5], b] <- x[few[1:5], b] + 2.5                   # 5 of 50 genes up a lot
  f <- rnorm(2 * n)                                        # a shared factor, unrelated to the groups
  x[corr, ] <- sqrt(rho) * matrix(f, k, 2 * n, byrow = TRUE) + sqrt(1 - rho) * x[corr, ]
  up <- sample(rest, round(0.1 * length(rest)))            # the treatment also switches on 10% of the rest
  x[up, b] <- x[up, b] + 1
  random <- replicate(n_random, sample(rest, k), simplify = FALSE)
  sets <- c(list(small_all = small, few_large = few, correlated = corr), random)
  names(sets)[-(1:3)] <- sprintf("random_%02d", 1:n_random)
  list(x = x, grp = grp, sets = lapply(sets, function(i) rownames(x)[i]), up = rownames(x)[up])
}
```

``` r
set.seed(15)
s <- sim_expr()
x <- s$x; grp <- s$grp; sets <- s$sets
dim(x)
```

    ## [1] 4000   20

``` r
lengths(sets)[1:5]
```

    ##  small_all  few_large correlated  random_01  random_02 
    ##         50         50         50         50         50

``` r
within_cor <- function(g) {                                # mean correlation between genes, group means removed
  e <- x[g, ] - t(apply(x[g, ], 1, ave, grp))
  r <- cor(t(e)); mean(r[upper.tri(r)])
}
round(sapply(sets[1:4], within_cor), 2)
```

    ##  small_all  few_large correlated  random_01 
    ##       0.00      -0.01       0.27       0.00

``` r
n_up <- sapply(sets, function(g) sum(g %in% s$up))         # genes truly switched on, outside the 3 built sets
summary(n_up[-(1:3)])
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    1.00    4.00    6.00    5.85    8.00    9.00

After removing the group means, the genes of `correlated` have a mean pairwise correlation of 0.27 in this dataset (0.5 in the population; with a single shared factor and 20 samples the realized value varies a lot between datasets); the other sets are close to 0. Each random set contains between 1 and 9 genes that the treatment switched on.

Every method starts from a gene-level analysis, so first limma on the 4,000 genes:

``` r
library(limma)
design <- model.matrix(~ grp)
fit <- eBayes(lmFit(x, design))
tt <- topTable(fit, coef = "grpB", number = Inf, sort.by = "none")
de <- rownames(tt)[tt$adj.P.Val < 0.05]
length(de)
```

    ## [1] 50

``` r
n_de <- sapply(sets, function(g) sum(g %in% de))
c(n_de[1:3], random_median = median(n_de[-(1:3)]))
```

    ##     small_all     few_large    correlated random_median 
    ##             1             5             0             0

Only 50 genes are DE at 5% FDR, although 440 are truly up: with 10 samples per group a shift of 1 SD is hard to call after multiple testing. Only 1 of the 50 genes of `small_all` made the list; `few_large` contributes all 5 of its strong genes, and the median random set 0. Fig 1 shows the moderated t-statistics of each set against the rest of the genes.

![fig 1: limma moderated t of the genes in each simulated set, against all other genes (grey); the dashed lines are the 5% FDR cut-offs](:gsea-gsva-ssgsea/t-fig-1.png)

*fig 1: limma moderated t of the genes in each simulated set, against all other genes (grey); the dashed lines are the 5% FDR cut-offs*

`small_all` is a whole cloud shifted up with few points past the cut-off. `few_large` has five genes far above it and 45 that look like noise. In this dataset the `correlated` set's t-statistics also sit together, a bit off zero: the genes move together, so by chance they all moved the same way.

### Six methods on one dataset

#### Over-representation

The hypergeometric p-value is the chance of drawing at least $$a$$ DE genes when drawing $$k$$ genes from $$N$$, of which $$K$$ are DE. `phyper()` gives it directly, and a one-sided Fisher test on the 2 × 2 table is the same test:

``` r
N <- nrow(x); K <- length(de)
ora_p <- sapply(sets, function(g) phyper(sum(g %in% de) - 1, K, N - K, length(g), lower.tail = FALSE))
tab <- table(in_set = rownames(x) %in% sets$few_large, DE = rownames(x) %in% de)
tab
```

    ##        DE
    ## in_set  FALSE TRUE
    ##   FALSE  3905   45
    ##   TRUE     45    5

``` r
c(phyper = ora_p[["few_large"]], fisher = fisher.test(tab, alternative = "greater")$p.value)
```

    ##       phyper       fisher 
    ## 0.0003452162 0.0003452162

#### Pre-ranked GSEA with fgsea

fgsea estimates its p-values by permuting genes, so the result changes slightly from run to run unless the seed is set.

``` r
library(fgsea)
stat <- setNames(tt$t, rownames(tt))
bp <- BiocParallel::SerialParam(progressbar = FALSE)   # serial and quiet; set.seed makes it repeatable
set.seed(1)
fg <- fgsea(sets, stat, BPPARAM = bp)
fg <- fg[match(names(sets), fg$pathway), ]
data.frame(fg[1:4, c("pathway", "ES", "NES", "pval")])
```

    ##      pathway         ES       NES         pval
    ## 1  small_all  0.5911714  2.037254 1.332334e-05
    ## 2  few_large  0.4689117  1.615931 1.100332e-02
    ## 3 correlated -0.3750130 -1.619144 5.680769e-03
    ## 4  random_01  0.2990190  1.030458 4.215080e-01

#### camera and fry

``` r
idx <- ids2indices(sets, rownames(x))
cam <- camera(x, idx, design, contrast = "grpB", sort = FALSE)
fr <- fry(x, idx, design, contrast = "grpB", sort = "none")
cbind(cam[1:4, c("Direction", "PValue")], fry_p = fr$PValue[1:4], fry_mixed_p = fr$PValue.Mixed[1:4])
```

    ##            Direction       PValue        fry_p  fry_mixed_p
    ## small_all         Up 6.736770e-06 3.113604e-07 8.762516e-09
    ## few_large         Up 1.610230e-01 3.091972e-04 8.213761e-18
    ## correlated      Down 9.735778e-03 5.008309e-01 5.969559e-01
    ## random_01         Up 7.340413e-01 4.022573e-02 6.878148e-05

fry reports two p-values: `PValue` for a directional change of the set (mostly up, or mostly down) and `PValue.Mixed` for genes changing in either direction.

#### GSVA and ssGSEA, then limma on the scores

``` r
library(GSVA)
gv <- gsva(gsvaParam(x, sets, kcdf = "Gaussian"), verbose = FALSE)
ss <- gsva(ssgseaParam(x, sets), verbose = FALSE)
dim(gv)
```

    ## [1] 23 20

``` r
round(gv[1:4, c("A1", "A2", "B1", "B2")], 2)
```

    ##               A1    A2    B1    B2
    ## small_all  -0.02 -0.33  0.30  0.39
    ## few_large  -0.01 -0.09 -0.07  0.11
    ## correlated  0.40  0.54  0.26  0.29
    ## random_01   0.06 -0.24  0.24 -0.01

``` r
round(ss[1:4, c("A1", "A2", "B1", "B2")], 2)
```

    ##              A1   A2   B1   B2
    ## small_all  0.26 0.12 0.41 0.49
    ## few_large  0.06 0.07 0.16 0.19
    ## correlated 0.37 0.42 0.14 0.19
    ## random_01  0.15 0.03 0.23 0.16

``` r
score_test <- function(sc, d = design, coef = "grpB")
  topTable(eBayes(lmFit(sc, d)), coef = coef, number = Inf, sort.by = "none")
gv_t <- score_test(gv); ss_t <- score_test(ss)
```

The score matrices have one row per set and one column per sample, and limma treats them like a tiny expression matrix of 23 "genes". Here are all six methods side by side, for the four sets and as the median over the 20 random sets:

``` r
one <- data.frame(ORA = ora_p, fgsea = fg$pval, camera = cam$PValue, fry = fr$PValue,
                  fry_mixed = fr$PValue.Mixed, GSVA_limma = gv_t$P.Value, ssGSEA_limma = ss_t$P.Value,
                  row.names = names(sets))
signif(rbind(one[1:4, ], random_median = apply(one[-(1:3), ], 2, median)), 2)
```

    ##                   ORA   fgsea  camera     fry fry_mixed GSVA_limma ssGSEA_limma
    ## small_all     0.47000 1.3e-05 6.7e-06 3.1e-07   8.8e-09    1.1e-07      1.2e-06
    ## few_large     0.00035 1.1e-02 1.6e-01 3.1e-04   8.2e-18    8.4e-01      1.6e-01
    ## correlated    1.00000 5.7e-03 9.7e-03 5.0e-01   6.0e-01    1.9e-01      1.7e-01
    ## random_01     0.47000 4.2e-01 7.3e-01 4.0e-02   6.9e-05    5.0e-01      6.5e-01
    ## random_median 1.00000 4.8e-01 6.3e-01 6.4e-02   7.0e-03    5.9e-01      4.0e-01

ORA misses `small_all` (p = 0.47) because only 1 of its genes passed the DE cut-off, while every method that uses all genes finds it with p-values of 1.3e-05 or smaller. The `correlated` set, which does not change at all, gets p = 0.0057 from fgsea and 0.0097 from camera. fry's mixed p-value for the random sets has a median of 0.007. One dataset can be lucky, so we will repeat this 100 times; first the score itself.

### ssGSEA by hand

The formula in the Background is a few lines of R. Rank the genes of one sample, walk down from the top, and add up the difference between the weighted hits and the misses:

``` r
ssgsea_by_hand <- function(expr, set, alpha = 0.25) {
  r <- rank(expr)                                  # 1 = lowest, p = highest
  o <- order(r, decreasing = TRUE)                 # walk from the most expressed gene down
  hit <- names(expr)[o] %in% set
  w <- r[o]^alpha * hit
  p_hit <- cumsum(w) / sum(w)
  p_miss <- cumsum(!hit) / sum(!hit)
  sum(p_hit - p_miss)
}
ss_raw <- gsva(ssgseaParam(x, sets, normalize = FALSE), verbose = FALSE)
c(by_hand = ssgsea_by_hand(x[, "B1"], sets$small_all), GSVA = ss_raw["small_all", "B1"])
```

    ##  by_hand     GSVA 
    ## 719.6094 719.6094

``` r
hand_all <- sapply(colnames(x), function(j) sapply(sets, function(g) ssgsea_by_hand(x[, j], g)))
all.equal(hand_all, ss_raw[names(sets), colnames(x)])
```

    ## [1] TRUE

The hand version matches the GSVA package for every set and sample. The default `normalize = TRUE` only divides by the range of the whole score matrix:

``` r
rng <- diff(range(ss_raw))
rng
```

    ## [1] 1750.701

``` r
all.equal(ss, ss_raw / rng)
```

    ## [1] TRUE

``` r
all.equal(score_test(ss)$t, score_test(ss_raw)$t)  # limma t is unchanged by a constant scale
```

    ## [1] TRUE

So within one run, normalizing ssGSEA scores changes nothing in the limma test: every score is divided by the same 1750.7. What it does change is comparability between runs, which we come back to below.

Fig 2 shows the walk for `small_all` in one sample of each group. The score is the area between the curve and zero, so it adds up evidence over the whole list instead of taking the peak as GSEA does.

![fig 2: the ssGSEA running difference P\_hit - P\_miss for the small\_all set in samples A1 and B1, genes ordered from highest to lowest expression; the score is the area under each curve](:gsea-gsva-ssgsea/walk-fig-1.png)

*fig 2: the ssGSEA running difference P\_hit - P\_miss for the small\_all set in samples A1 and B1, genes ordered from highest to lowest expression; the score is the area under each curve*

### 100 datasets: how often each method calls each kind of set

Now the whole analysis on 100 independent datasets from the same simulation. For each method I record the p-value of each set, and call the set at $$p < 0.05$$ (one set at a time, no multiple testing correction, so 5% is the target for sets that should not be called). I add three variants: camera with the inter-gene correlation estimated from the data (`inter.gene.cor = NA`) instead of its default preset of 0.01, and GSVA and ssGSEA scores tested with an ordinary t-test instead of limma's moderated one. I also keep the mean $$t$$ of each set.

{% capture text-capture %}

``` r
run_once <- function(seed) {
  set.seed(seed)
  s <- sim_expr(); x <- s$x; sets <- s$sets
  design <- model.matrix(~ s$grp)
  tt <- topTable(eBayes(lmFit(x, design)), coef = 2, number = Inf, sort.by = "none")
  de <- rownames(tt)[tt$adj.P.Val < 0.05]
  ora <- sapply(sets, function(g) phyper(sum(g %in% de) - 1, length(de), nrow(x) - length(de), length(g), lower.tail = FALSE))
  set.seed(seed)
  fg <- fgsea(sets, setNames(tt$t, rownames(tt)), BPPARAM = bp)
  idx <- ids2indices(sets, rownames(x))
  fr <- fry(x, idx, design, contrast = 2, sort = "none")
  gv <- lmFit(gsva(gsvaParam(x, sets, kcdf = "Gaussian"), verbose = FALSE), design)
  ss <- lmFit(gsva(ssgseaParam(x, sets), verbose = FALSE), design)
  ordinary_p <- function(f) 2 * pt(-abs(f$coef[, 2] / f$stdev.unscaled[, 2] / f$sigma), f$df.residual)
  data.frame(seed = seed, set = names(sets), mean_t = sapply(sets, function(g) mean(tt[g, "t"])),
             n_up = sapply(sets, function(g) sum(g %in% s$up)),
             `ORA` = ora,
             `fgsea` = fg$pval[match(names(sets), fg$pathway)],
             `camera (default)` = camera(x, idx, design, contrast = 2, sort = FALSE)$PValue,
             `camera (estimated correlation)` = camera(x, idx, design, contrast = 2, sort = FALSE, inter.gene.cor = NA)$PValue,
             `fry` = fr$PValue, `fry (mixed)` = fr$PValue.Mixed,
             `GSVA + limma` = eBayes(gv)$p.value[, 2], `GSVA + ordinary t` = ordinary_p(gv),
             `ssGSEA + limma` = eBayes(ss)$p.value[, 2], `ssGSEA + ordinary t` = ordinary_p(ss),
             check.names = FALSE)
}
f_reps <- "data/gsea-gsva-ssgsea_sim_reps.rds"
if (!file.exists(f_reps)) saveRDS(do.call(rbind, lapply(1:100, run_once)), f_reps)
reps <- readRDS(f_reps)
reps$type <- factor(ifelse(grepl("^random", reps$set), "random", reps$set),
                    levels = c("small_all", "few_large", "correlated", "random"))
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-reps" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
methods <- setdiff(names(reps), c("seed", "set", "mean_t", "n_up", "type"))
rate <- sapply(levels(reps$type), function(ty) colMeans(reps[reps$type == ty, methods] < 0.05))
round(rate, 2)
```

    ##                                small_all few_large correlated random
    ## ORA                                    0      1.00       0.01   0.02
    ## fgsea                                  1      0.76       0.61   0.05
    ## camera (default)                       1      0.26       0.54   0.02
    ## camera (estimated correlation)         1      0.36       0.03   0.03
    ## fry                                    1      0.95       0.06   0.37
    ## fry (mixed)                            1      1.00       0.07   0.63
    ## GSVA + limma                           1      0.05       0.12   0.08
    ## GSVA + ordinary t                      1      0.06       0.06   0.08
    ## ssGSEA + limma                         1      0.34       0.10   0.10
    ## ssGSEA + ordinary t                    1      0.35       0.04   0.10

![fig 3: share of 100 simulated datasets in which each method called each kind of set at p &lt; 0.05; for the correlated and random sets anything above 5% is a false positive under the competitive null](:gsea-gsva-ssgsea/reps-fig-1.png)

*fig 3: share of 100 simulated datasets in which each method called each kind of set at p &lt; 0.05; for the correlated and random sets anything above 5% is a false positive under the competitive null*

Fig 3 is the main result of the simulation. Read it one column at a time.

- **All genes a little (`small_all`)**: every method that uses all genes found it in every dataset; ORA found it in 0%. A cut-off on single genes throws away exactly the signal this set has.
- **A few genes a lot (`few_large`)**: the opposite. ORA found it in 100% of the datasets and fgsea in 76%, the methods that average over the whole set much less often: camera 26%, ssGSEA 34%, GSVA 5%. Five strong genes are diluted by 45 silent ones, and against a genome where 10% of the genes also go up, the set as a whole is only slightly more "up" than a random set. fry, which does not compare with the genome, called it 95% of the time.
- **Correlated, no change**: fgsea called it in 61% of the datasets and camera with its default settings in 54%, against a target of 5%. Everything that tests across samples stayed much closer to 5%.
- **Random sets**: every competitive method stayed at or below 5%. fry called 37% of them and fry (mixed) 63%: they are self-contained, and a random set here does contain about 5 truly changed genes.

The last two columns need a closer look.

### Why correlated genes break the gene-permutation null

The test statistic of camera is the mean $$t$$ of the set, and GSEA's ES behaves much like it. If the $$k$$ genes were independent, the mean of their $$t$$-statistics would have a variance of about $$1/k$$ under the null. If every pair has correlation $$\rho$$, the variance is

$$
\operatorname{Var}(\bar t) \approx \frac{1 + (k - 1)\rho}{k},
$$

which is $$1 + (k-1)\rho$$ times larger: the variance inflation factor. With $$k = 50$$ and $$\rho = 0.5$$ that is $$25.5$$. Gene permutation builds its null from random genes, which are nearly independent, so it uses a null distribution about five times too narrow (in SD). Our 100 datasets show it:

``` r
k <- 50; rho <- 0.5
c(theory_correlated = sqrt((1 + (k - 1) * rho) / k), theory_independent = sqrt(1 / k),
  observed_correlated = sd(reps$mean_t[reps$type == "correlated"]),
  observed_random = sd(reps$mean_t[reps$type == "random"] - ave(reps$mean_t[reps$type == "random"], reps$seed[reps$type == "random"])))
```

    ##   theory_correlated  theory_independent observed_correlated     observed_random 
    ##           0.7141428           0.1414214           0.7537713           0.1661505

The last value is the SD of a random set's mean $$t$$ around the average of the random sets of the same dataset (the background shift of 10% up genes is the same for all of them). Fig 4 shows the two distributions.

![fig 4: mean moderated t of the correlated set (100 datasets) and of the random sets (2,000), each centred on the average of the random sets of its dataset](:gsea-gsva-ssgsea/mean-t-fig-1.png)

*fig 4: mean moderated t of the correlated set (100 datasets) and of the random sets (2,000), each centred on the average of the random sets of its dataset*

The fix inside the competitive framework is to estimate the correlation, which is what camera was designed for. But since limma 3.30.0 (2016) camera uses a preset correlation of 0.01 unless told otherwise, reasonable for typical gene sets but not for a set like this one. With `inter.gene.cor = NA` it estimates the correlation of each set and its false positive rate for the correlated set drops to 3%. The price is power: it called `few_large` in 36% of the datasets.

GSVA and ssGSEA followed by limma avoid most of this, because the samples are the units: a set whose genes move together gets a score that moves a lot from sample to sample, and the test sees that variance. They were still above 5% for `correlated` (GSVA 12%, ssGSEA 10%), and the ordinary t-test rows show why: 6% and 4%. limma's empirical Bayes step shrinks each set's variance towards the typical variance of all sets. The correlated set's score varies far more than the others, so its variance is shrunk downwards and its p-value is too small. In our first dataset:

``` r
ef <- eBayes(lmFit(gv, design))
round(c(sd_correlated = ef$sigma[["correlated"]], sd_median_other_sets = median(ef$sigma[-3]),
        sd_after_moderation = sqrt(ef$s2.post[["correlated"]])), 3)
```

    ##        sd_correlated sd_median_other_sets  sd_after_moderation 
    ##                0.391                0.132                0.325

With thousands of genes that borrowing helps; with 23 (or 50 Hallmark) sets of very different variability it can hurt, and `eBayes(robust = TRUE)` or an ordinary t-test is worth a look.

### Competitive or self-contained: the random sets

A random set of 50 genes from this genome contains about 5 genes that the treatment really switched on. So the self-contained null, "no gene in the set changes", is false for almost every random set, and fry (mixed) rejects it in 63% of the sets. That is not a false positive; it answers a different question. The competitive null, "the set changes no more than the rest of the genes", is true for a random set, and ORA, fgsea and camera reject it at or below the 5% rate.

GSVA and ssGSEA sit in between (8% and 10%). Their scores are competitive by construction, because genes are ranked against the other genes within each sample: when 10% of the whole genome goes up, the ranks of a random set do not move on average. But the test is across samples, for this particular set of genes. A random set that happened to draw 9 switched-on genes instead of the average 5 really is a bit more up than the genome in every B sample, and one that drew 1 is a bit less up; a test with 20 samples can see that. Gene permutation, in contrast, treats the draw of genes itself as the randomness. The 2,000 random sets, grouped by how many switched-on genes they drew:

``` r
rs <- reps[reps$type == "random", ]
nup_group <- cut(rs$n_up, c(-1, 3, 6, 50), labels = c("0-3", "4-6", "7 or more"))
cols <- c("fgsea", "camera (default)", "GSVA + limma", "ssGSEA + limma")
round(sapply(levels(nup_group), function(l) colMeans(rs[nup_group == l, cols] < 0.05)), 2)
```

    ##                   0-3  4-6 7 or more
    ## fgsea            0.06 0.02      0.10
    ## camera (default) 0.04 0.00      0.02
    ## GSVA + limma     0.13 0.05      0.10
    ## ssGSEA + limma   0.17 0.05      0.13

``` r
table(nup_group)
```

    ## nup_group
    ##       0-3       4-6 7 or more 
    ##       483      1058       459

Random sets near the average were called by GSVA and ssGSEA at about the nominal rate (5% and 5%), and those far from it more often: 13% and 17% with 0-3 switched-on genes, 10% and 13% with 7 or more. fgsea shows the same pattern more weakly, and camera hardly reacts. So the "excess" calls of GSVA and ssGSEA on random sets are not noise: they are sets that really did move differently from the genome in these samples, by the luck of which genes they contain. Whether that counts as a finding depends on whether you see the genes of a set as fixed or as a sample from the genome, Goeman and Bühlmann's distinction between sampling subjects and sampling genes.

### GSVA scores depend on the other samples; ssGSEA scores do not

GSVA's first step estimates each gene's distribution across the samples of the run. Change the samples and every score can change. Here are the scores of sample A1 from the full run of 20 samples, and from a run on the 10 samples of group A only:

``` r
a_only <- grp == "A"
gv_A <- gsva(gsvaParam(x[, a_only], sets, kcdf = "Gaussian"), verbose = FALSE)
ss_A <- gsva(ssgseaParam(x[, a_only], sets), verbose = FALSE)
ss_raw_A <- gsva(ssgseaParam(x[, a_only], sets, normalize = FALSE), verbose = FALSE)
ss_22 <- gsva(ssgseaParam(x, sets[-3]), verbose = FALSE)          # all samples, without the correlated set
a1 <- data.frame(GSVA_all = gv[, "A1"], GSVA_A_only = gv_A[, "A1"],
                 ssGSEA_all = ss_raw[, "A1"], ssGSEA_A_only = ss_raw_A[, "A1"])
round(a1[1:4, ], 3)
```

    ##            GSVA_all GSVA_A_only ssGSEA_all ssGSEA_A_only
    ## small_all    -0.018       0.208    462.841       462.841
    ## few_large    -0.010      -0.055    111.896       111.896
    ## correlated    0.403       0.309    652.660       652.660
    ## random_01     0.063       0.075    259.242       259.242

``` r
c(GSVA = max(abs(gv[, "A1"] - gv_A[, "A1"])), ssGSEA_raw = max(abs(ss_raw[, "A1"] - ss_raw_A[, "A1"])))
```

    ##       GSVA ssGSEA_raw 
    ##  0.2259804  0.0000000

``` r
c(range_all = diff(range(ss_raw)), range_A_only = diff(range(ss_raw_A)), range_without_correlated = diff(range(ss_raw[-3, ])))
```

    ##                range_all             range_A_only range_without_correlated 
    ##                 1750.701                 1750.701                 1066.995

``` r
pos <- function(v) { w <- which(ss_raw == v, arr.ind = TRUE); paste(rownames(ss_raw)[w[1]], "in", colnames(ss_raw)[w[2]]) }
c(highest = pos(max(ss_raw)), lowest = pos(min(ss_raw)))
```

    ##            highest             lowest 
    ## "correlated in A8" "correlated in A4"

The raw ssGSEA score of A1 is identical in both runs: it only uses A1's own expression values. GSVA's score for `small_all` in A1 moved from -0.02 to 0.21. In the full run, A1's `small_all` genes are low compared with the B samples, where they are up, so the score is negative. In the A-only run there are no B samples to compare with, and A1 is an ordinary member of its group.

The normalized ssGSEA scores sit in between. Each run divides by the range of its own score matrix. Here that range happens to be the same with group A only (1750.7), because the highest and the lowest score of the whole run both come from A samples. Drop that set from the run, and the range falls to 1067, so every normalized score of every sample is multiplied by 1.64. The ranking of samples and the limma test do not change, but the numbers depend on which samples and which sets were in the run, and are not comparable between runs.

![fig 5: scores of sample A1 from the full run (x) against a smaller run (y): GSVA and raw ssGSEA run on the 10 samples of group A only; normalized ssGSEA run on all samples but without the correlated set; the dashed line is y = x](:gsea-gsva-ssgsea/subset-fig-1.png)

*fig 5: scores of sample A1 from the full run (x) against a smaller run (y): GSVA and raw ssGSEA run on the 10 samples of group A only; normalized ssGSEA run on all samples but without the correlated set; the dashed line is y = x*

In practice: a GSVA score only means something relative to the samples it was computed with. Score all samples of a study in one run, don't score new samples alone and compare them with old scores, and think twice before running GSVA per batch or per tissue.

### Does it hold on real data?

The `airway` data (Himes et al. 2014) are RNA-seq counts from primary human airway smooth muscle cells of four donors, each left untreated or treated with the glucocorticoid dexamethasone: 8 samples, a paired design. They come with the Bioconductor package airway. The gene sets are the 50 MSigDB Hallmark sets (Liberzon et al. 2015) from the msigdbr package.

``` r
library(airway); library(edgeR); library(SummarizedExperiment)
data(airway)
cnt <- assay(airway)
cd <- as.data.frame(colData(airway))[, c("cell", "dex")]
cd$dex <- relevel(cd$dex, "untrt")
dim(cnt)
```

    ## [1] 63677     8

``` r
cd
```

    ##               cell   dex
    ## SRR1039508  N61311 untrt
    ## SRR1039509  N61311   trt
    ## SRR1039512 N052611 untrt
    ## SRR1039513 N052611   trt
    ## SRR1039516 N080611 untrt
    ## SRR1039517 N080611   trt
    ## SRR1039520 N061011 untrt
    ## SRR1039521 N061011   trt

``` r
round(colSums(cnt) / 1e6, 1)                                     # library sizes, millions of reads
```

    ## SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516 SRR1039517 SRR1039520 
    ##       20.6       18.8       25.3       15.2       24.4       30.8       19.1 
    ## SRR1039521 
    ##       21.2

The usual voom-limma analysis, with the donor in the design:

``` r
y <- DGEList(cnt)
keep <- filterByExpr(y, group = cd$dex)
y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
design_a <- model.matrix(~ cell + dex, cd)
v <- voom(y, design_a)
tt_a <- topTable(eBayes(lmFit(v, design_a)), coef = "dextrt", number = Inf, sort.by = "none")
c(genes = nrow(v), DE = sum(tt_a$adj.P.Val < 0.05), share_DE = round(mean(tt_a$adj.P.Val < 0.05), 2))
```

    ##    genes       DE share_DE 
    ## 15926.00  5014.00     0.31

Dexamethasone changes a lot: 31% of the 15,926 expressed genes are DE at 5% FDR. That is the situation where competitive and self-contained tests part ways.

airway's rows are Ensembl gene IDs. msigdbr gives each set member's Ensembl ID next to its symbol, so the sets can be built in Ensembl IDs directly, with no separate mapping step (the [ID mapping post](/posts/2026-12-20-id-mapping-multiomics) is about what goes wrong when there is one):

``` r
library(msigdbr)
h <- as.data.frame(msigdbr(species = "Homo sapiens", collection = "H"))
c(sets = length(unique(h$gs_name)), members = nrow(h), ensembl_ids = length(unique(h$ensembl_gene)))
```

    ##        sets     members ensembl_ids 
    ##          50        7331        4391

``` r
unique(h$db_version)
```

    ## [1] "2026.2.Hs"

``` r
c(in_airway = mean(unique(h$ensembl_gene) %in% rownames(cnt)),
  expressed = mean(unique(h$ensembl_gene) %in% rownames(v)))
```

    ## in_airway expressed 
    ## 0.9954452 0.7979959

``` r
hsets <- lapply(split(h$ensembl_gene, h$gs_name), function(g) intersect(g, rownames(v)))
names(hsets) <- sub("HALLMARK_", "", names(hsets))
summary(lengths(hsets))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   19.00   80.75  138.00  120.40  162.75  199.00

``` r
symbol <- setNames(h$gene_symbol, h$ensembl_gene)                # for printing genes only
```

99.5% of the Hallmark genes are in airway's annotation, and 80% are expressed well enough to pass `filterByExpr()`. Only the expressed genes go into the sets, and they are also the universe for ORA. The same six methods:

{% capture text-capture %}

``` r
de_a <- rownames(tt_a)[tt_a$adj.P.Val < 0.05]
N_a <- nrow(tt_a); K_a <- length(de_a)
ora_a <- sapply(hsets, function(g) phyper(sum(g %in% de_a) - 1, K_a, N_a - K_a, length(g), lower.tail = FALSE))
set.seed(2)
fg_a <- fgsea(hsets, setNames(tt_a$t, rownames(tt_a)), BPPARAM = bp)
fg_a <- fg_a[match(names(hsets), fg_a$pathway), ]
idx_a <- ids2indices(hsets, rownames(v))
cam_a <- camera(v, idx_a, design_a, contrast = "dextrt", sort = FALSE)
fr_a <- fry(v, idx_a, design_a, contrast = "dextrt", sort = "none")
gv_a <- gsva(gsvaParam(v$E, hsets, kcdf = "Gaussian"), verbose = FALSE)
ss_a <- gsva(ssgseaParam(v$E, hsets), verbose = FALSE)
gv_at <- score_test(gv_a[names(hsets), ], design_a, "dextrt")
ss_at <- score_test(ss_a[names(hsets), ], design_a, "dextrt")
fdr_a <- data.frame(ORA = p.adjust(ora_a, "BH"), fgsea = fg_a$padj, camera = cam_a$FDR, fry = fr_a$FDR,
                    fry_mixed = fr_a$FDR.Mixed, GSVA_limma = gv_at$adj.P.Val, ssGSEA_limma = ss_at$adj.P.Val,
                    row.names = names(hsets))
dir_a <- data.frame(ORA = 0, fgsea = sign(fg_a$NES), camera = ifelse(cam_a$Direction == "Up", 1, -1),
                    fry = ifelse(fr_a$Direction == "Up", 1, -1), fry_mixed = 0,
                    GSVA_limma = sign(gv_at$logFC), ssGSEA_limma = sign(ss_at$logFC), row.names = names(hsets))
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-airway-methods" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
colSums(fdr_a < 0.05)
```

    ##          ORA        fgsea       camera          fry    fry_mixed   GSVA_limma 
    ##           33           14            1           16           50           15 
    ## ssGSEA_limma 
    ##           21

![fig 6: Hallmark sets called at FDR &lt; 0.05 in airway (dexamethasone vs untreated) by each method; sets ordered by fgsea NES; ORA and fry (mixed) have no direction](:gsea-gsva-ssgsea/airway-fig-1.png)

*fig 6: Hallmark sets called at FDR &lt; 0.05 in airway (dexamethasone vs untreated) by each method; sets ordered by fgsea NES; ORA and fry (mixed) have no direction*

Fig 6 has the same structure as the simulation, at a larger scale:

- fry (mixed) calls all 50 sets. With 31% of genes DE, every Hallmark set contains DE genes, so the self-contained null is false everywhere. It is a correct answer to a question nobody asked.
- ORA calls 33 sets, more than any other competitive method. With a DE list this long, it partly reflects which sets have genes that are easy to call. Across all 50 sets the link between ORA's p-value and the set's mean expression is weak (Spearman correlation 0.10), but it shows at the top. The DE rate rises with expression in these data, from 18% of the least expressed fifth of genes to 41% of the most expressed fifth, and the set ORA ranks first, EPITHELIAL\_MESENCHYMAL\_TRANSITION (p = 1.4e-19), has the highest mean expression of all 50 sets (6.9 log-CPM against a median gene of 3.8). fgsea gives it FDR 0.072. This is the background problem of the [metabolite enrichment post](/posts/2026-12-20-metabolite-enrichment-background) in another form: what matters is not only which genes were measured but which could have been called.
- camera calls 1: when a third of the genome moves, few sets' mean t stands out from the rest by enough.
- fgsea, fry, GSVA and ssGSEA call 14, 16, 15 and 21 sets. They overlap only in part, but they never disagree on the direction:

``` r
four <- c("fgsea", "fry", "GSVA_limma", "ssGSEA_limma")
called <- fdr_a[, four] < 0.05
dirs <- apply(dir_a[, four] * called, 1, function(d) length(unique(d[d != 0])))
c(called_by_any = sum(rowSums(called) > 0), called_by_all_four = sum(rowSums(called) == 4),
  called_up_by_one_and_down_by_another = sum(dirs > 1))
```

    ##                        called_by_any                   called_by_all_four 
    ##                                   27                                    7 
    ## called_up_by_one_and_down_by_another 
    ##                                    0

Which genes drive a call? The fgsea leading edge of the TNF-alpha/NF-kB set, translated to symbols with msigdbr's own columns:

``` r
le <- fg_a$leadingEdge[[match("TNFA_SIGNALING_VIA_NFKB", fg_a$pathway)]]
unname(symbol[head(le, 12)])
```

    ##  [1] "DUSP1"   "DNAJB4"  "PER1"    "PTX3"    "TSC22D1" "NR4A3"   "CEBPD"  
    ##  [8] "PDLIM5"  "ATF3"    "IRS2"    "KLF9"    "MAFF"

``` r
round(fdr_a["TNFA_SIGNALING_VIA_NFKB", ], 4)
```

    ##                         ORA fgsea camera  fry fry_mixed GSVA_limma ssGSEA_limma
    ## TNFA_SIGNALING_VIA_NFKB   0 1e-04 0.1886 0.03     1e-04     0.0701            0

The set is called by ORA (which has no direction) and called up by fgsea, fry and ssGSEA, but not by camera or GSVA. Its leading edge includes *DUSP1*, *PER1* and *KLF9*, well-known glucocorticoid-induced genes. Glucocorticoids are anti-inflammatory, so "TNF-alpha signalling up" should not be read as more inflammation: an enrichment result names a set of genes that moved, not the state of a pathway.

#### GSVA and ssGSEA on airway

Why do GSVA and ssGSEA give such different numbers for the same samples? Look at what the average score of a set tracks:

``` r
set_expr <- sapply(hsets, function(g) mean(tt_a[g, "AveExpr"]))
ss_raw_a <- gsva(ssgseaParam(v$E, hsets, normalize = FALSE), verbose = FALSE)[names(hsets), ]
c(ssGSEA_vs_expression = cor(rowMeans(ss_raw_a), set_expr, method = "spearman"),
  GSVA_vs_expression = cor(rowMeans(gv_a[names(hsets), ]), set_expr, method = "spearman"))
```

    ## ssGSEA_vs_expression   GSVA_vs_expression 
    ##           0.97829532           0.05066026

``` r
round(summary(rowMeans(gv_a)), 3)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  -0.038  -0.011  -0.003  -0.004   0.003   0.015

The mean ssGSEA score of a set has a Spearman correlation of 0.98 with the set's mean expression: a raw ssGSEA score mostly says "these genes are highly expressed", the same in every sample, plus a small sample-to-sample part that the limma test uses. GSVA's per-gene step removes that level, so its scores average close to 0 for every set. The two are on different scales by design, and their raw values should not be compared.

Is GSVA's dependence on the run visible in airway? Score the 4 untreated samples alone and compare with the full run:

``` r
untrt <- cd$dex == "untrt"
gv_u <- gsva(gsvaParam(v$E[, untrt], hsets, kcdf = "Gaussian"), verbose = FALSE)
ss_u <- gsva(ssgseaParam(v$E[, untrt], hsets, normalize = FALSE), verbose = FALSE)
s1 <- "SRR1039508"
c(GSVA_cor = cor(gv_a[names(hsets), s1], gv_u[names(hsets), s1]),
  GSVA_max_change = max(abs(gv_a[names(hsets), s1] - gv_u[names(hsets), s1])),
  ssGSEA_max_change = max(abs(ss_raw_a[, s1] - ss_u[names(hsets), s1])))
```

    ##          GSVA_cor   GSVA_max_change ssGSEA_max_change 
    ##         0.8401591         0.2701612         0.0000000

For the untreated sample SRR1039508, the GSVA scores from the two runs have a correlation of only 0.84, and the largest change is 0.27 on a scale that runs from about -1 to 1. With four or eight samples each gene's distribution is estimated from very few values, so GSVA scores of small studies move a lot with the choice of samples. The raw ssGSEA scores do not change at all.

#### The kernel: what GSVA's `kcdf` does

GSVA's `kcdf` says how to estimate each gene's distribution: `"Gaussian"` for continuous values like log-CPM, `"Poisson"` for integer counts, `"none"` for the empirical CDF (meant for large sample sizes). The tempting shortcut for RNA-seq is to give GSVA the raw counts with `kcdf = "Poisson"`. But the airway libraries range from 15.2 to 30.8 million reads, and GSVA does not normalize for that.

``` r
norm_counts <- round(cpm(y) * mean(y$samples$lib.size) / 1e6)       # counts scaled to a common library size
gv_k <- list(
  gaussian_logcpm = gv_a,
  poisson_raw_counts = gsva(gsvaParam(cnt[keep, ], hsets, kcdf = "Poisson"), verbose = FALSE),
  poisson_norm_counts = gsva(gsvaParam(norm_counts, hsets, kcdf = "Poisson"), verbose = FALSE),
  none_logcpm = gsva(gsvaParam(v$E, hsets, kcdf = "none"), verbose = FALSE))
kt <- lapply(gv_k, function(sc) score_test(sc[names(hsets), ], design_a, "dextrt"))
sapply(kt, function(r) sum(r$adj.P.Val < 0.05))
```

    ##     gaussian_logcpm  poisson_raw_counts poisson_norm_counts         none_logcpm 
    ##                  15                   3                  16                  11

``` r
round(cor(sapply(kt, `[[`, "t")), 2)
```

    ##                     gaussian_logcpm poisson_raw_counts poisson_norm_counts
    ## gaussian_logcpm                1.00               0.84                1.00
    ## poisson_raw_counts             0.84               1.00                0.85
    ## poisson_norm_counts            1.00               0.85                1.00
    ## none_logcpm                    0.99               0.85                0.99
    ##                     none_logcpm
    ## gaussian_logcpm            0.99
    ## poisson_raw_counts         0.85
    ## poisson_norm_counts        0.99
    ## none_logcpm                1.00

![fig 7: limma t-statistics of the 50 Hallmark GSVA scores in airway: Gaussian kernel on log-CPM (x) against the Poisson kernel on raw counts and on counts scaled to a common library size (y)](:gsea-gsva-ssgsea/kcdf-fig-1.png)

*fig 7: limma t-statistics of the 50 Hallmark GSVA scores in airway: Gaussian kernel on log-CPM (x) against the Poisson kernel on raw counts and on counts scaled to a common library size (y)*

The kernel itself matters little: Gaussian on log-CPM, Poisson on scaled counts and the empirical CDF give t-statistics with correlations of 0.995 and 0.991. What matters is the input. Poisson on raw counts calls 3 sets instead of 15, and its t-statistics correlate only 0.84 with the others (fig 7): the library size differences end up in the scores as extra noise. Whatever the kernel, give GSVA data that are already normalized between samples.

### Conclusion

ORA, GSEA, GSVA and ssGSEA are not four implementations of one idea. ORA looks only at genes past a cut-off, so it finds sets driven by a few strong genes and missed, in 100% of our datasets, a set where every gene moved a little and which every other method found every time. Pre-ranked GSEA uses every gene but treats genes as the random units, so a correlated set that did not change was called in 61% of the datasets; camera with its correlation estimated, or a sample-level test, fixes that. GSVA and ssGSEA give a score per sample and limma makes the test. ssGSEA's score compares the genes of one sample with each other and ignores the other samples; GSVA's compares a sample with the other samples of the run and changes when they change. Self-contained tests such as fry reject nearly every set when a treatment changes much of the genome: in airway all 50 Hallmark sets. Decide which question you are asking before choosing the method.

| Method | Question | Null | Random unit | Correlated genes | Score depends on other samples |
|------------|------------|------------|------------|------------|------------|
| ORA (hypergeometric) | are DE genes concentrated in the set? | competitive | genes | assumes independent genes | not a score |
| pre-ranked GSEA (fgsea) | does the set sit at the top or bottom of the ranked list? | competitive | genes | false positives | not a score |
| camera | does the set's mean t differ from the other genes'? | competitive | genes, corrected | handled if `inter.gene.cor = NA` | not a score |
| fry / roast | do the set's genes change (together, or in either direction)? | self-contained | samples (rotation) | handled | not a score |
| ssGSEA + limma | are the set's genes high within each sample, and does that differ by group? | competitive within sample, tested across samples | samples | mostly handled | no (raw); normalized scores scale with the run |
| GSVA + limma | is the set higher in this sample than in the others, and does that differ by group? | competitive within sample, tested across samples | samples | mostly handled | yes |

Practical advice: use the universe of genes that could have been called for ORA; set a seed for fgsea; prefer camera with `inter.gene.cor = NA` or a sample-level test when a set's genes are strongly correlated; run GSVA once on all samples of a study, on normalized data; and don't compare raw GSVA and ssGSEA scores with each other or across runs.

### References:

- Goeman JJ, Bühlmann P. 2007. Analyzing gene expression data in terms of gene sets: methodological issues. Bioinformatics 23:980–987. <https://doi.org/10.1093/bioinformatics/btm051>
- Subramanian A, Tamayo P, Mootha VK, et al. 2005. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. PNAS 102:15545–15550. <https://doi.org/10.1073/pnas.0506580102>
- Korotkevich G, Sukhov V, Budin N, et al. 2021. Fast gene set enrichment analysis. bioRxiv 060012. <https://doi.org/10.1101/060012>
- Barbie DA, Tamayo P, Boehm JS, et al. 2009. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature 462:108–112. <https://doi.org/10.1038/nature08460>
- Hänzelmann S, Castelo R, Guinney J. 2013. GSVA: gene set variation analysis for microarray and RNA-Seq data. BMC Bioinformatics 14:7. <https://doi.org/10.1186/1471-2105-14-7>
- Wu D, Smyth GK. 2012. Camera: a competitive gene set test accounting for inter-gene correlation. Nucleic Acids Research 40:e133. <https://doi.org/10.1093/nar/gks461>
- Wu D, Lim E, Vaillant F, et al. 2010. ROAST: rotation gene set tests for complex microarray experiments. Bioinformatics 26:2176–2182. <https://doi.org/10.1093/bioinformatics/btq401>
- Ritchie ME, Phipson B, Wu D, et al. 2015. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47. <https://doi.org/10.1093/nar/gkv007>
- Law CW, Chen Y, Shi W, Smyth GK. 2014. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biology 15:R29. <https://doi.org/10.1186/gb-2014-15-2-r29>
- Liberzon A, Birger C, Thorvaldsdóttir H, et al. 2015. The Molecular Signatures Database hallmark gene set collection. Cell Systems 1:417–425. <https://doi.org/10.1016/j.cels.2015.12.004>
- Himes BE, Jiang X, Wagner P, et al. 2014. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. PLoS ONE 9:e99625. <https://doi.org/10.1371/journal.pone.0099625>
