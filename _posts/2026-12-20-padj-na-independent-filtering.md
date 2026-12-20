---
lng_pair: id_padj_na_independent_filtering
title: "Why is my adjusted p-value NA (or 1)? Filtering, outliers and reading the p-value histogram"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["rna-seq", "differential expression", "false discovery rate", "DESeq2", "edgeR", "r"]
img: ":padj-na-independent-filtering/lfc-filter-fig-1.png"
date: 2026-12-20 09:05:00 -0600
meta_modify_date: 2026-12-20 09:05:00 -0600
meta_description: "Where the NAs and the 1s in a DESeq2 or edgeR results table come from, why filtering on mean count is safe and filtering on fold change is not, and how to read a p-value histogram."
---

### Introduction

<!-- outline-start -->A DESeq2 results table often has a few thousand genes with `padj = NA`, and an edgeR table can have most of its FDR column equal to exactly 1. Neither is a bug. The NAs come from three deliberate rules, the 1s come from how Benjamini–Hochberg works, and both are tied to the same thing: genes with very few reads.<!-- outline-end --> The questions on the forums keep coming back to this:

> What does an FDR of 1 mean? Why do some genes have a p-value but no adjusted p-value? Should I turn independent filtering off? Is `filterByExpr()` the same thing? Can I keep only genes with a fold change above 2 and then adjust?

In this post we simulate counts where we know which genes are differentially expressed (DE), then go through each of these. We do the Benjamini–Hochberg adjustment by hand to see where the 1s come from, reproduce each kind of NA on purpose, measure what filtering does to the number of discoveries and to the real false discovery rate, and learn to read the p-value histogram. Then we check it all on the pasilla RNA-seq data.

### Background

We test $$m$$ genes and get p-values $$p_1, \dots, p_m$$. Sort them, $$p_{(1)} \le p_{(2)} \le \dots \le p_{(m)}$$. The Benjamini–Hochberg (BH) procedure (Benjamini and Hochberg 1995) rejects the hypotheses with the $$k$$ smallest p-values, where $$k$$ is the largest $$i$$ with

$$
p_{(i)} \le \frac{i}{m} \alpha .
$$

This keeps the false discovery rate, the expected share of false positives among the genes called, at or below $$\alpha$$ (when the p-values of the null genes are uniform and independent, or positively dependent). Software reports the adjusted p-value instead, the smallest $$\alpha$$ at which gene $$(i)$$ would be called:

$$
\tilde{p}_{(i)} = \min_{j \ge i} \; \min\left(1, \; \frac{m \, p_{(j)}}{j}\right) .
$$

The minimum over $$j \ge i$$ is what makes BH a "step-up" procedure: a gene inherits the smaller adjusted value of any gene above it in the list. In R it is a reversed cumulative minimum.

**Independent filtering** (Bourgon, Gentleman and Huber 2010) removes genes before the adjustment, so $$m$$ is smaller and $$\frac{m \, p_{(j)}}{j}$$ is smaller for the genes that stay. It is only safe if the filter statistic $$U_1$$ (say the mean count over all samples) and the test statistic $$U_2$$ are independent **when the gene is not DE**. Then the null genes that pass the filter still have uniform p-values and BH still controls the FDR on the smaller set.

**DESeq2** (Love, Huber and Anders 2014) writes NA in its results table for three reasons:

1.  all counts of the gene are zero: `baseMean` is 0 and the p-value and padj are NA;
2.  one sample is an outlier by Cook's distance (Cook 1977): p-value and padj are NA;
3.  independent filtering removed the gene: it has a p-value, but padj is NA.

#### Intuitive explanation of the adjusted p-value

Think of $$\frac{m \, p_{(j)}}{j}$$ as an estimate of the FDR if we called the top $$j$$ genes: among $$m$$ null genes we expect $$m p_{(j)}$$ to have a p-value this small, and we called $$j$$ genes. When this estimate is above 1 it is cut at 1. A gene deep in the list with a modest p-value is given the best estimate from any cut-off at or below it. If the p-values near the top of the list are so large that $$m p_{(j)} \ge j$$ for every $$j$$ from that gene down, it gets exactly 1. That happens when there are more large p-values than a uniform distribution would give, and genes with very few reads are the main source of them: with 0, 1 or 2 reads in total no test can give a small p-value.

### Simulating counts where we know the answer

12,000 genes in two groups of three samples. The mean count of each gene comes from a wide log-normal distribution, so a large share of genes has only a handful of reads, as in real libraries. The first 600 genes are DE with a log2 fold change between 0.7 and 2.5 in either direction; the rest are not. Counts are negative binomial, with more dispersion at low counts. I also plant one extreme count in six genes, to make Cook's distance fire.

``` r
sim_counts <- function(m = 12000, n = 3, n_de = 600) {
  mu0 <- exp(rnorm(m, log(15), 2.3))                 # typical count: many genes with a few reads
  de <- seq_len(m) <= n_de
  lfc <- ifelse(de, sample(c(-1, 1), m, TRUE) * runif(m, 0.7, 2.5), 0)
  disp <- 0.05 + 1.5 / mu0                            # biological variance, larger at low counts
  cond <- factor(rep(c("A", "B"), each = n))
  sf <- exp(rnorm(2 * n, 0, 0.2))                     # library sizes differ a little
  mu <- outer(mu0, sf) * 2^outer(lfc, as.numeric(cond == "B"))
  counts <- matrix(rnbinom(length(mu), mu = mu, size = 1 / disp), m,
                   dimnames = list(sprintf("g%05d", 1:m), paste0(cond, rep(1:n, 2))))
  list(counts = counts, de = de, cond = cond)
}
set.seed(2022)
s <- sim_counts()
counts <- s$counts; de <- s$de
outl <- c("g00101", "g00102", "g03001", "g03002", "g03003", "g03004")   # 2 DE, 4 not DE
mid <- rowMeans(counts[outl, ])
counts[outl, "B2"] <- as.integer(pmax(30 * mid, 300))      # one wild count per gene
dim(counts)
```

    ## [1] 12000     6

``` r
summary(rowMeans(counts))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ##      0.0      3.0     14.5    179.0     68.0 138511.5

``` r
c(all_zero = sum(rowSums(counts) == 0), mean_below_5 = sum(rowMeans(counts) < 5), DE = sum(de))
```

    ##     all_zero mean_below_5           DE 
    ##          445         3855          600

Half the genes have a mean count below 14.5, and 445 have no reads at all.

### The default DESeq2 output: where the NAs come from

``` r
library(DESeq2)
cond <- s$cond
dds <- DESeqDataSetFromMatrix(counts, data.frame(cond), ~ cond)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, alpha = 0.1)
summary(res)
```

    ## 
    ## out of 11555 with nonzero total read count
    ## adjusted p-value < 0.1
    ## LFC > 0 (up)       : 142, 1.2%
    ## LFC < 0 (down)     : 102, 0.88%
    ## outliers [1]       : 6, 0.052%
    ## low counts [2]     : 2012, 17%
    ## (mean count < 2)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

2,463 of the 12,000 genes have no adjusted p-value. Each of the three rules is easy to reproduce from the table itself:

``` r
cause <- ifelse(res$baseMean == 0, "1. all counts zero",
         ifelse(is.na(res$pvalue), "2. Cook's outlier",
         ifelse(is.na(res$padj), "3. removed by independent filtering", "has padj")))
table(cause, truly_DE = de)
```

    ##                                      truly_DE
    ## cause                                 FALSE TRUE
    ##   1. all counts zero                    424   21
    ##   2. Cook's outlier                       4    2
    ##   3. removed by independent filtering  1922   90
    ##   has padj                             9050  487

The rows with no reads are obvious. The Cook's distance rule is the one people do not expect, so here are the planted genes:

``` r
cooks <- assays(dds)[["cooks"]]
p <- length(resultsNames(dds)); m_samples <- ncol(dds)
cutoff <- qf(0.99, p, m_samples - p)                # DESeq2's default cooksCutoff
data.frame(counts[outl, ], max_cooks = round(apply(cooks[outl, ], 1, max), 1),
           pvalue = signif(res[outl, "pvalue"], 2), truly_DE = de[match(outl, rownames(counts))])
```

    ##        A1 A2 A3 B1   B2 B3 max_cooks pvalue truly_DE
    ## g00101  1  9 16  2  300  1      29.4     NA     TRUE
    ## g00102  1  0  2  1  300  0      29.4     NA     TRUE
    ## g03001 22 48 45 60 1235 31      30.1     NA    FALSE
    ## g03002  1  4  0  7  300  1      28.5     NA    FALSE
    ## g03003  3  5  3  3  300  6      28.0     NA    FALSE
    ## g03004 29 48 47 81 1430 35      29.9     NA    FALSE

``` r
round(cutoff, 2)
```

    ## [1] 18

Cook's distance measures how much the fitted coefficients would move if one sample were left out. With three samples per group one wild count moves the group mean a lot, so its Cook's distance is far above the cutoff, the 99% quantile of an F distribution with 2 and 4 degrees of freedom (18). DESeq2 cannot replace the count with fewer than seven replicates per group, so it removes the p-value instead. Two of these six genes are truly DE, and we lose them. The fix is not to turn the rule off but to look at the gene: a single wild count is often a mapping artefact or a contamination, and a "DE gene" that rests on one sample is not much of a finding.

The third rule is the one this post is mostly about. The filtered genes do have p-values; DESeq2 just did not adjust them:

``` r
metadata(res)$filterThreshold
```

    ## 20.47619% 
    ##   2.02192

``` r
summary(res$baseMean[cause == "3. removed by independent filtering"])
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.1301  0.3637  0.7752  0.8718  1.3338  2.0181

``` r
summary(res$pvalue[cause == "3. removed by independent filtering"])
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ## 0.02146 0.46896 0.69906 0.64151 0.82155 0.99991

All genes with a mean normalized count below 2.02 were dropped, and their p-values are large: the smallest is 0.021. Why did DESeq2 choose that threshold, and is it allowed to drop genes at all? First, what happens without it.

### The common fixes, and where they go wrong

There are three things people do with these NAs and 1s. Turn the filtering off so every gene gets a padj. Use a method that adjusts every gene, including those with no reads. Or filter by their own rule, most often "keep genes with an absolute log2 fold change above 1" and then adjust. Because we know which genes are DE we can score each one:

``` r
score <- function(padj, alpha = 0.1) {
  called <- which(padj < alpha)
  c(called = length(called), false = sum(!de[called]),
    FDP = round(mean(!de[called]), 3), power = round(sum(de[called]) / sum(de), 3))
}
res_nofilt <- results(dds, independentFiltering = FALSE)
lfc_keep <- !is.na(res_nofilt$pvalue) & res_nofilt$baseMean > 5 & abs(res_nofilt$log2FoldChange) > 1
padj_lfc <- rep(NA, nrow(res)); padj_lfc[lfc_keep] <- p.adjust(res_nofilt$pvalue[lfc_keep], "BH")
rbind(DESeq2_default = score(res$padj), filtering_off = score(res_nofilt$padj),
      mean_above_5_and_LFC_above_1 = score(padj_lfc))
```

    ##                              called false   FDP power
    ## DESeq2_default                  244    16 0.066 0.380
    ## filtering_off                   231    13 0.056 0.363
    ## mean_above_5_and_LFC_above_1    403   117 0.290 0.477

The FDP is the false discovery proportion in this one dataset; the FDR is its average over many datasets, which we look at later. Turning the filter off cost 13 discoveries and bought nothing. The fold-change filter called more genes, but 29% of them are false, against a target of 10%.

And the 1s. edgeR's exact test (Robinson, McCarthy and Smyth 2010) gives every gene a p-value, including those with no reads, and its FDR column is BH over all of them:

``` r
library(edgeR)
y <- DGEList(counts, group = cond)
y <- calcNormFactors(y)
y <- estimateDisp(y)
et <- exactTest(y)$table
c(p_equal_1 = mean(et$PValue == 1), FDR_equal_1 = mean(p.adjust(et$PValue, "BH") == 1))
```

    ##   p_equal_1 FDR_equal_1 
    ##   0.1329167   0.8815000

88% of the genes have an FDR of exactly 1, though only 13% have a p-value of 1.

### Why so many adjusted p-values are exactly 1: BH by hand

Let us do the adjustment from the formula: sort, multiply by $$m/j$$, take the cumulative minimum from the bottom of the list, cap at 1, and put the genes back in their order.

``` r
bh_by_hand <- function(pv) {
  m <- length(pv)
  o <- order(pv, decreasing = TRUE)                  # largest p first
  j <- m:1                                           # rank of each in increasing order
  raw <- m * pv[o] / j
  adj <- pmin(1, cummin(raw))                        # step-up: the best value from any rank below
  out <- numeric(m); out[o] <- adj
  out
}
padj_hand <- bh_by_hand(et$PValue)
all.equal(padj_hand, p.adjust(et$PValue, "BH"))
```

    ## [1] TRUE

It agrees with `p.adjust()`. Now look at the list around the place where the 1s start:

``` r
pv <- sort(et$PValue); m <- length(pv); j <- seq_len(m)
first_one <- min(which(p.adjust(pv, "BH") == 1))
k <- (first_one - 3):(first_one + 3)
data.frame(rank = j[k], p = round(pv[k], 4), m_p_over_j = round(m * pv[k] / k, 4),
           padj = round(p.adjust(pv, "BH")[k], 4))
```

    ##   rank      p m_p_over_j   padj
    ## 1 1420 0.1183     1.0000 0.9995
    ## 2 1421 0.1184     0.9996 0.9995
    ## 3 1422 0.1184     0.9995 0.9995
    ## 4 1423 0.1188     1.0021 1.0000
    ## 5 1424 0.1190     1.0024 1.0000
    ## 6 1425 0.1191     1.0027 1.0000
    ## 7 1426 0.1192     1.0035 1.0000

``` r
low5 <- rowMeans(counts) < 5
c(share_p_is_1_low_count = mean(low5[et$PValue == 1]), share_low_count_p_above_half = mean(et$PValue[low5] > 0.5),
  share_other_p_above_half = mean(et$PValue[!low5] > 0.5))
```

    ##       share_p_is_1_low_count share_low_count_p_above_half 
    ##                    0.8420063                    0.6814527 
    ##     share_other_p_above_half 
    ##                    0.5084101

From rank 1,423 on, $$m p_{(j)} / j$$ is at or above 1 for every gene further down the list, so all of them get 1, starting from genes with p-values of only 0.12. The cause is visible in fig 1: the sorted p-values (the top of the list is on the left) climb above the diagonal $$j/m$$, which is where they would sit if all genes were null and their p-values uniform, and they stay above it to the end. The low-count genes are the main source: 84% of the genes with a p-value of exactly 1 have a mean count below 5, and 68% of all the low-count genes have a p-value above 0.5, against 51% of the others. With so few reads the exact test cannot produce small p-values, so the large ones pile up.

![fig 1: sorted edgeR exact-test p-values against rank (simulation); a gene's adjusted p-value is 1 when every point from it to the right is on or above the dashed diagonal](:padj-na-independent-filtering/bh-fig-1.png)

*fig 1: sorted edgeR exact-test p-values against rank (simulation); a gene's adjusted p-value is 1 when every point from it to the right is on or above the dashed diagonal*

DESeq2's Wald test does not give p-values of exactly 1, so without filtering its padj stop just short: 92% of them are above 0.99. Either way, an FDR of 1 does not say "this gene is certainly not DE". It says the data give no reason to call it, at any FDR.

### The p-value histogram, split by count

The low-count genes do not only inflate $$m$$. They also have p-values that cannot be small. Fig 2 splits DESeq2's p-values (filtering off) by the gene's mean normalized count.

![fig 2: DESeq2 p-values of the simulated genes by mean normalized count; the dashed line is what uniform p-values would give](:padj-na-independent-filtering/hist-by-count-1.png)

*fig 2: DESeq2 p-values of the simulated genes by mean normalized count; the dashed line is what uniform p-values would give*

``` r
round(tapply(res_nofilt$pvalue < 0.05, bins, mean, na.rm = TRUE), 3)
```

    ##      0-1      1-5     5-20   20-100 over 100 
    ##    0.000    0.023    0.050    0.072    0.106

``` r
tapply(de, bins, sum)
```

    ##      0-1      1-5     5-20   20-100 over 100 
    ##       60      108      132      145      134

Genes with a mean count below 1 make a hill in the middle of the histogram, with nothing near 0: the smallest of their p-values is 0.15, even though 60 of them are truly DE. They can never be discovered, but each of them adds 1 to $$m$$ and pushes every other gene's $$m p_{(j)} / j$$ up. Above a mean count of about 5 the null genes are close to uniform and the DE genes make the spike at 0.

### Independent filtering: more discoveries, FDR still controlled

#### Steps:

##### 1. Filter on the mean count over all samples

The filter must not look at the groups. The mean over all samples is the same whichever group the counts came from, so for a null gene it carries no information about the test.

##### 2. Adjust only the genes that pass

``` r
keep5 <- !is.na(res_nofilt$pvalue) & res_nofilt$baseMean > 5
padj5 <- rep(NA, nrow(res)); padj5[keep5] <- p.adjust(res_nofilt$pvalue[keep5], "BH")
c(genes_tested = sum(keep5))
```

    ## genes_tested 
    ##         8044

``` r
rbind(no_filter = score(res_nofilt$padj), mean_above_5 = score(padj5))
```

    ##              called false   FDP power
    ## no_filter       231    13 0.056 0.363
    ## mean_above_5    247    18 0.073 0.382

##### 3. Let the data pick the threshold

DESeq2 does the same thing for 50 thresholds, from the share of genes with zero mean to the 95% quantile of the mean count, counts the genes with padj below `alpha` at each, fits a lowess curve, and takes the first threshold whose count of discoveries is within one residual standard deviation of the curve's maximum. Here it is by hand:

``` r
bm <- res_nofilt$baseMean; pvals <- res_nofilt$pvalue
theta <- seq(mean(bm == 0), 0.95, length.out = 50)
cuts <- quantile(bm, theta)
padj_at <- sapply(cuts, function(ct) {
  use <- bm >= ct; out <- rep(NA, length(bm))
  out[use] <- p.adjust(pvals[use], "BH"); out })
num_rej <- colSums(padj_at < 0.1, na.rm = TRUE)
fit <- lowess(num_rej ~ theta, f = 1 / 5)
rmse <- sqrt(mean((num_rej[num_rej > 0] - fit$y[num_rej > 0])^2))
chosen <- which(num_rej > max(fit$y) - rmse)[1]
c(theta = theta[chosen], threshold = unname(cuts[chosen]), DESeq2 = unname(metadata(res)$filterThreshold))
```

    ##     theta threshold    DESeq2 
    ## 0.2047619 2.0219202 2.0219202

``` r
all.equal(padj_at[, chosen], res$padj, check.attributes = FALSE)
```

    ## [1] TRUE

![fig 3: genes called at padj &lt; 0.1 against the share of genes filtered out by mean count (simulation); the line is the lowess fit and the open circle the threshold DESeq2 chooses](:padj-na-independent-filtering/threshold-fig-1.png)

*fig 3: genes called at padj &lt; 0.1 against the share of genes filtered out by mean count (simulation); the line is the lowess fit and the open circle the threshold DESeq2 chooses*

The number of discoveries rises as the low-count genes go, flattens, and falls once the filter starts to throw out DE genes (fig 3). DESeq2 takes the start of the plateau, which removes 20% of the genes here.

### A filter that is not independent: fold change

The fold-change filter in the earlier table failed for a reason that the p-value histogram of the null genes shows at once (fig 4). Among genes with a mean count above 5, a null gene with a large estimated fold change is one where the groups happened to differ by chance, and that is exactly a gene with a small p-value. After a mean-count filter the null p-values are still uniform; after a fold-change filter they pile up near 0, and BH no longer has its uniform null to work with.

![fig 4: p-values of the genes that are not DE, after two filters (simulation); BH assumes these are uniform (dashed line)](:padj-na-independent-filtering/lfc-filter-fig-1.png)

*fig 4: p-values of the genes that are not DE, after two filters (simulation); BH assumes these are uniform (dashed line)*

One dataset can be lucky or unlucky, so let us repeat the whole simulation 20 times and average. Each filter is applied to the same DESeq2 p-values (Cook's rule off, so every filter sees the same genes); the mean of the FDP over the 20 runs is the FDR.

{% capture text-capture %}

``` r
filters_once <- function(seed) {
  set.seed(seed)
  s <- sim_counts()
  dd <- DESeq(DESeqDataSetFromMatrix(s$counts, data.frame(cond = s$cond), ~ cond), quiet = TRUE)
  r0 <- results(dd, independentFiltering = FALSE, cooksCutoff = FALSE)
  ra <- results(dd, alpha = 0.1, cooksCutoff = FALSE)
  fbe <- filterByExpr(DGEList(s$counts), group = s$cond)
  ok <- !is.na(r0$pvalue)
  keeps <- list(`none` = ok,
                `mean count above 5` = ok & r0$baseMean > 5,
                `DESeq2 automatic` = !is.na(ra$padj),
                `edgeR filterByExpr()` = ok & fbe,
                `|log2 FC| above 1` = ok & abs(r0$log2FoldChange) > 1,
                `mean above 5 and |log2 FC| above 1` = ok & r0$baseMean > 5 & abs(r0$log2FoldChange) > 1,
                `|Wald statistic| above 1` = ok & abs(r0$stat) > 1)
  t(sapply(keeps, function(k) {
    padj <- rep(NA, length(k)); padj[k] <- p.adjust(r0$pvalue[k], "BH")
    called <- which(padj < 0.1)
    c(genes_kept = sum(k), called = length(called),
      FDP = if (length(called)) mean(!s$de[called]) else 0, power = sum(s$de[called]) / sum(s$de))
  }))
}
f_rep <- "data/padj-na-independent-filtering_replicates.rds"
if (!file.exists(f_rep)) saveRDS(lapply(1:20, filters_once), f_rep)
reps <- readRDS(f_rep)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-replicate" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
avg <- Reduce(`+`, reps) / length(reps)
n_more <- sum(sapply(reps, function(r) r["DESeq2 automatic", "called"] > r["none", "called"]))
fdr_se <- apply(sapply(reps, function(r) r[, "FDP"]), 1, sd) / sqrt(length(reps))
data.frame(genes_kept = round(avg[, "genes_kept"]), called = round(avg[, "called"], 1),
           FDR = round(avg[, "FDP"], 3), FDR_se = round(fdr_se, 3), power = round(avg[, "power"], 3))
```

    ##                                    genes_kept called   FDR FDR_se power
    ## none                                    11547  249.2 0.061  0.003 0.390
    ## mean count above 5                       8178  262.8 0.075  0.004 0.405
    ## DESeq2 automatic                         8564  262.9 0.076  0.003 0.405
    ## edgeR filterByExpr()                     6986  262.4 0.083  0.004 0.401
    ## |log2 FC| above 1                        2458  302.4 0.116  0.005 0.445
    ## mean above 5 and |log2 FC| above 1        750  416.0 0.277  0.005 0.500
    ## |Wald statistic| above 1                 3223  352.6 0.206  0.005 0.466

Every filter on the mean count (a fixed 5, DESeq2's automatic choice, edgeR's `filterByExpr()`) called more DE genes than no filter on average, and kept the FDR below 10%. DESeq2's automatic filter called more genes than no filter in 20 of the 20 runs. The FDR goes up a little with filtering, from 0.061 to about 0.076, because the low-count null genes it removes have conservative p-values that were pulling the FDR below its target. Filtering on the Wald statistic pushes it to 0.206: a null gene that passes $$\lvert z \rvert > 1$$ has a p-value below 0.32 by construction. The fold-change filter alone landed at 0.116; it is diluted because most genes with a large fold change are low-count genes with wildly estimated fold changes and useless p-values. Combined with a sensible mean filter, which is what people actually do, the FDR is 0.277, close to three times the target.

If a minimum fold change matters for the biology, test for it: `results(dds, lfcThreshold = 1)` in DESeq2, or `glmTreat()` in edgeR, test $$\lvert \mathrm{LFC} \rvert > 1$$ as the null hypothesis, and their p-values stay valid.

### Reading the p-value histogram

The histogram of all p-values is the quickest check of a DE analysis, and its shape tells us which situation we are in. Fig 5 shows four: a dataset with no DE genes at all, our simulated data after filtering, the low-count genes alone, and a wrong model. For the last one I simulate a paired design (four subjects, each measured before and after a treatment) with a strong subject effect, and fit it once without the subject in the design.

{% capture text-capture %}

``` r
set.seed(7)
s_null <- sim_counts(n_de = 0)
dd_null <- DESeq(DESeqDataSetFromMatrix(s_null$counts, data.frame(cond = s_null$cond), ~ cond), quiet = TRUE)
r_null <- results(dd_null)
p_null <- r_null$pvalue[which(r_null$baseMean > 5)]

# paired design: 4 subjects x 2 conditions, subject effect on every gene
set.seed(11)
mp <- 8000; subj <- factor(rep(1:4, 2)); trt <- factor(rep(c("before", "after"), each = 4), c("before", "after"))
mu0 <- exp(rnorm(mp, log(200), 1.2)); de_p <- seq_len(mp) <= 800
lfc_p <- ifelse(de_p, sample(c(-1, 1), mp, TRUE) * runif(mp, 0.5, 1.5), 0)
subj_eff <- matrix(rnorm(mp * 4, 0, 0.7), mp)[, as.integer(subj)]          # log2 scale
mu_p <- mu0 * 2^(subj_eff + outer(lfc_p, as.numeric(trt == "after")))
cnt_p <- matrix(rnbinom(length(mu_p), mu = mu_p, size = 1 / 0.02), mp)
cd <- data.frame(subj, trt)
p_wrong <- results(DESeq(DESeqDataSetFromMatrix(cnt_p, cd, ~ trt), quiet = TRUE))$pvalue
p_right <- results(DESeq(DESeqDataSetFromMatrix(cnt_p, cd, ~ subj + trt), quiet = TRUE))$pvalue
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-shapes" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 5: four shapes of the p-value histogram (all simulated); the dashed line is the uniform density](:padj-na-independent-filtering/shapes-fig-1.png)

*fig 5: four shapes of the p-value histogram (all simulated); the dashed line is the uniform density*

``` r
c(no_DE_called = sum(p.adjust(p_null, "BH") < 0.1))
```

    ## no_DE_called 
    ##            0

``` r
c(with_subject = sum(p.adjust(p_right, "BH") < 0.1, na.rm = TRUE),
  without_subject = sum(p.adjust(p_wrong, "BH") < 0.1, na.rm = TRUE), truly_DE = sum(de_p))
```

    ##    with_subject without_subject        truly_DE 
    ##             742              43             800

-   **(a) roughly flat**: no signal, and the test behaves (slightly conservative, which is harmless). Nothing should be called; the number called was 0.
-   **(b) a spike at 0 on a flat floor**: what we hope for. The height of the floor is roughly the share of null genes.
-   **(c) a hill, or a spike at 1**: genes that cannot reach a small p-value, mostly low counts (or a discrete test on tiny counts). Filter them.
-   **(d) rising towards 1, with a small spike at 0**: the null p-values are conservative because the model's variance is too large. Here the subject-to-subject differences end up in the dispersion. The fit without the subject found 43 DE genes, the right model 742, of 800 truly DE.

The opposite problem, a variance that is too small (for example technical replicates treated as biological ones), gives a histogram that looks like (b) but with far too many genes in the spike. It looks like success, which is why it is the more dangerous of the two.

### Does it hold on real data?

The pasilla data (Brooks et al. 2011) are RNA-seq counts from *Drosophila* S2-DRSC cells, in which the splicing regulator *pasilla* was knocked down by RNAi (3 treated, 4 untreated samples). Some libraries are single-end and some paired-end, which goes in the design as a second factor, as in the DESeq2 vignette. The counts come with the Bioconductor data package pasilla; rather than install it, I download its source tarball and read the two text files.

``` r
f_tar <- "data/pasilla_1.26.0.tar.gz"
if (!file.exists(f_tar))
  download.file("https://bioconductor.org/packages/3.16/data/experiment/src/contrib/pasilla_1.26.0.tar.gz", f_tar)
ext <- "data/pasilla_1.26.0/pasilla/inst/extdata"
if (!dir.exists(ext)) untar(f_tar, exdir = "data/pasilla_1.26.0")
pas <- as.matrix(read.delim(file.path(ext, "pasilla_gene_counts.tsv"), row.names = "gene_id"))
ann <- read.csv(file.path(ext, "pasilla_sample_annotation.csv"), row.names = 1)
rownames(ann) <- sub("fb$", "", rownames(ann))
ann <- ann[colnames(pas), c("condition", "type")]
ann$condition <- factor(ann$condition, levels = c("untreated", "treated"))
ann$type <- factor(sub("-.*", "", ann$type))
dim(pas)
```

    ## [1] 14599     7

``` r
ann
```

    ##            condition   type
    ## untreated1 untreated single
    ## untreated2 untreated single
    ## untreated3 untreated paired
    ## untreated4 untreated paired
    ## treated1     treated single
    ## treated2     treated paired
    ## treated3     treated paired

``` r
dds_p <- DESeq(DESeqDataSetFromMatrix(pas, ann, ~ type + condition), quiet = TRUE)
res_p <- results(dds_p, alpha = 0.1)
res_p0 <- results(dds_p, independentFiltering = FALSE)
cause_p <- ifelse(res_p$baseMean == 0, "1. all counts zero",
           ifelse(is.na(res_p$pvalue), "2. Cook's outlier",
           ifelse(is.na(res_p$padj), "3. removed by independent filtering", "has padj")))
table(cause_p)
```

    ## cause_p
    ##                  1. all counts zero 3. removed by independent filtering 
    ##                                2240                                3560 
    ##                            has padj 
    ##                                8799

``` r
c(threshold = unname(metadata(res_p)$filterThreshold),
  called_filtered = sum(res_p$padj < 0.1, na.rm = TRUE), called_unfiltered = sum(res_p0$padj < 0.1, na.rm = TRUE))
```

    ##         threshold   called_filtered called_unfiltered 
    ##          3.897807       1330.000000       1186.000000

5,800 of the 14,599 genes have no padj: 2,240 without a single read, 0 flagged by Cook's distance, and 3,560 with a mean count below 3.9. The filtering gave 144 more genes at 10% FDR. edgeR's exact test, run over every gene, gives the same wall of 1s as the simulation:

``` r
y_p <- estimateDisp(calcNormFactors(DGEList(pas, group = ann$condition)))
et_p <- exactTest(y_p)$table
c(p_equal_1 = mean(et_p$PValue == 1), FDR_equal_1 = mean(p.adjust(et_p$PValue, "BH") == 1),
  all_zero_among_p_equal_1 = mean(rowSums(pas)[et_p$PValue == 1] == 0))
```

    ##                p_equal_1              FDR_equal_1 all_zero_among_p_equal_1 
    ##                0.2491952                0.7390917                0.6157229

74% of the pasilla genes have an FDR of 1. A gene with no reads gets a p-value of 1 in the exact test, and those genes alone make up 62% of the p-values equal to 1.

The p-value histograms before and after filtering (fig 6) look like the simulation: the low-count genes form a hill, and once they are gone the histogram is a spike at 0 on a nearly flat floor.

![fig 6: pasilla DESeq2 p-values (design ~ type + condition) for all genes with a p-value, for the genes removed by independent filtering, and for the genes kept](:padj-na-independent-filtering/pasilla-hist-1.png)

*fig 6: pasilla DESeq2 p-values (design ~ type + condition) for all genes with a p-value, for the genes removed by independent filtering, and for the genes kept*

#### DESeq2's filter or `filterByExpr()`?

edgeR's `filterByExpr()` keeps a gene if it has at least a minimum count per million (from `min.count = 10` reads at the median library size) in at least as many samples as the smallest group, and enough reads in total. It does not look at the condition of each sample, only at the group sizes, so it is also independent of the test under the null. It is meant to run before the model is fitted, which also keeps the low-count genes out of the dispersion trend.

``` r
keep_fbe <- filterByExpr(DGEList(pas), group = ann$condition)
padj_fbe <- rep(NA, nrow(pas)); ok <- keep_fbe & !is.na(res_p0$pvalue)
padj_fbe[ok] <- p.adjust(res_p0$pvalue[ok], "BH")
keep_ds <- cause_p == "has padj"
called_ds <- which(res_p$padj < 0.1); called_fbe <- which(padj_fbe < 0.1)
data.frame(filter = c("DESeq2 automatic", "filterByExpr()"),
           genes_kept = c(sum(keep_ds), sum(keep_fbe)),
           min_mean_count_kept = round(c(min(res_p$baseMean[keep_ds]), min(res_p$baseMean[keep_fbe])), 1),
           called = c(length(called_ds), length(called_fbe)),
           called_by_both = length(intersect(called_ds, called_fbe)))
```

    ##             filter genes_kept min_mean_count_kept called called_by_both
    ## 1 DESeq2 automatic       8799                 3.9   1330           1318
    ## 2   filterByExpr()       7919                 8.4   1353           1318

`filterByExpr()` is stricter (it keeps 7,919 genes against 8,799) and calls about as many genes, 1353 against 1330, with 1318 called by both. The two filters disagree only about genes at the edge of detection.

![fig 7: pasilla genes called at padj &lt; 0.1 against the mean-count threshold, with the thresholds chosen by DESeq2 and implied by filterByExpr()](:padj-na-independent-filtering/pasilla-curve-1.png)

*fig 7: pasilla genes called at padj &lt; 0.1 against the mean-count threshold, with the thresholds chosen by DESeq2 and implied by filterByExpr()*

In fig 7 the number of discoveries rises from 1186 with no filter to a peak of 1353 at a mean count of about 10, and falls once the threshold reaches the tens of reads, where DE genes start to go. DESeq2 stops at the first threshold that gets within noise of the top, on the shoulder of the curve; the `filterByExpr()` cut sits near the peak. Anywhere between them the count changes by 18 genes, so the exact threshold matters much less than having one.

Last, the design. The library type is a real effect in these data: 1278 genes differ between single-end and paired-end libraries at 10% FDR. Leaving it out of the design puts it in the dispersion:

``` r
res_p_cond <- results(DESeq(DESeqDataSetFromMatrix(pas, ann, ~ condition), quiet = TRUE), alpha = 0.1)
c(with_type = sum(res_p$padj < 0.1, na.rm = TRUE), without_type = sum(res_p_cond$padj < 0.1, na.rm = TRUE))
```

    ##    with_type without_type 
    ##         1330         1061

269 fewer genes without it, the same loss we saw in panel (d) of fig 5, on a smaller scale.

### Conclusion

An NA in DESeq2's padj column means one of three things, and the table says which: `baseMean` of 0 is a gene with no reads, a missing p-value is a Cook's outlier, and a p-value without a padj is a gene removed by independent filtering. An FDR of exactly 1 is the step-up rule at work when there are more large p-values than uniform ones would give, mostly from genes with almost no reads. Removing those genes by their mean count, blind to the groups, raised the number of discoveries in 20 of 20 simulated datasets and kept the FDR below its target; DESeq2 does it automatically and `filterByExpr()` does the same job before fitting. Filtering by fold change or by the test statistic does not: in the simulation it raised the FDR to between 0.12 and 0.28 at a nominal 0.1. Look at the p-value histogram before trusting any list.

| You see                               | It means                                                            | What to do                                                          |
|---------------------------------------|---------------------------------------------------------------------|---------------------------------------------------------------------|
| `baseMean` 0, p-value and padj NA     | no reads in any sample                                              | nothing; filter such genes out first                                |
| p-value NA, `baseMean` above 0        | Cook's outlier: one sample dominates the gene                       | look at its counts; `cooksCutoff = FALSE` only if the count is real |
| p-value present, padj NA              | removed by independent filtering (low mean count)                   | keep the filter; it adds discoveries and controls the FDR           |
| many padj equal to 1                  | BH over many genes with large p-values                              | filter low counts (DESeq2 default or `filterByExpr()`)              |
| want a minimum fold change            | a fold-change filter breaks BH                                      | `results(dds, lfcThreshold = 1)` or edgeR `glmTreat()`              |
| histogram: spike at 0 on a flat floor | healthy                                                             | carry on                                                            |
| histogram: hill, or spike at 1        | low-count or discrete genes                                         | filter them                                                         |
| histogram: rising towards 1           | variance too large: a missing factor (batch, subject, library type) | add it to the design                                                |

### References:

-   Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society B 57:289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>
-   Bourgon R, Gentleman R, Huber W. 2010. Independent filtering increases detection power for high-throughput experiments. PNAS 107:9546–9551. <https://doi.org/10.1073/pnas.0914005107>
-   Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. <https://doi.org/10.1186/s13059-014-0550-8>
-   Robinson MD, McCarthy DJ, Smyth GK. 2010. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics 26:139–140. <https://doi.org/10.1093/bioinformatics/btp616>
-   Law CW, Alhamdoosh M, Su S, et al. 2018. RNA-seq analysis is easy as 1-2-3 with limma, Glimma and edgeR (version 3). F1000Research 5:1408. <https://doi.org/10.12688/f1000research.9005.3>
-   Cook RD. 1977. Detection of influential observation in linear regression. Technometrics 19:15–18. <https://doi.org/10.1080/00401706.1977.10489493>
-   Breheny P, Stromberg A, Lambert J. 2018. p-Value histograms: inference and diagnostics. High-Throughput 7:23. <https://doi.org/10.3390/ht7030023>
-   McCarthy DJ, Smyth GK. 2009. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics 25:765–771. <https://doi.org/10.1093/bioinformatics/btp053>
-   Brooks AN, Yang L, Duff MO, et al. 2011. Conservation of an RNA regulatory map between *Drosophila* and mammals. Genome Research 21:193–202. <https://doi.org/10.1101/gr.108662.110>
