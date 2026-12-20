---
lng_pair: id_rnaseq_normalization_cpm_tpm_tmm
title: "CPM, TPM, TMM or DESeq2 size factors: what each normalization removes and when to use which"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["rna-seq", "normalization", "edgeR", "DESeq2", "spike-ins", "r"]
img: ":rnaseq-normalization-cpm-tpm-tmm/ma-sim-1.png"
date: 2020-12-09 09:00:00 -0600
meta_modify_date: 2020-12-09 09:00:00 -0600
meta_description: "Twenty genes go up and CPM says thousands went down. CPM, TPM, TMM and DESeq2 size factors by hand, and a check on the SEQC mixtures where the truth is known."
---

### Introduction

<!-- outline-start -->Every RNA-seq analysis starts by dividing the counts by something: the library size (CPM), the library size after a length correction (TPM), a trimmed mean of log ratios (TMM in edgeR) or a median of ratios (DESeq2's size factors). They look like four versions of the same idea, but each one decides differently what "unchanged" means, and they can disagree about thousands of genes.<!-- outline-end --> The questions about this on Biostars and the Bioconductor support site are some of the most viewed ones:

> What is the difference between CPM and TMM in edgeR? Which one should I use for downstream analysis? Can I give TPM to DESeq2?

The short answers are well known (TMM for between-sample, TPM for within-sample, raw counts into the model), but they are easier to remember when we have seen why. In this post we simulate counts where only 20 genes change and watch CPM and TPM report that thousands of others went down. Then we compute TMM and the median-of-ratios size factor by hand, check them against `calcNormFactors()` and `estimateSizeFactors()`, see where gene length comes in, and finish on the SEQC benchmark, where two RNA samples were mixed in known proportions so the true fold change of every gene is known.

### Background

We have counts $$y_{gj}$$ for gene $$g$$ in sample $$j$$, a library size $$N_j = \sum_g y_{gj}$$ and a transcript length $$L_g$$. If $$\mu_{gj}$$ is the number of molecules of gene $$g$$ in sample $$j$$, a sequencer that fragments the RNA and reads $$N_j$$ fragments at random gives roughly

$$
E[y_{gj}] = N_j \, \frac{\mu_{gj} L_g}{\sum_h \mu_{hj} L_h} .
$$

Longer transcripts give more fragments, and every gene competes with all the others for the same $$N_j$$ reads. The four normalizations are:

$$
\text{CPM}_{gj} = 10^6 \frac{y_{gj}}{N_j}, \qquad
\text{TPM}_{gj} = 10^6 \frac{y_{gj} / L_g}{\sum_h y_{hj} / L_h},
$$

$$
\text{TMM: } \; y_{gj} / (N_j f_j), \qquad
\text{DESeq2: } \; y_{gj} / s_j, \quad s_j = \operatorname{median}_g \frac{y_{gj}}{\left(\prod_{i=1}^{n} y_{gi}\right)^{1/n}} .
$$

$$f_j$$ is the TMM normalization factor (a trimmed, weighted mean of log ratios against a reference sample, derived below) and $$s_j$$ is the size factor: the median, over genes, of the ratio of a sample's count to that gene's geometric mean over all $$n$$ samples.

Putting the expected count into the formulas, $$\text{CPM}_{gj} \approx 10^6 \mu_{gj} L_g / \sum_h \mu_{hj} L_h$$ and $$\text{TPM}_{gj} \approx 10^6 \mu_{gj} / \sum_h \mu_{hj}$$. So CPM estimates a gene's share of the sequenced fragments and TPM its share of the molecules. Both are shares. Neither is the amount.

#### Intuitive explanation of composition bias

Think of the reads as a pie with a fixed number of slices. If a few genes make a lot more RNA in one group, they take a bigger part of the pie, and every other gene's slice gets thinner even though those genes made exactly as much RNA as before. CPM and TPM measure slice size, so they report the thinner slices as down-regulation. TMM and DESeq2 instead assume that most genes did not change and scale each sample so that the typical gene sits at a fold change of zero. That works when the assumption holds, and it quietly removes real global changes when it does not.

### Simulating counts where only 20 genes change

Two groups of 3 samples and 10,000 genes. Each gene gets a length and a number of molecules per cell. In the treated group the 20 genes with the most reads go up 5-fold and nothing else changes. Library sizes vary between 15 and 30 million reads, and counts are negative binomial with a dispersion of 0.05, which is about what biological replicates of a cell line look like.

``` r
set.seed(1209)
G <- 10000
grp <- factor(rep(c("ctrl", "treat"), each = 3))
len <- round(exp(rnorm(G, log(2000), 0.6)))   # transcript length in nt
mol <- exp(rnorm(G, 0, 1.5))                   # molecules per cell (relative), control
share <- mol * len / sum(mol * len)            # share of the reads each gene gets
up <- order(share, decreasing = TRUE)[1:20]    # the 20 biggest genes ...
fc <- rep(1, G); fc[up] <- 5                   # ... go up 5-fold; nothing else changes
lib <- round(runif(6, 15e6, 30e6))
mu <- sapply(1:6, function(j) {
  m <- mol * if (grp[j] == "treat") fc else 1
  lib[j] * m * len / sum(m * len)              # reads shared out by molecules x length
})
counts <- matrix(rnbinom(G * 6, mu = mu, size = 1 / 0.05), G,
                 dimnames = list(paste0("g", 1:G), paste0(grp, rep(1:3, 2))))
head(counts, 4)
```

    ##    ctrl1 ctrl2 ctrl3 treat1 treat2 treat3
    ## g1  4093  3353  2866   3679   2893   3696
    ## g2   622   346   667    208    263    272
    ## g3  4407  2782  1912   2196   1042   1484
    ## g4   204   109   213    134    127    129

``` r
rbind(library_size_M = round(colSums(counts) / 1e6, 1),
      share_of_top20 = round(colSums(counts[up, ]) / colSums(counts), 3))
```

    ##                ctrl1  ctrl2  ctrl3 treat1 treat2 treat3
    ## library_size_M 24.70 22.200 21.800 23.300 21.500 22.200
    ## share_of_top20  0.12  0.123  0.134  0.399  0.381  0.421

The 20 genes take 13% of the reads in the control samples and 40% in the treated ones. The other 9,980 genes have the same number of molecules in both groups, so the right answer for them is a log fold change of zero.

### CPM and TPM, the common way

CPM is one line, and edgeR's `cpm()` gives the same numbers. TPM first divides by length in kilobases (reads per kilobase, RPK) and then scales each sample to a million.

``` r
cpm_hand <- t(t(counts) / colSums(counts)) * 1e6
all.equal(cpm_hand, edgeR::cpm(counts))
```

    ## [1] TRUE

``` r
rpk <- counts / (len / 1000)
tpm <- t(t(rpk) / colSums(rpk)) * 1e6
colSums(tpm)
```

    ##  ctrl1  ctrl2  ctrl3 treat1 treat2 treat3 
    ##  1e+06  1e+06  1e+06  1e+06  1e+06  1e+06

Now the fold change of the genes that did not change, using the genes with a mean CPM above 1:

``` r
expressed <- rowMeans(cpm_hand) > 1
unchanged <- expressed & fc == 1
lfc <- function(norm) log2(rowMeans(norm[, grp == "treat"]) / rowMeans(norm[, grp == "ctrl"]))
round(c(n_unchanged = sum(unchanged),
        median_lfc_CPM = median(lfc(cpm_hand)[unchanged]),
        median_lfc_TPM = median(lfc(tpm)[unchanged]),
        share_below_zero_CPM = mean(lfc(cpm_hand)[unchanged] < 0)), 3)
```

    ##          n_unchanged       median_lfc_CPM       median_lfc_TPM 
    ##             9691.000               -0.548               -0.366 
    ## share_below_zero_CPM 
    ##                0.975

The typical unchanged gene has a CPM log fold change of -0.55 (it looks 1.5-fold lower in the treated group), and 98% of the unchanged genes have a negative fold change. TPM is off too, by -0.37. Fig 1 shows the whole cloud sitting below zero.

{% capture text-capture %}

``` r
ma_df <- function(norm, label) {
  data.frame(A = log2(rowMeans(norm))[expressed], M = lfc(norm)[expressed],
             truth = ifelse(fc == 1, "unchanged", "up 5-fold")[expressed], method = label)
}
d1 <- rbind(ma_df(cpm_hand, "CPM"), ma_df(tpm, "TPM"))
med1 <- aggregate(M ~ method, d1[d1$truth == "unchanged", ], median)
ggplot(d1, aes(A, M, colour = truth)) +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_hline(yintercept = 0) +
  geom_hline(data = med1, aes(yintercept = M), linetype = "dashed", colour = okabe[6]) +
  facet_wrap(~ method, scales = "free_x") +
  scale_colour_manual(values = c(unchanged = "grey55", `up 5-fold` = okabe[1])) +
  labs(x = "log2 mean expression (CPM or TPM)", y = "log2 fold change, treat vs control", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
```

![fig 1: simulated data, log2 fold change treat vs control against mean expression; grey genes did not change, orange genes went up 5-fold; the dashed line is the median of the unchanged genes](:rnaseq-normalization-cpm-tpm-tmm/ma-sim-1.png)

*fig 1: simulated data, log2 fold change treat vs control against mean expression; grey genes did not change, orange genes went up 5-fold; the dashed line is the median of the unchanged genes*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-ma-sim" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

#### What a DE test makes of it

A shift of -0.55 is not small next to the noise of a well-behaved experiment. edgeR without `calcNormFactors()` uses the library size alone, which is the CPM scaling inside a count model:

``` r
library(edgeR)
run_edger <- function(counts, tmm) {
  y <- DGEList(counts, group = grp)
  y <- y[filterByExpr(y), , keep.lib.sizes = FALSE]
  if (tmm) y <- calcNormFactors(y)
  design <- model.matrix(~ grp)
  fit <- glmQLFit(estimateDisp(y, design), design)
  res <- topTags(glmQLFTest(fit), n = Inf)$table
  called <- rownames(res)[res$FDR < 0.05]
  c(tested = nrow(res), called_up20 = sum(called %in% rownames(counts)[up]),
    called_unchanged = sum(!called %in% rownames(counts)[up]))
}
de_libsize <- run_edger(counts, tmm = FALSE)
de_libsize
```

    ##           tested      called_up20 called_unchanged 
    ##             9921               20             3214

3,214 of the 9,921 tested genes are called differentially expressed at a 5% FDR, and all of them are false. The method found the 20 real ones too, but they are lost in a list that is 99% wrong.

### Why it happens

From the expected count above, an unchanged gene's CPM in the treated group divided by its CPM in the control group is

$$
\frac{\text{CPM}_{g,\text{treat}}}{\text{CPM}_{g,\text{ctrl}}} \approx \frac{\sum_h \mu_h L_h}{\sum_h \mu_h \, \phi_h \, L_h},
$$

where $$\phi_h$$ is the true fold change of gene $$h$$ (5 for the 20 genes, 1 for the rest). It is the same number for every unchanged gene and it depends only on how much the total grew. For TPM the lengths drop out of the sums: $$\sum_h \mu_h / \sum_h \mu_h \phi_h$$. We know $$\mu$$, $$\phi$$ and $$L$$, so we can predict both shifts:

``` r
pred <- c(CPM = log2(sum(mol * len) / sum(mol * fc * len)),
          TPM = log2(sum(mol) / sum(mol * fc)))
rbind(predicted = pred,
      observed = c(median(lfc(cpm_hand)[unchanged]), median(lfc(tpm)[unchanged])))
```

    ##                  CPM        TPM
    ## predicted -0.5640554 -0.3724064
    ## observed  -0.5480298 -0.3661707

The prediction from the formula and the median in the data agree to the second decimal. TPM is shifted less than CPM because the 20 genes are a smaller share of the molecules than of the reads (they are long), not because TPM corrects anything between samples. The shift is a property of the total, so no per-gene normalization can fix it. We need a per-sample number that ignores the 20 genes.

### TMM and median of ratios by hand

Both methods find that number by assuming the typical gene did not change. They only differ in how they define "typical".

#### Steps: TMM

##### 1. Pick a reference sample

edgeR uses the sample whose upper quartile (75th percentile of the counts divided by library size) is closest to the mean upper quartile. All-zero genes are dropped first.

``` r
x <- counts[rowSums(counts) > 0, ]
N <- colSums(x)
uq <- apply(x, 2, quantile, 0.75) / N
ref <- which.min(abs(uq - mean(uq)))
colnames(x)[ref]
```

    ## [1] "treat2"

##### 2. M and A values against the reference

For each sample $$j$$ and gene $$g$$, $$M_g = \log_2 \frac{y_{gj}/N_j}{y_{gr}/N_r}$$ is the log ratio to the reference $$r$$ and $$A_g = \frac{1}{2}\log_2 \left( \frac{y_{gj}}{N_j} \frac{y_{gr}}{N_r} \right)$$ is the average log expression. Each $$M_g$$ gets a weight from its approximate variance, $$v_g = \frac{N_j - y_{gj}}{N_j y_{gj}} + \frac{N_r - y_{gr}}{N_r y_{gr}}$$, so genes with few reads count less.

##### 3. Trim

Drop the 30% most extreme $$M$$ values on each side (the genes that really changed end up here) and the 5% most extreme $$A$$ values on each side (very low and very high expression).

##### 4. Weighted mean, then centre

$$\log_2 f_j$$ is the weighted mean of the remaining $$M$$ values with weights $$1/v_g$$. Finally the factors are divided by their geometric mean so they multiply to 1.

``` r
tmm_one <- function(obs, refc, trimM = 0.3, trimA = 0.05) {
  No <- sum(obs); Nr <- sum(refc)
  M <- log2((obs / No) / (refc / Nr))
  A <- (log2(obs / No) + log2(refc / Nr)) / 2
  v <- (No - obs) / (No * obs) + (Nr - refc) / (Nr * refc)
  fin <- is.finite(M) & is.finite(A)          # genes with a zero in either sample drop out
  M <- M[fin]; A <- A[fin]; v <- v[fin]
  n <- length(M)
  keep <- rank(M) > floor(n * trimM) & rank(M) <= n - floor(n * trimM) &
          rank(A) > floor(n * trimA) & rank(A) <= n - floor(n * trimA)
  2^(sum(M[keep] / v[keep]) / sum(1 / v[keep]))
}
f_hand <- apply(x, 2, tmm_one, refc = x[, ref])
f_hand <- f_hand / exp(mean(log(f_hand)))
round(f_hand, 4)
```

    ##  ctrl1  ctrl2  ctrl3 treat1 treat2 treat3 
    ## 1.2106 1.2095 1.2047 0.8384 0.8492 0.7963

``` r
all.equal(f_hand, calcNormFactors(counts))
```

    ## [1] TRUE

The by-hand factors are the same as edgeR's. The treated samples get factors below 1 and the control samples above 1, which is the composition correction. Fig 2 shows what the trimming keeps for a control sample compared with the reference, which here is a treated sample.

{% capture text-capture %}

``` r
obs <- x[, "ctrl1"]; refc <- x[, ref]
M <- log2((obs / sum(obs)) / (refc / sum(refc)))
A <- (log2(obs / sum(obs)) + log2(refc / sum(refc))) / 2
fin <- is.finite(M) & is.finite(A)
n <- sum(fin)
kept <- rep(FALSE, length(M))
kept[fin] <- rank(M[fin]) > floor(n * 0.3) & rank(M[fin]) <= n - floor(n * 0.3) &
             rank(A[fin]) > floor(n * 0.05) & rank(A[fin]) <= n - floor(n * 0.05)
d2 <- data.frame(A, M, status = ifelse(rownames(x) %in% rownames(counts)[up], "up 5-fold",
                                       ifelse(kept, "kept by the trim", "trimmed")))[fin, ]
d2$status <- factor(d2$status, c("trimmed", "kept by the trim", "up 5-fold"))
d2 <- d2[order(d2$status), ]
ggplot(d2, aes(A, M, colour = status)) +
  geom_point(size = 0.5, alpha = 0.6) +
  geom_hline(yintercept = 0) +
  geom_hline(yintercept = log2(f_hand[["ctrl1"]] / f_hand[[ref]]), linetype = "dashed", colour = okabe[6]) +
  scale_colour_manual(values = c(trimmed = "grey70", `kept by the trim` = okabe[5], `up 5-fold` = okabe[1])) +
  labs(x = "A: mean log2 share of reads", y = "M: log2 ratio, ctrl1 / reference", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
```

![fig 2: M (log ratio) against A (mean log expression) for ctrl1 against the reference sample (treat2); blue genes survive the trimming and set the TMM factor, orange are the 20 genes that went up](:rnaseq-normalization-cpm-tpm-tmm/tmm-fig-1.png)

*fig 2: M (log ratio) against A (mean log expression) for ctrl1 against the reference sample (treat2); blue genes survive the trimming and set the TMM factor, orange are the 20 genes that went up*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-tmm-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

The dashed line is $$\log_2 f$$ for ctrl1 relative to the reference: the weighted centre of the kept genes, about half a unit above zero, while the 20 real changes sit far below and never enter the mean.

#### Steps: DESeq2's median of ratios

##### 1. A pseudo-reference sample

For every gene, the geometric mean of its counts over all samples. Genes with a zero anywhere have a geometric mean of zero and drop out.

##### 2. Ratios and their median

Divide each sample's counts by the pseudo-reference and take the median over genes. That median is the size factor.

``` r
log_geo <- rowMeans(log(counts))               # -Inf when any count is 0
use <- is.finite(log_geo)
sf_hand <- apply(counts[use, ], 2, function(col) exp(median(log(col) - log_geo[use])))
library(DESeq2)
dds <- DESeqDataSetFromMatrix(counts, data.frame(grp), ~ grp)
dds <- estimateSizeFactors(dds)
all.equal(sf_hand, sizeFactors(dds))
```

    ## [1] TRUE

Same numbers again. The two methods put the scale in different places: edgeR keeps the library size and multiplies it by $$f_j$$ (the "effective library size" $$N_j f_j$$), DESeq2 gives one size factor $$s_j$$ that already includes depth. To compare them, scale both to a geometric mean of 1:

``` r
eff <- colSums(counts) * f_hand
gm1 <- function(v) v / exp(mean(log(v)))
round(rbind(library_size = gm1(colSums(counts)), TMM_effective = gm1(eff), DESeq2 = gm1(sf_hand)), 3)
```

    ##               ctrl1 ctrl2 ctrl3 treat1 treat2 treat3
    ## library_size  1.093 0.984 0.963  1.031  0.952  0.984
    ## TMM_effective 1.323 1.190 1.160  0.864  0.809  0.784
    ## DESeq2        1.322 1.192 1.162  0.861  0.807  0.786

Library size alone puts the treated samples 1.21 times too high on average. TMM and DESeq2 agree with each other to within 0.4% for every sample.

### Does the fix work?

The same fold changes with the two normalizations, and the same DE tests. For DESeq2 we also run it once with the size factors replaced by the library sizes, which is what giving it CPM-like scaling does.

``` r
tmm_norm <- t(t(counts) / eff) * 1e6
deseq_norm <- counts(dds, normalized = TRUE)
round(c(median_lfc_TMM = median(lfc(tmm_norm)[unchanged]),
        median_lfc_DESeq2 = median(lfc(deseq_norm)[unchanged])), 3)
```

    ##    median_lfc_TMM median_lfc_DESeq2 
    ##            -0.001             0.002

``` r
de_tmm <- run_edger(counts, tmm = TRUE)
run_deseq <- function(dds) {
  res <- results(DESeq(dds, quiet = TRUE))
  called <- rownames(res)[which(res$padj < 0.05)]
  c(tested = sum(!is.na(res$padj)), called_up20 = sum(called %in% rownames(counts)[up]),
    called_unchanged = sum(!called %in% rownames(counts)[up]))
}
dds_lib <- dds
sizeFactors(dds_lib) <- gm1(colSums(counts))
de_deseq_lib <- run_deseq(dds_lib)
de_deseq <- run_deseq(dds)
rbind(edgeR_library_size = de_libsize, edgeR_TMM = de_tmm,
      DESeq2_library_size = de_deseq_lib, DESeq2_median_ratio = de_deseq)
```

    ##                     tested called_up20 called_unchanged
    ## edgeR_library_size    9921          20             3214
    ## edgeR_TMM             9921          20                2
    ## DESeq2_library_size  10000          20             3384
    ## DESeq2_median_ratio   6122          20               10

With TMM the false calls drop from 3,214 to 2, and with DESeq2's own size factors from 3,384 to 10, while the 20 real changes are still found. So the problem was never edgeR or DESeq2; it was the scaling. Fig 3 is fig 1 again with the two fixes.

{% capture text-capture %}

``` r
d3 <- rbind(ma_df(tmm_norm, "TMM"), ma_df(deseq_norm, "DESeq2 size factors"))
d3$method <- factor(d3$method, c("TMM", "DESeq2 size factors"))
med3 <- aggregate(M ~ method, d3[d3$truth == "unchanged", ], median)
ggplot(d3, aes(A, M, colour = truth)) +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_hline(yintercept = 0) +
  geom_hline(data = med3, aes(yintercept = M), linetype = "dashed", colour = okabe[6]) +
  facet_wrap(~ method, scales = "free_x") +
  scale_colour_manual(values = c(unchanged = "grey55", `up 5-fold` = okabe[1])) +
  labs(x = "log2 mean normalized expression", y = "log2 fold change, treat vs control", colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
```

![fig 3: the same simulated data after TMM and DESeq2 normalization; the unchanged genes are centred on zero](:rnaseq-normalization-cpm-tpm-tmm/ma-fix-1.png)

*fig 3: the same simulated data after TMM and DESeq2 normalization; the unchanged genes are centred on zero*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-ma-fix" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

### Where gene length comes in

TPM divides by length, so what is that good for? Within one sample a long gene collects more reads than a short gene with the same number of molecules. If the question is "which gene has more transcripts in this sample", length matters, and in the simulation we know the true number of molecules:

``` r
j <- "ctrl1"; e <- expressed
round(c(cor_logCPM_vs_molecules = cor(log(cpm_hand[e, j]), log(mol[e])),
        cor_logTPM_vs_molecules = cor(log(tpm[e, j]), log(mol[e]))), 3)
```

    ## cor_logCPM_vs_molecules cor_logTPM_vs_molecules 
    ##                   0.908                   0.987

TPM tracks the molecules better within a sample. Between samples it adds nothing: the length of a gene is the same in every sample, so it cancels in a fold change. $$\log_2 \text{TPM}_{gj} - \log_2 \text{CPM}_{gj} + \log_2 L_g$$ should be one constant per sample:

``` r
k_j <- log2(tpm) - log2(cpm_hand) + log2(len / 1000)
round(rbind(sd_over_genes = apply(k_j, 2, sd, na.rm = TRUE), constant = colMeans(k_j, na.rm = TRUE)), 3)
```

    ##               ctrl1 ctrl2 ctrl3 treat1 treat2 treat3
    ## sd_over_genes 0.000 0.000   0.0  0.000  0.000   0.00
    ## constant      1.292 1.289   1.3  1.478  1.459   1.49

Zero standard deviation across genes: between samples, TPM is CPM with a different per-sample divisor ($$\sum_h y_{hj}/L_h$$ instead of $$N_j$$). It is another library-size normalization, and it inherits composition bias in the same way, only weighted by molecules instead of reads.

#### Why neither goes into a count model

edgeR and DESeq2 model counts because the noise of a count depends on how many reads there are. A gene at 5 CPM is 10 reads in a 2-million-read library and 200 reads in a 40-million-read library, and the relative noise of those is very different. Once we divide by depth, that information is gone:

``` r
set.seed(7)
depth <- c(shallow_2M = 2e6, deep_40M = 40e6)
draws <- sapply(depth, function(N) rpois(5000, 5e-6 * N) / N * 1e6)   # a gene at 5 CPM
round(rbind(mean_CPM = colMeans(draws), sd_CPM = apply(draws, 2, sd),
            sd_a_count_model_assumes = sqrt(5)), 2)
```

    ##                          shallow_2M deep_40M
    ## mean_CPM                       5.01     5.01
    ## sd_CPM                         1.58     0.35
    ## sd_a_count_model_assumes       2.24     2.24

Given rounded CPM or TPM values, a count model would treat "5" as five reads in both libraries and assume a standard deviation of 2.24, when the real one is 1.58 in the shallow library and 0.35 in the deep one. That is why edgeR and DESeq2 take raw counts and put the normalization in as an offset ($$\log N_j f_j$$ or $$\log s_j$$), and why tximport passes transcript-length information to DESeq2 as offsets rather than as TPM.

### Does it hold on real data?

The SEQC (MAQC-III) project sequenced two reference RNAs, A (Universal Human Reference RNA, a pool of 10 cell lines) and B (Human Brain Reference RNA), and two mixtures of them, C = 3 parts A + 1 part B and D = 1 part A + 3 parts B. A and B each carry the ERCC spike-ins, 92 synthetic RNAs at known concentrations, added at 2% of the total RNA (mix 1 in A, mix 2 in B). The mixtures make the truth computable for every gene. I use the gene counts from the BGI sequencing site in the Bioconductor `seqc` package (5 libraries per sample, each sequenced on 16 lanes, which I add up).

{% capture text-capture %}

``` r
f_tar <- "data/seqc_1.24.0.tar.gz"   # Bioconductor 3.12 source package, 188 MB
if (!file.exists(f_tar))
  download.file("https://bioconductor.org/packages/3.12/data/experiment/src/contrib/seqc_1.24.0.tar.gz",
                f_tar, mode = "wb")
f_rda <- "data/seqc/data/ILM_refseq_gene_BGI.rda"
if (!file.exists(f_rda)) untar(f_tar, files = "seqc/data/ILM_refseq_gene_BGI.rda", exdir = "data")
f_ercc <- "data/ercc92_cms_095046.txt"   # ERCC concentrations in mix 1 and mix 2
if (!file.exists(f_ercc))
  download.file("https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_095046.txt", f_ercc)

load(f_rda)
bgi <- ILM_refseq_gene_BGI
lane_cols <- grep("^[ABCD]_", colnames(bgi), value = TRUE)    # E and F are not used here
library_id <- sub("_L0.*", "", lane_cols)                     # A_1_L01_FlowCellA -> A_1
seqc <- t(rowsum(t(as.matrix(bgi[, lane_cols])), library_id))
rownames(seqc) <- bgi$EntrezID
is_ercc <- bgi$IsERCC
gene_len <- setNames(bgi$GeneLength, bgi$EntrezID)
sgrp <- substr(colnames(seqc), 1, 1)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load-seqc" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
rbind(library_size_M = round(colSums(seqc) / 1e6, 1),
      ERCC_share = round(colSums(seqc[is_ercc, ]) / colSums(seqc), 3))
```

    ##                   A_1    A_2    A_3    A_4    A_5    B_1    B_2    B_3    B_4
    ## library_size_M 63.200 53.200 65.300 76.300 65.200 78.300 76.200 82.200 60.700
    ## ERCC_share      0.014  0.014  0.014  0.013  0.017  0.021  0.021  0.019  0.019
    ##                   B_5    C_1    C_2    C_3    C_4    C_5    D_1    D_2    D_3
    ## library_size_M 45.500 63.000 78.000 68.000 65.100 68.300 68.900 70.700 68.100
    ## ERCC_share      0.027  0.016  0.015  0.015  0.014  0.023  0.019  0.018  0.018
    ##                   D_4    D_5
    ## library_size_M 54.500 70.300
    ## ERCC_share      0.017  0.028

25,702 RefSeq genes and 92 ERCC spike-ins in 20 libraries of 46 to 82 million reads. The spike-ins take a larger share of the reads in B (2.1%) than in A (1.4%). They were added at the same fraction of total RNA, so B must contain less mRNA per microgram of total RNA. Keep that in mind; it comes back.

#### Gene length, checked on the spike-ins

The ERCC RNAs are 273 to 2022 nt long and their concentrations are known, so they test the length model behind TPM inside one sample: if reads are proportional to molecules times length, regressing log counts on log concentration and log length should give a slope of 1 for both.

``` r
ercc_info <- read.delim(f_ercc, check.names = FALSE)
ec <- seqc[is_ercc, ]
info <- ercc_info[match(rownames(ec), ercc_info[["ERCC ID"]]), ]
mix1 <- info[["concentration in Mix 1 (attomoles/ul)"]]
mix2 <- info[["concentration in Mix 2 (attomoles/ul)"]]
conc <- cbind(A = mix1, B = mix2, C = 0.75 * mix1 + 0.25 * mix2, D = 0.25 * mix1 + 0.75 * mix2)[, sgrp]
colnames(conc) <- colnames(ec)
detected <- rowSums(ec >= 10) == ncol(ec)
len_slope <- sapply(colnames(ec), function(j) {
  fit <- lm(log2(ec[detected, j]) ~ log2(conc[detected, j]) + log2(gene_len[is_ercc][detected]))
  coef(summary(fit))[, 1:2]
}, simplify = "array")
round(len_slope[, , "A_1"], 2)
```

    ##                                   Estimate Std. Error
    ## (Intercept)                           0.04       1.82
    ## log2(conc[detected, j])               0.99       0.03
    ## log2(gene_len[is_ercc][detected])     0.32       0.19

``` r
round(summary(len_slope[3, 1, ]), 2)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    0.11    0.21    0.26    0.26    0.32    0.37

With 56 spike-ins detected in every library, the concentration slope is 0.99 (median over libraries), as it should be. The length slope is only 0.26 (standard error about 0.19 in each library), not 1: in this protocol a long spike-in got more reads than a short one at the same concentration, but far less than in proportion to its length. Fig 4 shows it. The simulation above assumed reads proportional to length, so TPM looked perfect there. Here the length correction over-corrects: it is a model of the library preparation, not a law. For comparing genes within a sample it is still better than nothing, but it is not exact.

{% capture text-capture %}

``` r
d4 <- data.frame(len = gene_len[is_ercc][detected],
                 reads_per_conc = ec[detected, "A_1"] / conc[detected, "A_1"])
fit4 <- lm(log2(reads_per_conc) ~ log2(len), d4)
ggplot(d4, aes(log2(len), log2(reads_per_conc))) +
  geom_point(colour = okabe[5], size = 1.8) +
  geom_smooth(method = "lm", se = FALSE, colour = "black", size = 0.7) +
  geom_abline(intercept = coef(fit4)[1] + (coef(fit4)[2] - 1) * mean(log2(d4$len)), slope = 1,
              linetype = "dashed", colour = okabe[6]) +
  labs(x = "log2 transcript length (nt)", y = "log2 reads per attomole/ul") +
  theme_bw()
```

![fig 4: ERCC spike-ins in library A\_1, reads per unit concentration against transcript length; TPM assumes the dashed slope of 1, the solid line is the fitted slope](:rnaseq-normalization-cpm-tpm-tmm/ercc-fig-1.png)

*fig 4: ERCC spike-ins in library A\_1, reads per unit concentration against transcript length; TPM assumes the dashed slope of 1, the solid line is the fitted slope*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-ercc-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

#### A versus B: five answers to "where is zero?"

Each normalization gives every library one scale number. The library size, the TPM divisor $$\sum_h y_{hj}/L_h$$, TMM's effective library size and DESeq2's size factor are computed on the genes. The spike-in scale is the median, over detected spike-ins, of the count divided by the known concentration; because the spike-ins were added per microgram of total RNA, it measures reads per unit of input RNA.

``` r
gc <- seqc[!is_ercc, ]
gc <- gc[rowSums(gc) > 0, ]
dds_seqc <- estimateSizeFactors(DESeqDataSetFromMatrix(gc, data.frame(sgrp), ~ sgrp))
scales <- cbind(library_size = colSums(gc),
                TPM = colSums(gc / gene_len[rownames(gc)]),
                TMM = colSums(gc) * calcNormFactors(gc),
                DESeq2 = sizeFactors(dds_seqc),
                ERCC = apply(ec[detected, ] / conc[detected, ], 2, median))
log_scale <- log2(scales) - log2(scales[, "library_size"])      # relative to library size
shift_BA <- colMeans(log_scale[sgrp == "B", ]) - colMeans(log_scale[sgrp == "A", ])
round(shift_BA, 3)
```

    ## library_size          TPM          TMM       DESeq2         ERCC 
    ##        0.000       -0.284       -0.308       -0.303        0.423

These numbers are the B-vs-A log fold change that each method calls "no change", measured on the CPM scale. CPM's zero is at 0 by definition. TMM and DESeq2 put it at -0.31 and -0.30, so after TMM every gene's B/A fold change is 0.31 higher than with CPM. The spike-ins put it at 0.42, the other way. Between TMM and the spike-ins there is 0.73 on the log2 scale, a factor of 1.66 for every gene in the genome. Fig 5 draws the lines on top of the data.

{% capture text-capture %}

``` r
cpm_s <- t(t(seqc) / colSums(gc)) * 1e6
mA <- rowMeans(cpm_s[, sgrp == "A"]); mB <- rowMeans(cpm_s[, sgrp == "B"])
ok5 <- mA > 0.5 & mB > 0.5
d5 <- data.frame(A = log2((mA + mB) / 2), M = log2(mB / mA), ercc = is_ercc)[ok5, ]
d5$ratio <- NA
d5$ratio[d5$ercc] <- paste0("ERCC ", info$subgroup[match(rownames(d5)[d5$ercc], info[["ERCC ID"]])])
lab <- c(A = "ERCC 4:1", B = "ERCC 1:1", C = "ERCC 1:1.5", D = "ERCC 1:2")
d5$ratio[d5$ercc] <- lab[sub("ERCC ", "", d5$ratio[d5$ercc])]
line_col <- c(library_size = okabe[8], TPM = okabe[7], TMM = okabe[5], DESeq2 = okabe[3], ERCC = okabe[1])
lines5 <- data.frame(method = factor(names(shift_BA), names(line_col)), y = shift_BA)
labels5 <- data.frame(y = c(shift_BA[["ERCC"]] + 0.08, 0.06, mean(shift_BA[c("TPM", "TMM", "DESeq2")]) - 0.08),
                      x = 13.5, hjust = 1, vjust = c(0, 0, 1),
                      text = c("ERCC", "library size (CPM)", "TMM, DESeq2, TPM"))
ggplot(d5[!d5$ercc, ], aes(A, M)) +
  geom_point(size = 0.3, alpha = 0.15, colour = "grey40") +
  geom_hline(data = lines5, aes(yintercept = y, colour = method), size = 0.7) +
  geom_point(data = d5[d5$ercc, ], aes(shape = ratio), size = 2, colour = "black") +
  geom_label(data = labels5, aes(x = x, y = y, label = text, hjust = hjust, vjust = vjust), size = 3, label.size = 0,
             label.padding = unit(0.1, "lines")) +
  scale_colour_manual(values = line_col) +
  scale_shape_manual(values = c(16, 17, 15, 4)) +
  coord_cartesian(ylim = c(-5, 5)) +
  labs(x = "log2 mean CPM", y = "log2 fold change B / A (CPM)", colour = "zero line", shape = "spike-ins") +
  theme_bw()
```

![fig 5: SEQC sample B vs A on the CPM scale (mean of 5 libraries each); each coloured line is where one normalization puts zero; black symbols are ERCC spike-ins by their known mix 1 : mix 2 ratio](:rnaseq-normalization-cpm-tpm-tmm/ma-seqc-1.png)

*fig 5: SEQC sample B vs A on the CPM scale (mean of 5 libraries each); each coloured line is where one normalization puts zero; black symbols are ERCC spike-ins by their known mix 1 : mix 2 ratio*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-ma-seqc" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

The spike-ins are the only features in fig 5 with a known answer, and they line up with the design. Measured from the ERCC zero line, each group sits at its known ratio:

``` r
ercc_M <- tapply(d5$M[d5$ercc], d5$ratio[d5$ercc], median)
expected <- c(`ERCC 1:1` = 0, `ERCC 1:1.5` = log2(1.5), `ERCC 1:2` = 1, `ERCC 4:1` = -2)
round(cbind(observed = ercc_M - shift_BA[["ERCC"]], expected = expected[names(ercc_M)]), 2)
```

    ##            observed expected
    ## ERCC 1:1       0.01     0.00
    ## ERCC 1:1.5     0.59     0.58
    ## ERCC 1:2       1.00     1.00
    ## ERCC 4:1      -1.92    -2.00

TMM and DESeq2 put the 1:1 spike-ins at a fold change of 0.74 instead of 0. Brain and a pool of cell lines differ in thousands of genes, so "most genes do not change" is not true here, and TMM's zero is wherever the trimmed middle of that lopsided cloud happens to fall. TPM lands next to them for a different reason: its divisor weights every read by one over the gene's length, and the brain's reads come from longer genes.

``` r
read_weighted_len <- colSums(gc) / colSums(gc / gene_len[rownames(gc)])   # harmonic mean, weighted by reads
round(tapply(read_weighted_len, sgrp, mean))
```

    ##    A    B    C    D 
    ## 2252 2741 2337 2576

A log2 ratio of 0.28 between B and A, which is TPM's whole shift (with the sign flipped). So TPM's agreement with TMM here is a coincidence of lengths, not a composition correction.

Is the gap between CPM and TMM caused by a few dominant genes, as in the simulation? Dropping the most abundant genes before computing the library size barely moves it:

``` r
top_gap <- sapply(c(0, 10, 100, 1000), function(ntop) {
  topg <- order(rowMeans(t(t(gc) / colSums(gc))), decreasing = TRUE)[seq_len(ntop)]
  s <- log2(colSums(if (ntop > 0) gc[-topg, ] else gc)) - log2(colSums(gc))
  mean(s[sgrp == "B"]) - mean(s[sgrp == "A"])
})
setNames(round(top_gap, 3), paste0("drop_top_", c(0, 10, 100, 1000)))
```

    ##    drop_top_0   drop_top_10  drop_top_100 drop_top_1000 
    ##         0.000        -0.037        -0.039        -0.090

In real tissue comparisons the composition difference is spread over many genes, not a handful. That is what TMM's trimming is built for, and also why it is hard to say by eye whether its answer is right.

#### The mixtures tell us which zero is which

If A has $$k$$ times as much mRNA per microgram of total RNA as B, then mixture C (3:1 by total RNA) has gene shares

$$
p_{gC} = \frac{3 k \, a_g + b_g}{3k + 1} = w_C \, a_g + (1 - w_C) \, b_g, \qquad w_C = \frac{3k}{3k + 1},
$$

where $$a_g$$ and $$b_g$$ are the gene's shares of reads in A and B. For D, $$w_D = k/(k + 3)$$. We can fit $$w_C$$ and $$w_D$$ from the genes alone, without any spike-ins and without choosing a normalization, because shares are what CPM measures:

``` r
keep_g <- rowSums(gc >= 10) == ncol(gc)
p <- t(t(gc[keep_g, ]) / colSums(gc[keep_g, ]))
a <- rowMeans(p[, sgrp == "A"]); b <- rowMeans(p[, sgrp == "B"])
pC <- rowMeans(p[, sgrp == "C"]); pD <- rowMeans(p[, sgrp == "D"])
fit_w <- function(target) optimize(function(w) sum((log2(w * a + (1 - w) * b) - log2(target))^2), c(0, 1))$minimum
w <- c(C = fit_w(pC), D = fit_w(pD))
k_mix <- c(from_C = w[["C"]] / (3 * (1 - w[["C"]])), from_D = 3 * w[["D"]] / (1 - w[["D"]]))
k_ercc <- 2^shift_BA[["ERCC"]]
round(c(w, k_mix, from_ERCC = k_ercc), 3)
```

    ##         C         D    from_C    from_D from_ERCC 
    ##     0.791     0.293     1.262     1.245     1.341

Without the mRNA difference $$w_C$$ would be 0.75 and $$w_D$$ 0.25. The fitted values are 0.791 and 0.293, and they give the same mRNA ratio from two independent mixtures: A has 1.26 (from C) or 1.24 (from D) times as much mRNA per microgram as B. The spike-ins, which never entered this fit, say 1.34. Two independent measurements agree that the brain RNA has a fifth to a quarter less mRNA per microgram, and that is a global difference that CPM cannot see and TMM and DESeq2 remove on purpose.

#### C versus D, against the truth

With $$k$$ known, the true C-vs-D fold change of every gene per microgram of input RNA is $$\log_2 \frac{3 k a_g + b_g}{k a_g + 3 b_g}$$. I use the mixture estimate of $$k$$ (the mean of the two), so the spike-ins are tested rather than used. Then each normalization's C-vs-D fold change is compared with the truth:

``` r
k_use <- mean(k_mix)
truth_cd <- log2((3 * k_use * a + b) / (k_use * a + 3 * b))
obs_cd <- function(s) {
  nn <- t(t(gc[keep_g, ]) / s)
  log2(rowMeans(nn[, sgrp == "C"]) / rowMeans(nn[, sgrp == "D"]))
}
err <- sapply(colnames(scales), function(m) obs_cd(scales[, m]) - truth_cd)
round(rbind(median_error = apply(err, 2, median), spread_MAD = apply(err, 2, mad)), 3)
```

    ##              library_size    TPM    TMM DESeq2  ERCC
    ## median_error       -0.160 -0.300 -0.305 -0.288 0.045
    ## spread_MAD          0.051  0.051  0.052  0.052 0.053

``` r
round(c(predicted_CPM_error = log2((k_use + 3) / (3 * k_use + 1))), 3)
```

    ## predicted_CPM_error 
    ##              -0.162

Every method has the same spread around the truth, 0.052 on the log2 scale. Normalization is one number per library, so it cannot make a gene's fold change more or less accurate relative to other genes; it can only move the zero. And the zeros are where the composition argument says they should be. CPM is off by -0.16, which matches the error predicted from the mRNA ratio alone (-0.16): CPM measures shares, and C has more mRNA than D. TMM and DESeq2 are off by -0.31 and -0.29, because they also centre the typical gene, and the typical gene really does go up in C. The spike-ins are off by 0.05. Fig 6 shows the five error distributions.

{% capture text-capture %}

``` r
d6 <- data.frame(method = factor(rep(colnames(err), each = nrow(err)), colnames(err)), error = as.vector(err))
ggplot(d6, aes(error, colour = method)) +
  geom_density(size = 0.8) +
  geom_vline(xintercept = 0) +
  scale_colour_manual(values = okabe[c(8, 7, 5, 3, 1)]) +
  coord_cartesian(xlim = c(-0.8, 0.5)) +
  labs(x = "observed minus true log2 fold change, C vs D", y = "density", colour = NULL) +
  theme_bw()
```

![fig 6: SEQC C vs D, observed log2 fold change minus the truth from the mixture design, for each normalization; the spread is identical, only the centre moves](:rnaseq-normalization-cpm-tpm-tmm/cd-fig-1.png)

*fig 6: SEQC C vs D, observed log2 fold change minus the truth from the mixture design, for each normalization; the spread is identical, only the centre moves*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-cd-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

Does this mean TMM is wrong? Only if "per microgram of total RNA" is the question. In the simulation, "per cell" was the question and the cell's other genes did not change, so TMM was right and a spike-in added per microgram would have been wrong (the 20 genes raised the total, so per microgram everything else went down). The normalization does not discover the truth; it encodes an assumption about what stayed constant. TMM and DESeq2 assume the typical gene, spike-ins assume the amount of input RNA, and CPM and TPM assume the total output.

### Conclusion

When a few genes take more of the reads, CPM and TPM report every other gene as lower: 3,214 false calls in the simulation with the library size as the only scaling, against 2 with TMM and 10 with DESeq2's size factors. TMM and the median of ratios are a few lines of R each and match `calcNormFactors()` and `estimateSizeFactors()` exactly; they agree with each other to a few percent. TPM's length correction helps only for comparing genes within a sample, and on the ERCC spike-ins even that was approximate (length slope 0.26 instead of 1). On the SEQC mixtures, all normalizations gave the same gene-to-gene accuracy and differed only in where they put zero: the spike-ins were within 0.05 of the per-input truth, TMM and DESeq2 0.31 away, because brain RNA has less mRNA than the cell-line pool and they remove that on purpose. For differential expression, give raw counts to edgeR or DESeq2 and let TMM or the size factors handle depth and composition, and look at a plot like fig 5 when the two groups are very different. Use TPM to rank genes within a sample, not for between-sample tests. If a global change in RNA content is the biology you care about, you need spike-ins added per cell or per input amount, and you have to trust them.

| Normalization           | What it removes       | What it assumes is constant | Simulation: median log2FC of unchanged genes | SEQC C vs D: median error | Use it for                                         |
|-------------------------|-----------------------|-----------------------------|----------------------------------------------|---------------------------|----------------------------------------------------|
| CPM                     | sequencing depth      | total reads (output)        | -0.55                                        | -0.16                     | plots, filtering (`filterByExpr`), quick looks     |
| TPM                     | depth and length      | total molecules (output)    | -0.37                                        | -0.30                     | comparing genes within a sample                    |
| TMM (edgeR)             | depth and composition | the trimmed typical gene    | -0.00                                        | -0.31                     | between-sample DE, as an offset in the count model |
| DESeq2 median of ratios | depth and composition | the median gene             | 0.00                                         | -0.29                     | between-sample DE, as an offset in the count model |
| Spike-ins (ERCC)        | depth only            | amount of input RNA         | not simulated                                | 0.05                      | global changes in RNA content, if added carefully  |

### References:

-   Robinson MD, Oshlack A. 2010. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biology 11:R25. <https://doi.org/10.1186/gb-2010-11-3-r25>
-   Anders S, Huber W. 2010. Differential expression analysis for sequence count data. Genome Biology 11:R106. <https://doi.org/10.1186/gb-2010-11-10-r106>
-   Robinson MD, McCarthy DJ, Smyth GK. 2010. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics 26:139–140. <https://doi.org/10.1093/bioinformatics/btp616>
-   Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. <https://doi.org/10.1186/s13059-014-0550-8>
-   Li B, Dewey CN. 2011. RSEM: accurate transcript quantification from RNA-Seq data with or without a reference genome. BMC Bioinformatics 12:323. <https://doi.org/10.1186/1471-2105-12-323>
-   Wagner GP, Kin K, Lynch VJ. 2012. Measurement of mRNA abundance using RNA-seq data: RPKM measure is inconsistent among samples. Theory in Biosciences 131:281–285. <https://doi.org/10.1007/s12064-012-0162-3>
-   Soneson C, Love MI, Robinson MD. 2015. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. F1000Research 4:1521. <https://doi.org/10.12688/f1000research.7563.2>
-   Lovén J, Orlando DA, Sigova AA, et al. 2012. Revisiting global gene expression analysis. Cell 151:476–482. <https://doi.org/10.1016/j.cell.2012.10.012>
-   Jiang L, Schlesinger F, Davis CA, et al. 2011. Synthetic spike-in standards for RNA-seq experiments. Genome Research 21:1543–1551. <https://doi.org/10.1101/gr.121095.111>
-   SEQC/MAQC-III Consortium. 2014. A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium. Nature Biotechnology 32:903–914. <https://doi.org/10.1038/nbt.2957>
-   Evans C, Hardin J, Stoebel DM. 2018. Selecting between-sample RNA-Seq normalization methods from the perspective of their assumptions. Briefings in Bioinformatics 19:776–792. <https://doi.org/10.1093/bib/bbx008>
-   Zhao S, Ye Z, Stanton R. 2020. Misuse of RPKM or TPM normalization when comparing across samples and sequencing protocols. RNA 26:903–909. <https://doi.org/10.1261/rna.074922.120>
