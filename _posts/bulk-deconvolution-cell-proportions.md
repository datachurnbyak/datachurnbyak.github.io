---
lng_pair: id_bulk_deconvolution_cell_proportions
title: "Is it the genes or the cells? Estimating cell-type proportions from bulk RNA"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["deconvolution", "cell-type proportions", "rna-seq", "microarray", "limma", "r"]
img: ":bulk-deconvolution-cell-proportions/de-sim-volcano-1.png"
date: 2024-07-17 09:00:00 -0600
meta_modify_date: 2024-07-17 09:00:00 -0600
meta_description: "A bulk sample is a mix of cells. Non-negative least squares by hand, why the fit must be on the linear scale, what a missing cell type does, and DE genes that are only a change in cell mix."
---

### Introduction

<!-- outline-start -->A bulk RNA sample is a mix of cells. When a gene goes up between two groups, either the cells changed what they express, or the sample contains more of the cells that always express it. Deconvolution estimates how much of each cell type is in the mix, and it is simple enough to write by hand.<!-- outline-end --> The questions people ask about it are mostly about tools: which method is best, why CIBERSORT throws an error, whether to normalise first. The question they rarely ask is the more important one:

> Is my list of differentially expressed genes a list of genes, or a list of cell types?

In this post we mix pure cell-type profiles in known proportions, estimate the proportions back with non-negative least squares written in a few lines of R, and check it against the `nnls` package. Then we break it in the two common ways (fitting on the log scale, and leaving a cell type out of the reference), make a set of "DE genes" that come only from a change in cell mix, and see what adding the estimated proportions to the limma design does. Last, we try it on real arrays where the answer is known: four immune cell lines and their mixtures from Abbas et al. (2009).

### Background

We have $$G$$ genes, $$K$$ cell types and $$n$$ bulk samples. $$S$$ is the $$G \times K$$ reference (signature) matrix: $$S_{gk}$$ is the expression of gene $$g$$ in pure cell type $$k$$. $$p_i = (p_{i1}, \dots, p_{iK})$$ are the proportions of the cell types in bulk sample $$i$$. If expression adds up when cells are mixed, the bulk profile $$y_i$$ is

$$
y_{gi} = \sum_{k=1}^{K} S_{gk} \, p_{ik} + \varepsilon_{gi},
$$

a linear regression with the reference profiles as predictors and the proportions as coefficients. Proportions cannot be negative, so we solve the least squares problem with that constraint:

$$
\hat{p}_i = \arg\min_{p \ge 0} \lVert y_i - S p \rVert^2 ,
$$

and divide by the sum to get fractions, $$\hat{p}_{ik} / \sum_k \hat{p}_{ik}$$. The sum also soaks up any overall scale difference between the bulk sample and the reference (library size, array brightness). This is non-negative least squares (NNLS, Lawson and Hanson 1974).

One way to solve it is projected gradient descent: take a gradient step on the squared error, then set any negative value to zero,

$$
p^{(t+1)} = \max\!\left(0,\; p^{(t)} - \eta \left(S^T S \, p^{(t)} - S^T y\right)\right),
$$

with step $$\eta = 1/\lambda_{\max}(S^T S)$$, which is small enough that every step lowers the squared error.

#### Intuitive explanation of deconvolution

Each cell type contributes its own profile, scaled by how much of it is there. A gene expressed only in monocytes reads out the monocyte share directly; a gene expressed everywhere tells us little. Least squares weighs all genes together and finds the mix of profiles closest to the bulk sample. The equation only holds on the scale where expression adds up: counts or linear intensities. On the log scale, the log of a sum is not the sum of logs, and the regression no longer describes the mixing.

The same equation explains composition-driven DE. The log expression of gene $$g$$ in sample $$i$$ is $$\log \sum_k S_{gk} p_{ik}$$. If group 2 has more monocytes, every monocyte gene goes up in group 2 even when no cell changed its expression at all.

### Simulating mixtures where we know the answer

Five cell types and 1,000 genes. Every gene has a base level shared by all cell types plus a small cell-type deviation. Each cell type has 40 marker genes expressed about 6 to 30 times higher than elsewhere. NK cells are made to resemble T cells: their deviations are mostly the T cell ones, and they share part of the T cell markers. The reference we fit with is measured separately from the profiles that make the mixtures, so it carries its own noise, as a reference from sorted cells would.

{% capture text-capture %}

``` r
set.seed(2024)
G <- 1000; types <- c("T", "B", "mono", "NK", "neutro"); K <- length(types)
base <- rnorm(G, 7, 1.5)                                   # log2 base level of each gene
dev <- matrix(rnorm(G * K, 0, 0.5), G, K, dimnames = list(NULL, types))
dev[, "NK"] <- 0.8 * dev[, "T"] + 0.3 * rnorm(G)            # NK profile resembles T
markers <- split(1:(40 * K), rep(types, each = 40))[types]  # genes 1-40 T, 41-80 B, ...
for (k in types) dev[markers[[k]], k] <- dev[markers[[k]], k] + runif(40, 2.5, 5)
dev[markers$T, "NK"] <- dev[markers$T, "NK"] + 2            # NK shares part of the T markers
S <- 2^(base + dev)                                         # true pure profiles, linear scale
R <- S * 2^matrix(rnorm(G * K, 0, 0.15), G)                 # the reference we get to use
rdir <- function(n, a) {                                    # Dirichlet draws via gammas
  x <- matrix(rgamma(n * length(a), a), n, byrow = TRUE); x / rowSums(x)
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-sim-reference" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
round(R[c(1, 41, 81, 121, 161, 500), ])
```

    ##         T   B mono   NK neutro
    ## [1,] 4050 520  310  842    450
    ## [2,]   25 311   95   35     87
    ## [3,]   65  25 1519   56     34
    ## [4,]  104 159   86 1214     72
    ## [5,]  774 764  689  916   6507
    ## [6,]  146 145  154  174    178

``` r
round(cor(log2(R)), 2)
```

    ##           T    B mono   NK neutro
    ## T      1.00 0.72 0.71 0.85   0.74
    ## B      0.72 1.00 0.71 0.69   0.73
    ## mono   0.71 0.71 1.00 0.68   0.73
    ## NK     0.85 0.69 0.68 1.00   0.71
    ## neutro 0.74 0.73 0.73 0.71   1.00

The first five rows are one marker per cell type, the last an ordinary gene. On the log scale NK and T correlate at 0.85; the other pairs are much lower. Now 40 bulk samples with proportions drawn around a blood-like mix (mostly T cells), multiplicative noise for each gene and sample, and a random scale per sample for library size:

``` r
set.seed(1)
n <- 40
P <- rdir(n, c(8, 3, 4, 2, 3)); colnames(P) <- types        # true proportions
Y <- S %*% t(P) * 2^matrix(rnorm(G * n, 0, 0.25), G)        # mixing happens on the linear scale
Y <- sweep(Y, 2, runif(n, 0.7, 1.3), "*")                   # library size / array brightness
round(head(P), 3)
```

    ##          T     B  mono    NK neutro
    ## [1,] 0.226 0.194 0.242 0.079  0.259
    ## [2,] 0.525 0.190 0.160 0.037  0.088
    ## [3,] 0.386 0.140 0.117 0.154  0.203
    ## [4,] 0.391 0.149 0.139 0.148  0.173
    ## [5,] 0.422 0.133 0.227 0.102  0.116
    ## [6,] 0.230 0.236 0.150 0.172  0.211

### Non-negative least squares by hand

The projected gradient from the Background, with a stopping rule:

``` r
nnls_pg <- function(A, y, iters = 20000, tol = 1e-12) {
  AtA <- crossprod(A); Aty <- drop(crossprod(A, y))
  step <- 1 / max(eigen(AtA, symmetric = TRUE, only.values = TRUE)$values)
  p <- rep(0, ncol(A))
  for (i in seq_len(iters)) {
    p_new <- pmax(0, p - step * drop(AtA %*% p - Aty))     # gradient step, then clip at zero
    done <- max(abs(p_new - p)) < tol * max(p_new)
    p <- p_new
    if (done) break
  }
  p
}
p1 <- nnls_pg(R, Y[, 1])
library(nnls)
rbind(by_hand = p1, nnls = nnls(R, Y[, 1])$x)
```

    ##              [,1]      [,2]      [,3]       [,4]     [,5]
    ## by_hand 0.1931261 0.1640379 0.1593317 0.09334512 0.204762
    ## nnls    0.1931261 0.1640379 0.1593317 0.09334512 0.204762

``` r
all.equal(p1, nnls(R, Y[, 1])$x)
```

    ## [1] TRUE

``` r
rbind(estimate = round(p1 / sum(p1), 3), truth = round(P[1, ], 3))   # as fractions
```

    ##              T     B  mono    NK neutro
    ## estimate 0.237 0.201 0.196 0.115  0.251
    ## truth    0.226 0.194 0.242 0.079  0.259

The two solvers agree, and dividing by the sum gives fractions close to the truth for sample 1.

Now all 40 samples, and the root mean squared error (RMSE) for each cell type:

``` r
deconv <- function(R, Y) {
  E <- t(apply(Y, 2, function(y) nnls_pg(R, y)))
  colnames(E) <- colnames(R)
  E / rowSums(E)
}
rmse <- function(E, truth) sqrt(colMeans((E - truth)^2))
E_lin <- deconv(R, Y)
round(rbind(rmse = rmse(E_lin, P), correlation = diag(cor(E_lin, P))), 3)
```

    ##                 T     B  mono    NK neutro
    ## rmse        0.029 0.012 0.022 0.019  0.015
    ## correlation 0.974 0.983 0.980 0.982  0.966

With the right reference on the right scale, the error is 0.012 to 0.029 per cell type, and the estimates correlate with the truth at 0.97 or better. The largest error is for T cells, the type that NK cells resemble.

### Where it goes wrong

#### Fitting on the log scale

Expression data usually arrive log-transformed, and it is tempting to pass them straight to the deconvolution. Same samples, same reference, both in log2:

``` r
E_log <- deconv(log2(R), log2(Y))
round(rbind(rmse_linear = rmse(E_lin, P), rmse_log = rmse(E_log, P),
            mean_error_log = colMeans(E_log - P)), 3)
```

    ##                     T     B  mono    NK neutro
    ## rmse_linear     0.029 0.012 0.022 0.019  0.015
    ## rmse_log        0.092 0.029 0.020 0.086  0.026
    ## mean_error_log -0.083 0.015 0.007 0.074 -0.012

The overall RMSE goes from 0.020 to 0.060, and the errors are not random: T cells are underestimated by 0.083 on average and NK cells overestimated by 0.074. Fig 1 shows it.

![fig 1: estimated against true proportions in the 40 simulated samples, fitting on the linear scale (left) or the log2 scale (right); the dashed line is perfect agreement](:bulk-deconvolution-cell-proportions/fit-scatter-sim-1.png)

*fig 1: estimated against true proportions in the 40 simulated samples, fitting on the linear scale (left) or the log2 scale (right); the dashed line is perfect agreement*

{% capture text-capture %}

``` r
d1 <- rbind(data.frame(scale = "linear scale", truth = as.vector(P), estimate = as.vector(E_lin),
                       type = rep(types, each = n)),
            data.frame(scale = "log2 scale", truth = as.vector(P), estimate = as.vector(E_log),
                       type = rep(types, each = n)))
d1$type <- factor(d1$type, levels = types)
ggplot(d1, aes(truth, estimate, colour = type)) +
  geom_abline(linetype = 2, colour = "grey50") + geom_point(size = 1.6, alpha = 0.8) +
  facet_wrap(~scale) + coord_equal() +
  scale_colour_manual(values = okabe[1:5]) +
  labs(x = "true proportion", y = "estimated proportion", colour = "cell type") +
  theme_minimal(base_size = 12)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fit-scatter-sim" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

Why? Take one gene at 1,000 in cell type A and 10 in cell type B, and a 50:50 mix:

``` r
a <- c(A = 1000, B = 10)
mix <- 0.5 * a["A"] + 0.5 * a["B"]
c(linear_mix = unname(mix), log2_of_mix = unname(log2(mix)),
  mix_of_log2 = sum(0.5 * log2(a)))
```

    ##  linear_mix log2_of_mix mix_of_log2 
    ##  505.000000    8.980140    6.643856

``` r
# the share of A that the log-scale model needs to reach log2(mix)
unname((log2(mix) - log2(a["B"])) / (log2(a["A"]) - log2(a["B"])))
```

    ## [1] 0.8516457

The log of the mix is 8.98, close to the log of the high cell type (9.97), not halfway between. A model that mixes on the log scale needs 85% of A to get there. Each cell type is the high one for its own markers, so across genes these errors partly cancel, but not evenly: here T and NK share many of the same high genes, and the log-scale fit cannot split them. Zhong and Liu (2012) made this point for deconvolution methods, and the benchmark by Avila Cobos et al. (2020) found that keeping the data on the linear scale gave the best results. If your data are log2, use `2^x` before deconvolving.

#### A cell type missing from the reference

A reference rarely covers every cell in the tissue. Fit the same samples with NK cells left out:

``` r
E_noNK <- deconv(R[, types != "NK"], Y)
round(rbind(rmse = rmse(E_noNK, P[, types != "NK"]),
            mean_error = colMeans(E_noNK - P[, types != "NK"])), 3)
```

    ##                T     B  mono neutro
    ## rmse       0.067 0.026 0.034  0.029
    ## mean_error 0.046 0.019 0.025  0.020

The NK share does not disappear. The true NK share is 0.109 on average; T cells take the largest part of it, 0.046 (42%), and the rest spreads over the other three. A missing cell type goes first to its closest relative in the reference, and nothing in the proportions themselves tells us so. They still sum to one.

The residuals do tell us. Here is the fraction of each bulk profile that the fit leaves unexplained, and the genes with the largest relative residuals:

``` r
fit_resid <- function(R, Y) {
  B <- sapply(seq_len(ncol(Y)), function(i) nnls_pg(R, Y[, i]))
  Y - R %*% B
}
res_full <- fit_resid(R, Y); res_noNK <- fit_resid(R[, types != "NK"], Y)
unexplained <- function(res) mean(colSums(res^2) / colSums(Y^2))
c(full_reference = unexplained(res_full), without_NK = unexplained(res_noNK))
```

    ## full_reference     without_NK 
    ##     0.03156173     0.07135853

``` r
rel_resid <- rowMeans(res_noNK / Y)
top <- order(rel_resid, decreasing = TRUE)[1:40]
table(marker_of = c(rep(types, each = 40), rep("none", G - 200))[top])
```

    ## marker_of
    ## NK  T 
    ## 39  1

The unexplained part grows from 3.16% to 7.14%, but without a full reference to compare with we would not know whether 7% is a lot. The gene-level view is clearer: of the 40 genes the fit misses most, 39 are NK markers (fig 2). A set of genes the reference consistently under-predicts, all pointing to one biology, is the sign of a missing cell type.

![fig 2: mean relative residual of each gene when NK cells are left out of the reference; NK markers stand out](:bulk-deconvolution-cell-proportions/missing-nk-fig-1.png)

*fig 2: mean relative residual of each gene when NK cells are left out of the reference; NK markers stand out*

{% capture text-capture %}

``` r
d2 <- data.frame(gene = 1:G, rel_resid = rel_resid,
                 marker = factor(c(rep(types, each = 40), rep("none", G - 200)), levels = c(types, "none")))
ggplot(d2, aes(gene, rel_resid, colour = marker)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_point(size = 1) +
  scale_colour_manual(values = c(okabe[1:5], "grey80"), name = "marker of") +
  labs(x = "gene (markers first, 40 per cell type)", y = "mean (observed - fitted) / observed") +
  theme_minimal(base_size = 12)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-missing-nk-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

### DE genes that are only a change in cell mix

Now the reason to care. 40 new samples in two groups of 20. Cases have more monocytes on average, and in no cell type does any gene change, except 50 genes (not markers) that go up or down 1.5-fold in every cell type of the cases. Those 50 are the true DE genes.

``` r
set.seed(7)
grp <- factor(rep(c("control", "case"), each = 20), levels = c("control", "case"))
P2 <- rbind(rdir(20, c(8, 3, 4, 2, 3)), rdir(20, c(6, 3, 12, 2, 3))); colnames(P2) <- types
true_de <- sample(201:G, 50)
lfc <- rep(0, G); lfc[true_de] <- sample(c(-0.6, 0.6), 50, replace = TRUE)
Y2 <- sapply(1:40, function(i) S %*% P2[i, ] * 2^(lfc * (grp[i] == "case")))
Y2 <- Y2 * 2^matrix(rnorm(G * 40, 0, 0.25), G)
round(apply(P2, 2, tapply, grp, mean), 3)
```

    ##             T     B  mono    NK neutro
    ## control 0.393 0.148 0.217 0.122  0.120
    ## case    0.246 0.083 0.461 0.083  0.127

Monocytes go from 22% to 46%, mostly at the expense of T cells. First the usual analysis, limma on log2 expression with group as the only term:

``` r
library(limma)
de_count <- function(design) {
  fit <- eBayes(lmFit(log2(Y2), design))
  q <- topTable(fit, coef = 2, number = Inf, sort.by = "none")$adj.P.Val
  hits <- which(q < 0.05)
  c(called_DE = length(hits), true_DE_found = sum(hits %in% true_de),
    false_positives = sum(!hits %in% true_de))
}
de_count(model.matrix(~grp))
```

    ##       called_DE   true_DE_found false_positives 
    ##             350              50             300

![fig 3: limma on the simulated bulk samples, cases against controls, without (left) and with (right) the estimated proportions in the design; only the 50 orange genes change inside cells](:bulk-deconvolution-cell-proportions/de-sim-volcano-1.png)

*fig 3: limma on the simulated bulk samples, cases against controls, without (left) and with (right) the estimated proportions in the design; only the 50 orange genes change inside cells*

{% capture text-capture %}

``` r
naive <- de_count(model.matrix(~grp))
tt_naive <- topTable(eBayes(lmFit(log2(Y2), model.matrix(~grp))), coef = 2, number = Inf, sort.by = "none")
fp_mono <- sum(tt_naive$adj.P.Val < 0.05 & seq_len(G) %in% markers$mono)
E2 <- deconv(R, Y2)
fit_adj <- eBayes(lmFit(log2(Y2), model.matrix(~grp + E2[, types != "neutro"])))
tt_adj <- topTable(fit_adj, coef = 2, number = Inf, sort.by = "none")
cls <- ifelse(seq_len(G) %in% true_de, "true DE", ifelse(seq_len(G) %in% markers$mono, "monocyte marker",
              ifelse(seq_len(G) <= 200, "other marker", "unchanged")))
d3 <- rbind(data.frame(model = "~ group", logFC = tt_naive$logFC, q = tt_naive$adj.P.Val, cls = cls),
            data.frame(model = "~ group + estimated proportions", logFC = tt_adj$logFC, q = tt_adj$adj.P.Val, cls = cls))
d3$cls <- factor(d3$cls, levels = c("true DE", "monocyte marker", "other marker", "unchanged"))
d3 <- d3[order(d3$cls, decreasing = TRUE), ]
ggplot(d3, aes(logFC, -log10(q), colour = cls)) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey50") +
  geom_point(size = 1.1) + facet_wrap(~model) +
  scale_colour_manual(values = c("true DE" = okabe[5], "monocyte marker" = okabe[3],
                                 "other marker" = okabe[2], "unchanged" = "grey75"), name = NULL) +
  labs(x = "log2 fold change, case vs control", y = "-log10 adjusted p-value") +
  theme_minimal(base_size = 12) + theme(legend.position = "top")
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-de-sim-volcano" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

limma finds 50 of the 50 true DE genes, along with 300 genes whose expression in every cell type is the same in both groups. That includes 40 of the 40 monocyte markers and many genes going down: when monocytes take a larger share, everything that is lower in monocytes than in T cells drops in the bulk (fig 3). Each of these genes is a real, reproducible difference between the groups. It is just not a difference in what any cell does.

### A better approach: put the cell mix in the model

#### Steps:

##### 1. Estimate the proportions on the linear scale

``` r
E2 <- deconv(R, Y2)
round(apply(E2, 2, tapply, grp, mean), 3)
```

    ##             T     B  mono    NK neutro
    ## control 0.382 0.147 0.216 0.135  0.121
    ## case    0.232 0.077 0.468 0.095  0.129

The estimated monocyte shift (22% to 47%) matches the true one.

##### 2. Add them to the design, minus one

The proportions sum to one, so with an intercept one of them is redundant; we leave out neutrophils. Then test the group coefficient as before. It now asks whether a gene differs between groups beyond what the difference in cell mix predicts.

``` r
de_table <- rbind(
  "~ group"                                    = de_count(model.matrix(~grp)),
  "~ group + estimated proportions"            = de_count(model.matrix(~grp + E2[, types != "neutro"])),
  "~ group + true proportions"                 = de_count(model.matrix(~grp + P2[, types != "neutro"])),
  "~ group + proportions, monocytes not in reference" =
    de_count(model.matrix(~grp + deconv(R[, types != "mono"], Y2)[, c("T", "B", "NK")])))
de_table
```

    ##                                                   called_DE true_DE_found
    ## ~ group                                                 350            50
    ## ~ group + estimated proportions                          46            43
    ## ~ group + true proportions                               48            44
    ## ~ group + proportions, monocytes not in reference       284            49
    ##                                                   false_positives
    ## ~ group                                                       300
    ## ~ group + estimated proportions                                 3
    ## ~ group + true proportions                                      4
    ## ~ group + proportions, monocytes not in reference             235

Adding the estimated proportions cuts the false positives from 300 to 3 and keeps 43 of the 50 true DE genes; the true proportions give about the same (44 found, 4 false). The adjustment costs some power: 7 true genes drop below the cutoff, because the proportions take up degrees of freedom and are themselves related to group. A reference without monocytes still helps, since the other proportions must shrink when monocytes grow, but it leaves 235 false positives.

##### 3. Read the two lists as answers to two questions

`~ group` asks whether the tissue differs. `~ group + proportions` asks whether the cells differ. Both are valid questions. If the disease is what changes the cell mix, the unadjusted list is a true description of the tissue, and the adjusted one should not be read as "more correct". The mistake is reporting the first while interpreting it as the second. Adjusting also assumes that log expression changes linearly with the proportions, which is only an approximation of the log of a mix (Background); with large shifts in cell mix some composition signal leaks through. Shen-Orr et al. (2010) go one step further and estimate the change within each cell type (csSAM), and Jaffe and Irizarry (2014) show the same problem and fix for DNA methylation.

### Does it hold on real data?

Abbas et al. (2009) grew four immune cell lines (Jurkat, a T cell line; IM-9 and Raji, two B cell lines; THP-1, a monocyte line), ran each alone in triplicate on Affymetrix HG-U133 Plus 2 arrays, and ran four mixtures of them in triplicate. The mixing proportions are in the GEO series description (GSE11058). Here the truth is known on real arrays. The series matrix is 4.4 MB:

``` r
f <- "data/GSE11058_series_matrix.txt.gz"
if (!file.exists(f)) download.file(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11058/matrix/GSE11058_series_matrix.txt.gz", f)
x <- as.matrix(read.delim(gzfile(f), comment.char = "!", row.names = 1))
hdr <- readLines(gzfile(f), n = 80)
title <- scan(text = sub("^!Sample_title\t", "", grep("^!Sample_title", hdr, value = TRUE)),
              what = "", sep = "\t", quiet = TRUE)
sample_group <- sub("^PRB[0-9]+ ", "", title)
dim(x)
```

    ## [1] 54675    24

``` r
table(sample_group)
```

    ## sample_group
    ##   IM-9 Jurkat   MixA   MixB   MixC   MixD   Raji  THP-1 
    ##      3      3      3      3      3      3      3      3

Before anything else: which scale are the values on?

``` r
summary(as.vector(x))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ##     0.11    32.47   114.83   833.11   461.76 67454.91

``` r
strsplit(grep("^!Sample_data_processing", hdr, value = TRUE), "\t")[[1]][2]   # first sample's note
```

    ## [1] "\"The data were analyzed with Microarray Suite version 5.0 (MAS 5.0) using Affymetrix default analysis settings and global scaling as normalization method. The trimmed mean target intensity of each array was arbitrarily set to 500.\""

Values go up to 67,455 and the processing note says MAS 5.0 with a trimmed mean of 500, so this is the linear scale. Had the maximum been around 15, it would have been log2 and we would undo it with `2^x`. The known proportions, from the series description:

``` r
cell_lines <- c("Jurkat", "IM-9", "Raji", "THP-1")
mix_design <- rbind(MixA = c(2.5, 1.25, 2.5, 3.75), MixB = c(0.5, 3.17, 4.75, 1.58),
                    MixC = c(0.1, 4.95, 1.65, 3.3), MixD = c(0.02, 3.33, 3.33, 3.33)) / 10
colnames(mix_design) <- cell_lines
mix_design
```

    ##      Jurkat  IM-9  Raji THP-1
    ## MixA  0.250 0.125 0.250 0.375
    ## MixB  0.050 0.317 0.475 0.158
    ## MixC  0.010 0.495 0.165 0.330
    ## MixD  0.002 0.333 0.333 0.333

The reference is the mean of the three pure arrays of each cell line, and we fit all 54,675 probes:

``` r
ref <- sapply(cell_lines, function(l) rowMeans(x[, sample_group == l]))
is_mix <- grepl("^Mix", sample_group)
M <- x[, is_mix]; mix_id <- sample_group[is_mix]
truth <- mix_design[mix_id, ]
all.equal(nnls_pg(ref, M[, 1]), nnls(ref, M[, 1])$x)
```

    ## [1] TRUE

``` r
E_real <- deconv(ref, M)
round(cbind(E_real, truth)[c(1, 4, 7, 10), ], 3)                # one array per mixture
```

    ##           Jurkat  IM-9  Raji THP-1 Jurkat  IM-9  Raji THP-1
    ## GSM279601  0.221 0.109 0.182 0.488  0.250 0.125 0.250 0.375
    ## GSM279604  0.000 0.336 0.421 0.244  0.050 0.317 0.475 0.158
    ## GSM279607  0.000 0.438 0.125 0.437  0.010 0.495 0.165 0.330
    ## GSM279610  0.000 0.244 0.275 0.481  0.002 0.333 0.333 0.333

``` r
round(rbind(mean_error = colMeans(E_real - truth), rmse = rmse(E_real, truth)), 3)
```

    ##            Jurkat   IM-9   Raji THP-1
    ## mean_error -0.024 -0.046 -0.050 0.119
    ## rmse        0.031  0.061  0.055 0.121

The hand-written solver still agrees with `nnls`. The estimates are in the right range, but Jurkat at 5% or less comes out as zero and THP-1 is too high in every mixture (fig 4), by 0.119 on average. This is not a fault of the fit. The mixtures were made from cells, and least squares estimates the share of each cell type's RNA in the mix, because every array is run on the same amount of RNA. A cell line that holds more mRNA per cell takes a bigger share of the RNA than of the cells. Abbas et al. divided their coefficients by each cell line's mRNA yield per cell for this reason.

We can measure that factor from the data, because the truth is known. If $$b_{ik}$$ is the NNLS coefficient, $$f_{ik}$$ the known cell fraction and $$c_k$$ the RNA per cell of line $$k$$, then $$b_{ik} = s_i \, c_k f_{ik}$$ for some per-sample scale $$s_i$$, which is a linear model on the log scale:

``` r
B_real <- t(apply(M, 2, function(y) nnls_pg(ref, y))); colnames(B_real) <- cell_lines
d_y <- data.frame(b = as.vector(B_real), f = as.vector(truth),
                  sample = factor(rep(rownames(B_real), 4)),
                  line = factor(rep(cell_lines, each = nrow(B_real)), levels = cell_lines))
ok <- d_y$b > 0 & d_y$f >= 0.05                               # skip Jurkat at 1% and below
yield_fit <- lm(log(b) - log(f) ~ 0 + sample + line, data = d_y[ok, ])
rna_per_cell <- c(Jurkat = 1, exp(coef(yield_fit)[paste0("line", cell_lines[-1])]))
names(rna_per_cell) <- cell_lines
round(rna_per_cell, 2)
```

    ## Jurkat   IM-9   Raji  THP-1 
    ##   1.00   0.90   0.87   1.55

Relative to Jurkat, THP-1 gives 1.55 times as much RNA per cell. THP-1 is a monocytic line, larger than the lymphoid ones, so that is plausible. Dividing by these factors:

``` r
to_cells <- function(E) { z <- sweep(E, 2, rna_per_cell, "/"); z / rowSums(z) }
c(rmse_rna_share = sqrt(mean((E_real - truth)^2)),
  rmse_after_yield = sqrt(mean((to_cells(E_real) - truth)^2)))
```

    ##   rmse_rna_share rmse_after_yield 
    ##       0.07466083       0.03137602

The error drops from 0.075 to 0.031, close to the RMSE of 0.028 that Abbas et al. reported. A caution: the factors were fitted with the truth we are scoring against, so this shows that the error is one scale factor per cell line, not that we could remove it blind. In a real study that factor comes from cell size or RNA yield measured in the lab, or it stays in the interpretation: the proportions are RNA shares.

![fig 4: estimated against known proportions in the 12 mixture arrays of GSE11058; left as estimated (share of RNA), right after dividing by the RNA per cell of each line](:bulk-deconvolution-cell-proportions/real-scatter-1.png)

*fig 4: estimated against known proportions in the 12 mixture arrays of GSE11058; left as estimated (share of RNA), right after dividing by the RNA per cell of each line*

{% capture text-capture %}

``` r
d4 <- rbind(data.frame(version = "share of RNA", truth = as.vector(truth), estimate = as.vector(E_real),
                       line = rep(cell_lines, each = nrow(truth))),
            data.frame(version = "divided by RNA per cell", truth = as.vector(truth),
                       estimate = as.vector(to_cells(E_real)), line = rep(cell_lines, each = nrow(truth))))
d4$version <- factor(d4$version, levels = c("share of RNA", "divided by RNA per cell"))
d4$line <- factor(d4$line, levels = cell_lines)
ggplot(d4, aes(truth, estimate, colour = line)) +
  geom_abline(linetype = 2, colour = "grey50") + geom_point(size = 2, alpha = 0.8) +
  facet_wrap(~version) + coord_equal() +
  scale_colour_manual(values = okabe[c(1, 2, 4, 3)]) +
  labs(x = "known proportion of cells", y = "estimated proportion", colour = "cell line") +
  theme_minimal(base_size = 12)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-real-scatter" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

#### Log scale and missing cell lines on the real arrays

``` r
E_real_log <- deconv(log2(ref), log2(M))
c(linear = sqrt(mean((to_cells(E_real) - truth)^2)),
  log2 = sqrt(mean((to_cells(E_real_log) - truth)^2)))
```

    ##     linear       log2 
    ## 0.03137602 0.06382402

On the real arrays the log2 fit doubles the error even after the RNA correction (0.064 against 0.031). Now leave each cell line out of the reference in turn and see where its share goes. To keep the RNA question out of it, we compare with the fit using the full reference:

``` r
where_it_goes <- t(sapply(cell_lines, function(k) {
  E_k <- deconv(ref[, cell_lines != k], M)
  out <- setNames(rep(NA, 4), cell_lines)
  out[cell_lines != k] <- colMeans(E_k - E_real[, cell_lines != k])
  c(own_share = mean(E_real[, k]), out)
}))
round(where_it_goes, 3)
```

    ##        own_share Jurkat  IM-9  Raji THP-1
    ## Jurkat     0.054     NA 0.023 0.013 0.019
    ## IM-9       0.272  0.047    NA 0.156 0.069
    ## Raji       0.256  0.029 0.200    NA 0.027
    ## THP-1      0.418  0.152 0.187 0.078    NA

Each row is a cell line left out, its mean share in the full fit, and how much the other estimates rise on average. Without IM-9, Raji gains 0.156; without Raji, IM-9 gains 0.200. The two B cell lines stand in for each other, as NK stood in for T in the simulation. Without THP-1, which has no close relative here, its share spreads over all three. The missing share does not spread evenly; it goes to whatever in the reference looks most like it.

#### Composition-driven DE on the real arrays

MixA and MixB are made of the same four cell lines in different amounts. No cell is treated, no gene is changed inside any cell. limma on log2 expression, probes with mean log2 above 7 in these six arrays:

``` r
sel <- mix_id %in% c("MixA", "MixB")
logM <- log2(M[, sel]); keep <- rowMeans(logM) > 7
g <- factor(mix_id[sel])
tt_real <- topTable(eBayes(lmFit(logM[keep, ], model.matrix(~g))), coef = 2, number = Inf, sort.by = "none")
c(probes_tested = sum(keep), DE_at_5pct_FDR = sum(tt_real$adj.P.Val < 0.05),
  DE_and_over_2fold = sum(tt_real$adj.P.Val < 0.05 & abs(tt_real$logFC) > 1))
```

    ##     probes_tested    DE_at_5pct_FDR DE_and_over_2fold 
    ##             25791              4546               941

4,546 "DE" probes, 941 of them more than 2-fold, between samples made of the same cells. We can predict every one of these fold changes without looking at the mixtures, from the pure profiles and the recipe alone:

``` r
pred_A <- ref %*% mix_design["MixA", ]; pred_B <- ref %*% mix_design["MixB", ]
pred_lfc <- log2(pred_B / pred_A)[keep]
is_de <- tt_real$adj.P.Val < 0.05
c(all_probes = cor(pred_lfc, tt_real$logFC), DE_probes = cor(pred_lfc[is_de], tt_real$logFC[is_de]))
```

    ## all_probes  DE_probes 
    ##  0.8305931  0.9377267

The predicted fold change correlates with the observed one at 0.83 over all probes and 0.94 over the DE probes (fig 5). In a study with patients instead of recipes, the same list would be read as genes the disease switches on and off.

![fig 5: observed log2 fold change between MixB and MixA (GSE11058) against the fold change predicted from the pure cell-line profiles and the mixing recipe; DE probes at 5% FDR in orange](:bulk-deconvolution-cell-proportions/real-de-fig-1.png)

*fig 5: observed log2 fold change between MixB and MixA (GSE11058) against the fold change predicted from the pure cell-line profiles and the mixing recipe; DE probes at 5% FDR in orange*

{% capture text-capture %}

``` r
d5 <- data.frame(pred = pred_lfc, obs = tt_real$logFC, de = ifelse(is_de, "DE at 5% FDR", "not DE"))
d5 <- d5[order(d5$de, decreasing = TRUE), ]
ggplot(d5, aes(pred, obs, colour = de)) +
  geom_abline(linetype = 2, colour = "grey50") + geom_point(size = 0.4, alpha = 0.5) +
  scale_colour_manual(values = c("DE at 5% FDR" = okabe[1], "not DE" = "grey70"), name = NULL) +
  coord_equal() + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "predicted log2 fold change (pure profiles x recipe)", y = "observed log2 fold change") +
  theme_minimal(base_size = 12) + theme(legend.position = "top")
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-real-de-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

We cannot repeat the design adjustment here: each mixture has one recipe, so the proportions are constant within a group and the group and proportion terms cannot be separated. That is a useful reminder too. When every case has more monocytes than every control, no model can say whether a gene changed inside the cells; the adjustment needs proportions that vary within groups.

### Conclusion

Deconvolution is a regression of the bulk profile on pure profiles, with non-negative coefficients, and a few lines of projected gradient give the same answer as `nnls`. It works when the reference covers the cells in the sample and the data are on the scale where expression adds up. On the log scale the errors grew (overall RMSE 0.020 to 0.060 in the simulation, and about twice as large on the real arrays). A missing cell type was absorbed by its nearest relative, NK into T and one B cell line into the other, while the proportions still summed to one; the residuals, gene by gene, showed it. On the Abbas mixtures the estimates were shares of RNA, not of cells, and THP-1 needed a factor of 1.55 to match the cell counts. And a change in cell mix alone gave 300 false DE genes in the simulation and 4,546 DE probes between real mixtures of the same cells. Before interpreting a bulk DE list, estimate the proportions, check whether they differ between groups, and fit the model with and without them.

| Situation                          | What goes wrong                                                       | What to do                                                                 |
|------------------------------------|-----------------------------------------------------------------------|----------------------------------------------------------------------------|
| data are log2                      | log of a mix is not a mix of logs; proportions biased                 | deconvolve on `2^x` (counts, TPM or linear intensities)                    |
| cell type missing from reference   | its share goes to the most similar type; proportions still sum to one | check per-gene residuals for a coherent group of under-predicted genes     |
| cell types differ in RNA per cell  | estimates are RNA shares, not cell shares                             | report them as such, or divide by measured RNA per cell                    |
| groups differ in cell mix          | marker genes and their opposites called DE                            | add estimated proportions (minus one) to the design, and report both lists |
| cell mix is constant within groups | composition and group cannot be separated                             | say so; no model can split them                                            |

### References:

-   Abbas AR, Wolslegel K, Seshasayee D, Modrusan Z, Clark HF. 2009. Deconvolution of blood microarray data identifies cellular activation patterns in systemic lupus erythematosus. PLoS ONE 4:e6098. <https://doi.org/10.1371/journal.pone.0006098> (data: GEO GSE11058)
-   Lawson CL, Hanson RJ. 1974. Solving Least Squares Problems. Prentice-Hall (SIAM reprint 1995). <https://doi.org/10.1137/1.9781611971217>
-   Zhong Y, Liu Z. 2012. Gene expression deconvolution in linear space. Nature Methods 9:8–9. <https://doi.org/10.1038/nmeth.1830>
-   Shen-Orr SS, Tibshirani R, Khatri P, et al. 2010. Cell type-specific gene expression differences in complex tissues. Nature Methods 7:287–289. <https://doi.org/10.1038/nmeth.1439>
-   Newman AM, Liu CL, Green MR, et al. 2015. Robust enumeration of cell subsets from tissue expression profiles. Nature Methods 12:453–457. <https://doi.org/10.1038/nmeth.3337>
-   Avila Cobos F, Alquicira-Hernandez J, Powell JE, Mestdagh P, De Preter K. 2020. Benchmarking of cell type deconvolution pipelines for transcriptomics data. Nature Communications 11:5650. <https://doi.org/10.1038/s41467-020-19015-1>
-   Jaffe AE, Irizarry RA. 2014. Accounting for cellular heterogeneity is critical in epigenome-wide association studies. Genome Biology 15:R31. <https://doi.org/10.1186/gb-2014-15-2-r31>
-   Ritchie ME, Phipson B, Wu D, et al. 2015. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47. <https://doi.org/10.1093/nar/gkv007>
-   Barrett T, Wilhite SE, Ledoux P, et al. 2013. NCBI GEO: archive for functional genomics data sets—update. Nucleic Acids Research 41:D991–D995. <https://doi.org/10.1093/nar/gks1193>
