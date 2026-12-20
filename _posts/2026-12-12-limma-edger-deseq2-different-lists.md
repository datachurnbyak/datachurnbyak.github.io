---
lng_pair: id_limma_edger_deseq2_different_lists
title: "limma, edgeR and DESeq2 gave me different gene lists: which one is wrong?"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["rna-seq", "differential expression", "DESeq2", "edgeR", "limma", "r"]
img: ":limma-edger-deseq2-different-lists/scenario-fig-1.png"
date: 2026-12-12 09:00:00 -0600
meta_modify_date: 2026-12-12 09:00:00 -0600
meta_description: "Same counts, three DE tools, three gene lists. A simulation with known truth, variance moderation by hand, airway and the SEQC spike-ins show where and why they differ."
---

### Introduction

<!-- outline-start -->Run the same RNA-seq counts through DESeq2, edgeR and limma-voom and you get three gene lists that overlap by most, but not all, of their genes. The usual reaction is to decide that one tool is broken, or to keep the list that looks best. Neither is needed: the three tools rank the genes almost the same way, and their lists differ mainly in which genes land just above or just below the cut-off.<!-- outline-end --> The questions on the forums are always some version of these:

> Why does DESeq2 give me fewer genes than edgeR? Which list should I report? Why does a plain t-test on log-CPM find almost nothing? Can I take the genes that all three tools agree on?

We simulate counts where we know which genes are differentially expressed (DE), run DESeq2, edgeR's quasi-likelihood test, limma-voom and a plain t-test on log-CPM on the same genes, and score each against the truth. We work out variance moderation by hand to see why the t-test is so different, and plant outliers. Then we check it on `airway`, where the tools can only be compared with each other, and on the ERCC spike-ins of the SEQC project, where the true fold changes are known.

### Background

For gene $$g$$ in sample $$i$$ we have a count $$y_{gi}$$. All three count tools start from the negative binomial (NB) model

$$
y_{gi} \sim \mathrm{NB}(\mu_{gi}, \phi_g), \qquad \mathrm{Var}(y_{gi}) = \mu_{gi} + \phi_g \mu_{gi}^2, \qquad \log \mu_{gi} = \log N_i + x_i^T \beta_g ,
$$

where $$N_i$$ is the normalized library size of sample $$i$$, $$x_i$$ its row of the design matrix, $$\beta_g$$ the gene's coefficients (one of them is the log fold change) and $$\phi_g$$ the dispersion. The first term of the variance is Poisson counting noise, the second the biological variation between replicates. So the variance depends on the mean: relative to its mean, a gene with 5 reads is much noisier than a gene with 5,000. Each tool handles this mean–variance relationship in its own way:

- **DESeq2** (Love, Huber and Anders 2014) estimates $$\phi_g$$ for each gene, shrinks it towards a trend over the mean count, fits the NB GLM and tests the fold change with a Wald test, $$z = \hat\beta / \mathrm{SE}(\hat\beta)$$, against a standard normal.
- **edgeR quasi-likelihood** (Lund et al. 2012; Lun, Chen and Smyth 2016) fits the NB GLM with a trended dispersion, then adds a quasi-likelihood dispersion per gene that soaks up the rest of the variation. That one is shrunk by empirical Bayes, and the test is an F test with the degrees of freedom that the shrinkage gives.
- **limma-voom** (Law et al. 2014) works on log-CPM, $$\log_2$$ of counts per million. It fits the mean–variance trend of the log-CPM values, turns it into a precision weight for every observation, fits a weighted linear model per gene and uses limma's moderated t-test (Smyth 2004).
- **A plain t-test on log-CPM** uses each gene's own variance with $$d = n_1 + n_2 - 2$$ degrees of freedom and borrows nothing from other genes.

The moderated t-test is the piece that separates the first three from the fourth. Each gene's residual variance $$s_g^2$$, with $$d$$ degrees of freedom, is pulled towards a prior value $$s_0^2$$ that carries $$d_0$$ degrees of freedom, both estimated from all the genes:

$$
\tilde s_g^2 = \frac{d_0 s_0^2 + d \, s_g^2}{d_0 + d}, \qquad
\tilde t_g = \frac{\hat\beta_g}{\tilde s_g \sqrt{v_g}} \sim t_{d_0 + d} \text{ under the null},
$$

where $$v_g$$ is the unscaled variance of the coefficient (for two groups, $$1/n_1 + 1/n_2$$). edgeR's quasi-likelihood F test does the same thing to its quasi-likelihood dispersion, and DESeq2 does a version of it to $$\phi_g$$.

#### Intuitive explanation of variance moderation

With three samples per group a gene's variance is estimated from four degrees of freedom, which is very unreliable: by chance some null genes get a tiny variance and a huge t statistic, and some DE genes get a huge variance and are missed. The t-test protects itself from the first problem with the heavy tails of a t distribution on 4 degrees of freedom, and that costs almost all of its power. Moderation assumes genes are alike enough that the other 10,000 variances tell us something about this one. A gene's variance is replaced by a weighted average of its own and the typical one, the small variances go up, the large ones come down, and the test gets $$d_0 + d$$ degrees of freedom instead of $$d$$. The three count tools all do this, in slightly different ways, which is why they agree with each other much more than with the t-test.

### Simulating counts where we know the answer

10,000 genes in two groups of three. The mean count of each gene comes from a wide log-normal distribution, so there are many genes with a few reads and a few with tens of thousands. The dispersion follows the form DESeq2 assumes, $$\phi = 0.05 + 0.5/\mu$$, times a gene-specific log-normal factor so that genes scatter around the trend. The first 10% of genes are DE, with an absolute log2 fold change of 0.3 plus an exponential amount (mean 0.67), up or down at random. Library sizes vary by about 30%.

``` r
sim_counts <- function(m = 10000, n = 3, depth = 1, phi = 0.05, phi_sd = 0.5, p_de = 0.1) {
  mu0 <- exp(rnorm(m, log(50), 1.8)) * depth           # mean count of each gene
  de <- seq_len(m) <= m * p_de
  lfc <- ifelse(de, sample(c(-1, 1), m, TRUE) * (0.3 + rexp(m, 1.5)), 0)   # log2 scale
  disp <- (phi + 0.5 / mu0) * exp(rnorm(m, 0, phi_sd))   # trend over the mean, plus scatter
  grp <- factor(rep(c("ctrl", "trt"), each = n))
  sf <- exp(rnorm(2 * n, 0, 0.3))                         # library sizes differ
  mu <- outer(mu0, sf) * 2^outer(lfc, as.numeric(grp == "trt"))
  counts <- matrix(rnbinom(length(mu), mu = mu, size = 1 / disp), m,
                   dimnames = list(sprintf("g%05d", 1:m), paste0(grp, rep(1:n, 2))))
  list(counts = counts, de = de, lfc = lfc, grp = grp)
}
set.seed(2026)
s <- sim_counts()
head(s$counts, 4)
```

    ##        ctrl1 ctrl2 ctrl3 trt1 trt2 trt3
    ## g00001   125   166   180  276  126  194
    ## g00002    10     0     9    0    5    3
    ## g00003    58    60   126   56   85  123
    ## g00004    52    50    41   40   41   31

``` r
summary(rowMeans(s$counts))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ##     0.00    15.33    50.92   282.20   170.88 55567.67

All four methods should see the same genes, so I filter once with edgeR's `filterByExpr()`, which keeps genes with enough reads in at least as many samples as the smallest group, and give the kept genes to every tool.

``` r
library(edgeR)
keep <- filterByExpr(s$counts, group = s$grp)
counts <- s$counts[keep, ]; de <- s$de[keep]; grp <- s$grp
c(genes_kept = nrow(counts), DE_kept = sum(de), DE_total = sum(s$de))
```

    ## genes_kept    DE_kept   DE_total 
    ##       8183        834       1000

### Four tools, one dataset

Each tool is run the way its vignette runs it, with defaults.

``` r
library(DESeq2)
dds <- DESeqDataSetFromMatrix(counts, data.frame(grp), ~ grp)
dds <- DESeq(dds, quiet = TRUE)
res_deseq <- results(dds)
head(as.data.frame(res_deseq)[, c("baseMean", "log2FoldChange", "pvalue", "padj")], 3)
```

    ##         baseMean log2FoldChange    pvalue      padj
    ## g00001 176.81923      0.4574212 0.1614847 0.8432861
    ## g00003  81.84811      0.2966495 0.4000388 0.9797636
    ## g00004  42.60302     -0.2885332 0.4495265 0.9930769

``` r
design <- model.matrix(~ grp)
y <- calcNormFactors(DGEList(counts, group = grp))
y <- estimateDisp(y, design)
qlf <- glmQLFTest(glmQLFit(y, design), coef = 2)
head(qlf$table, 3)
```

    ##             logFC   logCPM         F    PValue
    ## g00001  0.4637446 6.022803 2.4145826 0.1369299
    ## g00003  0.2984994 4.933599 0.8873976 0.3581660
    ## g00004 -0.2752393 4.010662 0.6771722 0.4209084

``` r
library(limma)
v <- voom(y, design)                    # same TMM-normalized DGEList as edgeR
fit <- eBayes(lmFit(v, design))
head(topTable(fit, coef = 2, sort.by = "none"), 3)
```

    ##             logFC  AveExpr          t   P.Value adj.P.Val         B
    ## g00001  0.3970587 5.947668  1.3180210 0.2053928 0.7800039 -5.999216
    ## g00003  0.2330975 4.850016  0.7318757 0.4744491 0.9257774 -6.505397
    ## g00004 -0.2057154 3.930191 -0.6121663 0.5487204 0.9447798 -6.468692

The t-test is easy to write for all genes at once, and writing it out shows there is nothing in it but the gene's own two means and variances. One gene through `t.test()` confirms it.

``` r
row_ttest <- function(x, g) {
  a <- x[, g == levels(g)[1], drop = FALSE]; b <- x[, g == levels(g)[2], drop = FALSE]
  na <- ncol(a); nb <- ncol(b); df <- na + nb - 2
  s2 <- ((na - 1) * apply(a, 1, var) + (nb - 1) * apply(b, 1, var)) / df   # pooled variance
  t <- (rowMeans(b) - rowMeans(a)) / sqrt(s2 * (1 / na + 1 / nb))
  data.frame(t = t, s2 = s2, p = 2 * pt(-abs(t), df))
}
lcpm <- cpm(y, log = TRUE)              # log2 CPM, TMM-normalized
tt <- row_ttest(lcpm, grp)
all.equal(tt$p[1], t.test(lcpm[1, 4:6], lcpm[1, 1:3], var.equal = TRUE)$p.value)
```

    ## [1] TRUE

Now one table with every tool's Benjamini–Hochberg adjusted p-values. DESeq2's `padj` comes after its own independent filtering, so it has a few NAs.

``` r
padj <- data.frame(DESeq2 = res_deseq$padj,
                   edgeR = p.adjust(qlf$table$PValue, "BH"),
                   voom = p.adjust(fit$p.value[, 2], "BH"),
                   t_test = p.adjust(tt$p, "BH"), row.names = rownames(counts))
pvals <- data.frame(DESeq2 = res_deseq$pvalue, edgeR = qlf$table$PValue,
                    voom = fit$p.value[, 2], t_test = tt$p)
called <- padj < 0.05 & !is.na(padj)
colSums(called)
```

    ## DESeq2  edgeR   voom t_test 
    ##    265    238    222     33

At an FDR of 5% DESeq2 calls 265 genes, edgeR 238, voom 222 and the t-test 33: the forum situation. Before asking which is right, how different are the lists?

### How different are the lists?

``` r
pattern <- apply(called[, c("DESeq2", "edgeR", "voom")], 1,
                 function(z) paste(c("DESeq2", "edgeR", "voom")[z], collapse = " + "))
pattern[pattern == ""] <- "none"
sort(table(pattern), decreasing = TRUE)
```

    ## pattern
    ##                  none DESeq2 + edgeR + voom                DESeq2 
    ##                  7916                   220                    27 
    ##        DESeq2 + edgeR         DESeq2 + voom                 edgeR 
    ##                    17                     1                     1 
    ##                  voom 
    ##                     1

``` r
round(cor(pvals, method = "spearman", use = "pairwise.complete.obs"), 3)
```

    ##        DESeq2 edgeR  voom t_test
    ## DESeq2  1.000 0.997 0.955  0.904
    ## edgeR   0.997 1.000 0.958  0.903
    ## voom    0.955 0.958 1.000  0.929
    ## t_test  0.904 0.903 0.929  1.000

``` r
top_overlap <- function(a, b, k = 500) length(intersect(order(a)[1:k], order(b)[1:k])) / k
sapply(pvals, function(p) top_overlap(pvals$edgeR, p))
```

    ## DESeq2  edgeR   voom t_test 
    ##  0.948  1.000  0.934  0.664

The three count tools agree on 220 genes; 47 genes are called by one or two of them. The ranking agrees much more than the lists suggest: the Spearman correlation of the p-values between DESeq2, edgeR and voom is between 0.955 and 0.997, and of edgeR's top 500 genes, 95% are also in DESeq2's top 500 and 93% in voom's. The t-test is the odd one out, with a correlation of 0.903 with edgeR.

Fig 1 puts the adjusted p-values of each tool against edgeR's. The genes on which two tools disagree are the ones in the two off-diagonal corners, and they sit along the dashed cut-off lines.

{% capture text-capture %}

``` r
lp <- function(p) pmin(-log10(p), 10)
pd <- do.call(rbind, lapply(c("DESeq2", "voom", "t_test"), function(tool)
  data.frame(tool = tool, x = lp(padj$edgeR), y = lp(padj[[tool]]), de = de)))
pd$tool <- factor(pd$tool, levels = c("DESeq2", "voom", "t_test"))
pd <- pd[!is.na(pd$y), ]
ggplot(pd[order(pd$de), ], aes(x, y, colour = de)) +
  geom_point(size = 0.5, alpha = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) + geom_vline(xintercept = -log10(0.05), linetype = 2) +
  facet_wrap(~ tool) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = okabe[4]), labels = c("not DE", "DE")) +
  labs(x = "edgeR QL: -log10 adjusted p-value", y = "other tool: -log10 adjusted p-value", colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")
```

![fig 1: adjusted p-values of each tool against edgeR quasi-likelihood on the same simulated genes (-log10 scale, capped at 10); dashed lines mark FDR = 0.05, colour shows whether the gene is truly DE](:limma-edger-deseq2-different-lists/pairs-fig-1.png)

*fig 1: adjusted p-values of each tool against edgeR quasi-likelihood on the same simulated genes (-log10 scale, capped at 10); dashed lines mark FDR = 0.05, colour shows whether the gene is truly DE*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-pairs-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

### Where the lists differ: near the cut-off and at low counts

If the tools rank genes the same way, a gene that one tool calls and another does not should be close to the cut-off in the tool that did not call it. Take every gene called by one or two of the three count tools, and look up its adjusted p-value in a tool that missed it:

``` r
disc <- which(!pattern %in% c("none", "DESeq2 + edgeR + voom"))
missed_padj <- unlist(lapply(disc, function(i) {
  tools <- c("DESeq2", "edgeR", "voom"); miss <- tools[!called[i, tools]]
  unlist(padj[i, miss])
}))
table(cut(missed_padj, c(0.05, 0.1, 0.2, 0.5, 1), include.lowest = TRUE), useNA = "ifany")
```

    ## 
    ## [0.05,0.1]  (0.1,0.2]  (0.2,0.5]    (0.5,1] 
    ##         61         15          0          0

80% of the misses have an adjusted p-value between 0.05 and 0.1 in the tool that missed them, and 100% are below 0.2. A gene that one tool calls at 0.04 and another at 0.06 is not a contradiction; it is one result and an arbitrary line.

The second place they differ is the low counts, where the tools' models of the variance differ the most. Split the genes by mean count and count the discordant calls:

``` r
mean_cpm <- rowMeans(cpm(y))
bin <- cut(mean_cpm, quantile(mean_cpm, 0:5 / 5), include.lowest = TRUE,
           labels = c("lowest 20%", "20-40%", "40-60%", "60-80%", "highest 20%"))
n_call <- rowSums(called[, c("DESeq2", "edgeR", "voom")])
data.frame(genes = as.vector(table(bin)),
           called_by_any = round(tapply(n_call > 0, bin, mean), 3),
           discordant_share_of_called = round(tapply(n_call %in% 1:2, bin, sum) / tapply(n_call > 0, bin, sum), 3),
           row.names = levels(bin))
```

    ##             genes called_by_any discordant_share_of_called
    ## lowest 20%   1637         0.012                      0.350
    ## 20-40%       1636         0.023                      0.316
    ## 40-60%       1637         0.031                      0.180
    ## 60-80%       1636         0.043                      0.127
    ## highest 20%  1637         0.054                      0.114

![fig 2: share of called genes that only one or two of the three count tools call, by mean-count fifth (simulation)](:limma-edger-deseq2-different-lists/count-fig-1.png)

*fig 2: share of called genes that only one or two of the three count tools call, by mean-count fifth (simulation)*

In the lowest fifth of the genes 35% of the called genes are called by only one or two tools, against 11% in the highest fifth (fig 2).

### Which one is wrong? Scoring against the truth

Because we know which genes are DE, we can compute the false discovery proportion (FDP, the share of called genes that are not DE) and the power (the share of all DE genes that were called). The FDP in one dataset is noisy; its average over many datasets is the FDR. The last column checks the p-values of the null genes directly: if a test is calibrated, 1% of them should be below 0.01.

``` r
score <- function(padj, pvals, de, n_de) {
  t(sapply(names(padj), function(tool) {
    cl <- which(padj[[tool]] < 0.05)
    c(called = length(cl), FDP = if (length(cl)) round(mean(!de[cl]), 3) else 0,
      power = round(sum(de[cl]) / n_de, 3),
      null_p_below_0.01 = round(mean(pvals[[tool]][!de] < 0.01, na.rm = TRUE), 4))
  }))
}
sc1 <- score(padj, pvals, de, sum(s$de))
sc1
```

    ##        called   FDP power null_p_below_0.01
    ## DESeq2    265 0.060 0.249            0.0106
    ## edgeR     238 0.034 0.230            0.0098
    ## voom      222 0.027 0.216            0.0091
    ## t_test     33 0.030 0.032            0.0095

``` r
three <- called[, "DESeq2"] & called[, "edgeR"] & called[, "voom"]
any3 <- called[, "DESeq2"] | called[, "edgeR"] | called[, "voom"]
rbind(called_by_all_three = c(called = sum(three), FDP = round(mean(!de[three]), 3), power = round(sum(de[three]) / sum(s$de), 3)),
      called_by_any = c(called = sum(any3), FDP = round(mean(!de[any3]), 3), power = round(sum(de[any3]) / sum(s$de), 3)))
```

    ##                     called   FDP power
    ## called_by_all_three    220 0.027 0.214
    ## called_by_any          267 0.060 0.251

In this dataset DESeq2 has the most power and also the highest FDP, 0.060 against a target of 0.05; edgeR and voom stay under the target; the t-test has almost no power. One dataset can mislead, so let us repeat it: five datasets for each of six settings that change one thing from the setting above (three per group, dispersion 0.05, full depth): more replicates, a tenth of the reads, four times the dispersion, and twice the gene-to-gene scatter of the dispersion.

{% capture text-capture %}

``` r
run4 <- function(counts, grp, ctrl = NULL) {
  design <- model.matrix(~ grp)
  dds <- DESeqDataSetFromMatrix(counts, data.frame(grp), ~ grp)
  y <- DGEList(counts, group = grp)
  if (is.null(ctrl)) {
    y <- calcNormFactors(y)                       # TMM
  } else {                                        # normalize on control features only (used for SEQC)
    dds <- estimateSizeFactors(dds, controlGenes = ctrl)
    nf <- sizeFactors(dds) / y$samples$lib.size   # same effective library sizes in every tool
    y$samples$norm.factors <- nf / exp(mean(log(nf)))
  }
  r <- results(DESeq(dds, quiet = TRUE))
  y <- estimateDisp(y, design)
  q <- glmQLFTest(glmQLFit(y, design), coef = 2)
  f <- eBayes(lmFit(voom(y, design), design))
  tt <- row_ttest(cpm(y, log = TRUE), grp)
  list(padj = data.frame(DESeq2 = r$padj, edgeR = p.adjust(q$table$PValue, "BH"),
                         voom = p.adjust(f$p.value[, 2], "BH"), t_test = p.adjust(tt$p, "BH")),
       pvals = data.frame(DESeq2 = r$pvalue, edgeR = q$table$PValue, voom = f$p.value[, 2], t_test = tt$p),
       lfc = r$log2FoldChange, limma = f, lcpm = cpm(y, log = TRUE))
}
settings <- list(`3 vs 3 (base)` = list(), `5 vs 5` = list(n = 5), `10 vs 10` = list(n = 10),
                 `a tenth of the reads` = list(depth = 0.1), `dispersion 0.2` = list(phi = 0.2),
                 `more dispersion scatter` = list(phi_sd = 1))
one_run <- function(setting, seed) {
  set.seed(seed)
  s <- do.call(sim_counts, settings[[setting]])
  k <- filterByExpr(s$counts, group = s$grp)
  r <- run4(s$counts[k, ], s$grp)
  sc <- score(r$padj, r$pvals, s$de[k], sum(s$de))
  data.frame(setting = setting, seed = seed, tool = rownames(sc), sc, row.names = NULL)
}
f_scen <- "data/limma-edger-deseq2-different-lists_scenarios.rds"
if (!file.exists(f_scen))
  saveRDS(do.call(rbind, lapply(names(settings), function(st) do.call(rbind, lapply(1:5, function(i) one_run(st, i))))), f_scen)
scen <- readRDS(f_scen)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-scenarios" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
scen$setting <- factor(scen$setting, levels = names(settings))
scen$tool <- factor(scen$tool, levels = names(tool_col))
avg <- function(v, d = 3) round(tapply(scen[[v]], list(scen$setting, scen$tool), mean), d)
avg("called", 0)
```

    ##                         DESeq2 edgeR voom t_test
    ## 3 vs 3 (base)              307   262  246     15
    ## 5 vs 5                     456   404  388    281
    ## 10 vs 10                   604   579  565    538
    ## a tenth of the reads        97   100   74      5
    ## dispersion 0.2             118    29   17      0
    ## more dispersion scatter    297   168  151     29

``` r
avg("FDP")
```

    ##                         DESeq2 edgeR  voom t_test
    ## 3 vs 3 (base)            0.067 0.047 0.045  0.023
    ## 5 vs 5                   0.073 0.047 0.041  0.041
    ## 10 vs 10                 0.060 0.043 0.040  0.041
    ## a tenth of the reads     0.048 0.042 0.036  0.057
    ## dispersion 0.2           0.160 0.008 0.010  0.000
    ## more dispersion scatter  0.143 0.058 0.047  0.053

``` r
avg("power")
```

    ##                         DESeq2 edgeR  voom t_test
    ## 3 vs 3 (base)            0.286 0.249 0.235  0.015
    ## 5 vs 5                   0.422 0.385 0.372  0.269
    ## 10 vs 10                 0.568 0.554 0.542  0.516
    ## a tenth of the reads     0.092 0.095 0.071  0.005
    ## dispersion 0.2           0.099 0.029 0.017  0.000
    ## more dispersion scatter  0.255 0.158 0.144  0.027

``` r
avg("null_p_below_0.01", 4)
```

    ##                         DESeq2  edgeR   voom t_test
    ## 3 vs 3 (base)           0.0112 0.0104 0.0099 0.0112
    ## 5 vs 5                  0.0124 0.0098 0.0095 0.0095
    ## 10 vs 10                0.0115 0.0093 0.0093 0.0087
    ## a tenth of the reads    0.0072 0.0104 0.0095 0.0101
    ## dispersion 0.2          0.0159 0.0095 0.0085 0.0098
    ## more dispersion scatter 0.0150 0.0110 0.0103 0.0108

{% capture text-capture %}

``` r
summ <- function(v, f) as.data.frame(as.table(tapply(scen[[v]], list(setting = scen$setting, tool = scen$tool), f)))
long <- rbind(data.frame(summ("FDP", mean), se = summ("FDP", function(v) sd(v) / sqrt(length(v)))$Freq, metric = "FDR"),
              data.frame(summ("power", mean), se = summ("power", function(v) sd(v) / sqrt(length(v)))$Freq, metric = "power"))
names(long)[3] <- "value"
long$setting <- factor(long$setting, levels = rev(names(settings)))
ggplot(long, aes(value, setting, colour = tool)) +
  geom_vline(data = data.frame(metric = "FDR", x = 0.05), aes(xintercept = x), linetype = 2) +
  geom_pointrange(aes(xmin = pmax(value - se, 0), xmax = value + se), position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~ metric, scales = "free_x") +
  scale_colour_manual(values = tool_col) +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")
```

![fig 3: FDR (mean FDP over 5 simulated datasets, left) and power (right) of the four tests at a nominal FDR of 0.05 (dashed line), by setting; bars show plus or minus one standard error](:limma-edger-deseq2-different-lists/scenario-fig-1.png)

*fig 3: FDR (mean FDP over 5 simulated datasets, left) and power (right) of the four tests at a nominal FDR of 0.05 (dashed line), by setting; bars show plus or minus one standard error*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-scenario-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

Three things stand out in fig 3. First, edgeR and voom keep the FDR at or close to 0.05 in every setting (the highest is 0.058), and are often below it. Second, DESeq2 calls the most genes and has the most power in every setting except the low-depth one, where edgeR is level with it, but its FDR is above the target: 0.067 in the base setting and 0.143 to 0.16 when the dispersion is high or varies a lot from gene to gene. In the high-dispersion setting it calls 118 genes on average against edgeR's 29, which is the "different lists" problem at its worst. The last table shows where it comes from: 1.59% of the null p-values are below 0.01 in that setting, where a calibrated test has 1%. DESeq2's Wald test compares $$z$$ with a normal distribution, as if the shrunken dispersion were the true one; when genes scatter widely around the trend that value is uncertain and the normal reference is too narrow. edgeR's F test and limma's moderated t carry the uncertainty in their degrees of freedom, which is what the quasi-likelihood method was designed for (Lund et al. 2012). Third, the t-test is not wrong but powerless with three samples per group (power 0.015); with ten per group it is close to the others (0.516 against 0.542 for voom), because every gene then has enough degrees of freedom of its own.

So none of the tools is broken. They rank the genes the same way and differ in how they turn a ranking into p-values, and that moves the cut-off.

### Why the t-test is so different: variance moderation by hand

Let us redo limma's moderation for the simulated data from the formula. `eBayes()` estimates $$s_0^2$$ and $$d_0$$ from the distribution of the gene-wise variances (`squeezeVar()` does it), then combines them with each gene's own:

``` r
d <- fit$df.residual[1]; d0 <- fit$df.prior; s02 <- fit$s2.prior
c(d = d, d0 = round(d0, 2), s0_squared = round(s02, 3))
```

    ##          d         d0 s0_squared 
    ##      4.000     12.600      1.091

``` r
s2_post <- (d0 * s02 + d * fit$sigma^2) / (d0 + d)
t_mod <- fit$coefficients[, 2] / (fit$stdev.unscaled[, 2] * sqrt(s2_post))
p_mod <- 2 * pt(-abs(t_mod), df = d0 + d)
c(all.equal(s2_post, fit$s2.post), all.equal(t_mod, fit$t[, 2]), all.equal(p_mod, fit$p.value[, 2]))
```

    ## [1] TRUE TRUE TRUE

They agree. The prior is worth 12.6 degrees of freedom here against the 4 each gene has on its own, so it gets 76% of the weight in every gene's moderated variance. And the test has 16.6 degrees of freedom instead of 4. That alone changes the cut-off a lot: the t value needed for a two-sided p-value of 0.001 is 8.61 with 4 degrees of freedom and 3.98 with 16.6.

![fig 4: each gene's own residual SD against its moderated SD in limma-voom (simulation, log scales); the dashed diagonal is no moderation, the horizontal line the prior SD](:limma-edger-deseq2-different-lists/moderation-fig-1.png)

*fig 4: each gene's own residual SD against its moderated SD in limma-voom (simulation, log scales); the dashed diagonal is no moderation, the horizontal line the prior SD*

``` r
small_var <- tt$s2 < quantile(tt$s2, 0.05)          # the 5% of genes with the smallest own variance
rbind(t_test = c(called = sum(called[, "t_test"]), FDP = round(mean(!de[called[, "t_test"]]), 3),
                 share_with_smallest_5pct_variance = round(mean(small_var[called[, "t_test"]]), 3)),
      voom = c(called = sum(called[, "voom"]), FDP = round(mean(!de[called[, "voom"]]), 3),
               share_with_smallest_5pct_variance = round(mean(small_var[called[, "voom"]]), 3)))
```

    ##        called   FDP share_with_smallest_5pct_variance
    ## t_test     33 0.030                             0.394
    ## voom      222 0.027                             0.072

Fig 4 shows the formula at work: every gene's SD is pulled towards the prior. The smallest moderated SD is 0.91, against a smallest own SD of 0.069, and the largest ones come down too. A null gene cannot get a huge t statistic from a variance that happens to be tiny.

The t-test takes the gene's own variance at face value and pays for it with a t distribution on 4 degrees of freedom. The genes it still calls are often the lucky ones: 39% of its calls are among the 5% of genes with the smallest own variance, against 7% of voom's. Its FDP is fine (0.030); it found 32 of the 1000 DE genes. This is also why a moderated t differs from `stat_compare_means()`: different variances and different degrees of freedom, and with small samples that difference is most of the result.

### What an outlier does

The last source of disagreement in the forum questions is a sample that does not look like its replicates. I take the same simulated data and multiply one count in one treated sample by 10, in 100 null genes and in 100 DE genes, all with a mean count above 50.

``` r
set.seed(11)
cnt_o <- counts
ok <- rowMeans(counts) > 50
out_null <- sample(which(ok & !de), 100); out_de <- sample(which(ok & de), 100)
cnt_o[c(out_null, out_de), "trt3"] <- cnt_o[c(out_null, out_de), "trt3"] * 10L
r_o <- run4(cnt_o, grp)
rbind(null_called = colSums(r_o$padj[out_null, ] < 0.05, na.rm = TRUE),
      DE_called = colSums(r_o$padj[out_de, ] < 0.05, na.rm = TRUE),
      DE_called_before = colSums(called[out_de, ]),
      p_value_NA = colSums(is.na(r_o$pvals[c(out_null, out_de), ])))
```

    ##                  DESeq2 edgeR voom t_test
    ## null_called           2     0    0      0
    ## DE_called            11     5    2      0
    ## DE_called_before     39    37   37      5
    ## p_value_NA          110     0    0      0

An outlier rarely makes a tool call a null gene (DESeq2 called 2 of 100), but it costs every tool most of its power for those genes, each in its own way. DESeq2 flags the gene by Cook's distance and removes its p-value (110 of the 200), because with fewer than seven replicates per group it cannot replace the count. edgeR, voom and the t-test keep the gene, but the outlier inflates its variance. Of the 39 DE genes DESeq2 called before, it still calls 11; edgeR keeps 5 of 37, voom 2 of 37. A gene that is on one list and missing from another for this reason is a gene to plot, not a tool to blame. If a whole sample is off, limma's `voomWithQualityWeights()` gives each sample a weight.

### Does it hold on real data?

#### airway: four tools on the same experiment

The `airway` data (Himes et al. 2014) are RNA-seq counts from airway smooth muscle cells of four donors, each treated with dexamethasone or left untreated: 8 samples, a paired design. They come with the Bioconductor package of the same name. Each tool gets the design `~ cell + dex`; the t-test becomes a paired t-test on log-CPM, which is the same model.

``` r
library(airway)
data(airway)
air <- assay(airway)
cd <- as.data.frame(colData(airway))[, c("cell", "dex")]
cd$dex <- relevel(cd$dex, "untrt")
keep_a <- filterByExpr(air, group = cd$dex)
air <- air[keep_a, ]
dim(air)
```

    ## [1] 15926     8

``` r
table(cd$cell, cd$dex)
```

    ##          
    ##           untrt trt
    ##   N052611     1   1
    ##   N061011     1   1
    ##   N080611     1   1
    ##   N61311      1   1

``` r
design_a <- model.matrix(~ cell + dex, cd)
dds_a <- DESeq(DESeqDataSetFromMatrix(air, cd, ~ cell + dex), quiet = TRUE)
r_a <- results(dds_a)
y_a <- estimateDisp(calcNormFactors(DGEList(air)), design_a)
qf_a <- glmQLFit(y_a, design_a)
q_a <- glmQLFTest(qf_a, coef = "dextrt")
f_a <- eBayes(lmFit(voom(y_a, design_a), design_a))
lc_a <- cpm(y_a, log = TRUE)
dif <- lc_a[, cd$dex == "trt"] - lc_a[, cd$dex == "untrt"]   # columns are in donor order
t_pair <- rowMeans(dif) / (apply(dif, 1, sd) / sqrt(ncol(dif)))
p_pair <- 2 * pt(-abs(t_pair), ncol(dif) - 1)
all.equal(p_pair[[1]], t.test(lc_a[1, cd$dex == "trt"], lc_a[1, cd$dex == "untrt"], paired = TRUE)$p.value)
```

    ## [1] TRUE

``` r
pv_a <- data.frame(DESeq2 = r_a$pvalue, edgeR = q_a$table$PValue, voom = f_a$p.value[, "dextrt"], t_test = p_pair)
pa_a <- data.frame(DESeq2 = r_a$padj, edgeR = p.adjust(pv_a$edgeR, "BH"), voom = p.adjust(pv_a$voom, "BH"),
                   t_test = p.adjust(pv_a$t_test, "BH"))
called_a <- pa_a < 0.05 & !is.na(pa_a)
colSums(called_a)
```

    ## DESeq2  edgeR   voom t_test 
    ##   4062   4949   5014   1206

``` r
pat_a <- apply(called_a[, 1:3], 1, function(z) paste(c("DESeq2", "edgeR", "voom")[z], collapse = " + "))
pat_a[pat_a == ""] <- "none"
sort(table(pat_a), decreasing = TRUE)
```

    ## pat_a
    ##                  none DESeq2 + edgeR + voom          edgeR + voom 
    ##                 10812                  4001                   875 
    ##                  voom                 edgeR         DESeq2 + voom 
    ##                   107                    70                    31 
    ##                DESeq2        DESeq2 + edgeR 
    ##                    27                     3

``` r
round(cor(pv_a, method = "spearman"), 3)
```

    ##        DESeq2 edgeR  voom t_test
    ## DESeq2  1.000 0.988 0.989  0.902
    ## edgeR   0.988 1.000 0.998  0.926
    ## voom    0.989 0.998 1.000  0.920
    ## t_test  0.902 0.926 0.920  1.000

DESeq2 calls 4,062 genes, edgeR 4,949 and voom 5,014; the paired t-test, with 3 degrees of freedom, 1,206. The rankings agree closely again (Spearman 0.988 to 0.998 among the count tools), and 4,001 genes are called by all three. But this time DESeq2 is the conservative one, the opposite of the simulation: 875 genes are called by edgeR and voom and not by DESeq2. Where are they in DESeq2's list?

``` r
ev_only <- pat_a == "edgeR + voom"
table(DESeq2_padj = cut(pa_a$DESeq2[ev_only], c(0.05, 0.1, 0.2, 1)), useNA = "ifany")
```

    ## DESeq2_padj
    ## (0.05,0.1]  (0.1,0.2]    (0.2,1]       <NA> 
    ##        564        251          6         54

69% of those with an adjusted p-value have one between 0.05 and 0.1 in DESeq2, nearly all the rest are below 0.2, and 54 were removed by its independent filtering. Same genes, same order, a different place for the cut. The fold changes agree (correlation 0.997 between DESeq2 and edgeR), so the difference must be in the variance. Split the genes by mean count:

``` r
bin_a <- cut(r_a$baseMean, c(0, 30, 100, 300, 1000, 3000, Inf), dig.lab = 5)
air_tab <- data.frame(genes = as.vector(table(bin_a)), edgeR_voom_only = as.vector(table(bin_a[ev_only])),
  z2_over_F = tapply(r_a$stat^2 / q_a$table$F, bin_a, median),             # DESeq2 Wald z^2 / edgeR F
  trend_ratio = tapply(mcols(dds_a)$dispFit / y_a$trended.dispersion, bin_a, median),   # DESeq2 / edgeR
  edgeR_QL_disp = tapply(qf_a$s2.post, bin_a, median))
round(air_tab, 2)
```

    ##             genes edgeR_voom_only z2_over_F trend_ratio edgeR_QL_disp
    ## (0,30]       2269             163      0.35        9.27          0.99
    ## (30,100]     2453             180      0.40        3.69          0.93
    ## (100,300]    3061             209      0.45        2.22          0.73
    ## (300,1000]   4267             249      0.50        1.72          0.52
    ## (1000,3000]  2682              70      0.61        1.27          0.48
    ## (3000,Inf]   1194               4      0.75        1.02          0.58

DESeq2's Wald statistic squared is smaller than edgeR's F statistic at every abundance, a median ratio of 0.35 for the lowest counts and 0.75 for the highest. The two tools get there differently. At low counts DESeq2's fitted dispersion trend is 9.3 times edgeR's (fig 5). Above a few hundred reads the trends come together, but edgeR's quasi-likelihood dispersion, which multiplies its NB variance, is shrunk to about 0.52. With 8 samples and 5 coefficients each gene has only 3 residual degrees of freedom, so these shared estimates carry most of the weight, and they move every gene's statistic together. On airway nothing tells us which is closer to the truth; what we can see is that the difference is in the variance model, not in the fold changes, and that it shifts the whole list rather than picking odd genes.

{% capture text-capture %}

``` r
dd <- data.frame(mean = mcols(dds_a)$baseMean, gene = pmax(mcols(dds_a)$dispGeneEst, 1e-4),
                 DESeq2 = mcols(dds_a)$dispFit, edgeR = y_a$trended.dispersion)
tr <- rbind(data.frame(mean = dd$mean, disp = dd$DESeq2, tool = "DESeq2 trend"),
            data.frame(mean = dd$mean, disp = dd$edgeR, tool = "edgeR trend"))
ggplot(dd, aes(mean, gene)) +
  geom_point(size = 0.3, alpha = 0.3, colour = "grey50") +
  geom_line(data = tr[order(tr$mean), ], aes(mean, disp, colour = tool), linewidth = 1) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(`DESeq2 trend` = okabe[5], `edgeR trend` = okabe[4])) +
  labs(x = "mean normalized count", y = "dispersion", colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")
```

![fig 5: airway gene-wise dispersion estimates from DESeq2 (grey) with the trends fitted by DESeq2 and by edgeR, against the mean normalized count; gene-wise estimates below 1e-4 are drawn at 1e-4](:limma-edger-deseq2-different-lists/airway-fig-1.png)

*fig 5: airway gene-wise dispersion estimates from DESeq2 (grey) with the trends fitted by DESeq2 and by edgeR, against the mean normalized count; gene-wise estimates below 1e-4 are drawn at 1e-4*
{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-airway-fig" button-text="R code for plot" toggle-text=text-capture footer="done!" %}

#### SEQC spike-ins: a real test with a known answer

For a known answer I use the SEQC (MAQC-III) benchmark (SEQC/MAQC-III Consortium 2014). Two reference RNAs, A (a pool of cell lines) and B (brain), were mixed into C = 3 parts A + 1 part B and D = 1 part A + 3 parts B. A carries ERCC spike-in mix 1 and B mix 2: 92 synthetic RNAs in four subgroups whose mix 1 : mix 2 ratios are 4:1, 1:1, 1:1.5 and 1:2 (Jiang et al. 2011), so the expected D/C ratio of every spike-in is known. I use the BGI site's gene counts from the Bioconductor `seqc` package (Bioconductor 3.12 source tarball; 5 libraries each of C and D, each sequenced on 16 lanes, which I add up).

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
lane_cols <- grep("^[CD]_", colnames(bgi), value = TRUE)
seqc <- t(rowsum(t(as.matrix(bgi[, lane_cols])), sub("_L0.*", "", lane_cols)))
rownames(seqc) <- bgi$EntrezID
ercc_info <- read.delim(f_ercc, check.names = FALSE)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-seqc-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
grp_s <- factor(substr(colnames(seqc), 1, 1))           # C, C, ..., D, D
is_ercc <- bgi$IsERCC
info <- ercc_info[match(rownames(seqc), ercc_info[["ERCC ID"]]), ]
m1 <- info[["concentration in Mix 1 (attomoles/ul)"]]; m2 <- info[["concentration in Mix 2 (attomoles/ul)"]]
true_lfc <- log2((0.25 * m1 + 0.75 * m2) / (0.75 * m1 + 0.25 * m2))   # D over C
ratio <- c(A = "4:1", B = "1:1", C = "1:1.5", D = "1:2")[info$subgroup]
round(sapply(split(true_lfc, ratio), mean), 3)   # the same for every spike-in of a group
```

    ##    1:1  1:1.5    1:2    4:1 
    ##  0.000  0.290  0.485 -0.893

``` r
dim(seqc)
```

    ## [1] 25794    10

The expected D/C log2 fold changes are smaller than the mix ratios, because each mixture contains both mixes. The 5 libraries of each sample are technical replicates of the same RNA, so the noise is smaller than in a biological experiment. To make the 1:1 group a true null, I normalize on the 1:1 spike-ins (`controlGenes` in DESeq2, and the same effective library sizes for edgeR, voom and the t-test). This uses the null spike-ins to set the zero, so their own count of false calls is a little optimistic.

``` r
ercc_rows <- which(is_ercc & rowSums(seqc >= 10) == ncol(seqc))   # spike-ins detected in every library
r_e <- run4(seqc[ercc_rows, ], grp_s, ctrl = ratio[ercc_rows] == "1:1")
round(tapply(r_e$lfc, ratio[ercc_rows], median), 3)               # observed, DESeq2
```

    ##    1:1  1:1.5    1:2    4:1 
    ## -0.006  0.257  0.446 -0.885

``` r
calls_by_ratio <- function(padj, ratio) {
  out <- sapply(padj, function(p) tapply(p < 0.05 & !is.na(p), ratio, sum))
  cbind(spike_ins = as.vector(table(ratio)), out)
}
calls_by_ratio(r_e$padj, ratio[ercc_rows])
```

    ##       spike_ins DESeq2 edgeR voom t_test
    ## 1:1          14      0     0    0      0
    ## 1:1.5        15     10    10   10      9
    ## 1:2          13     12    12   12     12
    ## 4:1          15     15    15   15     15

First the spike-ins on their own: 57 of them are detected with at least 10 reads in every library. The observed fold changes match the design closely, and the four tests call almost exactly the same spike-ins: none of the 1:1 group, every 4:1, and 10 of 15 in the hardest group, 1:1.5. On real data with a known answer, the tools agree.

But nobody analyses spike-ins on their own. They sit in the count matrix with all the genes. Here are the same spike-ins, analysed together with every gene that passes `filterByExpr()`:

``` r
keep_s <- filterByExpr(seqc, group = grp_s)
keep_s[ercc_rows] <- TRUE                        # the same spike-ins as above
r_p <- run4(seqc[keep_s, ], grp_s, ctrl = (is_ercc & ratio %in% "1:1")[keep_s])
in_p <- match(rownames(seqc)[ercc_rows], rownames(seqc)[keep_s])
c(features = sum(keep_s), spike_ins = length(in_p))
```

    ##  features spike_ins 
    ##     20341        57

``` r
calls_by_ratio(r_p$padj[in_p, ], ratio[ercc_rows])
```

    ##       spike_ins DESeq2 edgeR voom t_test
    ## 1:1          14      0     0    0      0
    ## 1:1.5        15      4     0    0     10
    ## 1:2          13     12    10    9     12
    ## 4:1          15     15    15   15     15

Now the lists split. In the 1:1.5 group the t-test still calls 10, DESeq2 4, edgeR 0 and voom 0, with no false calls in the 1:1 group for any of them. This is the one place in this post where the plain t-test is right and the moderated tools are not, and moderation is the reason:

``` r
fp <- r_p$limma
c(d0 = fp$df.prior, d = fp$df.residual[1])
```

    ##  d0   d 
    ## Inf   8

``` r
is_sp <- seq_len(sum(keep_s)) %in% in_p
ab <- cut(fp$Amean, quantile(fp$Amean[is_sp], 0:4 / 4), include.lowest = TRUE)
sd_tab <- cbind(genes = tapply(fp$sigma[!is_sp], ab[!is_sp], median),
                spike_ins = tapply(fp$sigma[is_sp], ab[is_sp], median))
round(sd_tab, 3)
```

    ##              genes spike_ins
    ## [-1.83,1.27] 0.971     0.662
    ## (1.27,3.44]  0.986     0.482
    ## (3.44,6.84]  0.972     0.384
    ## (6.84,12.3]  0.992     0.304

limma estimates $$d_0 = \infty$$: the genes' variances are so alike that it decides they all share one, and gives every feature, spike-ins included, exactly the prior variance. But the spike-ins' own residual SD is only 0.31 to 0.68 times the genes' at the same abundance (the table, and fig 6), so the prior multiplies their variance by 2.2 to 10.6 and their t statistics shrink. edgeR's quasi-likelihood shrinkage does the same, and DESeq2 pulls their dispersions towards the genes' trend. The t-test only looks at each spike-in's own variance, so it is not fooled.

![fig 6: residual standard deviation of voom's weighted fit against average log-CPM, SEQC C vs D (5 libraries each), spike-in normalization; grey: genes, coloured: ERCC spike-ins by their mix ratio](:limma-edger-deseq2-different-lists/seqc-fig-1.png)

*fig 6: residual standard deviation of voom's weighted fit against average log-CPM, SEQC C vs D (5 libraries each), spike-in normalization; grey: genes, coloured: ERCC spike-ins by their mix ratio*

Are spike-ins simply quieter than genes? Not quite: it depends on the yardstick.

``` r
lc_ercc_norm <- r_p$lcpm                                      # normalized on the 1:1 spike-ins
y_tmm <- calcNormFactors(DGEList(seqc[keep_s, ], group = grp_s))
lc_tmm <- cpm(y_tmm, log = TRUE)                               # TMM on all features
pooled_sd <- function(x) sqrt((apply(x[, grp_s == "C"], 1, var) + apply(x[, grp_s == "D"], 1, var)) / 2)
hi <- rowMeans(lc_tmm) > 3                                     # well-expressed features
round(rbind(spike_in_normalization = c(genes = median(pooled_sd(lc_ercc_norm)[hi & !is_sp]),
                                       spike_ins = median(pooled_sd(lc_ercc_norm)[hi & is_sp])),
            TMM = c(genes = median(pooled_sd(lc_tmm)[hi & !is_sp]), spike_ins = median(pooled_sd(lc_tmm)[hi & is_sp]))), 3)
```

    ##                        genes spike_ins
    ## spike_in_normalization 0.275     0.095
    ## TMM                    0.080     0.254

With the spike-ins as the yardstick, any library-to-library change in the amount of spike-in relative to mRNA lands on every gene, and the genes look noisy; with TMM the spike-ins look noisy. Either way the two kinds of feature do not share a variance, and a method that assumes they do is miscalibrated for the minority, here the spike-ins.

### Conclusion

When DESeq2, edgeR and limma-voom give different lists, usually none of them is wrong. On simulated counts they ranked the genes almost identically (Spearman correlations of 0.955 and above), and the genes on one list but not another sat just past the cut-off in the tool that missed them, more often at low counts. The list lengths differ because each tool turns the ranking into p-values with its own model of the variance: DESeq2's Wald test, which treats the shrunken dispersion as known, called the most genes and ran above its FDR target when dispersions were high or scattered; edgeR's quasi-likelihood F test and voom stayed at or close to it. On airway the order flipped, because DESeq2's variance estimates were larger than edgeR's, and the cut moved again. The plain t-test borrows nothing from other genes: with three samples per group it found almost nothing, with ten it caught up, and on the SEQC spike-ins analysed with the genes it was the only test that kept its power, because moderation gave the spike-ins a variance that was not theirs. Taking the genes all three tools agree on is not a fix: in the simulation that list had an FDP of 0.027 and power 0.214, a stricter cut-off with no stated error rate.

| Tool | Variance model | Test | What we saw |
|------------------|------------------|------------------|------------------|
| DESeq2 | NB; dispersion shrunk towards a trend over the mean | Wald $$z$$ against a normal | most calls in the simulation, FDR 0.067 to 0.16 at a nominal 0.05; the fewest on airway |
| edgeR quasi-likelihood | NB with trended dispersion, plus a QL dispersion shrunk by empirical Bayes | F with $$d_0 + d$$ df | FDR at or close to the target in every setting (at most 0.058) |
| limma-voom | log-CPM with precision weights from the mean–variance trend | moderated t with $$d_0 + d$$ df | like edgeR QL, slightly more conservative |
| t-test on log-CPM | the gene's own variance | t with $$n_1 + n_2 - 2$$ df | power 0.015 at 3 vs 3 and 0.516 at 10 vs 10; right when the shared prior is wrong |

What to do with this on Monday:

- Choose the tool before looking at the results and report its list with its FDR. Switching tools until the list looks good is a form of p-hacking.
- Treat genes with an adjusted p-value between about 0.01 and 0.2 as uncertain, whichever tool you use.
- With few replicates and noisy samples, prefer edgeR's quasi-likelihood pipeline or voom; with many replicates the choice matters little.
- Plot the counts of any gene that is on one list and missing from another because of an NA or an outlier.
- Keep spike-ins, or any group of features that behaves differently from the genes, out of the genes' variance moderation.

### References:

- Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. <https://doi.org/10.1186/s13059-014-0550-8>
- Robinson MD, McCarthy DJ, Smyth GK. 2010. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics 26:139–140. <https://doi.org/10.1093/bioinformatics/btp616>
- Lund SP, Nettleton D, McCarthy DJ, Smyth GK. 2012. Detecting differential expression in RNA-sequence data using quasi-likelihood with shrunken dispersion estimates. Statistical Applications in Genetics and Molecular Biology 11(5). <https://doi.org/10.1515/1544-6115.1826>
- Lun ATL, Chen Y, Smyth GK. 2016. It's DE-licious: a recipe for differential expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR. Methods in Molecular Biology 1418:391–416. <https://doi.org/10.1007/978-1-4939-3578-9_19>
- Law CW, Chen Y, Shi W, Smyth GK. 2014. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biology 15:R29. <https://doi.org/10.1186/gb-2014-15-2-r29>
- Smyth GK. 2004. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Statistical Applications in Genetics and Molecular Biology 3:3. <https://doi.org/10.2202/1544-6115.1027>
- Himes BE, Jiang X, Wagner P, et al. 2014. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. PLoS ONE 9:e99625. <https://doi.org/10.1371/journal.pone.0099625>
- SEQC/MAQC-III Consortium. 2014. A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium. Nature Biotechnology 32:903–914. <https://doi.org/10.1038/nbt.2957>
- Jiang L, Schlesinger F, Davis CA, et al. 2011. Synthetic spike-in standards for RNA-seq experiments. Genome Research 21:1543–1551. <https://doi.org/10.1101/gr.121095.111>
- Schurch NJ, Schofield P, Gierliński M, et al. 2016. How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? RNA 22:839–851. <https://doi.org/10.1261/rna.053959.115>
- Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society B 57:289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>
