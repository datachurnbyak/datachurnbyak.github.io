---
lng_pair: id_compositional_microbiome_metabolome
title: "Microbiome meets metabolome: spurious correlations from compositional data"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "microbiome", "metabolomics", "compositional data", "correlation", "r"]
img: ":compositional-microbiome-metabolome/metab-hits-1.png"
date: 2023-09-25 09:00:00 -0600
meta_modify_date: 2023-09-25 09:00:00 -0600
meta_description: "Relative abundances sum to one, so independent taxa look correlated with each other and with metabolites. A simulation with known truth, log-ratios, and a test on the Franzosa 2019 IBD data."
---

### Introduction

<!-- outline-start -->A sequencing run gives us counts, but the number of reads says nothing about how many bacteria were in the sample, so we divide by the total and work with relative abundances. Every sample then sums to one. If one taxon doubles, the shares of all the others must go down, even if their real numbers did not change. Karl Pearson called the correlations this creates "spurious" in 1897, and they still end up in microbiome–metabolome papers.<!-- outline-end -->

> If none of the taxa in a community are related, how many of their pairs look correlated after we turn counts into proportions? And what happens when we correlate those proportions with metabolites?

In this post we simulate a community where we know the true absolute abundances, close it to proportions, and count the correlations that appear. Then we try the usual fixes (log-ratios, the centred log-ratio and proportionality), find where the centred log-ratio fails too, and run the same checks on a public inflammatory bowel disease (IBD) study with matched stool metagenomes and metabolomes.

### Background

We have $$n$$ samples and $$D$$ taxa. $$a_{ij}$$ is the true absolute abundance of taxon $$j$$ in sample $$i$$ (cells per gram, say), and $$T_i = \sum_j a_{ij}$$ is the total. Sequencing only gives us the proportions

$$
p_{ij} = \frac{a_{ij}}{T_i}, \qquad \sum_{j=1}^{D} p_{ij} = 1 .
$$

This step is called closure. Because every row sums to one, the sum has no variance, and the covariances of each taxon with all the others must cancel its own variance:

$$
0 = \mathrm{cov}\Big(p_j, \sum_k p_k\Big) = \mathrm{var}(p_j) + \sum_{k \ne j} \mathrm{cov}(p_j, p_k)
\quad \Rightarrow \quad \sum_{k \ne j} \mathrm{cov}(p_j, p_k) = -\mathrm{var}(p_j) .
$$

#### Intuitive explanation of closure

Every taxon has a fixed amount of negative covariance to share out among the others. If one taxon varies a lot (a dominant genus, or one that blooms in some samples), the others have to move against it, and that shows up as correlation, whatever the biology. Taking logs does not help: $$\log p_{ij} = \log a_{ij} - \log T_i$$, so every taxon now shares the same term $$\log T_i$$, and that shared term makes them look correlated with each other.

#### Log-ratios

Ratios do not depend on the total: $$p_{ij} / p_{ik} = a_{ij} / a_{ik}$$. Aitchison built compositional data analysis on this. Two tools from it:

- the **centred log-ratio** (CLR), the log of each part relative to the geometric mean of all parts in the sample: $$\mathrm{clr}(p_{ij}) = \log p_{ij} - \frac{1}{D}\sum_k \log p_{ik}$$;
- the **variance of the log-ratio** of two parts, $$\mathrm{vlr}(j, k) = \mathrm{var}(\log p_j - \log p_k)$$, which is 0 when two taxa stay in proportion. Lovell et al. (2015) and Erb and Notredame (2016) scale it into a proportionality coefficient that runs from -1 to 1, like a correlation:

$$
\rho_{jk} = 1 - \frac{\mathrm{vlr}(j, k)}{\mathrm{var}(\mathrm{clr}_j) + \mathrm{var}(\mathrm{clr}_k)} .
$$

### Simulating a community where nothing is correlated

40 taxa in 200 samples. The log absolute abundances are independent normals with different means, so a few taxa are common and most are rare. One pair is planted: taxon 15 is taxon 14 times some noise, so these two are truly proportional. Everything else is independent.

``` r
set.seed(2023)
n <- 200; D <- 40
mu <- sort(rnorm(D, 0, 1.5), decreasing = TRUE)          # a few taxa dominate
logA <- sapply(mu, function(m) rnorm(n, m, 1))            # independent log absolute abundances
logA[, 15] <- logA[, 14] + rnorm(n, 0, 0.3)               # the one real relationship
colnames(logA) <- sprintf("t%02d", 1:D)
A <- exp(logA)
P <- A / rowSums(A)                                       # what sequencing gives us
summary(apply(P, 1, max))                                 # share of the largest taxon per sample
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.1136  0.2577  0.3809  0.4045  0.5173  0.9063

The largest taxon takes a median of 38% of a sample. First the identity from the Background, checked by hand: each row of the covariance matrix of the proportions sums to zero.

``` r
range(rowSums(cov(P)))
```

    ## [1] -2.027458e-17  5.772953e-18

``` r
round(cor(logA)[1:4, 1:4], 2)
```

    ##       t01   t02   t03   t04
    ## t01  1.00 -0.10 -0.07 -0.07
    ## t02 -0.10  1.00  0.08 -0.11
    ## t03 -0.07  0.08  1.00 -0.05
    ## t04 -0.07 -0.11 -0.05  1.00

``` r
round(cor(P)[1:4, 1:4], 2)
```

    ##       t01   t02   t03   t04
    ## t01  1.00 -0.38 -0.31 -0.33
    ## t02 -0.38  1.00 -0.02 -0.05
    ## t03 -0.31 -0.02  1.00 -0.05
    ## t04 -0.33 -0.05 -0.05  1.00

The true abundances of taxa 1 to 4 are unrelated. As proportions, taxon 1, the most abundant, is negatively correlated with each of the next three.

#### How many pairs look correlated?

We correlate every pair of taxa on four scales: the true log abundance (which we never have in practice), the proportions, the log proportions and the CLR. Then we count the pairs with p &lt; 0.05 among the 779 pairs that are truly independent. If a method is right, about 5% should pass by chance.

``` r
clr <- function(x) log(x) - rowMeans(log(x))
r_to_p <- function(r, n) 2 * pt(abs(r) * sqrt((n - 2) / (1 - r^2)), n - 2, lower.tail = FALSE)
null_pair <- upper.tri(diag(D)); null_pair[14, 15] <- FALSE
scales <- list(true_log = logA, proportion = P, log_proportion = log(P), clr = clr(P))
r_all <- lapply(scales, cor)
data.frame(false_positive = sapply(r_all, function(r) pct(mean(r_to_p(r[null_pair], n) < 0.05), 1)),
           mean_r = sapply(r_all, function(r) round(mean(r[null_pair]), 3)),
           planted_pair_r = sapply(r_all, function(r) round(r[14, 15], 2)))
```

    ##                false_positive mean_r planted_pair_r
    ## true_log                 6.0%  0.000           0.96
    ## proportion              13.7%  0.034           0.91
    ## log_proportion          64.2%  0.139           0.96
    ## clr                      6.5% -0.027           0.96

![fig 1: correlations of the 779 truly independent taxon pairs on each scale](:compositional-microbiome-metabolome/pair-dens-1.png)

*fig 1: correlations of the 779 truly independent taxon pairs on each scale*

On the true scale 6.0% of the independent pairs pass, as they should. Proportions give 13.7%, and log proportions, the transformation most people would reach for next, give 64.2% (fig 1). The CLR is back near the nominal rate with 6.5%. The planted pair is found on every scale; the problem is not missing the real relationship but all the fake ones next to it.

#### Why log proportions are the worst

All log proportions share the term $$-\log T_i$$. If a taxon is too small to move the total, its log proportion is its own variation plus the variation of $$\log T$$, which is the same for every taxon. For two such taxa the correlation should be about $$\mathrm{var}(\log T) / (\mathrm{var}(\log a_j) + \mathrm{var}(\log T))$$:

``` r
logT <- log(rowSums(A))
small <- 21:40                                            # taxa that barely move the total
lp <- cor(log(P))[small, small]
c(var_logT = var(logT),
  predicted_r = var(logT) / (1 + var(logT)),              # var(log a_j) = 1 in the simulation
  observed_median_r = median(lp[upper.tri(lp)]))
```

    ##          var_logT       predicted_r observed_median_r 
    ##         0.2235572         0.1827108         0.1657870

The prediction and the median observed correlation agree. The rare taxa look correlated with each other only because they are all divided by the same total, which is driven by the few dominant taxa.

#### The CLR does not depend on the total

The CLR of the proportions is exactly the CLR of the true abundances, because $$\log T_i$$ is subtracted from every part and then removed again with the mean:

``` r
all.equal(clr(P), clr(A))
```

    ## [1] TRUE

That is why the CLR's false-positive rate was close to 5%. Note that the CLR is not the true log abundance; it is the log abundance relative to the geometric mean of the sample. We will come back to that.

### Adding metabolites

Now two metabolites. `m1` is produced by taxon 1, the dominant one, and `m2` by taxon 20, a mid-sized one. Both follow the true abundance of their producer plus measurement noise. No other taxon has anything to do with either metabolite.

``` r
set.seed(7)
m1 <- logA[, "t01"] + rnorm(n, 0, 0.5)
m2 <- logA[, "t20"] + rnorm(n, 0, 0.5)
hits <- function(m, X, producer) {
  r <- cor(m, X)[1, ]
  c(r_producer = round(unname(r[producer]), 2), other_taxa_p05 = sum(r_to_p(r[-producer], n) < 0.05))
}
rbind(m1_true = hits(m1, logA, 1), m1_prop = hits(m1, P, 1), m1_clr = hits(m1, clr(P), 1),
      m2_true = hits(m2, logA, 20), m2_prop = hits(m2, P, 20), m2_clr = hits(m2, clr(P), 20))
```

    ##         r_producer other_taxa_p05
    ## m1_true       0.91              4
    ## m1_prop       0.86             32
    ## m1_clr        0.90              2
    ## m2_true       0.89              3
    ## m2_prop       0.63              0
    ## m2_clr        0.88              3

With proportions, the metabolite made by the dominant taxon is significantly correlated with 32 of the other 39 taxa, all of them unrelated (fig 2). Whenever taxon 1 is high, the others have a smaller share, so they look negatively associated with its product. On the CLR scale the count drops to 2, close to the 2 we expect by chance. For `m2`, the problem is the opposite: the real producer is found, but its correlation drops from 0.89 to 0.63 on the proportion scale, because its share also depends on what all the other taxa did.

![fig 2: metabolite m1, made by taxon 1, against taxon 2, which has nothing to do with it](:compositional-microbiome-metabolome/metab-fig-1.png)

*fig 2: metabolite m1, made by taxon 1, against taxon 2, which has nothing to do with it*

### Proportionality: comparing taxa without a reference

For pairs of taxa there is a measure that does not depend on the total at all, the variance of the log-ratio. Written by hand:

``` r
vlr <- function(X) {
  lx <- log(X)
  outer(seq_len(ncol(X)), seq_len(ncol(X)), Vectorize(function(j, k) var(lx[, j] - lx[, k])))
}
all.equal(vlr(P), vlr(A))
```

    ## [1] TRUE

``` r
rho <- function(X) {
  v <- apply(clr(X), 2, var)
  1 - vlr(X) / outer(v, v, "+")
}
rho_P <- rho(P)
c(planted_pair = rho_P[14, 15], highest_other = max(rho_P[null_pair]))
```

    ##  planted_pair highest_other 
    ##     0.9571119     0.1835226

The log-ratio variance is identical on proportions and on true abundances, so whatever it finds is not caused by closure. The planted pair has $$\rho$$ = 0.96; the highest of the independent pairs reaches 0.18. Proportionality is a stricter question than correlation (do two taxa keep the same ratio?), but its answer survives closure. The `propr` package by Quinn et al. (2017) computes it for thousands of features and gives false discovery rates by permutation.

### When the CLR fails too

The CLR worked above because one taxon at a time changed and the geometric mean of 40 taxa barely moved. In a real gut, groups of taxa move together: a guild that grows on the same fibre, or the many taxa that drop at once in dysbiosis. If such a guild is large, the geometric mean moves with it, and every taxon outside the guild moves the other way on the CLR scale.

In this simulation a guild of $$g$$ taxa shares a hidden factor $$f$$, and a metabolite follows $$f$$. We count how many taxa *outside* the guild correlate with the metabolite at p &lt; 0.05, for guilds of 1 to 20 of the 40 taxa, 50 times each.

``` r
guild_sim <- function(g) {
  f <- rnorm(n)
  la <- sapply(mu, function(m) rnorm(n, m, 1))
  guild <- sample(D, g)
  la[, guild] <- la[, guild] + f
  Pg <- exp(la) / rowSums(exp(la))
  met <- f + rnorm(n, 0, 0.5)
  out <- setdiff(seq_len(D), guild)
  c(true_log = mean(r_to_p(cor(met, la[, out]), n) < 0.05),
    proportion = mean(r_to_p(cor(met, Pg[, out]), n) < 0.05),
    clr = mean(r_to_p(cor(met, clr(Pg)[, out]), n) < 0.05))
}
set.seed(2023)
guild_sizes <- c(1, 2, 5, 10, 20)
guild_fpr <- sapply(guild_sizes, function(g) rowMeans(replicate(50, guild_sim(g))))
colnames(guild_fpr) <- paste0("guild_", guild_sizes)
round(guild_fpr, 2)
```

    ##            guild_1 guild_2 guild_5 guild_10 guild_20
    ## true_log      0.05    0.05    0.04     0.04     0.05
    ## proportion    0.08    0.14    0.21     0.54     0.91
    ## clr           0.05    0.10    0.34     0.89     1.00

![fig 3: share of taxa outside the guild that correlate with the guild's metabolite (p &lt; 0.05)](:compositional-microbiome-metabolome/guild-fig-1.png)

*fig 3: share of taxa outside the guild that correlate with the guild's metabolite (p &lt; 0.05)*

With a single producer the CLR is fine (5%). With a guild of 10 taxa it calls 89% of the unrelated taxa associated, more than proportions do (54%), and with 20 it calls 100% (fig 3). This is not a bug. On the CLR scale those taxa really did go down *relative to the typical taxon*; they just did not go down in number. A CLR association answers "is this taxon high relative to the rest of the community?", and only absolute quantification (spike-ins, qPCR of the 16S gene or flow cytometry counts, as in Vandeputte et al. 2017) answers "are there more of them?".

### Does it hold on real data?

Franzosa et al. (2019) sequenced stool metagenomes and ran four LC-MS metabolomics methods on the same samples from people with Crohn's disease, ulcerative colitis and controls. I use the curated version of that study by Muller, Algavi and Borenstein (2022): genus-level relative abundances and metabolite tables with sample IDs already matched, from their GitHub repository at a commit from February 2023.

{% capture text-capture %}

``` r
library(data.table)
repo <- paste0("https://raw.githubusercontent.com/borenstein-lab/microbiome-metabolome-curated-data/",
               "c0a50b9cbf14f1ca9c039cde13b35b564b161425/data/processed_data/FRANZOSA_IBD_2019/")
for (f in c("genera.tsv", "mtb.tsv", "metadata.tsv")) {
  dest <- file.path("data", paste0("franzosa_", f))
  if (!file.exists(dest)) download.file(paste0(repo, f), dest)
}
meta <- fread("data/franzosa_metadata.tsv")
g <- fread("data/franzosa_genera.tsv"); G <- as.matrix(g[, -1]); rownames(G) <- g$Sample
m <- fread("data/franzosa_mtb.tsv");    M <- as.matrix(m[, -1]); rownames(M) <- m$Sample
stopifnot(identical(rownames(G), meta$Sample), identical(rownames(M), meta$Sample))
method <- sub("_Cluster.*", "", colnames(M))             # LC-MS method of each metabolite feature
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
table(meta$Study.Group)
```

    ## 
    ##      CD Control      UC 
    ##      88      56      76

``` r
dim(G); dim(M)
```

    ## [1]   220 11720

    ## [1]  220 8848

``` r
summary(rowSums(G))                                       # genera: closed to 1
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##       1       1       1       1       1       1

``` r
sapply(split(seq_along(method), method), function(j) round(median(rowSums(M[, j]))))   # metabolites
```

    ##   C18-neg    C8-pos HILIC-neg HILIC-pos 
    ##     1e+06     1e+06     1e+06     1e+06

Both tables are closed. The genera sum to one in every sample, and the metabolite features of each LC-MS method sum to one million: they were scaled to relative abundance as well. That matters more than it might seem, because the metabolite tables are dominated by a few features:

``` r
top10_share <- sapply(split(seq_along(method), method), function(j)
  median(apply(M[, j], 1, function(v) sum(sort(v, decreasing = TRUE)[1:10])) / 1e6))
round(top10_share, 2)
```

    ##   C18-neg    C8-pos HILIC-neg HILIC-pos 
    ##      0.35      0.25      0.50      0.35

In each method the 10 largest of about 2,000 features take 25% to 50% of the total. So both sides of a microbiome–metabolome correlation can carry closure.

I keep the 115 genera with a mean relative abundance above 0.1%, replace zeros with half the smallest non-zero value, and close again. On the metabolite side I keep the named metabolites present in at least half the samples and log them. For a CLR version of the metabolites I compute the CLR within each LC-MS method, over all its features, and then keep the same named metabolites.

``` r
keep <- colMeans(G) > 0.001
Pg <- G[, keep]; colnames(Pg) <- sub(".*;g__", "", colnames(Pg))
mean(Pg == 0)                                             # zeros left after filtering
```

    ## [1] 0.006126482

``` r
Pg <- Pg + min(Pg[Pg > 0]) / 2
Pg <- Pg / rowSums(Pg)
named <- !grepl(": NA$", colnames(M)) & colMeans(M > 0) >= 0.5
Mpc <- M + min(M[M > 0]) / 2
met_log <- log(Mpc[, named])
met_clr <- do.call(cbind, lapply(split(seq_along(method), method), function(j) clr(Mpc[, j])))
met_clr <- met_clr[, colnames(M)[named]]
c(genera = ncol(Pg), metabolites = ncol(met_log))
```

    ##      genera metabolites 
    ##         115         434

#### Genus–metabolite associations on three scales

Spearman correlation for every genus–metabolite pair, p-values from the t approximation, and Benjamini-Hochberg across all pairs. Spearman is popular here because it is "robust", but it is unchanged by any monotone transform of a single variable, so Spearman on proportions is the same as Spearman on log proportions and does nothing about closure.

``` r
spearman_q <- function(X, Y) {
  r <- cor(X, Y, method = "spearman")
  q <- matrix(p.adjust(r_to_p(r, nrow(X)), "BH"), nrow(r), dimnames = dimnames(r))
  list(r = r, q = q)
}
a_prop <- spearman_q(Pg, met_log)
a_clr <- spearman_q(clr(Pg), met_log)
a_both <- spearman_q(clr(Pg), met_clr)
sig <- sapply(list(proportion = a_prop, clr_genera = a_clr, clr_both = a_both), function(a) sum(a$q < 0.05))
c(pairs = length(a_prop$q), sig)
```

    ##      pairs proportion clr_genera   clr_both 
    ##      49910      24091      18570      21446

``` r
c(both_prop_and_clr = sum(a_prop$q < 0.05 & a_clr$q < 0.05),
  opposite_sign = sum(a_prop$q < 0.05 & a_clr$q < 0.05 & sign(a_prop$r) != sign(a_clr$r)))
```

    ## both_prop_and_clr     opposite_sign 
    ##             14016               109

Of 49,910 pairs, 24,091 are significant with genus proportions and 18,570 with genus CLR; taking the CLR of the metabolites as well gives 21,446. These counts are very high on every scale, because disease status moves hundreds of genera and metabolites at once and every pair inherits that; a real analysis would adjust for diagnosis. Here we only compare scales: the two use the same data and differ only in what each genus is measured relative to. Which genera do they disagree on?

``` r
per_genus <- data.frame(genus = colnames(Pg), mean_share = colMeans(Pg),
                        prop = rowMeans(a_prop$q < 0.05), clr = rowMeans(a_clr$q < 0.05))
per_genus$gain <- per_genus$prop - per_genus$clr
per_genus <- per_genus[order(-per_genus$gain), ]
rownames(per_genus) <- NULL
head(transform(per_genus, mean_share = pct(mean_share, 1), prop = pct(prop), clr = pct(clr), gain = pct(gain)), 6)
```

    ##                 genus mean_share prop clr gain
    ## 1        Scatavimonas       0.1%  59%  6%  53%
    ## 2             CAG-217       0.1%  59%  7%  52%
    ## 3             CAG-127       0.1%  60% 11%  49%
    ## 4 Lachnoclostridium_B       0.2%  66% 20%  46%
    ## 5              RUG115       0.1%  52%  6%  46%
    ## 6            UMGS1375       0.2%  52%  7%  45%

``` r
tail(transform(per_genus, mean_share = pct(mean_share, 1), prop = pct(prop), clr = pct(clr), gain = pct(gain)), 4)
```

    ##                 genus mean_share prop clr gain
    ## 112 Ligilactobacillus       0.1%  18% 58% -40%
    ## 113       Megasphaera       0.2%  17% 59% -42%
    ## 114   Acidaminococcus       0.4%   5% 51% -46%
    ## 115         Megamonas       0.1%   2% 49% -47%

![fig 4: share of metabolites significantly associated with each genus, using genus proportions or genus CLR; point size is the mean relative abundance](:compositional-microbiome-metabolome/metab-hits-1.png)

*fig 4: share of metabolites significantly associated with each genus, using genus proportions or genus CLR; point size is the mean relative abundance*

Both lists are led by rare genera, with a mean share of 0.1 to 0.4%. Some are associated with half the metabolites on one scale and almost none on the other (fig 4). Since one scale is relative to the total and the other to the geometric mean, the reference must be doing it. The CLR's reference is the mean log proportion of the sample, and for a fixed number of genera that is a measure of how even the community is:

``` r
log_gm <- rowMeans(log(Pg))                               # what the CLR subtracts
shannon <- -rowSums(G * log(ifelse(G > 0, G, 1)))
signif(c(cor_with_shannon = cor(log_gm, shannon, method = "spearman"),
         p_diagnosis = kruskal.test(log_gm ~ meta$Study.Group)$p.value,
         metabolites_assoc = mean(spearman_q(cbind(log_gm), met_log)$q < 0.05)), 2)
```

    ##  cor_with_shannon       p_diagnosis metabolites_assoc 
    ##           9.4e-01           2.3e-13           7.1e-01

``` r
round(tapply(log_gm, meta$Study.Group, median), 2)
```

    ##      CD Control      UC 
    ##   -7.81   -7.14   -7.48

``` r
shown <- c(head(per_genus$genus, 4), tail(per_genus$genus, 4))
round(data.frame(row.names = shown, gain = per_genus$gain[match(shown, per_genus$genus)],
                 r_logprop_gm = cor(log(Pg[, shown]), log_gm, method = "spearman")[, 1],
                 r_clr_gm = cor(clr(Pg)[, shown], log_gm, method = "spearman")[, 1]), 2)
```

    ##                      gain r_logprop_gm r_clr_gm
    ## Scatavimonas         0.53         0.56     0.06
    ## CAG-217              0.52         0.58     0.02
    ## CAG-127              0.49         0.58     0.02
    ## Lachnoclostridium_B  0.46         0.57     0.04
    ## Ligilactobacillus   -0.40        -0.01    -0.50
    ## Megasphaera         -0.42         0.31    -0.51
    ## Acidaminococcus     -0.46         0.04    -0.44
    ## Megamonas           -0.47         0.09    -0.55

The geometric mean of a sample tracks its Shannon diversity (rank correlation 0.94). It is lower in Crohn's disease and ulcerative colitis than in controls, and on its own it is associated with 71% of the metabolites. The genera that lose associations under the CLR are the ones whose share rises and falls with diversity; subtracting the geometric mean removes exactly that signal. The genera that gain associations have a share that follows diversity weakly or not at all, so their CLR is mostly minus the geometric mean, a diversity score with the sign flipped. This is the guild situation from the simulation: in IBD a large part of the community moves together, and neither reference stays still. Neither scale tells us which genus–metabolite pairs are real; they answer different relative questions, and they disagree on 14,629 pairs.

#### A test with a known answer: drop one genus

We do not know the true associations in this study, but we do know one thing that must hold. Whether genus A is associated with metabolite m cannot depend on whether genus B is in the table. Genera get dropped all the time, by a prevalence filter, by a database update or because they are "contaminants". So we remove one genus, close the table again, and count how many of the other genus–metabolite calls change.

``` r
drop_test <- function(genus) {
  j <- which(colnames(Pg) == genus)
  Pd <- Pg[, -j] / rowSums(Pg[, -j])
  out <- c(max_share = max(Pg[, j]))
  for (s in c("proportion", "clr")) {
    f <- if (s == "proportion") identity else clr
    before <- spearman_q(f(Pg)[, -j], met_log); after <- spearman_q(f(Pd), met_log)
    out[paste0(s, "_changed")] <- sum((before$q < 0.05) != (after$q < 0.05))
    out[paste0(s, "_max_dr")] <- max(abs(before$r - after$r))
  }
  out
}
drops <- c("Escherichia", "Blautia_A", "Bacteroides", "Akkermansia")
drop_tab <- t(sapply(drops, drop_test))
round(drop_tab, 2)
```

    ##             max_share proportion_changed proportion_max_dr clr_changed
    ## Escherichia      0.80               1059              0.04         442
    ## Blautia_A        0.43               1107              0.06         135
    ## Bacteroides      0.44                898              0.05         175
    ## Akkermansia      0.33                430              0.02         302
    ##             clr_max_dr
    ## Escherichia       0.02
    ## Blautia_A         0.01
    ## Bacteroides       0.01
    ## Akkermansia       0.02

The answer should be zero changes. With proportions, dropping one genus changes 430 to 1,107 significance calls involving *other* genera. With the CLR it changes 135 to 442, fewer but still not zero, because the geometric mean the CLR is relative to also lost a member. Escherichia, which reaches 80% of some samples, and Blautia\_A, the most abundant genus, move the most proportion calls. Only log-ratios between two named genera would give exactly zero, because the third genus never enters them.

### Conclusion

Relative abundances are not abundances. Closing a table to proportions forces the taxa to share a fixed amount of negative covariance, so independent taxa look correlated with each other, and with any metabolite made by a dominant or blooming taxon. Logging the proportions makes it worse, and Spearman correlation does not change anything. The centred log-ratio removes the dependence on the total and brings the false-positive rate back to nominal when taxa vary on their own, but it measures abundance relative to the geometric mean, so it fails in the same way when a large group of taxa moves together. In the IBD data, proportions and the CLR disagreed on 14,629 genus–metabolite pairs, mostly because community diversity drops with disease and moves the CLR's reference, and removing a single genus from the table changed up to 1,107 of the other calls with proportions. Metabolite tables scaled to a total are compositional too.

What to do on Monday: correlate CLR-transformed taxa (after a deliberate zero replacement), and say in the paper that the associations are relative; use proportionality or log-ratios between named taxa when the question is about pairs of taxa; check whether your metabolite table was normalised to a total; and if the claim is about how many bacteria there are, measure the load.

| Scale | Measures | Independent taxa (simulation) | A guild of 10 of 40 moves | Removing another genus |
|---------------|---------------|---------------|---------------|---------------|
| proportion | share of the sample | 14% false positives | 54% of unrelated taxa | changes many calls |
| log proportion | share of the sample, logged | 64% false positives | (as proportion) | (as proportion; Spearman is identical) |
| CLR | abundance relative to the geometric mean | 7% false positives | 89% of unrelated taxa | changes a few calls |
| log-ratio of two taxa, proportionality | whether two taxa keep their ratio | not affected by closure | not affected | no change |
| absolute abundance (spike-in, qPCR, flow cytometry) | how many cells | 6% false positives | 4% of unrelated taxa | no change |

### References:

- Pearson K. 1897. Mathematical contributions to the theory of evolution. On a form of spurious correlation which may arise when indices are used in the measurement of organs. Proceedings of the Royal Society of London 60:489–498. <https://doi.org/10.1098/rspl.1896.0076>
- Aitchison J. 1982. The statistical analysis of compositional data. Journal of the Royal Statistical Society B 44:139–160. <https://doi.org/10.1111/j.2517-6161.1982.tb01195.x>
- Friedman J, Alm EJ. 2012. Inferring correlation networks from genomic survey data. PLoS Computational Biology 8:e1002687. <https://doi.org/10.1371/journal.pcbi.1002687>
- Lovell D, Pawlowsky-Glahn V, Egozcue JJ, Marguerat S, Bähler J. 2015. Proportionality: a valid alternative to correlation for relative data. PLoS Computational Biology 11:e1004075. <https://doi.org/10.1371/journal.pcbi.1004075>
- Erb I, Notredame C. 2016. How should we measure proportionality on relative gene expression data? Theory in Biosciences 135:21–36. <https://doi.org/10.1007/s12064-015-0220-8>
- Quinn TP, Richardson MF, Lovell D, Crowley TM. 2017. propr: an R-package for identifying proportionally abundant features using compositional data analysis. Scientific Reports 7:16252. <https://doi.org/10.1038/s41598-017-16520-0>
- Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ. 2017. Microbiome datasets are compositional: and this is not optional. Frontiers in Microbiology 8:2224. <https://doi.org/10.3389/fmicb.2017.02224>
- Vandeputte D, Kathagen G, D'hoe K, et al. 2017. Quantitative microbiome profiling links gut community variation to microbial load. Nature 551:507–511. <https://doi.org/10.1038/nature24460>
- Franzosa EA, Sirota-Madi A, Avila-Pacheco J, et al. 2019. Gut microbiome structure and metabolic activity in inflammatory bowel disease. Nature Microbiology 4:293–305. <https://doi.org/10.1038/s41564-018-0306-4>
- Muller E, Algavi YM, Borenstein E. 2022. The gut microbiome-metabolome dataset collection: a curated resource for integrative meta-analysis. npj Biofilms and Microbiomes 8:79. <https://doi.org/10.1038/s41522-022-00345-5> (data: <https://github.com/borenstein-lab/microbiome-metabolome-curated-data>)
