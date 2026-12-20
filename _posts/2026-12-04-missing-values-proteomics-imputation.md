---
lng_pair: id_missing_values_proteomics_imputation
title: "Missing values in proteomics are not random, and your imputation method decides your result"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "proteomics", "metabolomics", "missing values", "imputation", "r"]
img: ":missing-values-proteomics-imputation/fc-scatter-1.png"
date: 2026-12-04 09:00:00 -0600
meta_modify_date: 2026-12-04 09:00:00 -0600
meta_description: "A simulation with known truth showing how missing-not-at-random values in proteomics bias fold changes, and which imputation methods make it worse."
---

### Introduction

<!-- outline-start -->In label-free proteomics and untargeted metabolomics, 10–50% of the values in a data matrix are often missing. Most of them are missing because the molecule was too low to be detected, not by chance, yet the usual fixes (fill with the mean, a nearest-neighbour average, or zero) assume the opposite.<!-- outline-end --> The choice looks like a pre-processing detail, but it changes the fold changes, the p-values and the list of "significant" proteins.

> If a protein is missing in four of six treated samples, is it absent, low, or just unlucky? And does it matter what number we put in the gap?

In this post we simulate a proteomics experiment where we know every true value, delete values in two different ways, fill the gaps with seven common approaches, and score each one against the truth. Then we check the conclusions on a real spike-in experiment where the truly changed proteins are known.

### Background

Statisticians describe three ways data can go missing (Rubin's classes):

- **MCAR**, missing completely at random: the chance of being missing has nothing to do with the value. A failed injection or a peptide that was not picked for fragmentation by chance.
- **MAR**, missing at random: the chance depends on other things we have measured (the batch, the run), but not on the missing value itself.
- **MNAR**, missing not at random: the chance depends on the value we did not see. In mass spectrometry this is the **detection limit**: low-abundance molecules fall below the noise and are not reported.

A simple model of MNAR is soft left-censoring. For a log2 intensity $$x$$, a detection threshold $$c$$ and a softness $$s$$:

$$
P(\text{missing} \mid x) = \Phi\left(\frac{c - x}{s}\right)
$$

where $$\Phi$$ is the standard normal cumulative distribution function. Values far below $$c$$ are almost always missing, values far above it almost never.

#### Intuitive explanation of why the observed mean is too high

If we only see the values above the detection limit, their average is pulled upwards. For a hard threshold $$c$$ and $$X \sim N(\mu, \sigma^2)$$, the mean of what we observe is the mean of a truncated normal:

$$
E[X \mid X > c] = \mu + \sigma \frac{\phi(a)}{1 - \Phi(a)}, \qquad a = \frac{c - \mu}{\sigma}
$$

with $$\phi$$ the standard normal density. The extra term is always positive, and it grows as more of the distribution falls below $$c$$. Lets check the formula against a simulation for a protein with true mean 22, standard deviation 1 and a detection limit of 21.5.

``` r
set.seed(1)
mu <- 22; sigma <- 1; c0 <- 21.5
x <- rnorm(1e6, mu, sigma)
a <- (c0 - mu) / sigma
by_formula <- mu + sigma * dnorm(a) / (1 - pnorm(a))
by_simulation <- mean(x[x > c0])
c(fraction_missing = mean(x <= c0), by_formula = by_formula, by_simulation = by_simulation)
```

    ## fraction_missing       by_formula    by_simulation 
    ##         0.308636        22.509160        22.509624

About 31% of the values are missing and the observed mean is 22.51, not 22. Now imagine the same protein in two groups, where group B is lower. Group B loses more values, so its observed mean is pushed up more, and the difference between the groups shrinks. Whatever we fill the gaps with either fixes this or makes it worse.

### Simulating a proteomics experiment where we know every value

The setup:

- 2,000 proteins, two groups (A and B) of 6 samples each, values on the log2 scale.
- Protein abundance varies over a wide range (mean 25, sd 2), as it does in real data, and each protein has its own within-group standard deviation (0.2 to 0.6).
- 10% of the proteins (200) are truly different between the groups, by a log2 fold change of +1 or −1 (two-fold). The rest are not different at all.

{% capture text-capture %}

``` r
set.seed(2026)
p <- 2000; n_per <- 6
group <- factor(rep(c("A", "B"), each = n_per))
design <- model.matrix(~ group)

mu_p   <- rnorm(p, mean = 25, sd = 2)       # protein abundance (log2)
sd_p   <- runif(p, 0.2, 0.6)                # within-group sd
is_de  <- seq_len(p) %in% sample(p, 200)    # truly different proteins
lfc    <- ifelse(is_de, sample(c(-1, 1), p, replace = TRUE), 0)

truth <- sapply(seq_along(group), function(j)
  mu_p + lfc * (group[j] == "B") + rnorm(p, 0, sd_p))
dimnames(truth) <- list(paste0("prot", seq_len(p)), paste0(group, rep(1:n_per, 2)))
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-simulate" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
dim(truth)
```

    ## [1] 2000   12

``` r
round(truth[1:4, c(1:3, 7:9)], 2)
```

    ##          A1    A2    A3    B1    B2    B3
    ## prot1 26.18 25.89 26.01 25.95 25.82 26.15
    ## prot2 23.02 22.83 23.41 22.95 23.37 22.85
    ## prot3 25.65 25.60 25.26 25.37 25.07 24.70
    ## prot4 25.01 25.38 24.82 24.70 24.37 24.83

``` r
table(true_log2FC = lfc)
```

    ## true_log2FC
    ##   -1    0    1 
    ##   90 1800  110

#### Two ways to lose values

We remove 25% of the values twice (typical for label-free proteomics at the protein level; peptide-level data are often worse): once completely at random (MCAR), and once by soft left-censoring (MNAR), where the threshold $$c$$ is found so that 25% of the values fall below it on average.

``` r
mcar_mask <- function(x, frac) matrix(runif(length(x)) < frac, nrow(x))
mnar_mask <- function(x, frac, s = 0.5) {
  # find the detection threshold that removes `frac` of the values
  c0 <- uniroot(function(c) mean(pnorm((c - x) / s)) - frac, range(x))$root
  matrix(runif(length(x)) < pnorm((c0 - x) / s), nrow(x))
}
frac <- 0.25
set.seed(7)
miss <- list(MCAR = mcar_mask(truth, frac), MNAR = mnar_mask(truth, frac))
X <- lapply(miss, function(m) { y <- truth; y[m] <- NA; y })
sapply(miss, function(m) c(pct_missing = 100 * mean(m),
                           proteins_with_any_missing = sum(rowSums(m) > 0)))
```

    ##                                 MCAR     MNAR
    ## pct_missing                 24.72917  24.9375
    ## proteins_with_any_missing 1937.00000 883.0000

Both matrices have the same amount of missing data. The difference is which values are gone. Because we kept the full matrix, we can look at the true values of the missing entries.

``` r
sapply(miss, function(m) round(c(mean_true_value_of_missing = mean(truth[m]),
                                 mean_true_value_of_observed = mean(truth[!m])), 2))
```

    ##                              MCAR  MNAR
    ## mean_true_value_of_missing  24.99 22.54
    ## mean_true_value_of_observed 25.01 25.83

Under MCAR the missing values look like the observed ones. Under MNAR they are about 3.3 log2 units (10-fold) lower.

### How to tell which one you have

In real data we never see the missing values, so we need a diagnostic that uses only what was observed. The simplest one is to plot, for each protein, the fraction of missing values against its mean observed intensity (fig 1).

![fig 1: fraction of missing values per protein against its mean observed log2 intensity](:missing-values-proteomics-imputation/diagnostic-1.png)

*fig 1: fraction of missing values per protein against its mean observed log2 intensity*

Under MCAR the line is flat. Under MNAR, proteins with low observed intensity are missing far more often. Real proteomics and metabolomics data almost always look like the right-hand panel, usually with some random missingness mixed in. Lets put a number on it with the correlation between the two.

``` r
sapply(X, function(x) {
  keep <- rowSums(!is.na(x)) > 0
  round(cor(rowMeans(x[keep, ], na.rm = TRUE), rowMeans(is.na(x[keep, ])),
            method = "spearman"), 2)
})
```

    ##  MCAR  MNAR 
    ## -0.01 -0.84

### Seven ways to fill the gaps

These are the approaches I see most often in pipelines and papers:

| Method | What goes in the gap | Assumes |
|------------------------|------------------------|------------------------|
| none | nothing; limma uses the observed values only | MCAR |
| zero | 0 on the log2 scale (what `log2(x + 1)` gives for a raw 0) | the molecule is absent |
| half-minimum | the protein's minimum minus 1 (half the minimum on the raw scale) | MNAR, just below the lowest seen |
| protein mean | the protein's mean over all samples | MCAR |
| kNN | the average of the 10 most similar proteins in that sample (`impute::impute.knn`) | MCAR / MAR |
| MinProb | a random draw around the sample's 1% quantile | MNAR |
| QRILC | a random draw from the lower tail of a normal fitted to the sample | MNAR |

MinProb and QRILC come from the `imputeLCMD` package (Lazar et al. 2016). Here I write both by hand, following the package's logic, which also shows that there is no magic in them.

#### MinProb by hand

For each sample, take a low quantile of the observed values (1%) as the centre, and use the median standard deviation of the well-measured proteins as the spread. Every missing value in that sample gets a random draw from that normal distribution.

``` r
impute_minprob <- function(x, q = 0.01, tune_sigma = 1) {
  centre <- apply(x, 2, quantile, probs = q, na.rm = TRUE)
  well_measured <- rowMeans(!is.na(x)) > 0.5
  spread <- median(apply(x[well_measured, ], 1, sd, na.rm = TRUE)) * tune_sigma
  for (j in seq_len(ncol(x))) {
    m <- is.na(x[, j])
    x[m, j] <- rnorm(sum(m), centre[j], spread)
  }
  x
}
```

#### QRILC by hand

QRILC assumes each sample is normally distributed and that the missing values are its lowest part. If a fraction $$\pi$$ of a sample is missing, the observed value at quantile $$q$$ of the observed data sits at quantile $$\pi + q(1 - \pi)$$ of the full distribution. Regressing the observed quantiles on the matching standard normal quantiles gives the mean (intercept) and standard deviation (slope) of the full distribution, and the missing values are drawn from its tail below quantile $$\pi$$.

``` r
impute_qrilc <- function(x, upper = 0.99) {
  for (j in seq_len(ncol(x))) {
    m <- is.na(x[, j]); pi_miss <- mean(m)
    if (pi_miss == 0) next
    probs <- seq(0, upper, length.out = 500)
    fit <- lm(quantile(x[!m, j], probs) ~ qnorm(pi_miss + probs * (1 - pi_miss)))
    mu_hat <- coef(fit)[1]; sd_hat <- coef(fit)[2]
    # inverse-CDF draw from the normal truncated above at its pi_miss quantile
    x[m, j] <- qnorm(runif(sum(m), 0, pi_miss), mu_hat, sd_hat)
  }
  x
}
```

Lets see what the fitted distribution looks like for the first sample under MNAR, compared with the true values of that sample (which we know, and QRILC does not).

``` r
x1 <- X$MNAR[, 1]; pi_miss <- mean(is.na(x1)); probs <- seq(0, 0.99, length.out = 500)
fit <- lm(quantile(x1, probs, na.rm = TRUE) ~ qnorm(pi_miss + probs * (1 - pi_miss)))
round(c(pi_missing = pi_miss, mean_fitted = unname(coef(fit)[1]), mean_true = mean(truth[, 1]),
        sd_fitted = unname(coef(fit)[2]), sd_true = sd(truth[, 1])), 3)
```

    ##  pi_missing mean_fitted   mean_true   sd_fitted     sd_true 
    ##       0.250      24.941      25.000       2.080       2.010

The regression recovers the mean and spread of the whole sample from the observed part only.

#### kNN: checking one value by hand

`impute.knn` finds, for a protein with a missing value, the $$k$$ proteins closest to it and averages their values in the missing sample. The details matter, so lets do one by hand and compare:

- candidate neighbours are the proteins with at most half their values missing (`rowmax = 0.5`);
- the distance is the mean squared difference over the samples where both proteins are observed;
- the $$k$$ nearest are picked *without* requiring them to be observed in the missing sample, and the imputed value is the average of those of the $$k$$ that are.

`maxp = nrow(x)` stops the function from first splitting large data into clusters.

``` r
x <- X$MNAR
i <- which(rowSums(is.na(x)) == 1)[1]          # a protein with one missing value
j <- which(is.na(x[i, ]))                       # the missing sample
cand <- setdiff(which(rowMeans(is.na(x)) <= 0.5), i)
d <- apply(x[cand, ], 1, function(r) {
  both <- !is.na(r) & !is.na(x[i, ]); mean((r[both] - x[i, both])^2)
})
nearest <- cand[order(d)[1:10]]
x[nearest, j]                                   # some neighbours are missing here too
```

    ##  prot653 prot1728 prot1112 prot1036  prot881  prot567 prot1910 prot1718 
    ## 25.07837 24.56663 24.87454 25.27810 25.23374 26.06220 25.67209 25.50141 
    ## prot1839  prot980 
    ##       NA 25.28477

``` r
by_hand <- mean(x[nearest, j], na.rm = TRUE)
built_in <- impute::impute.knn(x, k = 10, maxp = nrow(x))$data[i, j]
c(by_hand = by_hand, built_in = built_in, true_value = truth[i, j])
```

    ##    by_hand   built_in true_value 
    ##   25.28354   25.28354   23.40654

``` r
all.equal(by_hand, built_in)
```

    ## [1] TRUE

Same number. Note that kNN fills the gap with values from proteins that *look like* this one in the other samples, so it never goes below what similar proteins show in that sample. That is the right idea for random gaps and the wrong idea for values that are missing because they were low.

### Filling the gaps and scoring against the truth

First a common filter: keep proteins observed in at least 3 of 6 samples in at least one group. Then every method fills the same matrix, and limma tests group B against group A. Because we know the truth, we can score:

- **RMSE**: how far the imputed values are from the true values that were deleted (log2 units).
- **sensitivity**: the share of truly different proteins found at an adjusted p-value below 0.05, and
  **sens\_miss**, the same for the truly different proteins that have at least one missing value.
- **FDR**: the share of "significant" proteins that are not truly different.
- **FC**: for truly different proteins with at least one missing value, the estimated fold change in the direction of the true one (the truth is 1).

{% capture text-capture %}

``` r
methods <- list(
  "none"          = function(x) x,
  "zero"          = function(x) { x[is.na(x)] <- 0; x },
  "half-minimum"  = function(x) { m <- apply(x, 1, min, na.rm = TRUE) - 1
                                   x[is.na(x)] <- m[row(x)[is.na(x)]]; x },
  "protein mean"  = function(x) { m <- rowMeans(x, na.rm = TRUE)
                                   x[is.na(x)] <- m[row(x)[is.na(x)]]; x },
  "kNN"           = function(x) impute::impute.knn(x, k = 10, maxp = nrow(x))$data,
  "MinProb"       = impute_minprob,
  "QRILC"         = impute_qrilc
)

keep_filter <- function(x) {
  obs <- !is.na(x)
  rowSums(obs[, group == "A"]) >= 3 | rowSums(obs[, group == "B"]) >= 3
}

evaluate <- function(x_imp, x_na) {
  fit <- eBayes(lmFit(x_imp, design))
  tt  <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  de  <- is_de[match(rownames(x_na), rownames(truth))]
  tl  <- lfc[match(rownames(x_na), rownames(truth))]
  m   <- is.na(x_na)
  sig <- !is.na(tt$adj.P.Val) & tt$adj.P.Val < 0.05
  with_missing <- rowSums(m) > 0
  c(RMSE = if (any(m)) sqrt(mean((x_imp[m] - truth[rownames(x_na), ][m])^2)) else NA,
    sensitivity = mean(sig[de]),
    sens_miss = mean(sig[de & with_missing]),
    FDR = sum(sig & !de) / max(1, sum(sig)),
    n_significant = sum(sig),
    FC = mean((tt$logFC * sign(tl))[de & with_missing], na.rm = TRUE))
}

run_all <- function(x_na) {
  x_na <- x_na[keep_filter(x_na), ]
  t(sapply(methods, function(f) evaluate(f(x_na), x_na)))
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-evaluate" button-text="See code for details" toggle-text=text-capture footer="done!" %}

How many proteins survive the filter, and how many of the truly different ones have a missing value?

``` r
sapply(X, function(x) {
  k <- keep_filter(x)
  c(kept = sum(k), de_kept = sum(is_de[k]),
    de_kept_with_missing = sum(is_de[k] & rowSums(is.na(x[k, ])) > 0))
})
```

    ##                      MCAR MNAR
    ## kept                 2000 1624
    ## de_kept               200  177
    ## de_kept_with_missing  195   67

#### Results when values are missing at random (MCAR)

``` r
set.seed(11)
res_mcar <- run_all(X$MCAR)
round(res_mcar[, -5], 3)   # column 5, the number of significant proteins, is used in the text
```

    ##                RMSE sensitivity sens_miss   FDR    FC
    ## none             NA       0.600     0.600 0.040 0.983
    ## zero         25.070       0.000     0.000 0.000 0.774
    ## half-minimum  1.701       0.015     0.015 0.000 0.723
    ## protein mean  0.478       0.270     0.262 0.053 0.704
    ## kNN           0.598       0.540     0.538 0.044 0.748
    ## MinProb       5.134       0.000     0.000 0.000 0.734
    ## QRILC         5.248       0.000     0.000 0.000 0.741

#### Results when values are missing because they are low (MNAR)

``` r
set.seed(11)
res_mnar <- run_all(X$MNAR)
round(res_mnar[, -5], 3)
```

    ##                RMSE sensitivity sens_miss   FDR    FC
    ## none             NA       0.689     0.478 0.024 0.851
    ## zero         23.497       0.424     0.075 0.051 9.238
    ## half-minimum  1.064       0.701     0.612 0.039 1.167
    ## protein mean  0.711       0.593     0.284 0.028 0.555
    ## kNN           1.705       0.689     0.507 0.054 0.466
    ## MinProb       0.631       0.706     0.582 0.031 0.906
    ## QRILC         1.351       0.537     0.313 0.010 1.250

Start with the MCAR table. When values are missing by chance, doing nothing is the best option: limma on the observed values finds 60% of the true differences with an FDR of 4%, and kNN is close behind (54%). The protein mean finds only 27%. It puts the average of *both* groups into every gap, which pulls the two group means towards each other (FC 0.70). The four methods built for low values are a disaster here: zero, MinProb and QRILC find nothing at all, and half-minimum finds 3 proteins. They put very low values into random places, which inflates the within-group variance so much that no test reaches significance.

The MNAR table tells a different story. Look at `sens_miss`, the true differences that had at least one missing value. Doing nothing finds 48% of them, because a protein whose low group is mostly missing has too few values left to test. MinProb finds 58% with an FDR of 3% and fold changes close to the truth (0.91). The protein mean and kNN shrink the fold changes to 0.56 and 0.47: they fill the gaps of the low group with values that are too high, which is the bias from the background section made bigger. Half-minimum and QRILC go the other way and overshoot (1.17 and 1.25), because the values they put in are lower than the truth. Zero imputation is in a class of its own, with an average fold change of 9.24 for a true value of 1.

Fig 2 shows the same thing protein by protein. With kNN, many proteins with a true fold change of −1 or +1 are estimated near 0, and a few even change sign.

![fig 2: estimated against true log2 fold change for proteins with at least one missing value (MNAR). Dashed lines mark the true values; zero imputation is left out because its estimates are far off this scale.](:missing-values-proteomics-imputation/fc-scatter-1.png)

*fig 2: estimated against true log2 fold change for proteins with at least one missing value (MNAR). Dashed lines mark the true values; zero imputation is left out because its estimates are far off this scale.*

#### A hidden default in kNN

kNN has one more problem that is easy to miss. `impute.knn` only uses neighbours for proteins with at most half their values missing (`rowmax = 0.5`). Every other protein gets a warning, "rows with more than 50 % entries missing; mean imputation used for these rows", and that mean is the mean of the *sample* (the column), not of the protein. Under MNAR the proteins with most values missing are exactly the low-abundance ones, so they are filled with a typical, much higher intensity.

``` r
x <- X$MNAR[keep_filter(X$MNAR), ]
mostly_missing <- rowMeans(is.na(x)) > 0.5
sum(mostly_missing)
```

    ## [1] 85

``` r
k <- suppressWarnings(impute::impute.knn(x, k = 10, maxp = nrow(x))$data)
r <- which(mostly_missing)[1]; j <- which(is.na(x[r, ]))[1:4]
round(rbind(kNN_imputed = k[r, j],
            sample_mean = colMeans(x[!mostly_missing, ], na.rm = TRUE)[j],
            protein_observed_mean = mean(x[r, ], na.rm = TRUE),
            true_value = truth[rownames(x)[r], j]), 2)
```

    ##                          A1    A3    A5    A6
    ## kNN_imputed           25.90 25.92 25.89 25.89
    ## sample_mean           25.92 25.92 25.89 25.89
    ## protein_observed_mean 23.63 23.63 23.63 23.63
    ## true_value            23.30 23.41 23.61 23.96

This protein was observed at 23.63 on average, but kNN filled its gaps with values around 25.90, 2.3 log2 units above the truth. Under MNAR this is not a rare case: 85 of the 1624 proteins that passed the filter were handled this way. Read the warnings, and set `rowmax` on purpose.

### Is it just this one simulation?

One simulated dataset could be lucky. Lets repeat the whole thing 20 times (new data, new missing values each time) and average.

{% capture text-capture %}

``` r
one_run <- function(seed) {
  set.seed(seed)
  tr <- sapply(seq_along(group), function(j)
    mu_p + lfc * (group[j] == "B") + rnorm(p, 0, sd_p))
  dimnames(tr) <- dimnames(truth)
  truth <<- tr  # evaluate() compares with the current truth
  out <- lapply(list(MCAR = mcar_mask(tr, frac), MNAR = mnar_mask(tr, frac)), function(m) {
    y <- tr; y[m] <- NA; run_all(y)
  })
  out
}
truth_saved <- truth
reps <- lapply(1:20, function(s) one_run(1000 + s))
truth <- truth_saved
avg <- function(mech) Reduce(`+`, lapply(reps, `[[`, mech)) / length(reps)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-replicates" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
round(avg("MNAR")[, c("RMSE", "sensitivity", "sens_miss", "FDR", "FC")], 3)
```

    ##                RMSE sensitivity sens_miss   FDR     FC
    ## none             NA       0.686     0.393 0.054  0.844
    ## zero         23.493       0.470     0.073 0.041 10.125
    ## half-minimum  1.081       0.710     0.550 0.048  1.194
    ## protein mean  0.713       0.622     0.260 0.050  0.509
    ## kNN           1.640       0.676     0.410 0.068  0.373
    ## MinProb       0.648       0.735     0.559 0.049  0.890
    ## QRILC         1.374       0.648     0.423 0.038  1.267

``` r
round(avg("MCAR")[, c("sensitivity", "FDR")], 3)
```

    ##              sensitivity   FDR
    ## none               0.631 0.040
    ## zero               0.000 0.250
    ## half-minimum       0.022 0.091
    ## protein mean       0.347 0.018
    ## kNN                0.544 0.060
    ## MinProb            0.001 0.200
    ## QRILC              0.000 0.100

Over 20 runs the picture holds. Under MNAR, MinProb and half-minimum find the most true differences among the proteins with missing values (56% and 55%, against 39% for doing nothing), but only MinProb gets the fold changes about right (0.89 against 1.19). kNN shrinks the fold changes the most (0.37) and has the highest FDR (7%). Under MCAR, the left-censored methods lose almost all power every time (MinProb 0% against 63% for doing nothing).

One caveat: this simulation removed values exactly the way MinProb assumes (a soft detection limit), so its result here is a best case. Real data are messier.

### Does it hold on real data?

Simulations are only as good as their assumptions, so lets finish with a real experiment where the answer is still known: the **CPTAC study 6** spike-in benchmark. A mix of 48 human proteins (the UPS1 standard) was spiked into a constant yeast background at two concentrations, 0.25 fmol/µl (condition A) and 0.74 fmol/µl (condition B), and measured in three replicates each. Every UPS1 peptide should be higher in B by $$\log_2(0.74/0.25) =$$ 1.57, and every yeast peptide should not change. We use the MaxQuant `peptides.txt` of one lab (lab 3), shared by the statOmics group for their proteomics course.

``` r
f <- "data/cptac_lab3_peptides.txt"
if (!file.exists(f)) download.file(
  "https://raw.githubusercontent.com/statOmics/PDA22GTPB/data/quantification/cptacAvsB_lab3/peptides.txt", f)
pep <- read.delim(f, check.names = FALSE)
pep <- pep[pep$Reverse != "+" & pep[["Potential contaminant"]] != "+", ]
y <- as.matrix(pep[, grep("^Intensity 6", names(pep))])
colnames(y) <- sub("Intensity 6", "", colnames(y))
y[y == 0] <- NA                                   # MaxQuant writes 0 for "not quantified"
y <- log2(y)
keep_any <- rowSums(!is.na(y)) > 0
y <- y[keep_any, ]; pep <- pep[keep_any, ]
is_ups <- grepl("ups", pep[["Leading razor protein"]], ignore.case = TRUE)
dim(y)
```

    ## [1] 8343    6

``` r
table(UPS = is_ups)
```

    ## UPS
    ## FALSE  TRUE 
    ##  8120   223

``` r
round(100 * mean(is.na(y)), 1)
```

    ## [1] 25

Close to half of the values are missing. Before anything else, the same diagnostic as fig 1, now on real data (fig 3).

![fig 3: CPTAC spike-in peptides, fraction missing against mean observed log2 intensity](:missing-values-proteomics-imputation/cptac-diagnostic-1.png)

*fig 3: CPTAC spike-in peptides, fraction missing against mean observed log2 intensity*

``` r
rho_real <- cor(rowMeans(y, na.rm = TRUE), rowMeans(is.na(y)), method = "spearman")
round(rho_real, 2)
```

    ## [1] -0.43

``` r
missing_by_group <- sapply(c("A", "B"), function(g) rowSums(is.na(y[, startsWith(colnames(y), g)])))
mm <- apply(missing_by_group, 2, tapply, ifelse(is_ups, "UPS1", "yeast"), mean)
round(mm, 2)   # mean number of missing values out of 3
```

    ##          A    B
    ## UPS1  2.22 0.91
    ## yeast 0.71 0.75

The correlation is -0.43, weaker than in the MNAR simulation but clearly negative: missing values are more common at low intensity, yet they turn up at every intensity (fig 3). Real data are a mix of both mechanisms. The spiked peptides show the MNAR part directly. They are missing in 2.22 of 3 samples on average in condition A, where less was spiked, against 0.91 in B. Yeast peptides, which are the same in both conditions, are missing equally often in both (0.71 and 0.75).

Now the same pipeline as before: align the sample medians, keep peptides seen in at least 2 of 3 samples of at least one condition, impute with each method, and test B against A with limma. Each peptide is tested on its own, to keep the focus on imputation (summarising peptides to proteins is a separate step with its own choices).

``` r
med <- apply(y, 2, median, na.rm = TRUE)
y_n <- sweep(y, 2, med - median(med))   # align sample medians, keep the log2 scale (so 0 still means "absent")
cond <- factor(substr(colnames(y_n), 1, 1))
design_c <- model.matrix(~ cond)
keep_c <- rowSums(!is.na(y_n[, cond == "A"])) >= 2 | rowSums(!is.na(y_n[, cond == "B"])) >= 2
y_c <- y_n[keep_c, ]; ups_c <- is_ups[keep_c]
true_lfc <- log2(0.74 / 0.25)

auc <- function(score, pos) {        # chance a spiked peptide outranks a yeast one
  r <- rank(score); n1 <- sum(pos); n0 <- sum(!pos)
  (sum(r[pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
evaluate_cptac <- function(x_imp) {
  tt  <- topTable(eBayes(lmFit(x_imp, design_c)), coef = 2, number = Inf, sort.by = "none")
  sig <- !is.na(tt$adj.P.Val) & tt$adj.P.Val < 0.05
  wm  <- rowSums(is.na(y_c)) > 0
  t_stat <- ifelse(is.na(tt$t), 0, tt$t)   # untestable peptides count as "no evidence"
  c(AUC = auc(t_stat, ups_c), sensitivity = mean(sig[ups_c]), sens_miss = mean(sig[ups_c & wm]),
    FDR = sum(sig & !ups_c) / max(1, sum(sig)), n_significant = sum(sig),
    FC = mean(tt$logFC[ups_c & wm], na.rm = TRUE) / true_lfc)
}
c(peptides = nrow(y_c), UPS = sum(ups_c), UPS_with_missing = sum(ups_c & rowSums(is.na(y_c)) > 0))
```

    ##         peptides              UPS UPS_with_missing 
    ##             6845              147              125

``` r
set.seed(11)
res_cptac <- t(sapply(methods, function(f) evaluate_cptac(f(y_c))))
round(res_cptac[, -5], 3)
```

    ##                AUC sensitivity sens_miss   FDR    FC
    ## none         0.761       0.054     0.000 0.111 0.825
    ## zero         0.930       0.320     0.312 0.466 6.828
    ## half-minimum 0.956       0.000     0.000 0.000 0.857
    ## protein mean 0.758       0.054     0.000 0.000 0.251
    ## kNN          0.646       0.000     0.000 0.000 0.081
    ## MinProb      0.938       0.075     0.072 0.593 1.052
    ## QRILC        0.935       0.000     0.000 1.000 1.479

`AUC` is the chance that a randomly chosen spiked peptide gets a higher (moderated) t statistic than a randomly chosen yeast peptide: 0.5 is a coin flip, 1 is perfect, and it does not depend on a significance cut-off. `FC` is again the estimated fold change of the spiked peptides with missing values divided by the true one, so 1 is perfect.

With only 3 samples per condition and each peptide tested on its own, power is low, so look at `AUC` and `FC` first. The methods that assume low values (zero, half-minimum, MinProb, QRILC) rank the spiked peptides best (AUC 0.93 to 0.96). kNN ranks them worst (0.65), below doing nothing (0.76), and shrinks their fold change to 8% of the truth. That is the hidden default again: 211 peptides here have more than half their values missing and get the sample mean. The protein mean shrinks the fold change to 25%. MinProb gets it almost exactly right (1.05), QRILC overshoots (1.48) and zero is far off (6.83).

The cut-off columns are less flattering for everyone. Doing nothing finds 5% of the spiked peptides and none of those with missing values. MinProb finds 7%, but 59% of its calls are yeast peptides, and QRILC calls only 2 peptides, all of them yeast. Zero finds the most (32%) only because it turns every gap into an enormous difference, and 47% of its calls are false.

#### Mixed imputation

If a dataset has both kinds of gaps, we can treat them differently. A simple rule: a peptide missing in at least 2 of the 3 samples of one condition looks left-censored and gets MinProb; every other peptide has a few scattered gaps and gets kNN (which then never needs its 50% fallback, because these peptides have at most 2 of 6 values missing).

``` r
impute_mixed <- function(x) {
  censored <- rowSums(is.na(x[, cond == "A"])) >= 2 | rowSums(is.na(x[, cond == "B"])) >= 2
  out <- x
  out[censored, ]  <- impute_minprob(x)[censored, ]
  out[!censored, ] <- impute::impute.knn(x, k = 10, maxp = nrow(x))$data[!censored, ]
  out
}
table(censored = rowSums(is.na(y_c[, cond == "A"])) >= 2 | rowSums(is.na(y_c[, cond == "B"])) >= 2)
```

    ## censored
    ## FALSE  TRUE 
    ##  5608  1237

``` r
set.seed(11)
round(rbind(res_cptac[c("none", "kNN", "MinProb"), -5],
            mixed = evaluate_cptac(impute_mixed(y_c))[-5]), 3)
```

    ##           AUC sensitivity sens_miss   FDR    FC
    ## none    0.761       0.054     0.000 0.111 0.825
    ## kNN     0.646       0.000     0.000 0.000 0.081
    ## MinProb 0.938       0.075     0.072 0.593 1.052
    ## mixed   0.937       0.177     0.136 0.422 0.969

Mixed imputation keeps MinProb's ranking (AUC 0.93) and its accurate fold changes, and at the 5% cut-off it finds more spiked peptides than any method except zero. But its FDR is still high. Where do the false calls come from?

``` r
set.seed(11)
tt_mixed <- topTable(eBayes(lmFit(impute_mixed(y_c), design_c)), coef = 2, number = Inf, sort.by = "none")
fp <- tt_mixed$adj.P.Val < 0.05 & !ups_c
table(missing_in_A = rowSums(is.na(y_c[fp, cond == "A"])),
      missing_in_B = rowSums(is.na(y_c[fp, cond == "B"])))
```

    ##             missing_in_B
    ## missing_in_A  0  3
    ##            0  0  8
    ##            3 11  0

``` r
round(range(tt_mixed$logFC[fp]), 1)
```

    ## [1] -4.5  7.5

Every false call is a yeast peptide that was seen in all three samples of one condition and in none of the other. That happens by chance in data-dependent acquisition, where the instrument picks peptides for fragmentation partly at random. Imputed low values turn such a peptide into an on/off difference of several log2 units, and limma treats the imputed numbers as if they had been measured. This is the deeper problem with any imputation: the p-values do not know which values were made up. Models that use the missingness as information, rather than filling it in, such as proDA, are built for exactly this.

### Conclusion

In proteomics and metabolomics, most missing values are missing because they are low, and the imputation method is an assumption about *why* they are missing, not a cleaning step. Methods that assume random gaps (protein mean, kNN) shrink real differences when the gaps come from the detection limit, and kNN quietly falls back to the sample mean for proteins that are mostly missing. Methods that assume left-censoring (MinProb, QRILC, half-minimum) do well when that is true, but destroy power when the gaps are random. The CPTAC spike-in data, which have both kinds of gaps, agree: the left-censored methods ranked the truly changed peptides best, kNN ranked them worst and almost erased their fold changes, and the methods that found more than doing nothing paid for it with false discovery rates above 40%, because limma treats imputed values as measured ones. So look before you impute: plot missingness against intensity (fig 1). Real data are usually a mix, which is why mixed imputation (a neighbour method for proteins with a few scattered gaps, a left-censored method for proteins missing mostly in one group) and models that treat missingness as information, such as proDA, are worth trying. Whatever you choose, run the analysis with a second method and see which results survive.

| What fig 1 shows | Reasonable choices | Avoid |
|------------------------|------------------------|------------------------|
| flat line (MCAR) | no imputation, kNN | zero, half-minimum, MinProb, QRILC |
| missingness falls with intensity (MNAR) | MinProb; QRILC or half-minimum (fold changes too large) | protein mean, kNN (and its &gt;50% fallback), zero |
| a mix of both | mixed imputation or a model (proDA), compared with a second method | one method chosen out of habit |

### References:

- Rubin DB. 1976. Inference and missing data. Biometrika 63:581–592. <https://doi.org/10.1093/biomet/63.3.581>
- Lazar C, Gatto L, Ferro M, Bruley C, Burger T. 2016. Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. Journal of Proteome Research 15:1116–1125. <https://doi.org/10.1021/acs.jproteome.5b00981>
- Wei R, Wang J, Su M, Jia E, Chen S, Chen T, Ni Y. 2018. Missing value imputation approach for mass spectrometry-based metabolomics data. Scientific Reports 8:663. <https://doi.org/10.1038/s41598-017-19120-0>
- Troyanskaya O, Cantor M, Sherlock G, et al. 2001. Missing value estimation methods for DNA microarrays. Bioinformatics 17:520–525. <https://doi.org/10.1093/bioinformatics/17.6.520>
- Paulovich AG, Billheimer D, Ham AJ, et al. 2010. Interlaboratory study characterizing a yeast performance standard for benchmarking LC-MS platform performance. Molecular & Cellular Proteomics 9:242–254. <https://doi.org/10.1074/mcp.M900222-MCP200> (CPTAC study 6; data file from the statOmics course repository <https://github.com/statOmics/PDA22GTPB>)
- Ahlmann-Eltze C, Anders S. 2020. proDA: probabilistic dropout analysis for identifying differentially abundant proteins in label-free mass spectrometry. bioRxiv. <https://doi.org/10.1101/661496>
- Ritchie ME, Phipson B, Wu D, et al. 2015. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47. <https://doi.org/10.1093/nar/gkv007>
