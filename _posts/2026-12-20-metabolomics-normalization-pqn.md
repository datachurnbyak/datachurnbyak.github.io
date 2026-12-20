---
lng_pair: id_metabolomics_normalization_pqn
title: "Normalizing metabolomics: total-ion, PQN or internal standards, judged on known dilutions"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "metabolomics", "normalization", "pqn", "urine", "r"]
img: ":metabolomics-normalization-pqn/sim-fc-1.png"
date: 2026-12-20 09:17:00 -0600
meta_modify_date: 2026-12-20 09:17:00 -0600
meta_description: "Total-ion normalization invents changes when a few abundant metabolites truly change. PQN by hand, against median, internal standard and creatinine, scored on known dilutions."
---

### Introduction

<!-- outline-start -->Two urine samples from the same person can differ five-fold in concentration because one was collected after a litre of water. Every metabolite in the dilute sample is lower, and none of that is biology. Normalization tries to estimate this dilution factor for each sample and divide it out; the default in many tools is to divide by the total signal, and that default breaks as soon as a few abundant metabolites truly change.<!-- outline-end --> The same problem appears in plasma, tissue extracts and cell pellets, where the sample-wise factor comes from how much material went into the tube and how much reached the detector, rather than from water intake.

> If citrate doubles in one group, does dividing by the total make every other metabolite look lower? Is one internal standard enough? What does PQN actually compute?

We will simulate a metabolome where we know each sample's dilution factor and which metabolites really change, and score four normalizations against that truth: total signal, median, a single internal standard and probabilistic quotient normalization (PQN, Dieterle et al. 2006), which we will write by hand. Then we take a public urine NMR dataset of cancer patients with and without muscle wasting, compare PQN with creatinine (the clinical way to correct urine for dilution), and plant known dilution factors and known changes in the real data to see which method gets them back.

### Background

We have $$n$$ samples and $$p$$ metabolites. $$c_{ij}$$ is the true concentration of metabolite $$j$$ in sample $$i$$ before any dilution, $$d_i$$ the dilution factor of sample $$i$$ and $$\varepsilon_{ij}$$ measurement noise. What we measure is

$$
x_{ij} = d_i \, c_{ij} \, \varepsilon_{ij} .
$$

A normalization produces an estimate $$\hat{d}_i$$ and reports $$x_{ij} / \hat{d}_i$$. Only ratios between samples matter, so $$\hat{d}_i$$ is right if it is proportional to $$d_i$$. The four estimates we compare are

$$
\hat{d}_i^{\,\mathrm{total}} = \sum_{j=1}^{p} x_{ij}, \qquad
\hat{d}_i^{\,\mathrm{median}} = \mathrm{median}_j \, x_{ij}, \qquad
\hat{d}_i^{\,\mathrm{IS}} = x_{i,s}, \qquad
\hat{d}_i^{\,\mathrm{PQN}} = \mathrm{median}_j \, \frac{x_{ij}}{r_j} ,
$$

where $$x_{i,s}$$ is a standard compound $$s$$ added in the same amount to every sample, and $$r_j$$ is a reference spectrum: in Dieterle et al. the median of metabolite $$j$$ over all samples, after each sample has first been divided by its total.

The total is right only if the total true concentration $$\sum_j c_{ij}$$ is the same in every sample:

$$
\hat{d}_i^{\,\mathrm{total}} \approx d_i \sum_{j} c_{ij} .
$$

If a few metabolites that make up a share $$s$$ of the total go up by a factor $$f$$ in one group, that group's total goes up by $$1 + s (f - 1)$$, and after dividing by it **every other metabolite** in that group drops by the same factor.

#### Intuitive explanation of the probabilistic quotient

PQN asks each metabolite separately "how much more concentrated is this sample than a typical sample?". That ratio is the quotient $$x_{ij} / r_j$$. For a metabolite that does not change biologically, the quotient is $$d_i$$ times noise. For a metabolite that does change, it is $$d_i$$ times the change. If only a small share of the metabolites change, the median of the quotients is still close to a quotient of an unchanged metabolite, so it estimates $$d_i$$ no matter how large the real changes are (how small the share must be, we will test). The total instead weighs metabolites by their abundance, so the few largest peaks decide it. The median of the raw intensities, $$\mathrm{median}_j \, x_{ij}$$, is in between: it is robust to a few changes, but it is the value of whichever metabolite happens to sit in the middle of the abundance range in that sample, so it is noisier than a median of many quotients. A spiked internal standard has neither problem, but it carries its own measurement error into every metabolite, and it only sees what happens to the sample after it was added. Several standards, chosen per metabolite (Sysi-Aho et al. 2007), reduce the first problem but not the second.

### Simulating a metabolome with known dilutions

40 samples in two groups of 20 and 100 metabolites whose typical levels span several orders of magnitude, as in a real profile. Each sample gets a random dilution factor (log-normal, so the most concentrated samples are several times the most dilute). The five most abundant metabolites are 2.5 times higher in group B; the other 95 do not change. Every sample also contains an internal standard, added at the same amount, which sees the same dilution and has its own measurement error.

``` r
set.seed(318)
n <- 40; p <- 100
group <- factor(rep(c("A", "B"), each = n / 2))
mu <- sort(rnorm(p, 4, 2), decreasing = TRUE)              # typical log level, most abundant first
changed <- 1:5; fc <- 2.5                                  # the true group effect
C <- exp(matrix(mu, n, p, byrow = TRUE) + matrix(rnorm(n * p, 0, 0.3), n, p))   # biological variation
C[group == "B", changed] <- C[group == "B", changed] * fc
d <- exp(rnorm(n, 0, 0.5))                                 # true dilution factor of each sample
X <- d * C * exp(matrix(rnorm(n * p, 0, 0.1), n, p))       # measured = dilution x concentration x noise
is_std <- 100 * d * exp(rnorm(n, 0, 0.15))                 # internal standard, about 15% measurement error
dimnames(X) <- list(sprintf("S%02d", 1:n), sprintf("m%03d", 1:p))
round(X[1:4, c(1:3, 50, 100)], 1)
```

    ##       m001   m002   m003 m050 m100
    ## S01 2702.3  472.3  400.0 25.1  0.0
    ## S02 4940.5 1016.4  706.5 39.2  0.1
    ## S03 1990.2  928.8  709.6 29.8  0.0
    ## S04 7934.8 4496.4 3458.1 96.6  0.2

How much of the total signal do the five changed metabolites carry, and how spread out are the dilutions?

``` r
share_A <- mean(rowSums(C[group == "A", changed]) / rowSums(C[group == "A", ]))
c(share_of_total_in_A = round(share_A, 2), dilution_max_over_min = round(max(d) / min(d), 1))
```

    ##   share_of_total_in_A dilution_max_over_min 
    ##                   0.5                   6.9

The five changed metabolites make up 50% of the signal in group A, about what creatinine alone contributes in urine, and the most concentrated sample is 6.9 times the most dilute.

![fig 1: log2 intensity of all 100 metabolites in each sample before normalization; the box moves up and down with the sample's dilution factor](:metabolomics-normalization-pqn/sim-raw-1.png)

*fig 1: log2 intensity of all 100 metabolites in each sample before normalization; the box moves up and down with the sample's dilution factor*

Fig 1 shows the problem: the whole profile of each sample rises with its dilution factor, and this sample-to-sample shift is larger than most biological differences we would hope to find.

### The common approach: divide by the total

Total-ion-current (TIC) or "sum" normalization divides each sample by the sum of all its features. Then we compare the groups metabolite by metabolite on the log2 scale with a Welch t-test and Benjamini–Hochberg (BH) adjusted p-values, as most pipelines do.

``` r
compare_groups <- function(X, f, group, changed) {
  Y <- log2(X / f)                                         # divide sample i by its factor f[i]
  lfc <- colMeans(Y[group == "B", ]) - colMeans(Y[group == "A", ])
  padj <- p.adjust(apply(Y, 2, function(y) t.test(y ~ group)$p.value), "BH")
  c(null_median_log2fc = median(lfc[-changed]), false_pos = sum(padj[-changed] < 0.05),
    changed_log2fc = mean(lfc[changed]), true_pos = sum(padj[changed] < 0.05))
}
f_total <- rowSums(X)
round(compare_groups(X, f_total, group, changed), 2)
```

    ## null_median_log2fc          false_pos     changed_log2fc           true_pos 
    ##              -0.87              95.00               0.51               5.00

The true log2 fold change of the five changed metabolites is 1.32; after total normalization it is estimated at 0.51. Worse, the 95 metabolites that do not change have a median log2 fold change of -0.87, and 95 of the 95 are called significantly lower in group B. Every unchanged metabolite became a false positive.

### Why it happens

The total of a group-B sample contains the extra signal from the five metabolites that went up. From the equation in the background, the group-B total should be higher by $$1 + s(f-1)$$, so every other metabolite should drop by $$\log_2(1 + s(f-1))$$. We can compute this by hand from the share in group A and compare with what the t-tests saw:

``` r
predicted <- -log2(1 + share_A * (fc - 1))
observed <- compare_groups(X, f_total, group, changed)["null_median_log2fc"]
round(c(predicted = predicted, observed = unname(observed)), 3)
```

    ## predicted  observed 
    ##    -0.808    -0.869

The prediction and the observed shift agree to within the noise. The size of the artefact depends only on how much of the signal the changed metabolites carry and how much they change, not on how many metabolites there are. A single metabolite such as glucose in a diabetic's urine can do this on its own.

The estimated dilution factors tell the same story. Because only ratios matter, we compare $$\log_2 \hat{d}_i - \log_2 d_i$$ after removing its mean: the spread of that error says how noisy a method is, and its mean difference between the groups is the bias that turns into false positives.

``` r
score_factor <- function(f, d, group) {
  e <- log2(f) - log2(d); e <- e - mean(e)
  c(error_sd = sd(e), group_bias = mean(e[group == "B"]) - mean(e[group == "A"]),
    cor_log = cor(log(f), log(d)))
}
round(score_factor(f_total, d, group), 3)
```

    ##   error_sd group_bias    cor_log 
    ##      0.469      0.862      0.818

The total still correlates with the true dilution (0.82 on the log scale), which is why the method looks reasonable on a scatter plot. But group B's factors are too high by 0.86 on the log2 scale, a bias that lines up exactly with the comparison we care about.

### Probabilistic quotient normalization, by hand

#### Steps:

##### 1. Divide each sample by its total

This first step only puts the samples on a common scale so that a reference spectrum can be built. It is the same total normalization as above.

``` r
Xt <- X / rowSums(X)
round(rowSums(Xt)[1:5], 3)
```

    ## S01 S02 S03 S04 S05 
    ##   1   1   1   1   1

##### 2. Build the reference spectrum

The reference is the median of each metabolite over all samples. With 40 samples, the median for a metabolite that changes in half of them sits between the two groups, which is fine: a constant offset in one metabolite's reference shifts only that metabolite's quotients.

``` r
ref <- apply(Xt, 2, median)
round(head(ref, 6), 4)
```

    ##   m001   m002   m003   m004   m005   m006 
    ## 0.2731 0.1163 0.0786 0.0652 0.0510 0.0285

##### 3. Compute the quotients

Each metabolite of each sample is divided by the reference.

``` r
Q <- sweep(Xt, 2, ref, "/")
round(Q[c(1, 21), 1:6], 2)
```

    ##     m001 m002 m003 m004 m005 m006
    ## S01 1.31 0.54 0.67 0.91 0.50 0.89
    ## S21 0.83 1.06 2.37 1.28 1.57 0.74

Sample S01 is in group A and S21 in group B. Single quotients are noisy, so here is the average log2 quotient of the five changed and the 95 unchanged metabolites in each group:

``` r
lq <- log2(Q)
round(rbind(changed = tapply(rowMeans(lq[, changed]), group, mean),
            unchanged = tapply(rowMeans(lq[, -changed]), group, mean)), 2)
```

    ##               A     B
    ## changed   -0.26  0.25
    ## unchanged  0.42 -0.44

The unchanged metabolites are 0.86 lower in group B than in group A on the log2 scale: that is the shift the total introduced, the same as in the t-tests above. The changed metabolites are only 0.51 higher, which is the true 1.32 minus that shift. Because the reference is a median over both groups, the two groups sit on either side of it.

##### 4. Take the median quotient as the dilution factor

``` r
q_med <- apply(Q, 1, median)
round(head(q_med), 3)
```

    ##   S01   S02   S03   S04   S05   S06 
    ## 1.230 1.217 1.242 1.318 1.324 1.210

##### 5. Divide the total-normalized sample by its median quotient

``` r
X_pqn <- Xt / q_med
f_pqn <- rowSums(X) * q_med                                # the overall factor each raw sample was divided by
all.equal(X_pqn, X / f_pqn)
```

    ## [1] TRUE

![fig 2: the quotients of one group-A and one group-B sample against the reference, on the log2 scale; the solid line is the sample's median quotient (its PQN factor), the dashed line the reference (quotient 1)](:metabolomics-normalization-pqn/quotients-1.png)

*fig 2: the quotients of one group-A and one group-B sample against the reference, on the log2 scale; the solid line is the sample's median quotient (its PQN factor), the dashed line the reference (quotient 1)*

Fig 2 is the whole method in one picture. The group-A sample's quotients centre at 0.30 and the group-B sample's at -0.29. The five changed metabolites (pink) sit to the left of the median in S01 and to the right in S21, because their reference lies between the groups, but five values out of 100 barely move a median. Dividing each sample by its median quotient puts the unchanged metabolites of both samples at the same level, which is all a normalization has to do.

#### Is the first total normalization needed?

Writing out steps 1, 4 and 5 shows that the total cancels: $$\frac{x_{ij}/T_i}{\mathrm{median}_j\left(\frac{x_{ij}/T_i}{r_j}\right)} = \frac{x_{ij}}{\mathrm{median}_j (x_{ij}/r_j)}$$, with $$T_i$$ the total of sample $$i$$. The total normalization matters only for building the reference, not for the final factor. A compact function that skips it in the last step gives the same answer:

``` r
pqn_factor <- function(X) {
  ref <- apply(X / rowSums(X), 2, median)                 # reference from total-normalized samples
  apply(sweep(X, 2, ref, "/"), 1, median)                 # median quotient of the raw sample
}
all.equal(pqn_factor(X), f_pqn)
```

    ## [1] TRUE

### Scoring the four methods on the simulation

Now the median of the raw intensities and the internal standard, and all four scored against the truth: the error in the dilution factor, its group bias, and what the t-tests find.

``` r
factors <- list(total = f_total, median = apply(X, 1, median), IS = is_std, PQN = pqn_factor(X))
res <- t(sapply(factors, function(f) c(score_factor(f, d, group), compare_groups(X, f, group, changed))))
round(res, 3)
```

    ##        error_sd group_bias cor_log null_median_log2fc false_pos changed_log2fc
    ## total     0.469      0.862   0.818             -0.869        95          0.510
    ## median    0.095     -0.044   0.991              0.036         0          1.416
    ## IS        0.175     -0.055   0.971              0.047         0          1.426
    ## PQN       0.067      0.075   0.995             -0.083         0          1.297
    ##        true_pos
    ## total         5
    ## median        5
    ## IS            5
    ## PQN           5

PQN recovers the dilution factors best (error SD 0.067 on the log2 scale), with a small group bias of 0.075 (five shifted quotients out of 100 nudge the median a little), no false positives among the 95 unchanged metabolites, and a fold change for the five changed ones of 1.30 against the true 1.32. The median of raw intensities also has no false positives here but is noisier (0.095), because it hangs on the few metabolites in the middle of each sample's abundance range. The internal standard has an error SD of 0.175, which is its own 15% measurement error: every metabolite inherits it, so the tests become less precise even though they stay unbiased.

![fig 3: estimated log2 fold change (B vs A) of every metabolite after each normalization; the 5 changed metabolites (pink) should be at 1.32 and the other 95 (grey) at 0](:metabolomics-normalization-pqn/sim-fc-1.png)

*fig 3: estimated log2 fold change (B vs A) of every metabolite after each normalization; the 5 changed metabolites (pink) should be at 1.32 and the other 95 (grey) at 0*

In fig 3 the total-normalized panel has the whole cloud of unchanged metabolites pushed down to about -0.87, and the real changes pulled down by the same amount. The other three panels are centred where they should be.

#### When does PQN break?

PQN assumes that most metabolites do not change, and the median is only safe if the changes do not all go the same way. Lets increase the share of metabolites that change in group B, choosing them at random this time rather than only the most abundant, in two ways: all of them go up 2.5-fold, or half go up and half go down by the same factor. For each share we run the simulation 50 times and record the group bias of each method's dilution factor.

{% capture text-capture %}

``` r
sim_once <- function(frac, direction, n = 40, p = 100, fc = 2.5) {
  group <- factor(rep(c("A", "B"), each = n / 2))
  mu <- rnorm(p, 4, 2)
  ch <- sample(p, round(frac * p))
  up <- if (direction == "all up") rep(TRUE, length(ch)) else seq_along(ch) %% 2 == 1
  C <- exp(matrix(mu, n, p, byrow = TRUE) + matrix(rnorm(n * p, 0, 0.3), n, p))
  C[group == "B", ch] <- sweep(C[group == "B", ch, drop = FALSE], 2, ifelse(up, fc, 1 / fc), "*")
  d <- exp(rnorm(n, 0, 0.5))
  X <- d * C * exp(matrix(rnorm(n * p, 0, 0.1), n, p))
  is_std <- 100 * d * exp(rnorm(n, 0, 0.15))
  f <- list(total = rowSums(X), median = apply(X, 1, median), IS = is_std, PQN = pqn_factor(X))
  sapply(f, function(x) score_factor(x, d, group)["group_bias"])
}
set.seed(2006)
fracs <- c(0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
bias <- lapply(c("all up", "half up, half down"), function(dir) {
  b <- t(sapply(fracs, function(fr) rowMeans(replicate(50, sim_once(fr, dir)))))
  dimnames(b) <- list(paste0(100 * fracs, "%"), c("total", "median", "IS", "PQN"))
  b
})
names(bias) <- c("all up", "half up, half down")
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-breakdown" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
lapply(bias, round, 2)
```

    ## $`all up`
    ##     total median    IS  PQN
    ## 0%   0.00   0.00  0.01 0.00
    ## 5%   0.08   0.06  0.01 0.05
    ## 10%  0.24   0.11  0.00 0.11
    ## 20%  0.33   0.27  0.02 0.22
    ## 30%  0.53   0.39 -0.01 0.37
    ## 40%  0.66   0.54  0.00 0.51
    ## 50%  0.87   0.65 -0.01 0.68
    ## 60%  0.94   0.79  0.00 0.82
    ## 
    ## $`half up, half down`
    ##     total median   IS  PQN
    ## 0%   0.01  -0.01 0.01 0.00
    ## 5%   0.05   0.01 0.00 0.01
    ## 10%  0.06  -0.01 0.01 0.01
    ## 20%  0.17  -0.02 0.00 0.01
    ## 30%  0.16   0.00 0.00 0.01
    ## 40%  0.16   0.02 0.00 0.01
    ## 50%  0.26   0.00 0.01 0.02
    ## 60%  0.31  -0.03 0.00 0.02

![fig 4: average group bias of the estimated dilution factor (log2) as more metabolites change 2.5-fold in group B, all upwards (left) or half up and half down (right); the dotted line is the true log2 fold change](:metabolomics-normalization-pqn/breakdown-fig-1.png)

*fig 4: average group bias of the estimated dilution factor (log2) as more metabolites change 2.5-fold in group B, all upwards (left) or half up and half down (right); the dotted line is the true log2 fold change*

When the changes all go up, no method that looks at the metabolites is safe (fig 4, left). PQN is better than the total at every share, but its bias grows steadily: 0.11 on the log2 scale with 10% of metabolites changing, 0.37 at 30% and 0.68 at half, which is 51% of the true effect. A median is robust to a few outliers, but each shifted quotient on one side moves the middle of the rest a little. When the changes are balanced (fig 4, right), the median and PQN stay within 0.03 of zero up to 60%, while the total still wanders (up to 0.31) because which metabolites happen to be abundant decides which way it tips. Only the internal standard, which does not look at the metabolites at all, is unbiased in both. For a targeted panel of a few dozen metabolites chosen because they relate to the disease, a large one-directional change is not far-fetched, and that is where a spiked standard or a biological reference earns its place.

### Does it hold on real data?

The urine NMR dataset of Eisner et al. (2011) has 63 metabolite concentrations (in µM) for 77 cancer patients, 47 with cachexia (muscle wasting) and 30 without. It is the standard example of the MetaboAnalyst tutorials (Xia & Wishart 2011); we use the copy of `human_cachexia.csv` kept in the Metabolomics Workbench MetENP repository on GitHub, at a fixed commit.

``` r
f <- "data/human_cachexia.csv"
if (!file.exists(f)) download.file(paste0("https://raw.githubusercontent.com/metabolomicsworkbench/MetENP/",
  "0766bfe5d9a3a66507ba8eaeb674a4e73e2d1287/inst/extdata/human_cachexia.csv"), f)
cx <- read.csv(f, check.names = FALSE)
R <- as.matrix(cx[, -(1:2)]); rownames(R) <- cx[["Patient ID"]]
grp <- factor(cx[["Muscle loss"]], levels = c("control", "cachexic"))
c(dim(R), missing = sum(is.na(R)))
```

    ##                 missing 
    ##      77      63       0

``` r
table(grp)
```

    ## grp
    ##  control cachexic 
    ##       30       47

``` r
share <- sort(colMeans(R / rowSums(R)), decreasing = TRUE)
round(head(share, 5), 3)
```

    ##             Creatinine              Hippurate                Citrate 
    ##                  0.399                  0.104                  0.103 
    ##                Glycine Trimethylamine N-oxide 
    ##                  0.039                  0.031

``` r
round(quantile(rowSums(R), c(0, 0.5, 1)))
```

    ##    0%   50%  100% 
    ##  2696 21563 77965

Creatinine alone is 40% of the summed concentration, and hippurate and citrate another 21%, so a total normalization here is mostly a creatinine normalization. The summed concentration varies 29-fold between samples, most of it from how concentrated the urine was. These concentrations were already computed against a reference compound added to each NMR tube; that corrects the instrument, but it was added after collection, so it knows nothing about how dilute the urine was. There is no internal standard for dilution in urine; the clinical answer is creatinine, which the kidneys excrete at a roughly steady rate. Warrack et al. (2009) compared creatinine, total and other normalizations on urine; here we can test them against planted answers.

#### Creatinine, total and PQN on the cachexia data

``` r
rf <- list(creatinine = R[, "Creatinine"], total = rowSums(R), PQN = pqn_factor(R))
round(cor(log(sapply(rf, identity))), 3)
```

    ##            creatinine total   PQN
    ## creatinine      1.000 0.962 0.952
    ## total           0.962 1.000 0.976
    ## PQN             0.952 0.976 1.000

All three estimates agree closely (correlations of 0.95 or more on the log scale). Muscle wasting could lower creatinine excretion, which would make creatinine a biased reference in exactly this comparison. If so, the ratio of the PQN factor to creatinine would be higher in the cachexic group:

``` r
ratio <- log2(rf$PQN / rf$creatinine)
round(tapply(ratio, grp, median), 3)
```

    ##  control cachexic 
    ##    1.369    1.320

``` r
wilcox.test(ratio ~ grp, exact = FALSE)$p.value
```

    ## [1] 0.9625088

It is not: the medians differ by 0.05 on the log2 scale (p = 0.96). In this cohort, creatinine is not a biased reference for the cachexia comparison.

![fig 5: cachexia urine data, dilution factor estimated by PQN against creatinine and against the total, log2 scale (each centred on its median); the dashed line is equality](:metabolomics-normalization-pqn/real-scatter-1.png)

*fig 5: cachexia urine data, dilution factor estimated by PQN against creatinine and against the total, log2 scale (each centred on its median); the dashed line is equality*

How much does the choice matter for the group comparison? Here is the number of metabolites that differ between cachexic and control patients (Welch t-test on log2 values, BH-adjusted p &lt; 0.05) without normalization and with each method. Creatinine is left out of the tests: after dividing by itself it is the same in every sample.

``` r
n_sig <- function(R, f, grp) {
  Y <- log2(R[, colnames(R) != "Creatinine"] / f)
  sum(p.adjust(apply(Y, 2, function(y) t.test(y ~ grp)$p.value), "BH") < 0.05)
}
sig <- sapply(c(list(none = rep(1, nrow(R))), rf), function(f) n_sig(R, f, grp))
sig
```

    ##       none creatinine      total        PQN 
    ##         53          0          2          2

``` r
round(tapply(log2(rf$PQN), grp, median), 2)
```

    ##  control cachexic 
    ##    13.03    14.58

Without normalization, 53 of the 62 metabolites differ, because the cachexic patients' urine is on average more concentrated (their median PQN factor is 2.93 times that of the controls). After normalization almost nothing is left (0 with creatinine, 2 with the total and 2 with PQN). The three methods agree on this dataset, which does not tell us which is right. For that we need known answers.

#### Planting known dilutions and known changes

We take only the 30 control patients, so that there is no real group effect, split them at random into two fake groups of 15, multiply each sample by a known random dilution factor, and in the second fake group plant a real change in one of two ways:

-   **abundant up:** hippurate, citrate and glycine (about a quarter of the signal) are tripled, the case that should break the total;
-   **creatinine down:** creatinine is halved, as muscle loss might do, which should break creatinine normalization.

We repeat this 200 times. For each method we score how well it recovers the planted factor (the factor estimated after planting divided by the factor estimated on the untouched data should equal the planted one) and how many of the untouched metabolites come out significant.

{% capture text-capture %}

``` r
methods_real <- function(R) list(creatinine = R[, "Creatinine"], total = rowSums(R), PQN = pqn_factor(R))
plant_once <- function(R0, scenario) {
  n0 <- nrow(R0)
  g <- factor(sample(rep(c("A", "B"), length.out = n0)))
  a <- exp(rnorm(n0, 0, 0.5))                              # planted dilution factors
  Rp <- R0 * a
  touched <- if (scenario == "abundant up") c("Hippurate", "Citrate", "Glycine") else "Creatinine"
  Rp[g == "B", touched] <- Rp[g == "B", touched] * if (scenario == "abundant up") 3 else 0.5
  before <- methods_real(R0); after <- methods_real(Rp)
  keep <- setdiff(colnames(R0), c(touched, "Creatinine"))   # creatinine/creatinine is constant
  sapply(names(after), function(m) {
    e <- log2(after[[m]]) - log2(before[[m]]) - log2(a); e <- e - mean(e)
    Y <- log2(Rp[, keep] / after[[m]])
    padj <- p.adjust(apply(Y, 2, function(y) t.test(y ~ g)$p.value), "BH")
    c(error_sd = sd(e), group_bias = mean(e[g == "B"]) - mean(e[g == "A"]), false_pos = sum(padj < 0.05))
  })
}
R0 <- R[grp == "control", ]
set.seed(77)
planted <- lapply(c("abundant up", "creatinine down"), function(s) {
  reps <- replicate(200, plant_once(R0, s))
  m <- apply(reps, c(1, 2), mean)
  data.frame(scenario = s, method = colnames(m), round(t(m), 3), row.names = NULL)
})
planted <- do.call(rbind, planted)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-plant" button-text="See code for details" toggle-text=text-capture footer="done!" %}

First the easy case, a pure dilution with no change in composition. Every method is a scale-free summary of the sample, so all three should give back the planted factors exactly:

``` r
set.seed(1)
a <- exp(rnorm(nrow(R0), 0, 0.5))
pure <- sapply(names(methods_real(R0)), function(m) {
  ratio <- methods_real(R0 * a)[[m]] / methods_real(R0)[[m]]
  sd(log2(ratio) - log2(a))
})
round(pure, 12)
```

    ## creatinine      total        PQN 
    ##          0          0          0

All three recover a pure dilution exactly, PQN included: its reference is built from total-normalized samples, and total normalization removes a pure dilution, so the reference does not change. A dilution series alone therefore cannot tell the methods apart: every method recovers it. What separates them is a real change in composition on top of the dilution.

``` r
planted
```

    ##          scenario     method error_sd group_bias false_pos
    ## 1     abundant up creatinine    0.000      0.000     0.075
    ## 2     abundant up      total    0.312      0.577    12.420
    ## 3     abundant up        PQN    0.071      0.076     0.095
    ## 4 creatinine down creatinine    0.509     -1.000    42.985
    ## 5 creatinine down      total    0.172     -0.328     1.235
    ## 6 creatinine down        PQN    0.051     -0.043     0.050

![fig 6: planted dilutions and changes in the 30 control urine samples (200 random splits); top, unchanged metabolites called significant (of 59 or 62; creatinine is not tested); bottom, group bias of the recovered dilution factor (log2)](:metabolomics-normalization-pqn/plant-fig-1.png)

*fig 6: planted dilutions and changes in the 30 control urine samples (200 random splits); top, unchanged metabolites called significant (of 59 or 62; creatinine is not tested); bottom, group bias of the recovered dilution factor (log2)*

With hippurate, citrate and glycine tripled, the total over-estimates group B's dilution by 0.58 on the log2 scale and calls on average 12.4 of the 59 untouched metabolites significant, while creatinine and PQN stay at 0.07 and 0.10 (fig 6). With creatinine halved, creatinine normalization is the one that fails: a group bias of -1.00 and 43 of 62 metabolites falsely called. Because creatinine is 40% of the total, the total is dragged along with it (a bias of -0.33 and 1.2 false positives on average). PQN is the only method that holds in both scenarios, with an error SD of 0.071 or less: one or three of 63 metabolites changing barely moves a median.

### Conclusion

A sample-wise dilution factor is easy to remove when the composition of the samples is the same, and every method does it. The methods differ when some metabolites really change. Dividing by the total turns a change in a few abundant metabolites into an equal and opposite change in all the others, of size $$\log_2(1 + s(f-1))$$; in the simulation that made all 95 unchanged metabolites significant. PQN takes the median of per-metabolite quotients against a reference spectrum; it was nearly unbiased when a few metabolites changed, stayed unbiased with many changes as long as they went both ways, and drifted steadily when a large share all went the same way. A single internal standard is unbiased but passes its own measurement error to every metabolite, and in urine it cannot see dilution at all; creatinine, the clinical reference, worked on the cachexia data but fails as soon as creatinine itself changes. On Monday: use PQN for untargeted profiles and biofluids, report the factors and check whether they differ between groups (a large difference is a finding in itself, as the cachexic patients' more concentrated urine was here), and when a few dominant peaks or a single reference metabolite are suspect, rerun without them. If drift across the run is the problem rather than dilution, that is a different correction (see [signal drift and pooled QCs](/posts/2026-12-20-metabolomics-signal-drift-qc-correction)), and it should come before this one.

| Method            | Estimate of the dilution                     | Assumes                                               | Fails when                                                                            |
|-------------------|----------------------------------------------|-------------------------------------------------------|---------------------------------------------------------------------------------------|
| total (TIC, sum)  | sum of all features                          | total true concentration is the same in every sample  | a few abundant metabolites change (glucose, citrate, a drug)                          |
| median            | median feature intensity                     | the middle of the profile does not change             | many changes; noisier with few features                                               |
| internal standard | one spiked compound                          | the sample-wise factor arises after spiking           | dilution before collection (urine); its own measurement error goes into every feature |
| creatinine        | one endogenous metabolite                    | creatinine excretion is constant                      | creatinine itself differs (muscle mass, kidney function)                              |
| PQN               | median quotient against a reference spectrum | most features do not change, and changes go both ways | many features change in the same direction (small targeted panels)                    |

### References:

-   Dieterle F, Ross A, Schlotterbeck G, Senn H. 2006. Probabilistic quotient normalization as robust method to account for dilution of complex biological mixtures. Application in 1H NMR metabonomics. Analytical Chemistry 78:4281–4290. <https://doi.org/10.1021/ac051632c>
-   Eisner R, Stretch C, Eastman T, et al. 2011. Learning to predict cancer-associated skeletal muscle wasting from 1H-NMR profiles of urinary metabolites. Metabolomics 7:25–34. <https://doi.org/10.1007/s11306-010-0232-9>
-   Xia J, Wishart DS. 2011. Web-based inference of biological patterns, functions and pathways from metabolomic data using MetaboAnalyst. Nature Protocols 6:743–760. <https://doi.org/10.1038/nprot.2011.319> (data file: <https://github.com/metabolomicsworkbench/MetENP>)
-   Warrack BM, Hnatyshyn S, Ott KH, et al. 2009. Normalization strategies for metabonomic analysis of urine samples. Journal of Chromatography B 877:547–552. <https://doi.org/10.1016/j.jchromb.2009.01.007>
-   Sysi-Aho M, Katajamaa M, Yetukuri L, Orešič M. 2007. Normalization method for metabolomics data using optimal selection of multiple internal standards. BMC Bioinformatics 8:93. <https://doi.org/10.1186/1471-2105-8-93>
-   Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society B 57:289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>
