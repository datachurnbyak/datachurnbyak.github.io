---
lng_pair: id_overfit_multiomics_signature
title: "Your multi-omics biomarker signature is probably overfit: a demonstration on pure noise"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "machine learning", "cross-validation", "feature selection", "biomarkers", "r"]
img: ":overfit-multiomics-signature/cv-hist-1.png"
date: 2024-10-11 09:00:00 -0600
meta_modify_date: 2024-10-11 09:00:00 -0600
meta_description: "Random numbers with random labels give a perfect multi-omics signature and near-perfect cross-validation when features are selected before the folds. The leak, nested cross-validation and permutation tests, on simulated noise and TCGA breast cancer."
---

### Introduction

<!-- outline-start -->A typical multi-omics biomarker study has a few dozen patients and tens of thousands of features: transcripts, proteins, metabolites. Pick the features that differ most between cases and controls, train a classifier on them, and the groups separate beautifully on a PCA plot and in cross-validation. The trouble is that the same happens with random numbers, if the features were picked before the cross-validation started.<!-- outline-end --> Ambroise and McLachlan pointed this out for microarrays in 2002; integrative methods that select features from several blocks at once make it easier to fall into, not harder.

> If none of the 2,700 features had anything to do with the disease, what cross-validated accuracy would your pipeline report?

In this post we build a small but typical multi-omics pipeline (select the top features from each block, then classify), run it on pure noise, and compare the leaky way of cross-validating it with the honest way. Then we look at tuning, which leaks in the same way, at permutation tests, and at the TCGA breast cancer data with real and with shuffled labels.

### Background

Cross-validation estimates how well a **procedure** predicts new samples. With $$K$$ folds, every sample $$i$$ is predicted by a model $$\hat{f}^{-\kappa(i)}$$ built without the fold $$\kappa(i)$$ that contains it:

$$
\widehat{\mathrm{acc}} = \frac{1}{n} \sum_{i=1}^{n} I\left(\hat{f}^{-\kappa(i)}(x_i) = y_i\right) .
$$

The estimate is honest only if $$\hat{f}^{-\kappa(i)}$$ is built by the *whole* procedure without seeing sample $$i$$: feature selection, scaling, tuning, everything that used the labels. If the features were chosen using all samples, the held-out samples helped pick them, and the estimate describes a procedure that has already seen the test data.

#### Intuitive explanation of the leak

With thousands of features and a few dozen samples, some noise features differ between the two groups by chance, and the more features there are, the larger the best chance difference. Selecting the top features finds exactly those. They separate *these* samples, all of them, including the ones that will later be "held out". A classifier trained on four fifths of the samples, using features chosen because they separate all five fifths, will of course predict the last fifth well. On new patients those features are noise again.

How large do chance differences get? The largest of $$p$$ independent $$\lvert t \rvert$$ statistics grows roughly like $$\sqrt{2 \log p}$$:

``` r
set.seed(1)
n <- 40; y <- factor(rep(c("case", "control"), each = n / 2))
tstat <- function(X, y) {                                 # Welch t for every column
  a <- X[y == levels(y)[1], , drop = FALSE]; b <- X[y == levels(y)[2], , drop = FALSE]
  (colMeans(a) - colMeans(b)) / sqrt(apply(a, 2, var) / nrow(a) + apply(b, 2, var) / nrow(b))
}
p_values <- c(10, 100, 1000, 10000)
max_t <- sapply(p_values, function(p) mean(replicate(20, max(abs(tstat(matrix(rnorm(n * p), n), y))))))
round(rbind(features = p_values, mean_max_abs_t = max_t, sqrt_2_log_p = sqrt(2 * log(p_values))), 2)
```

    ##                 [,1]   [,2]    [,3]     [,4]
    ## features       10.00 100.00 1000.00 10000.00
    ## mean_max_abs_t  2.15   2.97    3.72     4.39
    ## sqrt_2_log_p    2.15   3.03    3.72     4.29

``` r
qt(0.975, n - 2)                                          # one pre-chosen feature, p = 0.05
```

    ## [1] 2.024394

With 10,000 noise features the best one has an average $$\lvert t \rvert$$ of 4.4, about twice the usual significance threshold, and a selection step will find it every time.

### Simulating a multi-omics study with no biology

40 samples, 20 "cases" and 20 "controls", and three blocks of independent standard normal noise: 2,000 transcripts, 500 proteins and 200 metabolites. Nothing in the data relates to the labels.

``` r
make_noise <- function(n = 40, sizes = c(rna = 2000, protein = 500, metab = 200)) {
  blocks <- lapply(names(sizes), function(b)
    matrix(rnorm(n * sizes[[b]]), n, dimnames = list(NULL, paste0(b, "_", seq_len(sizes[[b]])))))
  names(blocks) <- names(sizes)
  list(blocks = blocks, y = factor(rep(c("case", "control"), each = n / 2)))
}
set.seed(2024)
d <- make_noise()
sapply(d$blocks, dim)
```

    ##       rna protein metab
    ## [1,]   40      40    40
    ## [2,] 2000     500   200

#### The pipeline

The pipeline is deliberately ordinary: take the `k` features with the largest $$\lvert t \rvert$$ from each block, standardise them, and classify each sample by its nearest class centroid (a plain version of the shrunken centroids of Tibshirani et al. 2002). Selecting per block keeps every omics layer in the signature, which is what integrative methods such as DIABLO (Singh et al. 2019) also do, with a more elaborate model.

``` r
select_features <- function(blocks, y, k, score = tstat)
  unlist(lapply(blocks, function(X) names(sort(abs(score(X, y)), decreasing = TRUE))[1:k]), use.names = FALSE)
fit_centroid <- function(X, y) {
  mu <- colMeans(X); s <- apply(X, 2, sd)
  Z <- scale(X, mu, s)
  list(mu = mu, s = s, levels = levels(y),
       centroids = t(sapply(levels(y), function(l) colMeans(Z[y == l, , drop = FALSE]))))
}
predict_centroid <- function(fit, X) {
  Z <- scale(X, fit$mu, fit$s)
  dist <- sapply(fit$levels, function(l) rowSums(sweep(Z, 2, fit$centroids[l, ])^2))
  factor(fit$levels[apply(dist, 1, which.min)], levels = fit$levels)
}
```

Train on all 40 samples with 10 features per block and predict the same samples:

``` r
all_X <- do.call(cbind, d$blocks)
feat <- select_features(d$blocks, d$y, k = 10)
fit <- fit_centroid(all_X[, feat], d$y)
resub_acc <- mean(predict_centroid(fit, all_X[, feat]) == d$y)   # accuracy on the training samples
resub_acc
```

    ## [1] 1

![fig 1: PCA of the 30 selected features: a perfect-looking multi-omics signature made of random numbers](:overfit-multiomics-signature/pca-sig-1.png)

*fig 1: PCA of the 30 selected features: a perfect-looking multi-omics signature made of random numbers*

Every sample is classified correctly, and the PCA of the 30 "biomarkers" (fig 1) is the kind of figure that ends up in papers. Nobody would trust accuracy on the training samples, so we cross-validate.

#### Leaky and honest cross-validation

The two versions differ in one line: whether `select_features()` runs once on all samples before the folds, or inside each fold on the training samples only.

``` r
cv_accuracy <- function(blocks, y, k, leaky, folds = 5, score = tstat) {
  X <- do.call(cbind, blocks)
  fold <- sample(rep(seq_len(folds), length.out = length(y)))
  if (leaky) feat <- select_features(blocks, y, k, score)              # the leak
  pred <- factor(rep(NA, length(y)), levels = levels(y))
  for (f in seq_len(folds)) {
    train <- fold != f
    if (!leaky) feat <- select_features(lapply(blocks, function(B) B[train, , drop = FALSE]), y[train], k, score)
    fit <- fit_centroid(X[train, feat, drop = FALSE], y[train])
    pred[!train] <- predict_centroid(fit, X[!train, feat, drop = FALSE])
  }
  mean(pred == y)
}
set.seed(2024)
noise_cv <- t(replicate(200, {
  d <- make_noise()
  c(leaky = cv_accuracy(d$blocks, d$y, 10, TRUE), honest = cv_accuracy(d$blocks, d$y, 10, FALSE))
}))
round(apply(noise_cv, 2, quantile, c(0.05, 0.5, 0.95)), 3)
```

    ##     leaky honest
    ## 5%   0.95  0.324
    ## 50%  1.00  0.475
    ## 95%  1.00  0.625

![fig 2: 5-fold cross-validated accuracy on 200 pure-noise datasets, with features selected before the folds (leaky) or inside them (honest)](:overfit-multiomics-signature/cv-hist-1.png)

*fig 2: 5-fold cross-validated accuracy on 200 pure-noise datasets, with features selected before the folds (leaky) or inside them (honest)*

On data with no signal at all, leaky cross-validation reports a median accuracy of 100% and is perfect in 57% of the datasets. Honest cross-validation is centred on chance, with a median of 48% (fig 2). It sits a little *below* 50% on average: when a fold holds out more cases than controls, the training set has more controls, and the classifier leans the wrong way for that fold. That small pessimism is a known property of cross-validation on balanced noise and nothing to worry about. Note also the spread: 3% of the honest estimates reach 65% or more by chance, with 40 samples.

#### More features, more leak

The leak grows with the number of features to choose from, because the best chance difference grows. Here the transcript block goes from 100 to 10,000 features, with the other two blocks as before:

``` r
set.seed(7)
rna_sizes <- c(100, 500, 2000, 10000)
size_cv <- do.call(rbind, lapply(rna_sizes, function(p) {
  r <- t(replicate(40, {
    d <- make_noise(sizes = c(rna = p, protein = 500, metab = 200))
    c(leaky = cv_accuracy(d$blocks, d$y, 10, TRUE), honest = cv_accuracy(d$blocks, d$y, 10, FALSE))
  }))
  data.frame(rna_features = p, leaky = median(r[, "leaky"]), honest = median(r[, "honest"]))
}))
size_cv
```

    ##   rna_features leaky honest
    ## 1          100 0.975 0.5125
    ## 2          500 0.975 0.4875
    ## 3         2000 1.000 0.4500
    ## 4        10000 1.000 0.4750

![fig 3: median cross-validated accuracy on pure noise as the transcript block grows (40 datasets per point)](:overfit-multiomics-signature/more-features-fig-1.png)

*fig 3: median cross-validated accuracy on pure noise as the transcript block grows (40 datasets per point)*

Even with only 100 transcripts the leaky estimate is 98%; with 10,000 it is 100% (fig 3). The honest estimate stays at chance whatever the size.

### Tuning is selection too

Most pipelines also choose how many features to keep, the `keepX` of sparse PLS-DA. The usual way is to cross-validate each candidate and keep the best. Reporting the best candidate's cross-validated accuracy is a smaller version of the same leak: we picked the setting that did best on these folds. The honest answer is **nested** cross-validation, where the choice of `k` is made inside each outer training set by an inner cross-validation, and only the outer folds are used to report (Varma and Simon 2006).

``` r
ks <- c(2, 5, 10, 25, 50)
nested_accuracy <- function(blocks, y, folds = 5) {
  X <- do.call(cbind, blocks)
  fold <- sample(rep(seq_len(folds), length.out = length(y)))
  pred <- factor(rep(NA, length(y)), levels = levels(y))
  for (f in seq_len(folds)) {
    train <- fold != f
    tb <- lapply(blocks, function(B) B[train, , drop = FALSE])
    inner <- sapply(ks, function(k) cv_accuracy(tb, y[train], k, leaky = FALSE))   # inner CV picks k
    k <- ks[which.max(inner)]
    feat <- select_features(tb, y[train], k)
    pred[!train] <- predict_centroid(fit_centroid(X[train, feat], y[train]), X[!train, feat, drop = FALSE])
  }
  mean(pred == y)
}
set.seed(11)
tune_cv <- t(replicate(60, {
  d <- make_noise()
  per_k <- sapply(ks, function(k) cv_accuracy(d$blocks, d$y, k, leaky = FALSE))
  c(best_k_reported = max(per_k), nested = nested_accuracy(d$blocks, d$y))
}))
round(apply(tune_cv, 2, quantile, c(0.05, 0.5, 0.95)), 3)
```

    ##     best_k_reported nested
    ## 5%            0.424  0.325
    ## 50%           0.575  0.500
    ## 95%           0.725  0.626

With feature selection already inside the folds, reporting the best of five settings gives a median of 57% on pure noise. Nested cross-validation brings it back to 50%. The bias is smaller than the selection leak, but it is the difference between "no signal" and a result that looks worth following up, and it grows with the number of settings tried.

### Permutation tests: the check that catches both

A single honest estimate of 65% from 40 samples can be luck, as fig 2 showed. A permutation test asks how often the *whole procedure* reaches that accuracy when the labels are shuffled (Ojala and Garriga 2010). The key word is whole: every shuffle reruns selection and cross-validation. Done that way, the test also exposes a leaky pipeline, because the leak works just as well on shuffled labels.

``` r
set.seed(3)
d <- make_noise()
observed <- c(leaky = cv_accuracy(d$blocks, d$y, 10, TRUE), honest = cv_accuracy(d$blocks, d$y, 10, FALSE))
perm <- t(replicate(200, {
  yp <- sample(d$y)
  c(leaky = cv_accuracy(d$blocks, yp, 10, TRUE), honest = cv_accuracy(d$blocks, yp, 10, FALSE))
}))
data.frame(observed = observed, permutation_median = apply(perm, 2, median),
           p_value = (1 + colSums(sweep(perm, 2, observed, ">="))) / (1 + nrow(perm)))
```

    ##        observed permutation_median   p_value
    ## leaky     1.000              1.000 0.5572139
    ## honest    0.325              0.475 0.9203980

![fig 4: cross-validated accuracy for 200 shuffles of the labels (bars) and for the real labels (line), one noise dataset](:overfit-multiomics-signature/perm-fig-1.png)

*fig 4: cross-validated accuracy for 200 shuffles of the labels (bars) and for the real labels (line), one noise dataset*

The leaky pipeline reports 100%, but shuffled labels give a median of 100% (fig 4), so the permutation p-value is 0.56: the impressive number is what this pipeline produces for any labels. A permutation test that shuffles labels *after* selecting features would not catch this; it has to wrap the whole thing.

### Does it matter on real data?

The `breast.TCGA` data from mixOmics have 150 training tumours with mRNA (200 genes), miRNA (184) and protein (142, RPPA) and the PAM50 subtype (Basal, Her2, LumA), plus 70 separate test tumours with mRNA and miRNA. With three classes I rank features by the one-way ANOVA F statistic in place of $$\lvert t \rvert$$.

{% capture text-capture %}

``` r
f <- "data/breast.TCGA.rda"
if (!file.exists(f)) download.file(paste0("https://raw.githubusercontent.com/mixOmicsTeam/mixOmics/",
                                          "6d8fe2107ee38286cb3bc33393c4a0f6db32741b/data/breast.TCGA.rda"), f)
load(f)
train <- breast.TCGA$data.train; test <- breast.TCGA$data.test
fstat <- function(X, y) {                                 # one-way ANOVA F for every column
  m <- colMeans(X); between <- 0; within <- 0
  for (l in levels(y)) {
    Xl <- X[y == l, , drop = FALSE]
    between <- between + nrow(Xl) * (colMeans(Xl) - m)^2
    within <- within + colSums(sweep(Xl, 2, colMeans(Xl))^2)
  }
  (between / (nlevels(y) - 1)) / (within / (length(y) - nlevels(y)))
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
blocks3 <- train[c("mrna", "mirna", "protein")]
y <- train$subtype
table(y)
```

    ## y
    ## Basal  Her2  LumA 
    ##    45    30    75

``` r
set.seed(5)
real_cv <- t(replicate(20, c(leaky = cv_accuracy(blocks3, y, 10, TRUE, score = fstat),
                             honest = cv_accuracy(blocks3, y, 10, FALSE, score = fstat))))
round(colMeans(real_cv), 3)
```

    ##  leaky honest 
    ##  0.956  0.948

With real subtypes the leak hardly matters: 96% against 95%. PAM50 subtypes are defined from expression, so many features separate them strongly and the selection finds the same features with or without the held-out samples. That is the uncomfortable part: a leaky pipeline gives the right answer when the signal is strong and a wrong one when it is weak, which is when we most need the estimate.

The test tumours let us check the honest estimate against truly new samples, using the two blocks the test set has:

``` r
blocks2 <- train[c("mrna", "mirna")]
set.seed(5)
honest2 <- mean(replicate(20, cv_accuracy(blocks2, y, 10, FALSE, score = fstat)))
feat <- select_features(blocks2, y, 10, score = fstat)
fit <- fit_centroid(do.call(cbind, blocks2)[, feat], y)
test_acc <- mean(predict_centroid(fit, do.call(cbind, test[c("mrna", "mirna")])[, feat]) == test$subtype)
c(honest_cv = honest2, independent_test = test_acc)
```

    ##        honest_cv independent_test 
    ##        0.8760000        0.8857143

Honest cross-validation on the training tumours predicted 88%, and the 70 new tumours gave 89%.

Now the same data with the subtype labels shuffled, so there is again nothing to find. With three classes, guessing gives 33%, and always guessing the largest class (LumA) gives 50%.

``` r
set.seed(9)
real_perm <- t(replicate(100, {
  yp <- sample(y)
  c(leaky = cv_accuracy(blocks3, yp, 10, TRUE, score = fstat), honest = cv_accuracy(blocks3, yp, 10, FALSE, score = fstat))
}))
round(apply(real_perm, 2, quantile, c(0.05, 0.5, 0.95)), 3)
```

    ##     leaky honest
    ## 5%  0.440  0.273
    ## 50% 0.527  0.360
    ## 95% 0.593  0.434

With shuffled labels the leaky pipeline still reports a median of 53%, above both random guessing (33%) and always guessing LumA, and its 95th percentile is 59%. The honest one reports 36%. The leak is smaller than on the simulated noise because here we have 150 samples and only about 500 features, a much kinder ratio than most biomarker studies, and it is still large enough to make a random three-group split look like a result.

### Conclusion

Cross-validation estimates the performance of everything that touched the labels, so everything that touched the labels has to happen inside the folds: feature selection, the choice of how many features to keep, and any other tuning. Selecting features on the full data gave a median cross-validated accuracy of 100% on pure noise with 40 samples and 2,700 features; honest cross-validation gave 48%. Tuning the number of features on the same folds added a smaller optimism that nested cross-validation removes. A permutation test that reruns the whole pipeline catches both. On real data with a strong signal the leak can be invisible, which is exactly why it survives review.

What to check in a biomarker paper, or before submitting one: where the feature selection happened relative to the folds; whether tuning was nested; whether there is a permutation test of the whole pipeline; and whether there is an independent test set, which beats all of the above.

| Way of estimating accuracy | Pure noise, 40 samples (median) | breast.TCGA, shuffled labels (median) | Honest? |
|------------------|------------------|------------------|------------------|
| training samples (resubstitution) | 100% (one dataset) | — | no |
| CV, features selected before the folds | 100% | 53% | no |
| CV, selection inside folds, best `k` reported | 57% | — | slightly optimistic |
| nested CV (selection and tuning inside folds) | 50% | 36% (fixed `k`) | yes |
| permutation test of the whole pipeline | flags the leaky pipeline (p = 0.56) | — | yes |

### References:

- Ambroise C, McLachlan GJ. 2002. Selection bias in gene extraction on the basis of microarray gene-expression data. PNAS 99:6562–6566. <https://doi.org/10.1073/pnas.102102699>
- Simon R, Radmacher MD, Dobbin K, McShane LM. 2003. Pitfalls in the use of DNA microarray data for diagnostic and prognostic classification. Journal of the National Cancer Institute 95:14–18. <https://doi.org/10.1093/jnci/95.1.14>
- Varma S, Simon R. 2006. Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics 7:91. <https://doi.org/10.1186/1471-2105-7-91>
- Hastie T, Tibshirani R, Friedman J. 2009. The Elements of Statistical Learning, 2nd ed., section 7.10.2 "The wrong and right way to do cross-validation". Springer. <https://doi.org/10.1007/978-0-387-84858-7>
- Tibshirani R, Hastie T, Narasimhan B, Chu G. 2002. Diagnosis of multiple cancer types by shrunken centroids of gene expression. PNAS 99:6567–6572. <https://doi.org/10.1073/pnas.082099299>
- Ojala M, Garriga GC. 2010. Permutation tests for studying classifier performance. Journal of Machine Learning Research 11:1833–1863. <https://www.jmlr.org/papers/v11/ojala10a.html>
- Rohart F, Gautier B, Singh A, Lê Cao KA. 2017. mixOmics: an R package for 'omics feature selection and multiple data integration. PLOS Computational Biology 13:e1005752. <https://doi.org/10.1371/journal.pcbi.1005752>
- Singh A, Shannon CP, Gautier B, et al. 2019. DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays. Bioinformatics 35:3055–3062. <https://doi.org/10.1093/bioinformatics/bty1054>
