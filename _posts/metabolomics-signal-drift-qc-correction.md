---
lng_pair: id_metabolomics_signal_drift_qc_correction
title: "Signal drift in metabolomics: correcting with pooled QCs without fooling yourself"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "metabolomics", "quality control", "batch effect", "LOESS", "r"]
img: ":metabolomics-signal-drift-qc-correction/span-curves-1.png"
date: 2022-09-10 09:00:00 -0600
meta_modify_date: 2022-09-10 09:00:00 -0600
meta_description: "QC-based LOESS drift correction for metabolomics, written by hand, and why QC RSD on the fitted QCs rewards overfitting."
---

### Introduction

<!-- outline-start -->In a long mass spectrometry run, the same sample gives a smaller signal at injection 100 than at injection 1: the ion source gets dirty, the column ages, and a new batch on a new day starts from a different level. The standard fix is to inject a pooled quality control (QC) sample every few injections, fit a smooth curve through the QC intensities of each feature, and divide it out.<!-- outline-end --> The method (QC-RLSC, quality control-based robust LOESS signal correction) is simple, but it has one knob, how flexible the curve is, and the number most people use to judge the result, the QC relative standard deviation, will always tell you to make the curve more flexible.

> If a correction makes the QCs look perfect, has it removed the drift, or has it just memorised the QCs?

In this post we simulate a run where we know the drift and the biology, write the LOESS fit by hand, correct the data with different amounts of flexibility, and score each against the truth. Then we use a public run of 172 injections in 8 batches to see what the same checks say on real data.

### Background

For feature $$i$$ measured at injection $$t$$, a simple model of the log intensity is

$$
y_i(t) = \mu_i + \beta_i(t) + \varepsilon_{i}(t)
$$

where $$\mu_i$$ is the biological signal we care about, $$\beta_i(t)$$ is the drift (a smooth function of injection order, with a jump between batches) and $$\varepsilon_i(t)$$ is measurement noise. A pooled QC is the same material every time, so for QC injections $$\mu_i$$ is constant and any change is drift plus noise. QC-RLSC estimates $$\hat\beta_i(t)$$ from the QCs only and corrects every injection:

$$
y_i^{corr}(t) = y_i(t) - \hat\beta_i(t) + \text{median}(y_i^{QC})
$$

On the raw (not log) scale this is dividing by the fitted curve and multiplying by the median QC intensity.

The usual quality measure is the relative standard deviation (RSD, also called CV) of each feature over the QC injections, and a common rule is to keep features with QC RSD below 20–30% (Broadhurst et al. 2018).

#### Intuitive explanation of LOESS

LOESS fits a separate small regression around every point where we want a prediction. To predict at injection $$t_0$$ it

1.  takes the $$q = \lfloor \alpha n \rfloor$$ QCs closest to $$t_0$$, where $$n$$ is the number of QCs and $$\alpha$$ is the **span**;
2.  weights them by distance with the tricube function, $$w = (1 - (d/h)^3)^3$$, where $$h$$ is the distance to the farthest of the $$q$$ points (so the farthest one gets weight 0);
3.  fits a weighted quadratic and reads off its value at $$t_0$$.

A small span uses few, nearby QCs: the curve can bend sharply, and it follows the noise. A span of 1 uses all QCs: the curve is smooth, and may miss real bends. Lets check that this is all `loess()` does, on 11 QCs with some drift.

``` r
set.seed(1)
t_qc <- c(seq(1, 55, by = 6), 60)                 # QC injection positions
y_qc <- -0.6 * (t_qc / 60)^1.5 + rnorm(length(t_qc), 0, 0.1)
loess_by_hand <- function(t0, t, y, span) {
  d <- abs(t - t0)
  h <- sort(d)[floor(length(t) * span)]           # distance to the q-th nearest QC
  w <- ifelse(d < h, (1 - (d / h)^3)^3, 0)        # tricube weights
  predict(lm(y ~ t + I(t^2), weights = w), data.frame(t = t0))
}
t0 <- c(10, 33, 58)
fit <- loess(y_qc ~ t_qc, span = 0.75, degree = 2, surface = "direct")
rbind(by_hand  = sapply(t0, loess_by_hand, t = t_qc, y = y_qc, span = 0.75),
      built_in = predict(fit, data.frame(t_qc = t0)))
```

    ##                   1          1          1
    ## by_hand  -0.0279007 -0.2570604 -0.4864357
    ## built_in -0.0279007 -0.2570604 -0.4864357

Identical. (`surface = "direct"` asks `loess()` to compute the local fit at every point exactly, instead of interpolating between a few of them; with tens of QCs it costs nothing.)

### Simulating a run where we know the drift and the biology

The setup:

- 300 features measured in 2 batches of 60 injections; in each batch a pooled QC is injected at positions 1, 7, 13, … 55 and 60 (11 QCs), and the other 49 injections are study samples, randomly from group A or B.
- 30 features (10%) truly differ between groups by ±0.3 log2 (about 1.25-fold), a modest effect that drift can hide.
- Drift: within a batch each feature loses between 15% and 50% of its signal along the run, with a wobble of up to 0.4 log2 on top (1.5 cycles per batch), and each batch starts from its own level.
- Measurement noise of about 7% (0.1 on the log2 scale); biological variation between samples of 0.25 log2.

{% capture text-capture %}

``` r
set.seed(2022)
n_feat <- 300; batch_len <- 60
run <- data.frame(batch = rep(1:2, each = batch_len), pos = rep(1:batch_len, 2))
run$order <- seq_len(nrow(run))
run$type  <- ifelse(run$pos %in% c(seq(1, 55, by = 6), 60), "QC", "sample")
run$group <- NA
run$group[run$type == "sample"] <- sample(rep(c("A", "B"), length.out = sum(run$type == "sample")))

mu     <- rnorm(n_feat, 16, 2)                               # feature level (log2)
effect <- rep(0, n_feat); de <- sample(n_feat, 30)
effect[de] <- sample(c(-0.3, 0.3), 30, replace = TRUE)       # group B minus group A

# biology: what we would measure without drift or noise
bio <- sapply(seq_len(nrow(run)), function(j) {
  if (run$type[j] == "QC") mu + effect / 2                    # the pool sits between the groups
  else mu + effect * (run$group[j] == "B") + rnorm(n_feat, 0, 0.25)
})

loss   <- runif(n_feat, log2(1 / 0.85), log2(1 / 0.5))       # 15% to 50% signal loss per batch
wobble <- runif(n_feat, 0, 0.4); phase <- runif(n_feat, 0, 2 * pi)
offset <- matrix(rnorm(n_feat * 2, 0, 0.4), n_feat)          # batch starting levels
drift <- sapply(seq_len(nrow(run)), function(j) {
  tb <- run$pos[j] / batch_len
  -loss * tb^1.5 + wobble * sin(2 * pi * tb * 1.5 + phase) + offset[, run$batch[j]]
})
y <- bio + drift + matrix(rnorm(length(bio), 0, 0.1), n_feat)
dimnames(y) <- list(paste0("feat", seq_len(n_feat)), paste0("inj", run$order))
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-simulate" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
dim(y)
```

    ## [1] 300 120

``` r
table(run$type, run$batch)
```

    ##         
    ##           1  2
    ##   QC     11 11
    ##   sample 49 49

``` r
table(run$group[run$type == "sample"])
```

    ## 
    ##  A  B 
    ## 49 49

#### What drift does to the data

Lets look at the data the way it usually gets looked at first: a PCA of all injections.

``` r
qc <- run$type == "QC"
pca_raw <- prcomp(t(y), scale. = TRUE)
round(cor(pca_raw$x[, 1:2], cbind(order = run$order, batch = run$batch)), 2)
```

    ##     order batch
    ## PC1  0.78  0.99
    ## PC2  0.62  0.15

![fig 1: PCA of the raw simulated run. Each point is an injection; QCs are the same material and should sit on top of each other.](:metabolomics-signal-drift-qc-correction/pca-raw-plot-1.png)

*fig 1: PCA of the raw simulated run. Each point is an injection; QCs are the same material and should sit on top of each other.*

The first two components follow injection order and batch, not the groups, and the QCs are spread over the whole plot. The QC RSD tells the same story:

``` r
rsd <- function(m) apply(2^m, 1, function(v) sd(v) / mean(v))   # on the raw scale
summary(rsd(y[, qc]))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ## 0.06782 0.21534 0.25254 0.27157 0.30894 0.64229

### QC-RLSC, step by step

#### Steps:

##### 1. For each feature and batch, fit LOESS to the QC intensities against injection order

##### 2. Predict the drift at every injection of that batch, samples included

##### 3. Subtract it, and add back the feature's median QC level over the whole run (this also removes the batch steps)

``` r
# fit a curve to QC values v at positions t, predict it at positions t_new
trend_loess <- function(v, t, t_new, span) {
  fit <- suppressWarnings(loess(v ~ t, data = data.frame(v = v, t = t), span = span,
                                degree = 2, surface = "direct"))
  predict(fit, data.frame(t = t_new))
}
qcrlsc <- function(y, run, span = 0.75, by_batch = TRUE) {
  groups <- if (by_batch) split(seq_len(ncol(y)), run$batch) else list(seq_len(ncol(y)))
  out <- y
  for (g in groups) {
    q <- g[run$type[g] == "QC"]
    for (i in seq_len(nrow(y))) {
      trend <- trend_loess(y[i, q], run$order[q], run$order[g], span)
      out[i, g] <- y[i, g] - trend          # the drift is gone, and so is this batch's level
    }
  }
  out + apply(y[, run$type == "QC"], 1, median)   # one common level: the median QC over the run
}
y_corr <- qcrlsc(y, run, span = 0.75)
summary(rsd(y_corr[, qc]))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ## 0.02837 0.05148 0.05902 0.05926 0.06578 0.09480

The median QC RSD dropped from 25.3% to 5.9%. That looks like success, but notice what we did: we fitted the curve to these QCs and then measured how close these QCs are to it.

### The span problem: QC RSD rewards overfitting

Because this is a simulation, we can measure three things for any span:

- **QC RSD, in-sample**: the usual number, on the QCs used for the fit.
- **QC RSD, held out**: leave each QC out in turn, fit the curve on the others, and correct the left-out QC. This is what the correction does to an injection it has not seen, which is exactly the situation of every study sample.
- **sample error**: how far the corrected study samples are from their true biological values (root mean squared error, log2), which we can only know in a simulation.

{% capture text-capture %}

``` r
heldout_rsd <- function(y, run, span) {
  out <- matrix(NA, nrow(y), sum(run$type == "QC"))
  for (b in unique(run$batch)) {
    q <- which(run$batch == b & run$type == "QC")
    for (k in seq_along(q)) {
      fit_q <- q[-k]
      for (i in seq_len(nrow(y))) {
        trend <- trend_loess(y[i, fit_q], run$order[fit_q], run$order[q[k]], span)
        out[i, match(q[k], which(run$type == "QC"))] <- y[i, q[k]] - trend + median(y[i, fit_q])
      }
    }
  }
  # align batches on the held-out values themselves before computing the RSD
  for (b in unique(run$batch)) {
    cols <- which(run$batch[run$type == "QC"] == b)
    out[, cols] <- out[, cols] - apply(out[, cols], 1, median)
  }
  rsd(out)
}
sample_error <- function(y_c) {
  s <- run$type == "sample"
  e <- (y_c[, s] - bio[, s])
  sqrt(mean((e - rowMeans(e))^2))     # remove each feature's constant offset first
}
spans <- c(0.5, 0.6, 0.75, 0.9, 1)
scan <- t(sapply(spans, function(s) {
  yc <- qcrlsc(y, run, span = s)
  c(span = s, rsd_in_sample = median(rsd(yc[, qc])),
    rsd_held_out = median(heldout_rsd(y, run, s)), sample_error = sample_error(yc))
}))
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-span-scan" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
round(scan, 4)
```

    ##      span rsd_in_sample rsd_held_out sample_error
    ## [1,] 0.50        0.0183       0.1291       0.1249
    ## [2,] 0.60        0.0442       0.1274       0.1208
    ## [3,] 0.75        0.0590       0.1252       0.1203
    ## [4,] 0.90        0.0652       0.1253       0.1247
    ## [5,] 1.00        0.0827       0.1286       0.1426

``` r
c(uncorrected_sample_error = sample_error(y))
```

    ## uncorrected_sample_error 
    ##                0.4036989

``` r
best_span <- scan[which.min(scan[, "rsd_held_out"]), "span"]   # the span a held-out check would choose
```

The in-sample QC RSD falls steadily as the span shrinks, from 8.3% at span 1 to 1.8% at span 0.5, so it would always pick the most flexible curve. The truth disagrees. The corrected samples are closest to their real values at span 0.75, and both ends are worse: the stiffest curve cannot follow the wobble in the drift, and the most flexible one follows the noise in the QCs. The held-out QC RSD picks span 0.75 without knowing the truth (fig 2). It is never as low as the in-sample number, because it includes the measurement noise of the left-out QC, which no correction can remove; that is the honest size of the error left in a study sample. Note also how flat it is between 0.6 and 0.9: within that range the choice hardly matters.

![fig 2: what three different scores say about the span. Lower is better for all three; only the in-sample QC RSD keeps falling as the curve gets more flexible.](:metabolomics-signal-drift-qc-correction/span-curves-1.png)

*fig 2: what three different scores say about the span. Lower is better for all three; only the in-sample QC RSD keeps falling as the curve gets more flexible.*

#### Ignoring the batches

A second common mistake is to fit one curve over the whole run. LOESS is smooth by design, so it cannot follow the jump between batches.

``` r
y_global <- qcrlsc(y, run, span = 0.75, by_batch = FALSE)
round(c(per_batch = median(rsd(y_corr[, qc])), one_curve = median(rsd(y_global[, qc]))), 4)
```

    ## per_batch one_curve 
    ##    0.0590    0.1516

``` r
pc1_cor <- function(m) abs(cor(prcomp(t(m), scale. = TRUE)$x[, 1], run$batch))
round(c(raw = pc1_cor(y), one_curve = pc1_cor(y_global), per_batch = pc1_cor(y_corr)), 2)
```

    ##       raw one_curve per_batch 
    ##      0.99      0.25      0.05

The correlation of PC1 with batch shows how much batch structure is left: one curve over the run removes part of the drift but leaves the batch step.

#### Does the biology survive?

The point of the correction is to see the group difference. A t-test for every feature, B against A, on the study samples only:

``` r
test_groups <- function(m) {
  s <- run$type == "sample"; gB <- run$group[s] == "B"
  p <- apply(m[, s], 1, function(v) t.test(v[gB], v[!gB])$p.value)
  sig <- p.adjust(p, "BH") < 0.05
  c(found = sum(sig[de]) / length(de), false_pos = sum(sig[-de]))
}
bio_tab <- rbind(raw = test_groups(y),
                 one_curve = test_groups(y_global),
                 smallest_span = test_groups(qcrlsc(y, run, span = min(spans))),
                 held_out_choice = test_groups(qcrlsc(y, run, span = best_span)))
bio_tab
```

    ##                     found false_pos
    ## raw             0.6666667         0
    ## one_curve       0.9666667         0
    ## smallest_span   1.0000000         1
    ## held_out_choice 1.0000000         1

Without any correction only 67% of the true differences are found: the drift adds variance that hides a 1.25-fold change. One curve over the whole run, which leaves the batch step in, finds 97%. Every per-batch correction finds all of them here, with 1 false positive among the 270 unchanged features. For a two-group test with this many samples the span hardly matters. It shows up in the error left in each sample, which matters more when the corrected values feed something sensitive to noise, such as a correlation analysis.

### Does it hold on real data?

MTBLS79 (Kirwan et al. 2014) is a public direct-infusion mass spectrometry dataset made for exactly this question: serum from 10 cows and 10 sheep, each sample measured repeatedly, in 8 batches over 7 days, with pooled QCs in every batch. It has 172 injections and 2,488 features. I use the copy that ships with the `pmp` Bioconductor package, which keeps the injections in run order.

``` r
f <- "data/MTBLS79.rda"
if (!file.exists(f)) download.file(
  "https://raw.githubusercontent.com/computational-metabolomics/pmp/master/data/MTBLS79.rda", f)
load(f)
x  <- SummarizedExperiment::assay(MTBLS79)
cd <- as.data.frame(SummarizedExperiment::colData(MTBLS79))
dim(x)
```

    ## [1] 2488  172

``` r
table(cd$Class, cd$Batch)
```

    ##     
    ##       1  2  3  4  5  6  7  8
    ##   C   8 10 10  7  7  8  8  8
    ##   QC  7  4  4  4  5  5  5  4
    ##   S   8 10 10  9  5  7  9 10

`C` and `S` are cow and sheep samples, and `Class2` names the animal, so the same serum sample appears in several batches. With only 3 to 6 QCs per batch, a quadratic LOESS has very little to work with, so I compare four corrections of increasing flexibility, all fitted on the QCs of each batch: a batch offset only (the QC median), a straight line, and LOESS with span 1 and 0.75 (with at most 6 points, even span 1 is close to interpolation).

{% capture text-capture %}

``` r
qc_r <- cd$Class == "QC"
# keep features seen in every QC and in at least 90% of all injections, then log2
keep <- rowSums(is.na(x[, qc_r])) == 0 & rowMeans(!is.na(x)) >= 0.9
xr <- log2(x[keep, ])
xr[is.na(xr)] <- apply(xr, 1, min, na.rm = TRUE)[row(xr)[is.na(xr)]]   # few left; feature minimum
run_r <- data.frame(batch = as.integer(cd$Batch), order = seq_len(ncol(xr)),
                    type = ifelse(qc_r, "QC", "sample"))

correct_real <- function(m, how) {
  out <- m
  for (b in unique(run_r$batch)) {
    g <- which(run_r$batch == b); q <- g[run_r$type[g] == "QC"]
    for (i in seq_len(nrow(m))) {
      v <- m[i, q]; t <- run_r$order[q]; t_new <- run_r$order[g]
      trend <- switch(how,
        offset   = rep(median(v), length(g)),
        line     = predict(lm(v ~ t), data.frame(t = t_new)),
        loess1   = trend_loess(v, t, t_new, span = 1),
        loess075 = trend_loess(v, t, t_new, span = 0.75))
      out[i, g] <- m[i, g] - trend
    }
  }
  out + apply(m[, run_r$type == "QC"], 1, median)
}
# score that the correction never sees: agreement between repeat measurements of the same animal
replicate_rsd <- function(m) {
  s <- cd$Class != "QC"
  per_animal <- sapply(split(which(s), cd$Class2[s]), function(j) median(rsd(m[, j, drop = FALSE])))
  median(per_animal)
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-mtbls79-prep" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
dim(xr)
```

    ## [1] 1789  172

``` r
methods_r <- c(none = "none", offset = "offset", line = "line", loess_span1 = "loess1", loess_span075 = "loess075")
res_r <- t(sapply(methods_r, function(h) {
  m <- if (h == "none") xr else correct_real(xr, h)
  c(QC_RSD_in_sample = median(rsd(m[, qc_r])), replicate_RSD = replicate_rsd(m),
    PC1_batch_R2 = summary(lm(prcomp(t(m), scale. = TRUE)$x[, 1] ~ factor(run_r$batch)))$r.squared)
}))
round(res_r, 3)
```

    ##               QC_RSD_in_sample replicate_RSD PC1_batch_R2
    ## none                     0.220         0.225        0.195
    ## offset                   0.103         0.165        0.020
    ## line                     0.081         0.171        0.023
    ## loess_span1              0.042         0.187        0.025
    ## loess_span075            0.012         1.021        0.156

`PC1_batch_R2` is the share of the first principal component explained by batch: how much the biggest pattern in the data is still the batch.

The real data repeat the lesson of the simulation. The in-sample QC RSD improves with every step in flexibility, from 22.0% without correction to 1.2% for LOESS with span 0.75. The repeat measurements of the same animal, which no correction uses, say the opposite: they agree best after the simplest correction, a batch offset (16.5%, from 22.5%), and get worse with every step in flexibility, up to 102% for LOESS with span 0.75. The batch offset also removes almost all batch structure from the first principal component of all injections, QCs included (2% of it explained by batch, against 19% before).

Two things make flexible curves fail here. With 4 to 7 QCs per batch there is little information for a curve. And in several batches study samples were run before the first QC or after the last one, where a curve has to extrapolate:

``` r
sapply(split(seq_len(ncol(xr)), run_r$batch), function(g) {
  q <- g[run_r$type[g] == "QC"]
  sum(g < min(q) | g > max(q))      # study samples outside the QC range of their batch
})
```

    ## 1 2 3 4 5 6 7 8 
    ## 0 5 5 4 0 0 0 5

A quadratic extrapolated beyond its data can go anywhere, and those samples carry the damage. Fig 3 shows the batch-offset correction. Before it, species separates the samples along PC1, but batches 7 and 8 form clusters of their own along PC2 and split each species in two. After it, the batches overlap and species is the only structure left.

![fig 3: MTBLS79, PCA of the study samples before and after the per-batch QC offset correction, coloured by batch (left) and species (right).](:metabolomics-signal-drift-qc-correction/mtbls79-pca-1.png)

*fig 3: MTBLS79, PCA of the study samples before and after the per-batch QC offset correction, coloured by batch (left) and species (right).*

### Conclusion

QC-based drift correction works, but the QC RSD on the QCs you fitted is not a fair judge of it: it improves with every bit of extra flexibility, in the simulation and in real data, while the error in the study samples does not. Judge the correction on injections it did not see. Leave QCs out in turn, or use repeated study samples when the design has them, and pick the simplest correction that does well on those. Fit per batch, put QCs at the start and the end of every batch so the curve never has to extrapolate, and with only a handful of QCs per batch prefer a batch offset or a straight line to a curve.

| Check | What it tells you | Trust it for choosing the correction? |
|------------------------|------------------------|------------------------|
| QC RSD on the fitted QCs | how well the curve matches the QCs it was fitted to | no, it always prefers the most flexible curve |
| QC RSD on held-out QCs | how well the correction works on an injection it has not seen | yes |
| agreement of repeated study samples | the same, on real biology | yes, when the design has repeats |
| PCA coloured by injection order and batch | whether drift or batch is still the main pattern | yes, as a sanity check |

### References:

- Dunn WB, Broadhurst D, Begley P, et al. 2011. Procedures for large-scale metabolic profiling of serum and plasma using gas chromatography and liquid chromatography coupled to mass spectrometry. Nature Protocols 6:1060–1083. <https://doi.org/10.1038/nprot.2011.335>
- Broadhurst D, Goodacre R, Reinke SN, et al. 2018. Guidelines and considerations for the use of system suitability and quality control samples in mass spectrometry assays applied in untargeted clinical metabolomic studies. Metabolomics 14:72. <https://doi.org/10.1007/s11306-018-1367-3>
- Kirwan JA, Weber RJM, Broadhurst DI, Viant MR. 2014. Direct infusion mass spectrometry metabolomics dataset: a benchmark for data processing and quality control. Scientific Data 1:140012. <https://doi.org/10.1038/sdata.2014.12>
- Cleveland WS, Devlin SJ. 1988. Locally weighted regression: an approach to regression analysis by local fitting. Journal of the American Statistical Association 83:596–610. <https://doi.org/10.1080/01621459.1988.10478639>
