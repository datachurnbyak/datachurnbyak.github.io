---
lng_pair: id_methylation_beta_vs_m_values
title: "Beta values or M-values? Statistics on a bounded methylation scale"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["methylation", "450k", "limma", "minfi", "statistics", "r"]
img: ":methylation-beta-vs-m-values/fpr-sim-fig-1.png"
date: 2026-12-20 09:07:00 -0600
meta_modify_date: 2026-12-20 09:07:00 -0600
meta_description: "Beta values are easy to read but squeezed near 0 and 1. A simulation with known truth and two public 450k data sets show where limma on beta goes wrong, and why the advice is test on M, report delta-beta."
---

### Introduction

<!-- outline-start -->A methylation array measures two intensities for every CpG, one from the methylated and one from the unmethylated version of the probe, and we summarise them as a single number. The beta value is the fraction methylated, between 0 and 1, and everyone can read it. The M-value is a log ratio that nobody can read, but statisticians keep recommending it. The difference matters most for the CpGs near 0 and 1, which on the 450k array (Bibikova et al. 2011) are most of them.<!-- outline-end -->

> If I run limma on beta values, which CpGs do I lose? Does a plain t-test care which scale I use? And if I test on M-values, what do I put in the paper?

Du et al. (2010) compared the two and gave the advice that most pipelines still follow: test on M-values, report beta. In this post we take that advice apart. We first simulate methylated and unmethylated intensities where we know the true methylation of every CpG, look at how the variance depends on the mean on each scale, and then count false positives and missed CpGs for t-tests and limma on each scale. Then we check the same on two public 450k data sets, using the X chromosome as a positive control.

### Background

For CpG $$j$$ in sample $$i$$ the array gives a methylated intensity $$M_{ij}$$ and an unmethylated intensity $$U_{ij}$$ (to keep the two Ms apart, I write $$\mathrm{Meth}$$ and $$\mathrm{Unmeth}$$ in the code). The two summaries, with the offsets used by Du et al. (2010), are

$$
\beta_{ij} = \frac{M_{ij}}{M_{ij} + U_{ij} + 100}, \qquad
\mathrm{M}_{ij} = \log_2 \frac{M_{ij} + 1}{U_{ij} + 1}.
$$

The offset of 100 keeps beta stable when both intensities are tiny, and the 1 keeps the log away from zero. Without the offsets the two are tied by the logit function:

$$
\mathrm{M} = \log_2 \frac{\beta}{1 - \beta}, \qquad
\beta = \frac{2^{\mathrm{M}}}{2^{\mathrm{M}} + 1}.
$$

So the M-value is the logit of beta, in base 2. Its derivative tells us how a small spread on one scale becomes a spread on the other:

$$
\frac{d\beta}{d\mathrm{M}} = \ln 2 \, \beta (1 - \beta)
\quad \Rightarrow \quad
\mathrm{sd}(\beta) \approx \ln 2 \, \beta (1 - \beta) \, \mathrm{sd}(\mathrm{M}).
$$

#### Intuitive explanation of the squeeze

The term $$\beta(1-\beta)$$ is 0.25 at $$\beta = 0.5$$ and 0.0475 at $$\beta = 0.05$$. If the biological and technical noise is about the same size on the M scale for every CpG, then on the beta scale it is five times smaller near 0 and 1 than in the middle. That is not a problem for a test that looks at one CpG at a time. It is a problem for any method that assumes the CpGs share a common variance, and limma's empirical Bayes step does exactly that: it borrows strength across CpGs by pulling every CpG's variance towards a common value.

### Simulating arrays where we know the methylation

Each CpG gets a true level $$\mu_j$$ on the logit scale. Each sample varies around it with a biological standard deviation of 0.25 logits, and a group effect $$\delta_j$$ can shift one group. That gives the true methylated fraction $$\theta_{ij}$$. The probe's brightness varies from array to array, both channels get a little multiplicative noise, and both get an additive background of about 400 counts. These numbers are roughly what the public data below show.

``` r
simulate_arrays <- function(mu, group, delta = 0, tau = 0.25) {
  p <- length(mu); n <- length(group)
  eta <- mu + outer(rep(delta, length.out = p), group) + matrix(rnorm(p * n, 0, tau), p)
  theta <- plogis(eta)                                            # true methylated fraction
  total <- matrix(exp(rnorm(p * n, log(10000), 0.35)), p)         # probe brightness on this array
  noise <- function() matrix(exp(rnorm(p * n, 0, 0.1)), p)        # channel-specific noise
  background <- function() matrix(rgamma(p * n, shape = 8, rate = 8 / 400), p)
  list(theta = theta,
       Meth = theta * total * noise() + background(),
       Unmeth = (1 - theta) * total * noise() + background())
}
to_beta <- function(Meth, Unmeth) Meth / (Meth + Unmeth + 100)
to_M <- function(Meth, Unmeth) log2((Meth + 1) / (Unmeth + 1))
```

First 20,000 CpGs on 40 arrays from one group, with true levels spread evenly on the logit scale from 2% to 98% methylated:

``` r
set.seed(2023)
p <- 20000
mu <- runif(p, qlogis(0.02), qlogis(0.98))
one <- simulate_arrays(mu, group = rep(0, 40))
beta1 <- to_beta(one$Meth, one$Unmeth)
M1 <- to_M(one$Meth, one$Unmeth)
round(cbind(Meth = one$Meth[1:5, 1], Unmeth = one$Unmeth[1:5, 1], theta = one$theta[1:5, 1],
            beta = beta1[1:5, 1], M = M1[1:5, 1]), 3)
```

    ##          Meth   Unmeth theta  beta      M
    ## [1,] 4670.459 3372.515 0.541 0.574  0.470
    ## [2,] 2455.585 8009.262 0.225 0.232 -1.705
    ## [3,]  558.907 6045.301 0.055 0.083 -3.433
    ## [4,] 2081.717 6245.100 0.295 0.247 -1.584
    ## [5,]  448.787 5977.239 0.029 0.069 -3.732

#### The mean–variance relation on each scale

``` r
mv <- data.frame(mean_beta = rowMeans(beta1), sd_beta = apply(beta1, 1, sd), sd_M = apply(M1, 1, sd))
mv$bin <- cut(mv$mean_beta, seq(0, 1, 0.1))
mv_tab <- aggregate(cbind(sd_beta, sd_M) ~ bin, data = mv, FUN = median)
mv_tab$ratio <- mv_tab$sd_beta / mv_tab$sd_M
mv_tab[, -1] <- round(mv_tab[, -1], 3)
mv_tab
```

    ##          bin sd_beta  sd_M ratio
    ## 1    (0,0.1]   0.020 0.426 0.048
    ## 2  (0.1,0.2]   0.031 0.372 0.083
    ## 3  (0.2,0.3]   0.048 0.376 0.126
    ## 4  (0.3,0.4]   0.059 0.380 0.155
    ## 5  (0.4,0.5]   0.064 0.383 0.167
    ## 6  (0.5,0.6]   0.064 0.382 0.166
    ## 7  (0.6,0.7]   0.057 0.377 0.152
    ## 8  (0.7,0.8]   0.046 0.372 0.125
    ## 9  (0.8,0.9]   0.030 0.376 0.081
    ## 10   (0.9,1]   0.022 0.437 0.050

The standard deviation of beta goes from 0.02 in the lowest bin to 0.064 in the middle and back down, a factor of 3.2. The standard deviation of M stays between 0.372 and 0.437. It rises a little at the edges, because there the methylated (or unmethylated) channel is mostly background and the background noise is large relative to the signal.

![fig 1: standard deviation against mean beta for 20,000 simulated CpGs on 40 arrays; the red curve is the logit-link prediction ln2 beta(1 - beta) times the median sd of M](:methylation-beta-vs-m-values/mean-var-sim-fig-1.png)

*fig 1: standard deviation against mean beta for 20,000 simulated CpGs on 40 arrays; the red curve is the logit-link prediction ln2 beta(1 - beta) times the median sd of M*

#### By hand: the logit link

Without the offsets the two scales are the same information, and beta is exactly the inverse logit of M in base 2:

``` r
b0 <- one$Meth / (one$Meth + one$Unmeth)
M0 <- log2(one$Meth / one$Unmeth)
all.equal(b0, 2^M0 / (2^M0 + 1))
```

    ## [1] TRUE

``` r
all.equal(b0, plogis(M0 * log(2)))
```

    ## [1] TRUE

With the offsets the match is close but not exact; beta comes out a little smaller, because of the 100 in its denominator:

``` r
summary(as.vector(beta1 - 2^M1 / (2^M1 + 1)))
```

    ##       Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
    ## -3.372e-02 -7.227e-03 -4.223e-03 -4.770e-03 -1.528e-03 -8.302e-05

And the delta method from the Background predicts the beta standard deviation of each CpG from its M standard deviation:

``` r
mv$sd_beta_pred <- log(2) * mv$mean_beta * (1 - mv$mean_beta) * mv$sd_M
round(c(correlation = cor(mv$sd_beta, mv$sd_beta_pred),
        median_ratio = median(mv$sd_beta / mv$sd_beta_pred)), 3)
```

    ##  correlation median_ratio 
    ##        0.998        0.981

The prediction explains the beta spread almost perfectly. So the inverted U in fig 1 is not something about the biology; it is the logit squeeze applied to noise that is roughly constant on the M scale.

### Testing on each scale, with the truth known

Now two groups. 30,000 CpGs, of which 10% have a real difference between the groups: a shift of 0.8 logits up or down, which multiplies the odds of methylation by about 2.2 (a change of 1.15 in M). Near 0.05 that moves beta by about 0.05; in the middle by about 0.2. The other 90% have no difference at all, so every hit among them is a false positive.

For each data set I run four tests on the group coefficient:

-   an ordinary t-test for each CpG, on beta and on M (no information shared between CpGs);
-   limma with `eBayes()` (Smyth 2004; Ritchie et al. 2015), on beta and on M;
-   limma with `eBayes(trend = TRUE)` on beta, which lets the prior variance depend on the mean.

The CpGs are split by their baseline methylation into near 0 (below 0.15), middle, and near 1 (above 0.85). False positive rate is the share of the null CpGs with p &lt; 0.05. Power is the share of the real differences found at a Benjamini–Hochberg FDR of 5% (computed over all CpGs together, as one would in practice). Five data sets each for 3 against 3 and 10 against 10 arrays.

{% capture text-capture %}

``` r
library(limma)
ttest_p <- function(Y, design) {                           # ordinary t-test, CpG by CpG
  fit <- lmFit(Y, design)
  t <- fit$coefficients[, 2] / (fit$stdev.unscaled[, 2] * fit$sigma)
  2 * pt(-abs(t), fit$df.residual)
}
run_tests <- function(Y_beta, Y_M, design) {
  list(`t-test, beta` = ttest_p(Y_beta, design),
       `t-test, M` = ttest_p(Y_M, design),
       `limma, beta` = eBayes(lmFit(Y_beta, design))$p.value[, 2],
       `limma, M` = eBayes(lmFit(Y_M, design))$p.value[, 2],
       `limma-trend, beta` = eBayes(lmFit(Y_beta, design), trend = TRUE)$p.value[, 2])
}
score <- function(pv, is_dm, bin) {
  do.call(rbind, lapply(names(pv), function(m) {
    found <- p.adjust(pv[[m]], "BH") < 0.05
    data.frame(method = m, bin = levels(bin),
               fpr = as.vector(tapply(pv[[m]][!is_dm] < 0.05, bin[!is_dm], mean)),
               power = as.vector(tapply(found[is_dm], bin[is_dm], mean)))
  }))
}
set.seed(2023)
p2 <- 30000
mu2 <- runif(p2, qlogis(0.02), qlogis(0.98))
is_dm <- seq_len(p2) <= 0.1 * p2
delta <- ifelse(is_dm, 0.8 * sample(c(-1, 1), p2, replace = TRUE), 0)
bin3 <- cut(plogis(mu2), c(0, 0.15, 0.85, 1), labels = c("near 0", "middle", "near 1"))
bin10 <- cut(plogis(mu2), seq(0, 1, 0.1))
sim_res <- list(); sim_fine <- list()
for (n in c(3, 10)) for (r in 1:5) {
  group <- rep(0:1, each = n)
  x <- simulate_arrays(mu2, group, delta)
  design <- model.matrix(~ group)
  pv <- run_tests(to_beta(x$Meth, x$Unmeth), to_M(x$Meth, x$Unmeth), design)
  sim_res[[length(sim_res) + 1]] <- cbind(n_per_group = n, rep = r, score(pv, is_dm, bin3))
  if (n == 3) sim_fine[[r]] <- cbind(rep = r, score(pv, is_dm, bin10))
}
sim_res <- do.call(rbind, sim_res); sim_fine <- do.call(rbind, sim_fine)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-sim-tests" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
sim_sum <- aggregate(cbind(fpr, power) ~ method + bin + n_per_group, data = sim_res, FUN = mean)
sim_sum$bin <- factor(sim_sum$bin, levels = levels(bin3))
sim_sum$method <- factor(sim_sum$method, levels = names(pv))
tab_of <- function(n, what) round(xtabs(as.formula(paste(what, "~ method + bin")),
                                        data = sim_sum[sim_sum$n_per_group == n, ]), 3)
list(false_positive_rate_3_vs_3 = tab_of(3, "fpr"), power_3_vs_3 = tab_of(3, "power"),
     false_positive_rate_10_vs_10 = tab_of(10, "fpr"), power_10_vs_10 = tab_of(10, "power"))
```

    ## $false_positive_rate_3_vs_3
    ##                    bin
    ## method              near 0 middle near 1
    ##   t-test, beta       0.049  0.050  0.049
    ##   t-test, M          0.051  0.050  0.051
    ##   limma, beta        0.017  0.094  0.020
    ##   limma, M           0.057  0.041  0.055
    ##   limma-trend, beta  0.050  0.048  0.048
    ## 
    ## $power_3_vs_3
    ##                    bin
    ## method              near 0 middle near 1
    ##   t-test, beta       0.000  0.000  0.000
    ##   t-test, M          0.000  0.000  0.000
    ##   limma, beta        0.014  0.184  0.013
    ##   limma, M           0.174  0.460  0.183
    ##   limma-trend, beta  0.188  0.478  0.168
    ## 
    ## $false_positive_rate_10_vs_10
    ##                    bin
    ## method              near 0 middle near 1
    ##   t-test, beta       0.051  0.049  0.048
    ##   t-test, M          0.051  0.049  0.049
    ##   limma, beta        0.038  0.063  0.037
    ##   limma, M           0.058  0.041  0.056
    ##   limma-trend, beta  0.053  0.049  0.048
    ## 
    ## $power_10_vs_10
    ##                    bin
    ## method              near 0 middle near 1
    ##   t-test, beta       0.618  0.987  0.587
    ##   t-test, M          0.637  0.989  0.657
    ##   limma, beta        0.587  0.994  0.573
    ##   limma, M           0.763  0.998  0.772
    ##   limma-trend, beta  0.697  0.998  0.661

Three things stand out in the tables.

The ordinary t-test does not care which scale we use: with 3 arrays per group its false positive rate is 4.9% on beta and 5.1% on M near 0, and close to 5% everywhere. Each CpG is tested against its own variance, so it does not matter that the variance differs between CpGs. It finds almost nothing at 3 against 3 (4 degrees of freedom per CpG are too few to pass an FDR correction over 30,000 tests), which is why nobody uses it there. With 10 per group it works, and the scale starts to matter a little even here: near 1 the t-test on M finds 66% of the real differences and the t-test on beta 59%. Near the boundary the two groups have different spreads on the beta scale and the values are skewed, which costs the t-test a little.

limma on beta values is wrong in both directions at once. Near 0 and 1 its false positive rate is 1.7% and 2.0% instead of 5%, and it finds 1% of the real differences near 0, against 17% for limma on M. In the middle its false positive rate is 9.4%, above the nominal 5%. With 10 arrays per group the gap shrinks but stays: near 0, limma on beta finds 59% and limma on M 76%.

limma on M keeps the false positive rate near 5% in every bin (5.7% near 0, 4.1% in the middle). It is not perfect: the M-value variance rises a little at the edges (fig 1), so it is slightly liberal there and slightly conservative in the middle. limma-trend on beta lands in the same place (power near 0 of 19% against 17% for limma on M at 3 against 3; 70% against 76% at 10 against 10), because it fixes the very thing that goes wrong with plain limma on beta.

![fig 2: false positive rate at p &lt; 0.05 by the CpG's baseline methylation, 3 against 3 simulated arrays (mean of five data sets); the dashed line is the nominal 5%](:methylation-beta-vs-m-values/fpr-sim-fig-1.png)

*fig 2: false positive rate at p &lt; 0.05 by the CpG's baseline methylation, 3 against 3 simulated arrays (mean of five data sets); the dashed line is the nominal 5%*

Fig 2 shows the shape: the false positive rate of limma on beta follows the same arch as the beta standard deviation in fig 1, while the other methods stay within about 1.5 percentage points of the dashed line.

### Why limma on beta fails

limma fits each CpG separately and gets a residual variance $$s_j^2$$ on $$d$$ degrees of freedom. Then `eBayes()` assumes that the true variances of all CpGs come from one scaled inverse chi-square distribution with $$d_0$$ degrees of freedom and scale $$s_0^2$$, estimates $$d_0$$ and $$s_0^2$$ from all CpGs, and replaces each variance by a weighted average (Smyth 2004):

$$
\tilde{s}_j^2 = \frac{d_0 s_0^2 + d \, s_j^2}{d_0 + d}.
$$

The moderated t-statistic uses $$\tilde{s}_j$$ in place of $$s_j$$. On the beta scale there is not one common variance: the CpGs near 0 and 1 have a much smaller one. Pulling them towards $$s_0^2$$ inflates their variance, so their t-statistics shrink (too few hits, too little power); pulling the middle CpGs down makes their t-statistics too large (too many false positives).

Lets compute the moderated variance by hand for one simulated data set with 3 arrays per group and compare it with limma:

``` r
set.seed(7)
group <- rep(0:1, each = 3)
x <- simulate_arrays(mu2, group, delta)
design <- model.matrix(~ group)
fit_b <- eBayes(lmFit(to_beta(x$Meth, x$Unmeth), design))
fit_m <- eBayes(lmFit(to_M(x$Meth, x$Unmeth), design))
post_by_hand <- function(fit) (fit$df.prior * fit$s2.prior + fit$df.residual * fit$sigma^2) / (fit$df.prior + fit$df.residual)
c(beta = all.equal(post_by_hand(fit_b), fit_b$s2.post), M = all.equal(post_by_hand(fit_m), fit_m$s2.post))
```

    ## beta    M 
    ## TRUE TRUE

``` r
rbind(beta = c(d0 = fit_b$df.prior, s0 = sqrt(fit_b$s2.prior)),
      M = c(d0 = fit_m$df.prior, s0 = sqrt(fit_m$s2.prior)))
```

    ##              d0         s0
    ## beta   3.461712 0.02984026
    ## M    149.627411 0.39486080

On the M scale the CpG variances really are similar, so limma estimates a prior worth 150 degrees of freedom and shrinks each CpG's variance strongly towards a value that suits all of them. On the beta scale it sees a wide spread of variances, estimates only 3.5 prior degrees of freedom, and still moves every CpG towards one $$s_0$$ of 0.03, which is the typical spread of a CpG in the middle. How much does that change each CpG's standard deviation?

``` r
shrink <- data.frame(bin = bin3,
                     beta = sqrt(fit_b$s2.post / fit_b$sigma^2),
                     M = sqrt(fit_m$s2.post / fit_m$sigma^2))
aggregate(cbind(beta = round(beta, 3), M = round(M, 3)) ~ bin, data = shrink, FUN = median)
```

    ##      bin  beta      M
    ## 1 near 0 1.196 1.0600
    ## 2 middle 0.842 1.1315
    ## 3 near 1 1.147 1.0575

![fig 3: moderated standard deviation divided by the CpG's own standard deviation, against baseline methylation (one simulated data set, 3 against 3); above 1 means limma made the CpG look noisier](:methylation-beta-vs-m-values/shrink-fig-1.png)

*fig 3: moderated standard deviation divided by the CpG's own standard deviation, against baseline methylation (one simulated data set, 3 against 3); above 1 means limma made the CpG look noisier*

Near 0 limma on beta makes the typical CpG 1.2 times noisier than its own data say, and in the middle it makes it 1.19 times quieter (fig 3). On the M scale the correction is about the same everywhere (1.06, 1.13, 1.06 from near 0 to near 1). It sits a little above 1 because a variance estimated from 4 degrees of freedom is more often too small than too large, and the prior pulls those up; that is the noise in the variance estimate being removed, which is what empirical Bayes is for.

This is also why `eBayes(trend = TRUE)` rescues the beta values: it lets $$s_0^2$$ follow a smooth curve in the CpG's average level (Sartor et al. 2006), so each CpG is shrunk towards CpGs like itself. Testing on M does the same job by making the variances similar in the first place.

### A better approach: test on M, report delta-beta

The M-value result is hard to report. A logFC of 1 on the M scale means the odds of methylation doubled; nobody reading a paper knows what that means for the fraction of methylated cells, and the answer depends on where the CpG starts:

``` r
base_beta <- c(0.02, 0.05, 0.2, 0.5, 0.8, 0.95)
after <- function(b, dM) { m <- log2(b / (1 - b)) + dM; 2^m / (2^m + 1) }
data.frame(baseline_beta = base_beta,
           delta_beta_if_dM_1 = round(after(base_beta, 1) - base_beta, 3),
           delta_beta_if_dM_2 = round(after(base_beta, 2) - base_beta, 3))
```

    ##   baseline_beta delta_beta_if_dM_1 delta_beta_if_dM_2
    ## 1          0.02              0.019              0.055
    ## 2          0.05              0.045              0.124
    ## 3          0.20              0.133              0.300
    ## 4          0.50              0.167              0.300
    ## 5          0.80              0.089              0.141
    ## 6          0.95              0.024              0.037

The same change of 1 on the M scale is a change of 0.019 in beta at a baseline of 0.02 and of 0.167 at 0.5. So the M-value is the right scale for the test and the wrong one for the reader. The fix is to use each for what it is good at.

#### Steps:

##### 1. Compute both scales from the intensities

Use the same offsets for every array, and keep both matrices.

##### 2. Test on M

Fit the design with limma on the M-values and use the moderated p-values.

##### 3. Report delta-beta next to it

Take the difference of the group means on the beta scale for every CpG and put it in the results table beside the p-value. On the simulated data from above:

``` r
beta_x <- to_beta(x$Meth, x$Unmeth)
res <- topTable(fit_m, coef = 2, number = Inf, sort.by = "none")
res$delta_beta <- rowMeans(beta_x[, group == 1]) - rowMeans(beta_x[, group == 0])
res$true_delta_beta <- plogis(mu2 + delta) - plogis(mu2)
res$baseline <- plogis(mu2)
hits <- res[res$adj.P.Val < 0.05, ]
round(head(hits[order(hits$P.Value), c("baseline", "logFC", "delta_beta", "true_delta_beta", "adj.P.Val")]), 3)
```

    ##      baseline  logFC delta_beta true_delta_beta adj.P.Val
    ## 383     0.273 -2.124     -0.228          -0.129         0
    ## 2564    0.236  2.132      0.305           0.171         0
    ## 2336    0.748 -2.137     -0.328          -0.177         0
    ## 1830    0.439  2.071      0.333           0.196         0
    ## 2851    0.662  2.039      0.241           0.151         0
    ## 2290    0.438  1.943      0.319           0.196         0

The `logFC` column is the change in M and `delta_beta` the change a reader understands. In this first look both are larger than the true change: with 3 arrays per group, the CpGs that reach the top of the list are the ones whose noise happened to point the same way as the effect (the winner's curse). Every simulated difference is the same size on the M scale, so what matters is how the two columns behave across the range:

``` r
hits$bin <- bin3[res$adj.P.Val < 0.05]
by_bin <- sapply(split(hits, hits$bin), function(h) c(hits = nrow(h),
  median_abs_logFC = median(abs(h$logFC)), median_abs_delta_beta = median(abs(h$delta_beta)),
  median_abs_true_delta_beta = median(abs(h$true_delta_beta))))
round(by_bin, 3)
```

    ##                             near 0  middle  near 1
    ## hits                       208.000 634.000 186.000
    ## median_abs_logFC             1.171   1.242   1.157
    ## median_abs_delta_beta        0.083   0.182   0.088
    ## median_abs_true_delta_beta   0.060   0.170   0.064

The hits have about the same logFC everywhere (1.17, 1.24, 1.16 from near 0 to near 1), as they should, because every simulated difference is 0.8 logits. Their delta-beta is 0.083 near 0 and 0.182 in the middle: the same change on the odds scale is a two to three times smaller change in the fraction of methylated copies near the boundary. The true delta-beta (last row) shows the same pattern, a little smaller, because the hits are the CpGs whose noise added to the effect. That is the number to report.

##### 4. Filter on delta-beta, not on logFC

If a minimum effect size is needed (a common choice is an absolute delta-beta of 0.05 or 0.1), apply it to delta-beta. A cut-off of 1 on the logFC is, by the table above, a cut-off of about 0.02 in beta for a CpG at 2% and of 0.17 for a CpG at 50%; no one would choose those two numbers on purpose.

### Does it hold on real data?

#### minfiData: the definitions on a real 450k array

`minfiData` is the example data set of the minfi package (Aryee et al. 2014): six 450k arrays from three people, each with a normal and a cancer sample. I take the source tarball from the Bioconductor 3.17 release (April 2023), unpack it and load the raw red/green channel object, so it works without installing the data package.

``` r
library(minfi)
f <- "data/minfiData_0.46.0.tar.gz"
if (!file.exists(f)) {
  download.file("https://bioconductor.org/packages/3.17/data/experiment/src/contrib/minfiData_0.46.0.tar.gz",
                f, mode = "wb")
}
if (!dir.exists("data/minfiData_0.46.0")) untar(f, exdir = "data/minfiData_0.46.0")
load("data/minfiData_0.46.0/minfiData/data/RGsetEx.rda")
pData(RGsetEx)[, c("Sample_Name", "person", "sex", "status")]
```

    ## DataFrame with 6 rows and 4 columns
    ##                   Sample_Name      person         sex      status
    ##                   <character> <character> <character> <character>
    ## 5723646052_R02C02    GroupA_3         id3           M      normal
    ## 5723646052_R04C01    GroupA_2         id2           F      normal
    ## 5723646052_R05C02    GroupB_3         id3           M      cancer
    ## 5723646053_R04C02    GroupB_1         id1           F      cancer
    ## 5723646053_R05C02    GroupA_1         id1           F      normal
    ## 5723646053_R06C02    GroupB_2         id2           F      cancer

`preprocessRaw()` turns the red and green channels into methylated and unmethylated intensities without any normalisation. We compute beta and M by hand and check them against minfi's own functions:

``` r
Mset <- preprocessRaw(RGsetEx)
Meth <- getMeth(Mset); Unmeth <- getUnmeth(Mset)
dim(Meth)
```

    ## [1] 485512      6

``` r
beta_hand <- Meth / (Meth + Unmeth + 100)
all.equal(beta_hand, getBeta(Mset, offset = 100))
```

    ## [1] TRUE

``` r
all.equal(log2(Meth / Unmeth), getM(Mset))
```

    ## [1] TRUE

``` r
c(zero_meth = sum(Meth == 0), zero_unmeth = sum(Unmeth == 0))
```

    ##   zero_meth zero_unmeth 
    ##          22          20

minfi's `getM()` has no offset, so a CpG with a zero intensity gets an infinite M-value; the +1 in the Du et al. definition avoids that, and I use it below. The X chromosome is the classic positive control: in women one X is inactivated and its CpG island promoters are methylated, so these CpGs sit near 0.5 in female and near 0 in male samples.

``` r
ann <- getAnnotation(RGsetEx)
chr <- ann$chr[match(rownames(Meth), rownames(ann))]
beta_mf <- getBeta(Mset, offset = 100)
M_mf <- log2((Meth + 1) / (Unmeth + 1))
x_island <- chr == "chrX" & ann$Relation_to_Island[match(rownames(Meth), rownames(ann))] == "Island"
sex_mf <- pData(RGsetEx)$sex
round(sapply(split(seq_along(sex_mf), sex_mf), function(i) c(n_arrays = length(i),
  median_beta_X_island = median(beta_mf[x_island, i]), median_M_X_island = median(M_mf[x_island, i]))), 2)
```

    ##                         F     M
    ## n_arrays             4.00  2.00
    ## median_beta_X_island 0.56  0.09
    ## median_M_X_island    0.36 -3.26

![fig 4: X-chromosome CpG island probes in minfiData, by recorded sex; the male arrays pile up against 0 on the beta scale and spread out on the M scale](:methylation-beta-vs-m-values/minfidata-fig-1.png)

*fig 4: X-chromosome CpG island probes in minfiData, by recorded sex; the male arrays pile up against 0 on the beta scale and spread out on the M scale*

Fig 4 is the bounded scale in one picture: on the beta scale the male X CpG islands are squeezed into a narrow spike just above 0, while on the M scale the male peak is at least as wide as the female one: the same probes, measured with the same noise, but on a scale that does not squeeze them. But six arrays from three people (only one of them a man) cannot measure a false positive rate. For that we need more arrays.

#### GSE85311: 38 blood samples with raw intensities

GSE85311 (Martens et al., GEO, public since October 2020) has 450k profiles of peripheral blood mononuclear cells from 38 adults, 27 men and 11 women, and, usefully, the methylated and unmethylated intensities for every array, so we can compute both scales with the same offsets as in the simulation. The intensity file is 102 MB; the sample information comes from GEO's text view of the series. I keep CpGs that pass the detection p-value (&lt; 0.01) on every array, a random 150,000 of the autosomal ones to keep things quick, and all of the X chromosome.

{% capture text-capture %}

``` r
library(data.table)
f_int <- "data/GSE85311_Unmethylated_and_methylated_signal_intensities.csv.gz"
f_smp <- "data/GSE85311_samples.txt"
f_rds <- "data/methylation-beta-vs-m-values_gse85311.rds"
if (!file.exists(f_int)) download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85311/suppl/",
                                             basename(f_int)), f_int, mode = "wb")
if (!file.exists(f_smp)) download.file(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?",
                                             "acc=GSE85311&targ=gsm&form=text&view=brief"), f_smp)
if (!file.exists(f_rds)) {
  d <- fread(f_int)
  u_col <- grep("Unmethylated Signal", names(d)); m_col <- grep(" Methylated Signal", names(d))
  p_col <- grep("Detection Pval", names(d))
  U <- as.matrix(d[, ..u_col]); M <- as.matrix(d[, ..m_col]); P <- as.matrix(d[, ..p_col])
  rownames(U) <- rownames(M) <- d[[1]]
  colnames(U) <- colnames(M) <- sub(" Unmethylated Signal", "", names(d)[u_col])
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  ann450 <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  chr <- ann450$chr[match(d[[1]], rownames(ann450))]
  pass <- rowSums(P > 0.01) == 0
  set.seed(85311)
  keep <- c(sample(which(pass & chr %in% paste0("chr", 1:22)), 150000), which(pass & chr == "chrX"))
  saveRDS(list(Meth = M[keep, ], Unmeth = U[keep, ], chr = chr[keep], n_probes = nrow(d), n_pass = sum(pass)), f_rds)
}
geo <- readRDS(f_rds)
# sample sheet: sex and the sample code that matches the column names of the intensity file
L <- readLines(f_smp)
smp <- data.frame(gsm = sub("^\\^SAMPLE = ", "", grep("^\\^SAMPLE", L, value = TRUE)),
                  sex = sub(".*Sex: ", "", grep("^!Sample_characteristics_ch1 = Sex:", L, value = TRUE)),
                  code = sub("^!Sample_description = ", "", grep("^!Sample_description = [A-Z]{2}[0-9]", L, value = TRUE)))
smp$column <- sub("^YS", "Ysed", sub("^OS", "Osed", sub("^OT", "Oex", smp$code)))
smp <- smp[match(colnames(geo$Meth), smp$column), ]
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-geo-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
c(probes = geo$n_probes, pass_detection = geo$n_pass, kept = nrow(geo$Meth))
```

    ##         probes pass_detection           kept 
    ##         485512         481101         161049

``` r
table(chr = ifelse(geo$chr == "chrX", "X", "autosome"))
```

    ## chr
    ##        X autosome 
    ##    11049   150000

``` r
head(smp, 3)
```

    ##          gsm sex code column
    ## 1 GSM2264517   M  YS1  Ysed1
    ## 2 GSM2264518   M  YS2  Ysed2
    ## 3 GSM2264519   M  YS3  Ysed3

``` r
table(smp$sex)
```

    ## 
    ##  F  M 
    ## 11 27

``` r
beta_g <- to_beta(geo$Meth, geo$Unmeth)
M_g <- to_M(geo$Meth, geo$Unmeth)
```

#### Mean and variance in real blood

Using only the 27 men and the autosomes, so that sex does not add variance:

``` r
men <- smp$sex == "M"
auto <- geo$chr != "chrX"
mv_g <- data.frame(mean_beta = rowMeans(beta_g[auto, men]),
                   sd_beta = apply(beta_g[auto, men], 1, sd), sd_M = apply(M_g[auto, men], 1, sd))
mv_g$bin <- cut(mv_g$mean_beta, seq(0, 1, 0.1))
mv_g_tab <- aggregate(cbind(sd_beta, sd_M) ~ bin, data = mv_g, FUN = median)
mv_g_tab$n_cpg <- as.vector(table(mv_g$bin))
mv_g_tab[, 2:3] <- round(mv_g_tab[, 2:3], 3)
mv_g_tab
```

    ##          bin sd_beta  sd_M n_cpg
    ## 1    (0,0.1]   0.014 0.329 18552
    ## 2  (0.1,0.2]   0.025 0.321 27993
    ## 3  (0.2,0.3]   0.041 0.326  8453
    ## 4  (0.3,0.4]   0.049 0.314  5075
    ## 5  (0.4,0.5]   0.051 0.305  5005
    ## 6  (0.5,0.6]   0.050 0.303  6745
    ## 7  (0.6,0.7]   0.046 0.303 11159
    ## 8  (0.7,0.8]   0.033 0.277 25462
    ## 9  (0.8,0.9]   0.021 0.242 37854
    ## 10   (0.9,1]   0.012 0.287  3702

![fig 5: standard deviation against mean beta for 150,000 autosomal CpGs in 27 men from GSE85311 (a random 5,000 shown); the red line is the median in bins of 0.05](:methylation-beta-vs-m-values/geo-meanvar-fig-1.png)

*fig 5: standard deviation against mean beta for 150,000 autosomal CpGs in 27 men from GSE85311 (a random 5,000 shown); the red line is the median in bins of 0.05*

The real data have the same shape as the simulation (fig 5): the beta standard deviation goes from 0.014 near 0 up to 0.051 in the middle, while the M standard deviation stays between 0.242 and 0.329. Note also where the CpGs are: 59% of them have a mean beta below 0.2 or above 0.8, exactly the region where the beta scale is squeezed. Unlike my simulation, the real M-values are a little less variable near 1 than in the middle; the constant-variance assumption is approximate, but much closer to the truth than on the beta scale.

#### False positives: random splits of the men

If we split the 27 men into two random groups, there is no real difference between the groups, so every hit is a false positive. I take 4 random men against 4 others, 20 times, and run limma on beta, on M and limma-trend on beta, using the autosomal CpGs.

``` r
set.seed(2023)
bin_g <- cut(rowMeans(beta_g[auto, men]), c(0, 0.15, 0.85, 1), labels = c("near 0", "middle", "near 1"))
null_res <- do.call(rbind, lapply(1:20, function(r) {
  pick <- sample(which(men), 8)
  group <- rep(0:1, each = 4)
  design <- model.matrix(~ group)
  Yb <- beta_g[auto, pick]; Ym <- M_g[auto, pick]
  pv <- list(`limma, beta` = eBayes(lmFit(Yb, design))$p.value[, 2],
             `limma, M` = eBayes(lmFit(Ym, design))$p.value[, 2],
             `limma-trend, beta` = eBayes(lmFit(Yb, design), trend = TRUE)$p.value[, 2])
  do.call(rbind, lapply(names(pv), function(m)
    data.frame(rep = r, method = m, bin = levels(bin_g), fpr = as.vector(tapply(pv[[m]] < 0.05, bin_g, mean)))))
}))
null_tab <- aggregate(fpr ~ method + bin, data = null_res, FUN = mean)
null_tab$bin <- factor(null_tab$bin, levels = levels(bin_g))
round(xtabs(fpr ~ method + bin, data = null_tab), 3)
```

    ##                    bin
    ## method              near 0 middle near 1
    ##   limma, M           0.049  0.061  0.050
    ##   limma, beta        0.021  0.076  0.036
    ##   limma-trend, beta  0.045  0.064  0.064

The pattern from the simulation is there in real blood. limma on beta has a false positive rate of 2.1% near 0 and 3.6% near 1, and 7.6% in the middle. limma on M is at 4.9% and 5.0% at the edges. Unlike the simulation, every method is a little above 5% in the middle (6.1% for limma on M): real people and arrays have outliers and cell-mix differences that a clean simulation does not. limma-trend on beta matches limma on M near 0, but sits at 6.4% near 1.

#### Power: women against men on the X chromosome

For a positive control we need CpGs where we know there is a difference. Using all 38 samples, I call an X-chromosome CpG truly different between the sexes when the female and male means differ by between 0.05 and 0.2 in beta. The very large differences (the X CpG islands at 0.05 in men and 0.5 in women) are found by any method; the moderate ones are where the choice matters. Then, 20 times, I draw 3 women and 3 men, fit limma on all kept CpGs (autosomes and X together, as in a real analysis) and count how many of the true X differences each method finds at FDR 5%, split by where the CpG sits in men.

``` r
women <- smp$sex == "F"
xchr <- geo$chr == "chrX"
db_full <- rowMeans(beta_g[, women]) - rowMeans(beta_g[, men])
truth_x <- xchr & abs(db_full) > 0.05 & abs(db_full) < 0.2
male_level <- cut(rowMeans(beta_g[, men]), c(0, 0.15, 0.85, 1), labels = c("near 0", "middle", "near 1"))
table(male_level[truth_x])
```

    ## 
    ## near 0 middle near 1 
    ##    575   2779    202

``` r
set.seed(14)
pow_res <- do.call(rbind, lapply(1:20, function(r) {
  pick <- c(sample(which(women), 3), sample(which(men), 3))
  group <- rep(1:0, each = 3)                                # 1 = woman
  design <- model.matrix(~ group)
  Yb <- beta_g[, pick]; Ym <- M_g[, pick]
  pv <- list(`limma, beta` = eBayes(lmFit(Yb, design))$p.value[, 2],
             `limma, M` = eBayes(lmFit(Ym, design))$p.value[, 2],
             `limma-trend, beta` = eBayes(lmFit(Yb, design), trend = TRUE)$p.value[, 2])
  do.call(rbind, lapply(names(pv), function(m) {
    found <- p.adjust(pv[[m]], "BH") < 0.05
    data.frame(rep = r, method = m, bin = levels(male_level),
               power = as.vector(tapply(found[truth_x], male_level[truth_x], mean)))
  }))
}))
pow_tab <- aggregate(power ~ method + bin, data = pow_res, FUN = mean)
pow_tab$bin <- factor(pow_tab$bin, levels = levels(male_level))
round(xtabs(power ~ method + bin, data = pow_tab), 3)
```

    ##                    bin
    ## method              near 0 middle near 1
    ##   limma, M           0.808  0.373  0.579
    ##   limma, beta        0.646  0.341  0.398
    ##   limma-trend, beta  0.832  0.379  0.669

Where the men are near 0, limma on M finds 81% of the moderate X differences and limma on beta 65%; where they are near 1, 58% against 40%. In the middle the three methods are within a few points of each other (fig 6). limma-trend on beta does as well as M, and a little better near 1 (67%), but that is also where it had the higher false positive rate in the random splits, so I would not read much into the difference.

![fig 6: GSE85311. Left: false positive rate at p &lt; 0.05 in random 4 against 4 splits of the men (autosomes). Right: share of the X-chromosome CpGs that differ moderately between the sexes (delta-beta 0.05 to 0.2) found at FDR 5% with 3 women against 3 men, by the CpG's level in men. Means over 20 draws](:methylation-beta-vs-m-values/geo-fig-1.png)

*fig 6: GSE85311. Left: false positive rate at p &lt; 0.05 in random 4 against 4 splits of the men (autosomes). Right: share of the X-chromosome CpGs that differ moderately between the sexes (delta-beta 0.05 to 0.2) found at FDR 5% with 3 women against 3 men, by the CpG's level in men. Means over 20 draws*

#### Reporting the X-chromosome hits

The last step on real data is the reporting rule: the test on M, the effect on beta. One draw of 3 women against 3 men:

``` r
set.seed(14)
pick <- c(sample(which(women), 3), sample(which(men), 3))
group <- rep(1:0, each = 3)
fit_x <- eBayes(lmFit(M_g[, pick], model.matrix(~ group)))
tab <- topTable(fit_x, coef = 2, number = Inf, sort.by = "none")
tab$mean_beta_men <- rowMeans(beta_g[, pick[group == 0]])
tab$delta_beta <- rowMeans(beta_g[, pick[group == 1]]) - tab$mean_beta_men
tab$chr <- geo$chr
top <- tab[tab$adj.P.Val < 0.05, ]
round(head(top[order(top$P.Value), c("mean_beta_men", "logFC", "delta_beta", "adj.P.Val")], 4), 3)
```

    ##            mean_beta_men logFC delta_beta adj.P.Val
    ## cg25132467         0.063 4.317      0.509         0
    ## cg26023405         0.060 4.671      0.556         0
    ## cg01058588         0.048 4.108      0.415         0
    ## cg06041068         0.080 3.941      0.493         0

``` r
top_x <- top[top$chr == "chrX", ]
level_x <- male_level[tab$adj.P.Val < 0.05 & tab$chr == "chrX"]
round(sapply(split(top_x, level_x), function(h) c(hits = nrow(h), median_abs_logFC = median(abs(h$logFC)),
  median_abs_delta_beta = median(abs(h$delta_beta)))), 3)
```

    ##                         near 0   middle  near 1
    ## hits                  2898.000 1963.000 140.000
    ## median_abs_logFC         2.508    1.475   1.351
    ## median_abs_delta_beta    0.295    0.215   0.134

With 3 women and 3 men, limma on M finds 5,263 CpGs at FDR 5%, 5,001 of them on the X chromosome (some autosomal CpGs also differ between the sexes, and some 450k probes bind the sex chromosomes as well as their target). The top of the list are X CpG islands, at about 0.06 in men and 0.55 in women. A logFC of 4 says the odds of methylation are 16 times higher in women, which is true but not how anyone thinks about it; a delta-beta of 0.5 says half of the copies went from unmethylated to methylated, which is the X inactivation story in one number. Across all X hits, those where men are near 0 have a median logFC of 2.51 and a median delta-beta of 0.3; those in the middle 1.48 and 0.21. By logFC the near-0 hits look 1.7 times as affected as the middle ones; by delta-beta, 1.4 times.

### Conclusion

Beta values squeeze the CpGs near 0 and 1: their standard deviation was 3 to 4 times smaller than in the middle, in the simulation and in real blood, while on the M scale it was about the same everywhere. A test that looks at one CpG at a time hardly cares. limma does, because its empirical Bayes step pulls every CpG towards one common variance. On beta values that made the CpGs near the edges look noisier than they are and the middle ones quieter: with 3 arrays per group limma on beta found 1% of the simulated differences near 0 where limma on M found 17%, and had a false positive rate of 9.4% in the middle. In GSE85311 the same pattern showed up in random splits of the men and in the moderate X-chromosome differences between women and men. On a 450k array most CpGs sit near 0 or 1 (59% below 0.2 or above 0.8 in these data), so this is not an edge case. The rule of thumb: test on M-values, or use `eBayes(trend = TRUE)` if you must stay on beta; report and filter on delta-beta, because a change in M means a different change in methylation at every level. With many arrays per group the differences shrink, and with very few arrays no scale will save the study.

| Approach                  | Variance assumption                 | Near 0 and 1                                                                                     | Middle                          | What to report        |
|---------------------------|-------------------------------------|--------------------------------------------------------------------------------------------------|---------------------------------|-----------------------|
| t-test per CpG, beta or M | each CpG its own                    | correct error rate; almost no power with 3 per group; M a little better near 1 with 10 per group | correct                         | delta-beta            |
| limma on beta             | one shared prior for all CpGs       | too conservative: false positive rate 2–4%, power lost                                           | too many false positives (6–9%) | delta-beta            |
| limma-trend on beta       | prior follows the mean              | close to nominal, power close to M                                                               | close to nominal                | delta-beta            |
| limma on M                | one shared prior, roughly true on M | close to nominal, best or near-best power                                                        | close to nominal                | delta-beta, not logFC |

### References:

-   Du P, Zhang X, Huang CC, et al. 2010. Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. BMC Bioinformatics 11:587. <https://doi.org/10.1186/1471-2105-11-587>
-   Smyth GK. 2004. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Statistical Applications in Genetics and Molecular Biology 3:3. <https://doi.org/10.2202/1544-6115.1027>
-   Sartor MA, Tomlinson CR, Wesselkamper SC, et al. 2006. Intensity-based hierarchical Bayes method improves testing for differentially expressed genes in microarray experiments. BMC Bioinformatics 7:538. <https://doi.org/10.1186/1471-2105-7-538>
-   Ritchie ME, Phipson B, Wu D, et al. 2015. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47. <https://doi.org/10.1093/nar/gkv007>
-   Aryee MJ, Jaffe AE, Corrada-Bravo H, et al. 2014. Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays. Bioinformatics 30:1363–1369. <https://doi.org/10.1093/bioinformatics/btu049>
-   Bibikova M, Barnes B, Tsan C, et al. 2011. High density DNA methylation array with single CpG site resolution. Genomics 98:288–295. <https://doi.org/10.1016/j.ygeno.2011.07.007>
-   Martens CR, Lubieniecki KL, McNamara MN, Bohr AD, McQueen MB, Seals DR. 2016. Epigenetic patterns with aging and exercise are associated with indicators of healthspan in humans. Gene Expression Omnibus GSE85311. <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85311>
