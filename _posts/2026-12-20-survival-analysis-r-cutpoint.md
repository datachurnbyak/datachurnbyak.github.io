---
lng_pair: id_survival_analysis_r_cutpoint
title: "Survival analysis in R: censoring, Kaplan-Meier by hand, and the 'best cutpoint' trap"
author: "Amrit Koirala"
category: "Statistics"
tags: ["survival", "kaplan-meier", "cox", "log-rank", "tcga", "r"]
img: ":survival-analysis-r-cutpoint/null-scan-fig-1.png"
date: 2026-12-20 09:00:00 -0600
meta_modify_date: 2026-12-20 09:00:00 -0600
meta_description: "Why censored patients cannot be dropped or counted as deaths, Kaplan-Meier, log-rank and Cox built by hand in R, and how the 'best cutpoint' for a gene turns noise into a survival signal."
---

### Introduction

<!-- outline-start -->Survival data have a twist that most other data do not: for many patients we never see the outcome, only that they were still alive the last time anyone checked. Dropping those patients, or counting them as deaths, gives wrong answers, and the Kaplan-Meier estimate, the log-rank test and the Cox model exist to use them properly. Once those are in place, the most common mistake in gene-expression survival analysis is splitting a gene at the cutpoint that gives the smallest p-value.<!-- outline-end -->

Questions like "how do I make a KM plot for TP53 in TCGA?" or "how do I calculate the survival rate from TCGA?" come up again and again on Biostars and the Bioconductor support site, and the answers often stop at the code. Two things go wrong in practice:

> What is the median survival if most of the patients are still alive at the end of the study? And if I try every cutpoint for my gene and keep the best one, is p = 0.01 still p = 0.01?

In this post we simulate survival times where we know the true median and hazard ratio, see what the shortcuts get wrong, then build Kaplan-Meier, the log-rank test and the Cox partial likelihood by hand and check each against the `survival` package. Then the cutpoint trap: a gene that has nothing to do with survival, scanned over all cutpoints. Finally, the same on about 1,100 breast cancer patients from TCGA. It builds on the [expected value](/posts/2019-11-01-Expected-value) and [chi-square](/posts/2020-02-07-ChiSquare-Distribution) posts: the log-rank test turns out to be an observed-minus-expected chi-square.

### Background

For patient $$i$$ let $$T_i$$ be the time from diagnosis to death and $$C_i$$ the time until they leave observation (end of the study, lost to follow-up). We only see the smaller one, $$Y_i = \min(T_i, C_i)$$, and whether it was a death, $$\delta_i = 1$$ if $$T_i \le C_i$$ and $$0$$ otherwise. A patient with $$\delta_i = 0$$ is **censored**: we know $$T_i > Y_i$$, nothing more.

The **survival function** is $$S(t) = P(T > t)$$ and the **hazard** $$h(t)$$ is the rate of death at time $$t$$ among those still alive. If the hazard is a constant $$\lambda$$, survival times are exponential:

$$
S(t) = e^{-\lambda t}, \qquad \text{median} = \frac{\log 2}{\lambda} .
$$

Sort the distinct death times $$t_1 < t_2 < \dots$$. At $$t_j$$, $$n_j$$ patients are still **at risk** (alive and not yet censored) and $$d_j$$ of them die. The **Kaplan-Meier** estimate multiplies the conditional chances of getting past each death time:

$$
\hat S(t) = \prod_{t_j \le t} \left(1 - \frac{d_j}{n_j}\right) .
$$

To compare two groups, the **log-rank test** asks at each death time how many of the $$d_j$$ deaths we would expect in group 1 if the groups had the same hazard. With $$n_{1j}$$ of the $$n_j$$ at-risk patients in group 1, the deaths are drawn like balls from an urn (a hypergeometric distribution):

$$
E_{1j} = d_j \frac{n_{1j}}{n_j}, \qquad
V_j = \frac{n_{1j}\,(n_j - n_{1j})\, d_j\,(n_j - d_j)}{n_j^2\,(n_j - 1)}, \qquad
\chi^2 = \frac{\left(\sum_j (d_{1j} - E_{1j})\right)^2}{\sum_j V_j} ,
$$

which has a chi-square distribution with 1 degree of freedom under the null.

The **Cox model** says each patient's hazard is a shared baseline times a factor for their covariate $$x_i$$: $$h(t \mid x_i) = h_0(t)\, e^{\beta x_i}$$, so $$e^{\beta}$$ is the **hazard ratio** (HR). $$\beta$$ is estimated from the partial likelihood, which only uses who died out of who was at risk at each death time $$t_i$$ (the risk set $$R(t_i)$$):

$$
\ell(\beta) = \sum_{i:\ \delta_i = 1} \left[ \beta x_i - \log \sum_{k \in R(t_i)} e^{\beta x_k} \right] .
$$

#### Intuitive explanation of censoring

A patient censored at 30 months tells us they survived 30 months. Dropping them throws away exactly the long survivors, so the patients left look sicker than the cohort. Counting them as dying at 30 months makes their survival shorter than it is. Kaplan-Meier does neither: the censored patient counts in the denominator $$n_j$$ for every death before 30 months, then quietly leaves the risk set. Each factor $$1 - d_j/n_j$$ only uses patients whose fate at $$t_j$$ we actually know. The only assumption is that being censored says nothing about the risk of dying (non-informative censoring), which holds for administrative censoring at the end of a study.

### Simulating survival with a known truth

Two groups of 150 patients. Group 0 has a constant hazard of 0.03 deaths per patient-month, so its true median survival is $$\log 2 / 0.03 =$$ 23.1 months. Group 1 has twice that hazard (true HR = 2). Patients enter the study evenly over three years and the study closes two years after the last one entered, so the follow-up is between 24 and 60 months; on top of that some patients are lost to follow-up at random.

``` r
sim_surv <- function(n, lambda, accrual = 36, followup = 24, loss = 0.01) {
  t_death <- rexp(n, lambda)                         # true survival time (months)
  t_close <- runif(n, followup, accrual + followup)  # time from entry to study close
  t_loss  <- rexp(n, loss)                           # lost to follow-up
  time <- pmin(t_death, t_close, t_loss)
  data.frame(time = round(time, 2), status = as.integer(t_death <= pmin(t_close, t_loss)))
}
lambda0 <- 0.03; true_hr <- 2
true_median <- log(2) / lambda0
set.seed(2021)
d <- rbind(cbind(sim_surv(150, lambda0), group = 0),
           cbind(sim_surv(150, lambda0 * true_hr), group = 1))
head(d)
```

    ##    time status group
    ## 1 39.50      1     0
    ## 2 16.03      0     0
    ## 3  9.09      1     0
    ## 4 13.42      1     0
    ## 5  9.36      1     0
    ## 6 14.86      0     0

``` r
table(group = d$group, died = d$status)
```

    ##      died
    ## group   0   1
    ##     0  64  86
    ##     1  35 115

33% of the patients are censored, more in group 0 (who live longer, so the study closes on more of them).

### Two shortcuts, and what they cost

The two shortcuts people take with censored patients are: **drop them** (use only the patients who died) or **count them as deaths** (use every time as if it were a death time). We estimate the median survival of group 0 and the hazard ratio each way, and the right way: the Kaplan-Meier median from `survfit()` and the HR from `coxph()`. To see bias rather than luck we repeat the simulation 1,000 times, with the follow-up above and with a shorter one (study closes one year after the last patient entered, and more loss to follow-up).

{% capture text-capture %}

``` r
one_trial <- function(accrual, followup, loss) {
  d <- rbind(cbind(sim_surv(150, lambda0, accrual, followup, loss), group = 0),
             cbind(sim_surv(150, lambda0 * true_hr, accrual, followup, loss), group = 1))
  d0 <- d[d$group == 0, ]
  dead <- d[d$status == 1, ]
  c(censored = 1 - mean(d$status),
    med_km = unname(summary(survfit(Surv(time, status) ~ 1, data = d0))$table["median"]),
    med_drop = median(d0$time[d0$status == 1]),
    med_death = median(d0$time),
    hr_cox = unname(exp(coef(coxph(Surv(time, status) ~ group, data = d)))),
    hr_drop = unname(exp(coef(coxph(Surv(time, status) ~ group, data = dead)))),
    hr_death = unname(exp(coef(coxph(Surv(time, rep(1, nrow(d))) ~ group, data = d)))))
}
set.seed(1)
long  <- t(replicate(1000, one_trial(accrual = 36, followup = 24, loss = 0.01)))
short <- t(replicate(1000, one_trial(accrual = 36, followup = 12, loss = 0.03)))
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-shortcuts" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
summ <- function(m) c(censored = median(m[, "censored"]),
                      median_km = median(m[, "med_km"], na.rm = TRUE),
                      median_drop = median(m[, "med_drop"]), median_as_death = median(m[, "med_death"]),
                      hr_cox = median(m[, "hr_cox"]), hr_drop = median(m[, "hr_drop"]),
                      hr_as_death = median(m[, "hr_death"]))
round(rbind(truth = c(NA, true_median, true_median, true_median, true_hr, true_hr, true_hr),
            long_followup = summ(long), short_followup = summ(short)), 2)
```

    ##                censored median_km median_drop median_as_death hr_cox hr_drop
    ## truth                NA     23.10       23.10           23.10   2.00    2.00
    ## long_followup       0.3     23.31       12.64           17.42   2.01    1.39
    ## short_followup      0.5     23.18        8.52           11.56   2.00    1.28
    ##                hr_as_death
    ## truth                 2.00
    ## long_followup         1.64
    ## short_followup        1.42

With the longer follow-up, 30% of patients are censored. The Kaplan-Meier median is 23.3 months against a truth of 23.1. Dropping the censored patients gives 12.6 months and counting them as deaths 17.4. Both shortcuts also shrink the hazard ratio, from the true 2 to 1.39 and 1.64: in both, the long survivors of the low-risk group are the ones that get thrown away or cut short. With the shorter follow-up (50% censored), the shortcuts get worse (median 8.5 and 11.6 months) while Kaplan-Meier and Cox stay on target. The bias of the shortcuts is not a fixed amount: it depends on how long the study ran, which has nothing to do with the disease.

![fig 1: median survival of group 0 (left) and hazard ratio (right) over 1,000 simulated studies with short follow-up; dashed line is the truth](:survival-analysis-r-cutpoint/shortcuts-fig-1.png)

*fig 1: median survival of group 0 (left) and hazard ratio (right) over 1,000 simulated studies with short follow-up; dashed line is the truth*

Fig 1 shows that this is not noise: the shortcut boxes do not even overlap the truth.

### Kaplan-Meier by hand

Back to the single simulated study. For group 0 we list the death times, count who is at risk and who dies at each one, and multiply.

``` r
d0 <- d[d$group == 0, ]
tj <- sort(unique(d0$time[d0$status == 1]))
n_risk  <- sapply(tj, function(t) sum(d0$time >= t))
n_event <- sapply(tj, function(t) sum(d0$time == t & d0$status == 1))
S_hand <- cumprod(1 - n_event / n_risk)
head(data.frame(time = tj, n_risk, n_event, surv = round(S_hand, 4)))
```

    ##   time n_risk n_event   surv
    ## 1 0.37    149       1 0.9933
    ## 2 0.39    148       1 0.9866
    ## 3 0.40    147       1 0.9799
    ## 4 0.43    146       1 0.9732
    ## 5 0.76    145       1 0.9664
    ## 6 0.79    144       2 0.9530

The number at risk drops by more than the number of deaths between rows: those are the censored patients leaving. Now `survfit()`:

``` r
km0 <- survfit(Surv(time, status) ~ 1, data = d0)
all.equal(S_hand, km0$surv[km0$n.event > 0])
```

    ## [1] TRUE

``` r
c(km_median = min(tj[S_hand <= 0.5]), survfit_median = unname(summary(km0)$table["median"]))
```

    ##      km_median survfit_median 
    ##          24.19          24.19

The by-hand curve and `survfit()` agree, and so does the median: the first time the curve reaches 0.5.

![fig 2: Kaplan-Meier curves (solid) for the simulated study, the true survival curves (dashed), and the curve we get after dropping the censored patients (dotted)](:survival-analysis-r-cutpoint/km-fig-1.png)

*fig 2: Kaplan-Meier curves (solid) for the simulated study, the true survival curves (dashed), and the curve we get after dropping the censored patients (dotted)*

Fig 2: the Kaplan-Meier curves follow the true curves, while dropping the censored patients drives every curve to zero by the last death time, as if nobody survived the study.

### The log-rank test is an observed-minus-expected chi-square

Now the comparison of the two groups. At each death time in the pooled data we count who is at risk in group 1, the expected number of group-1 deaths, and the hypergeometric variance from the Background.

``` r
tj <- sort(unique(d$time[d$status == 1]))
n  <- sapply(tj, function(t) sum(d$time >= t))
n1 <- sapply(tj, function(t) sum(d$time >= t & d$group == 1))
dj <- sapply(tj, function(t) sum(d$time == t & d$status == 1))
d1 <- sapply(tj, function(t) sum(d$time == t & d$status == 1 & d$group == 1))
E1 <- dj * n1 / n
V  <- n1 * (n - n1) * dj * (n - dj) / (n^2 * pmax(n - 1, 1))
c(observed = sum(d1), expected = sum(E1), chisq = sum(d1 - E1)^2 / sum(V))
```

    ##  observed  expected     chisq 
    ## 115.00000  83.28495  21.19812

Group 1 had 115 deaths where 83.3 were expected under equal hazards. `survdiff()` gives the same table and statistic:

``` r
lr <- survdiff(Surv(time, status) ~ group, data = d)
lr
```

    ## Call:
    ## survdiff(formula = Surv(time, status) ~ group, data = d)
    ## 
    ##           N Observed Expected (O-E)^2/E (O-E)^2/V
    ## group=0 150       86    117.7      8.54      21.2
    ## group=1 150      115     83.3     12.08      21.2
    ## 
    ##  Chisq= 21.2  on 1 degrees of freedom, p= 4e-06

``` r
all.equal(sum(d1 - E1)^2 / sum(V), lr$chisq)
```

    ## [1] TRUE

Note that `survdiff()` also prints $$(O-E)^2/E$$ per group, the Pearson-style version from the chi-square post. The test statistic is the $$(O-E)^2/V$$ column, which uses the hypergeometric variance.

### The Cox model and its hazard ratio

The partial log-likelihood from the Background is a few lines of R. With one binary covariate we can maximise it with `optimize()`:

``` r
partial_loglik <- function(beta, time, status, x) {
  sum(sapply(which(status == 1), function(i) {
    at_risk <- time >= time[i]
    beta * x[i] - log(sum(exp(beta * x[at_risk])))
  }))
}
beta_hand <- optimize(partial_loglik, c(-3, 3), time = d$time, status = d$status, x = d$group,
                      maximum = TRUE, tol = 1e-8)$maximum
fit_b <- coxph(Surv(time, status) ~ group, data = d, ties = "breslow")  # the sum above is Breslow's form for tied times
fit <- coxph(Surv(time, status) ~ group, data = d)                       # default: Efron's
round(c(by_hand = exp(beta_hand), coxph_breslow = unname(exp(coef(fit_b))),
        coxph = unname(exp(coef(fit))), lower95 = summary(fit)$conf.int[3], upper95 = summary(fit)$conf.int[4]), 4)
```

    ##       by_hand coxph_breslow         coxph       lower95       upper95 
    ##        1.9273        1.9273        1.9278        1.4511        2.5611

``` r
cox.zph(fit)
```

    ##         chisq df    p
    ## group  0.0912  1 0.76
    ## GLOBAL 0.0912  1 0.76

The estimated HR is 1.93 (95% CI 1.45 to 2.56), and the true 2 is inside the interval. A few simulated times are tied after rounding to 0.01 months, so the by-hand sum matches `coxph()` with Breslow's handling of ties exactly, and the default (Efron's) differs in the fourth digit. `cox.zph()` tests whether the effect changes over time, i.e. whether the hazards are really proportional (Grambsch and Therneau 1994). Here they are by construction, and the test agrees (p = 0.76). We will meet a real violation in the TCGA data.

### The "best cutpoint" trap

Gene expression is continuous, but KM plots need groups, so the gene gets split into "high" and "low". The question is where. A median split is the usual default. A popular alternative, built into several web tools, is to try every cutpoint and report the one with the smallest log-rank p-value. Altman et al. (1994) showed what this does to the false positive rate, and we can reproduce it.

To make a scan over many cutpoints fast, we write the log-rank test as matrix products. Let $$\mathbf R$$ be the $$n \times J$$ matrix with $$R_{ij} = 1$$ if patient $$i$$ is at risk at death time $$t_j$$, $$\mathbf D$$ the same for "died at $$t_j$$", and $$\mathbf G$$ the $$n \times K$$ matrix with $$G_{ik} = 1$$ if patient $$i$$ is above cutpoint $$k$$. Then $$\mathbf R^T \mathbf G$$ holds $$n_{1j}$$ for every death time and every cutpoint at once, and $$\mathbf D^T \mathbf G$$ holds $$d_{1j}$$.

``` r
logrank_from_counts <- function(n1, d1, n, d) {     # n1, d1: J x K; n, d: length J
  oe <- colSums(d1 - n1 * d / n)
  v  <- colSums(n1 * (n - n1) * d * (n - d) / (n^2 * pmax(n - 1, 1)))
  data.frame(chisq = oe^2 / v, p = pchisq(oe^2 / v, 1, lower.tail = FALSE), log_hr = oe / v)
}
logrank_scan <- function(time, status, x, probs = seq(0.10, 0.90, by = 0.01)) {
  cuts <- unique(quantile(x, probs, names = FALSE))
  tj <- sort(unique(time[status == 1]))
  R <- outer(time, tj, ">=") * 1
  D <- (outer(time, tj, "==") & status == 1) * 1
  G <- outer(x, cuts, ">") * 1
  res <- logrank_from_counts(crossprod(R, G), crossprod(D, G), colSums(R), colSums(D))
  cbind(cut = cuts, res)
}
```

`log_hr` is $$\sum (O-E) / \sum V$$, the one-step estimate of the log hazard ratio (Peto and Peto 1972), close to the Cox estimate when the effect is not huge. We scan the 81 cutpoints from the 10th to the 90th percentile, a common choice. First a check on one cutpoint against `survdiff()`:

``` r
set.seed(8)
null <- sim_surv(200, lambda0)
null$gene <- rnorm(200)                    # unrelated to survival by construction
scan <- logrank_scan(null$time, null$status, null$gene)
k <- 25
c(by_matrix = scan$chisq[k],
  survdiff = survdiff(Surv(time, status) ~ I(gene > scan$cut[k]), data = null)$chisq)
```

    ##  by_matrix   survdiff 
    ## 0.01668174 0.01668174

``` r
best <- which.min(scan$p)
out <- rbind(scan[41, ], scan[best, ])
rownames(out) <- c("median split", "best cutpoint")
round(out, 4)
```

    ##                   cut  chisq      p  log_hr
    ## median split  -0.0120 0.0481 0.8264 -0.0398
    ## best cutpoint  0.7835 6.1460 0.0132 -0.5290

The gene is pure noise. (I picked a seed where the best cutpoint crosses 0.05; we will see below that this happens for a large share of null genes.) The median split gives p = 0.83, but the best of the 81 cutpoints (the 80th percentile) gives p = 0.013 and a hazard ratio of 0.59 for high versus low expression.

![fig 3: left, log-rank p-value for each cutpoint of a gene unrelated to survival; right, the Kaplan-Meier plot at the best cutpoint, the one that would be published](:survival-analysis-r-cutpoint/null-scan-fig-1.png)

*fig 3: left, log-rank p-value for each cutpoint of a gene unrelated to survival; right, the Kaplan-Meier plot at the best cutpoint, the one that would be published*

The p-value curve in fig 3 is jagged: neighbouring cutpoints move one or two patients between groups, and each move changes the statistic. Taking the minimum of 81 correlated tests is a multiple-testing problem in disguise. How often does it go wrong? We repeat the experiment 2,000 times and compare three analyses of the same null gene: the median split, the gene as a continuous covariate in `coxph()`, and the best cutpoint.

``` r
set.seed(11)
null_reps <- t(replicate(2000, {
  s <- sim_surv(200, lambda0)
  x <- rnorm(200)
  scan <- logrank_scan(s$time, s$status, x)
  c(median_split = scan$p[41],
    continuous = unname(summary(coxph(Surv(s$time, s$status) ~ x))$sctest["pvalue"]),
    best_cut = min(scan$p),
    best_cut_hr = exp(abs(scan$log_hr[which.min(scan$p)])))
}))
fpr <- colMeans(null_reps[, 1:3] < 0.05)
round(fpr, 3)
```

    ## median_split   continuous     best_cut 
    ##        0.060        0.050        0.414

The median split and the continuous Cox model call the null gene significant at p &lt; 0.05 in 5.9% and 5.0% of studies, as a test should. The best cutpoint does so in 41.4%, 8 times the nominal rate, close to the "about 40%" Altman et al. reported for the same range of cutpoints. And the effect it reports for a gene with no effect (as the larger of HR and 1/HR) has a median of 1.52: the search selects the split where noise happened to separate the curves most, so the effect size is inflated too.

![fig 4: distribution of p-values for a gene unrelated to survival over 2,000 simulated studies; a valid test gives the diagonal](:survival-analysis-r-cutpoint/null-pvals-fig-1.png)

*fig 4: distribution of p-values for a gene unrelated to survival over 2,000 simulated studies; a valid test gives the diagonal*

Fig 4: the median split and the continuous model lie on the diagonal, so their p-values mean what they say. The best-cutpoint curve rises steeply: half of the null genes get a "best" p-value below 0.07.

### A better approach

#### Steps:

##### 1. Keep the gene continuous, or fix the cutpoint before looking

A Cox model with the gene as a continuous covariate (log expression, or scaled so the HR is per standard deviation) uses all the information and has a valid p-value. If a two-group plot is needed for the figure, choose the split before looking at survival (median, tertiles, or a threshold from an earlier study) and report that p-value. Royston et al. (2006) list what dichotomizing costs even when the cut is fixed: lost power, and a step-shaped risk that is not biological.

##### 2. If you must search, correct the minimum p-value

The best cutpoint is a legitimate question ("is there a threshold?") if the test accounts for the search. Lausen and Schumacher (1992) worked out the distribution of the maximally selected statistic. Altman et al. (1994) give an approximation that is easy to use: with the search between the $$\varepsilon$$ and $$1-\varepsilon$$ quantiles and $$z = \Phi^{-1}(1 - p_{\min}/2)$$,

$$
p_{\text{cor}} \approx \phi(z)\left(z - \frac{1}{z}\right) \log\frac{(1-\varepsilon)^2}{\varepsilon^2} + \frac{4\,\phi(z)}{z} ,
$$

where $$\phi$$ is the standard normal density. Over the 2,000 null studies:

``` r
p_cor <- function(p_min, eps = 0.10) {
  z <- qnorm(1 - p_min / 2)
  pmin(1, dnorm(z) * (z - 1 / z) * log((1 - eps)^2 / eps^2) + 4 * dnorm(z) / z)
}
c(corrected_fpr = mean(p_cor(null_reps[, "best_cut"]) < 0.05),
  minp_needed_for_5pct = unname(quantile(null_reps[, "best_cut"], 0.05)))
```

    ##        corrected_fpr minp_needed_for_5pct 
    ##          0.041000000          0.002781354

After correction the false positive rate is back to 4.1%. The second number is the same lesson read the other way: to keep 5% false positives, the best cutpoint's raw p-value has to be below 0.0028, not below 0.05.

The other way is a **permutation test of the whole search**: shuffle the gene values across patients many times, repeat the full scan each time, and see how often the shuffled minimum p-value beats the observed one. It needs no formula, and with the matrix version of the scan it is fast. For the noise gene from fig 3:

``` r
set.seed(3)
perm_minp <- replicate(999, min(logrank_scan(null$time, null$status, sample(null$gene))$p))
c(best_cut_p = min(scan$p), permutation_p = (1 + sum(perm_minp <= min(scan$p))) / 1000,
  formula_p = p_cor(min(scan$p)))
```

    ##    best_cut_p permutation_p     formula_p 
    ##    0.01317132    0.14900000    0.19821793

The permutation and the formula agree that the "best" split of this gene is nothing (p = 0.15 and 0.20). The `maxstat` package (Hothorn and Lausen 2003) does the same with exact and approximate distributions.

### Does it hold on real data? TCGA breast cancer

The TCGA breast invasive carcinoma cohort (Cancer Genome Atlas Network 2012) has overall survival, stage, age and RNA-seq for about 1,100 patients. I use the patient table and the RSEM gene expression table from the cBioPortal datahub (Cerami et al. 2012), pinned to a fixed commit of the repository so the numbers do not change. The expression file is 192 MB.

``` r
library(data.table)
repo <- paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/",
               "a9a814dcd4cff5f4d156f708a64b26eb7cac34fb/public/brca_tcga/")
for (f in c("data_bcr_clinical_data_patient.txt", "data_RNA_Seq_v2_expression_median.txt")) {
  dest <- file.path("data", paste0("brca_tcga_2020_", f))
  if (!file.exists(dest)) download.file(paste0(repo, f), dest, mode = "wb")
}
clin <- fread("data/brca_tcga_2020_data_bcr_clinical_data_patient.txt", skip = 4)
table(clin$OS_STATUS)
```

    ## 
    ##   0:LIVING 1:DECEASED 
    ##        945        152

``` r
clin$os_months <- suppressWarnings(as.numeric(clin$OS_MONTHS))   # "[Not Available]" becomes NA
summary(clin$os_months)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
    ##   -0.23   14.80   27.83   40.96   55.27  282.69       2

2 patients have no survival time and 1 has a negative one; we drop them.

``` r
clin <- clin[!is.na(os_months) & os_months >= 0]
clin$os_event <- as.integer(clin$OS_STATUS == "1:DECEASED")
clin$age <- as.numeric(clin$AGE)
clin$stage <- sub("Stage (IV|I{1,3}).*", "\\1", clin$AJCC_PATHOLOGIC_TUMOR_STAGE)
clin$stage[!clin$stage %in% c("I", "II", "III", "IV")] <- NA      # Stage X, discrepancies, not available
clin$er <- ifelse(clin$ER_STATUS_BY_IHC %in% c("Positive", "Negative"), clin$ER_STATUS_BY_IHC, NA)
c(patients = nrow(clin), deaths = sum(clin$os_event), censored = 1 - mean(clin$os_event))
```

    ##     patients       deaths     censored 
    ## 1094.0000000  151.0000000    0.8619744

#### What 86% censoring does to naive summaries

``` r
km_all <- survfit(Surv(os_months, os_event) ~ 1, data = clin)
fu <- survfit(Surv(os_months, 1 - os_event) ~ 1, data = clin)    # reverse KM: censoring is the "event"
km5 <- summary(km_all, times = 60)
round(c(share_died = mean(clin$os_event),
        median_deaths_only = median(clin$os_months[clin$os_event == 1]),
        median_all_as_deaths = median(clin$os_months),
        km_median = unname(summary(km_all)$table["median"]),
        km_5yr_survival = km5$surv,
        median_followup = unname(summary(fu)$table["median"])), 2)
```

    ##           share_died   median_deaths_only median_all_as_deaths 
    ##                 0.14                41.79                27.86 
    ##            km_median      km_5yr_survival      median_followup 
    ##               129.47                 0.82                31.34

Every naive summary is wrong in its own way. "14% died" ignores that most patients were followed for only a few years. Counting everyone as a death gives a "median survival" of 27.9 months, which is really the median follow-up. The Kaplan-Meier estimate of 5-year survival is 82%, and its median survival is 129.5 months, but with a wide confidence interval (114.7 to 244.9 months), because by 10 years only 42 patients are still at risk. The median follow-up from the reverse Kaplan-Meier (treating censoring as the event) is 31.3 months. For a cancer where many deaths come 5 to 15 years after diagnosis, that is short.

#### Stage and age

``` r
survdiff(Surv(os_months, os_event) ~ stage, data = clin)
```

    ## Call:
    ## survdiff(formula = Surv(os_months, os_event) ~ stage, data = clin)
    ## 
    ## n=1070, 24 observations deleted due to missingness.
    ## 
    ##             N Observed Expected (O-E)^2/E (O-E)^2/V
    ## stage=I   182       16    30.63      6.99      8.98
    ## stage=II  620       65    79.20      2.54      5.87
    ## stage=III 248       44    27.94      9.23     11.55
    ## stage=IV   20       15     2.23     72.96     74.28
    ## 
    ##  Chisq= 91.9  on 3 degrees of freedom, p= <2e-16

![fig 5: overall survival by AJCC pathologic stage in TCGA breast cancer; the numbers below the axis are patients still at risk](:survival-analysis-r-cutpoint/km-stage-fig-1.png)

*fig 5: overall survival by AJCC pathologic stage in TCGA breast cancer; the numbers below the axis are patients still at risk*

``` r
fit_sa <- coxph(Surv(os_months, os_event) ~ stage + age, data = clin)
round(summary(fit_sa)$conf.int[, c(1, 3, 4)], 2)
```

    ##          exp(coef) lower .95 upper .95
    ## stageII       1.80      1.04      3.12
    ## stageIII      3.61      2.03      6.44
    ## stageIV      12.08      5.96     24.50
    ## age           1.04      1.02      1.05

``` r
cox.zph(fit_sa)
```

    ##          chisq df      p
    ## stage  12.0346  3 0.0073
    ## age     0.0338  1 0.8541
    ## GLOBAL 12.0503  4 0.0170

The ordering in fig 5 is what we expect: stage IV patients have 12.1 times the hazard of stage I, adjusted for age, and each year of age adds 3.6% to the hazard. But `cox.zph()` flags stage (p = 0.007): the stage effect is not constant over time. The right end of fig 5 rests on very few patients (at 10 years the stage IV curve is down to 1 of its 20 patients), so the late part of these curves says little.

#### A hazard ratio that changes over time: ER status

``` r
fit_er <- coxph(Surv(os_months, os_event) ~ er, data = clin)
round(summary(fit_er)$conf.int, 2)
```

    ##            exp(coef) exp(-coef) lower .95 upper .95
    ## erPositive      0.73       1.36      0.51      1.06

``` r
cox.zph(fit_er)
```

    ##        chisq df     p
    ## er      6.35  1 0.012
    ## GLOBAL  6.35  1 0.012

![fig 6: left, overall survival by ER status; right, the scaled Schoenfeld residuals from cox.zph(), an estimate of the ER-positive log hazard ratio over time (solid) with its confidence band (dashed)](:survival-analysis-r-cutpoint/er-fig-1.png)

*fig 6: left, overall survival by ER status; right, the scaled Schoenfeld residuals from cox.zph(), an estimate of the ER-positive log hazard ratio over time (solid) with its confidence band (dashed)*

The Cox model says ER status barely matters (HR 0.73, p = 0.10), and that is a misleading average. `cox.zph()` rejects proportional hazards (p = 0.012), and fig 6 shows why: ER-negative patients die more in the first years, ER-positive patients catch up later and the curves cross. This is a known pattern in breast cancer (ER-positive tumours recur late), and one constant hazard ratio cannot describe it. Splitting time into early and late, or reporting survival at fixed times, would.

This is also why the TCGA Pan-Cancer Clinical Data Resource (Liu et al. 2018) advises caution with overall survival in TCGA breast cancer: the follow-up is too short for the late events. They recommend progression-free interval (PFI) or disease-free interval for this cohort. The cBioPortal table used here has overall survival and disease-free status; for real analyses, the TCGA-CDR endpoints are the place to start.

#### The cutpoint trap on real genes

Now the expression data. We keep the primary tumours (sample code 01), take $$\log_2(x+1)$$ of the RSEM values and keep genes with median log expression of at least 3.

{% capture text-capture %}

``` r
expr <- fread("data/brca_tcga_2020_data_RNA_Seq_v2_expression_median.txt")
X <- as.matrix(expr[, -(1:2)])
rownames(X) <- expr$Entrez_Gene_Id                       # symbols in this file are not all current
symbol <- setNames(expr$Hugo_Symbol, expr$Entrez_Gene_Id)
X <- X[, substr(colnames(X), 14, 15) == "01"]            # primary tumours
colnames(X) <- substr(colnames(X), 1, 12)                # patient barcode
pts <- intersect(clin$PATIENT_ID, colnames(X))
clin_x <- clin[match(pts, PATIENT_ID)]
X <- log2(X[, pts] + 1)
X <- X[apply(X, 1, median) >= 3, ]
rm(expr)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load-expr" button-text="See code for details" toggle-text=text-capture footer="done!" %}

Rows are indexed by Entrez gene ID rather than symbol, because some symbols in this version of the file are out of date or wrong. Looking up TP53, FOXM1 and CCND1 by their Entrez IDs:

``` r
symbol[c("7157", "2305", "595")]                         # Entrez IDs of TP53, FOXM1, CCND1
```

    ##        7157        2305         595 
    ## "LOC146749"     "MPP-2"  "LOC88572"

``` r
c(genes = nrow(X), patients = ncol(X), deaths = sum(clin_x$os_event))
```

    ##    genes patients   deaths 
    ##    15046     1090      151

With 1,090 patients and 15,046 genes the matrix product gets slow, so we use a shortcut: the "high" group at any cutpoint is always the top $$m$$ patients by expression, so $$\mathbf R^T \mathbf G$$ is a running sum of the rows of $$\mathbf R$$ after sorting patients by the gene. We build $$\mathbf R$$ and $$\mathbf D$$ once and check the fast version against the matrix version on TP53.

``` r
time <- clin_x$os_months; status <- clin_x$os_event
tj <- sort(unique(time[status == 1]))
R <- outer(time, tj, ">=") * 1
D <- (outer(time, tj, "==") & status == 1) * 1
probs <- seq(0.10, 0.90, by = 0.01)
fast_scan <- function(x, R, D) {
  cuts <- unique(quantile(x, probs, names = FALSE))
  m <- colSums(outer(x, cuts, ">"))                     # size of the high group at each cutpoint
  o <- order(x, decreasing = TRUE)
  n1 <- t(matrixStats::colCumsums(R[o, ])[m, , drop = FALSE])
  d1 <- t(matrixStats::colCumsums(D[o, ])[m, , drop = FALSE])
  logrank_from_counts(n1, d1, colSums(R), colSums(D))
}
all.equal(fast_scan(X["7157", ], R, D)$p, logrank_scan(time, status, X["7157", ])$p)
```

    ## [1] TRUE

The continuous Cox test can also be done for all genes at once. The score test (the test `coxph()` reports as "Score (logrank) test") compares each death's expression with the mean of its risk set: $$U = \sum_j \left( \sum_{i \text{ dies at } t_j} x_i - d_j \bar x_j \right)$$, with variance $$\sum_j d_j \, \mathrm{var}_j(x)$$ (Breslow ties).

``` r
score_test <- function(X, R, D) {
  Xt <- t(X); nj <- colSums(R); dj <- colSums(D)
  m <- crossprod(R, Xt) / nj                       # risk-set mean of each gene, J x genes
  v <- crossprod(R, Xt^2) / nj - m^2
  U <- colSums(Xt * rowSums(D)) - colSums(dj * m)
  pchisq(U^2 / colSums(dj * v), 1, lower.tail = FALSE)
}
all.equal(unname(score_test(X["7157", , drop = FALSE], R, D)),
          unname(summary(coxph(Surv(time, status) ~ X["7157", ], ties = "breslow"))$sctest["pvalue"]))
```

    ## [1] TRUE

The minimum p-value over cutpoints only depends on the order of the patients, so for a gene without ties one permutation distribution serves every gene. We build it once from 999 shuffles, then run all three analyses on every gene: once with the real survival, and once with the survival shuffled across patients, which keeps the real expression and the real censoring but breaks any link between them (a real-data null).

{% capture text-capture %}

``` r
cache <- "data/survival-analysis-r-cutpoint_scan.rds"
if (!file.exists(cache)) {
  set.seed(19)
  null_minp <- replicate(999, min(fast_scan(sample(ncol(X)), R, D)$p))
  shuffle <- sample(ncol(X))
  run_all <- function(R, D) {
    sc <- t(apply(X, 1, function(x) {
      s <- fast_scan(x, R, D)
      c(median_split = s$p[41], best_cut = min(s$p), best_pct = probs[which.min(s$p)] * 100,
        best_hr = exp(s$log_hr[which.min(s$p)]))
    }))
    cbind(sc, continuous = score_test(X, R, D),
          best_cut_perm = (1 + sapply(sc[, "best_cut"], function(p) sum(null_minp <= p))) / 1000)
  }
  saveRDS(list(null_minp = null_minp, shuffle = shuffle, real = run_all(R, D),
               shuffled = run_all(R[shuffle, ], D[shuffle, ])), cache)
}
gs <- readRDS(cache)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-genome-scan" button-text="See code for details" toggle-text=text-capture footer="done!" %}

First, a few genes people ask about, with the real survival:

``` r
genes <- c(TP53 = "7157", ESR1 = "2099", ERBB2 = "2064", MKI67 = "4288", FOXM1 = "2305")
tab <- gs$real[genes, c("continuous", "median_split", "best_cut", "best_pct", "best_hr", "best_cut_perm")]
rownames(tab) <- names(genes)
round(tab, 4)
```

    ##       continuous median_split best_cut best_pct best_hr best_cut_perm
    ## TP53      0.2271       0.0689   0.0141       42  1.4996         0.150
    ## ESR1      0.9562       0.3993   0.0463       87  1.6860         0.358
    ## ERBB2     0.7336       0.8794   0.1475       27  0.7684         0.762
    ## MKI67     0.3324       0.4882   0.2034       68  1.2447         0.874
    ## FOXM1     0.4558       0.0181   0.0181       50  1.4695         0.185

Read across a row and the trap is visible. TP53 mRNA is not associated with survival as a continuous variable (p = 0.23) or at the median (p = 0.07), but its best cutpoint, at the 42nd percentile, gives p = 0.014, and the permutation-adjusted p-value of that search is 0.15. A paper reporting the TP53 split would publish the raw number. Now the whole genome, with the real and the shuffled survival:

``` r
share_sig <- function(m) c(continuous = mean(m[, "continuous"] < 0.05),
                           median_split = mean(m[, "median_split"] < 0.05),
                           best_cut = mean(m[, "best_cut"] < 0.05),
                           best_cut_perm = mean(m[, "best_cut_perm"] < 0.05))
round(rbind(real_survival = share_sig(gs$real), shuffled_survival = share_sig(gs$shuffled)), 3)
```

    ##                   continuous median_split best_cut best_cut_perm
    ## real_survival          0.129        0.095    0.527         0.117
    ## shuffled_survival      0.057        0.058    0.424         0.049

With the survival shuffled, no gene can be related to survival, and the median split and the continuous model call 5.8% and 5.7% of genes significant. The best cutpoint calls 42.4%, close to the 41.4% from the simulation: the inflation is a property of the search, not of the simulated data. The permutation-adjusted p-value brings it back to 4.9%. With the real survival, the best cutpoint calls 52.7% of all expressed genes prognostic. Some of that is real (12.9% of genes pass the continuous test, more than the 5.7% expected by chance), but most of it is the search.

![fig 7: the best-looking gene after shuffling survival across patients, split at its best cutpoint; it cannot be related to survival](:survival-analysis-r-cutpoint/shuffled-best-fig-1.png)

*fig 7: the best-looking gene after shuffling survival across patients, split at its best cutpoint; it cannot be related to survival*

Fig 7 is the gene with the smallest best-cutpoint p-value in the shuffled data, MAPKAPK2 (Entrez ID 9261), with p = 4.7e-07. It is a clean, convincing KM plot of a gene with no relation to survival. Across 15,046 genes and 81 cutpoints each, plots like this are guaranteed to exist.

### Conclusion

Censored patients carry information: they survived at least until they were last seen. Dropping them or counting them as deaths biased the median survival down by 25% to 63% and pulled a true hazard ratio of 2 towards 1, and the size of the bias depended on how long the study ran. Kaplan-Meier, the log-rank test and the Cox model handle censoring through the risk set, and each is a few lines of R that match `survfit()`, `survdiff()` and `coxph()` exactly. In TCGA breast cancer, with 86% of patients censored and a median follow-up of about 2.6 years, naive summaries are meaningless, the ER effect is not proportional, and the TCGA-CDR advises PFI or DFI over overall survival. For a gene, taking the best of 81 cutpoints called a gene with no effect significant in 41% of simulated studies and in 42% of real TCGA genes once survival was shuffled, and it inflated the hazard ratio as well. The fix is cheap: keep the gene continuous in a Cox model, pre-specify the split if a KM figure is needed, and if the threshold itself is the question, report a p-value that accounts for the search (permutation or the Altman formula). Before trusting any TCGA survival result, check the censoring share, the median follow-up and the endpoint, and run `cox.zph()`.

| Analysis of a gene's effect on survival             | False positives at p &lt; 0.05 (null gene) | When to use                             |
|-----------------------------------------------------|--------------------------------------------|-----------------------------------------|
| continuous covariate in a Cox model                 | 5.0% (simulated), 5.7% (TCGA, shuffled)    | the default                             |
| split at the median (or another pre-specified cut)  | 5.9%, 5.8%                                 | for a KM figure; loses power            |
| best of 81 cutpoints, raw p-value                   | 41.4%, 42.4%                               | never                                   |
| best cutpoint with corrected or permutation p-value | 4.1%, 4.9%                                 | when a threshold itself is the question |

### References:

-   Kaplan EL, Meier P. 1958. Nonparametric estimation from incomplete observations. Journal of the American Statistical Association 53:457–481. <https://doi.org/10.1080/01621459.1958.10501452>
-   Peto R, Peto J. 1972. Asymptotically efficient rank invariant test procedures. Journal of the Royal Statistical Society A 135:185–207. <https://doi.org/10.2307/2344317>
-   Cox DR. 1972. Regression models and life-tables. Journal of the Royal Statistical Society B 34:187–220. <https://doi.org/10.1111/j.2517-6161.1972.tb00899.x>
-   Grambsch PM, Therneau TM. 1994. Proportional hazards tests and diagnostics based on weighted residuals. Biometrika 81:515–526. <https://doi.org/10.1093/biomet/81.3.515>
-   Lausen B, Schumacher M. 1992. Maximally selected rank statistics. Biometrics 48:73–85. <https://doi.org/10.2307/2532740>
-   Altman DG, Lausen B, Sauerbrei W, Schumacher M. 1994. Dangers of using "optimal" cutpoints in the evaluation of prognostic factors. Journal of the National Cancer Institute 86:829–835. <https://doi.org/10.1093/jnci/86.11.829>
-   Hothorn T, Lausen B. 2003. On the exact distribution of maximally selected rank statistics. Computational Statistics & Data Analysis 43:121–137. <https://doi.org/10.1016/S0167-9473(02)00225-6>
-   Royston P, Altman DG, Sauerbrei W. 2006. Dichotomizing continuous predictors in multiple regression: a bad idea. Statistics in Medicine 25:127–141. <https://doi.org/10.1002/sim.2331>
-   Cancer Genome Atlas Network. 2012. Comprehensive molecular portraits of human breast tumours. Nature 490:61–70. <https://doi.org/10.1038/nature11412>
-   Liu J, Lichtenberg T, Hoadley KA, et al. 2018. An integrated TCGA Pan-Cancer Clinical Data Resource to drive high-quality survival outcome analytics. Cell 173:400–416. <https://doi.org/10.1016/j.cell.2018.02.052>
-   Cerami E, Gao J, Dogrusoz U, et al. 2012. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discovery 2:401–404. <https://doi.org/10.1158/2159-8290.CD-12-0095> (data: <https://github.com/cBioPortal/datahub>)
-   Therneau TM, Grambsch PM. 2000. Modeling Survival Data: Extending the Cox Model. Springer. <https://doi.org/10.1007/978-1-4757-3294-8>
