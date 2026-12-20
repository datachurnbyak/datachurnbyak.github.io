---
lng_pair: id_interaction_terms_difference_of_differences
title: "Interaction terms: test the difference of differences, don't compare two gene lists"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["rna-seq", "experimental design", "interaction", "limma", "DESeq2", "r"]
img: ":interaction-terms-difference-of-differences/calls-scatter-1.png"
date: 2021-10-06 09:00:00 -0600
meta_modify_date: 2021-10-06 09:00:00 -0600
meta_description: "Significant in one genotype but not the other is not a genotype-specific response. Build the design matrix by hand and test the interaction in limma and DESeq2."
---

### Introduction

<!-- outline-start -->Many experiments cross two factors: wild type and mutant, each with and without a treatment. The question is almost always "does the mutation change the response to the treatment?". The usual shortcut is to find the treatment-responsive genes in each genotype separately and call the genes that are significant in one list but not the other "genotype-specific". That shortcut compares two p-values, and the difference between significant and not significant is not itself significant.<!-- outline-end --> The right test is an interaction term: a difference of differences, tested in one model.

> I ran DESeq2 in the wild type and in the mutant separately, and hundreds of genes respond only in the wild type. Does the mutation switch them off?

Questions about designs and contrasts are among the most common on the Bioconductor support site and on Biostars, and this one comes up again and again. In this post we simulate a 2 × 2 experiment where we know which genes really respond differently, watch the two-lists approach label genes that respond the same way in both genotypes as specific, work out why, then build the design matrix by hand, read every coefficient, and test the interaction with limma and DESeq2. Finally we repeat it on a fission yeast stress time course. This post builds on [one-way ANOVA](/posts/2021-06-14-OneWay-ANOVA), which compared means of several groups along one factor; here there are two factors.

### Background

Take one gene. $$y_{ijk}$$ is its log expression in genotype $$i$$ (wt or mut), treatment $$j$$ (ctrl or stress), replicate $$k = 1, \dots, n$$. With two indicator variables, $$\text{mut}_i$$ (1 for the mutant) and $$\text{stress}_j$$ (1 for the stressed samples), the two-way model with interaction is

$$
y_{ijk} = \beta_0 + \beta_1\, \text{mut}_i + \beta_2\, \text{stress}_j + \beta_3\, \text{mut}_i\, \text{stress}_j + \varepsilon_{ijk}, \qquad \varepsilon_{ijk} \sim N(0, \sigma^2).
$$

Filling in the four combinations gives the mean of each cell:

|     | ctrl                  | stress                                    | response (stress − ctrl) |
|-----|-----------------------|-------------------------------------------|--------------------------|
| wt  | $$\beta_0$$           | $$\beta_0 + \beta_2$$                     | $$\beta_2$$              |
| mut | $$\beta_0 + \beta_1$$ | $$\beta_0 + \beta_1 + \beta_2 + \beta_3$$ | $$\beta_2 + \beta_3$$    |

So $$\beta_0$$ is the wild-type control mean, $$\beta_1$$ is the genotype difference in control, $$\beta_2$$ is the stress response **in wild type** (not "the stress effect"), and

$$
\beta_3 = (\mu_{\text{mut,stress}} - \mu_{\text{mut,ctrl}}) - (\mu_{\text{wt,stress}} - \mu_{\text{wt,ctrl}}),
$$

the mutant's response minus the wild type's response. A gene whose response depends on genotype is a gene with $$\beta_3 \neq 0$$, and that is the hypothesis to test.

The two-lists approach tests $$\beta_2 = 0$$ and $$\beta_2 + \beta_3 = 0$$ separately and reads "rejected once, not rejected the other time" as $$\beta_3 \neq 0$$. Not rejecting a hypothesis does not show it is true, so that conclusion does not follow.

#### Intuitive explanation of the difference of differences

Draw the four cell means as two lines, one per genotype, from control to stress (an interaction plot). The slope of each line is that genotype's response. If the lines are parallel the genotypes respond the same way, whatever their starting levels; the interaction is the difference in slope. Each slope is estimated with noise, so with three replicates one slope can clear the significance bar while a parallel one just misses it. Calling that gene "specific" is reading noise in the second slope as biology.

### Simulating data where we know the answer

6,000 genes, 3 replicates in each of the four cells, counts drawn from a negative binomial as in real RNA-seq. Three kinds of genes:

-   **no response** (4,200): stress does nothing; 15% of all genes differ between genotypes at baseline.
-   **same response** (1,500): stress changes them by the same log2 fold change in both genotypes, between 0.3 and 1.5 in size, up or down.
-   **different response** (300): a third respond only in wild type, a third only in the mutant, and a third in opposite directions, with log2 fold changes of 1 to 2.

``` r
set.seed(2021)
G <- 6000; n <- 3
truth <- rep(c("none", "same", "different"), c(4200, 1500, 300))
kind <- rep(c("none", "same", "wt only", "mut only", "opposite"), c(4200, 1500, 100, 100, 100))
geno_lfc <- ifelse(runif(G) < 0.15, rnorm(G, 0, 1), 0)       # baseline genotype differences
lfc_wt <- lfc_mut <- rep(0, G)
same <- truth == "same"
lfc_wt[same] <- sample(c(-1, 1), sum(same), TRUE) * runif(sum(same), 0.3, 1.5)
lfc_mut[same] <- lfc_wt[same]
d <- truth == "different"
size <- sample(c(-1, 1), sum(d), TRUE) * runif(sum(d), 1, 2)
lfc_wt[d]  <- ifelse(kind[d] == "mut only", 0, size)
lfc_mut[d] <- ifelse(kind[d] == "wt only", 0, ifelse(kind[d] == "opposite", -size, size))
table(kind)
```

    ## kind
    ## mut only     none opposite     same  wt only 
    ##      100     4200      100     1500      100

``` r
coldata <- data.frame(genotype  = factor(rep(c("wt", "mut"), each = 2 * n), levels = c("wt", "mut")),
                      treatment = factor(rep(rep(c("ctrl", "stress"), each = n), 2), levels = c("ctrl", "stress")))
is_mut <- coldata$genotype == "mut"; is_stress <- coldata$treatment == "stress"
base_mean <- pmax(exp(rnorm(G, log(150), 1.3)), 5)
log2_mu <- outer(geno_lfc, is_mut) + outer(lfc_wt, !is_mut & is_stress) + outer(lfc_mut, is_mut & is_stress)
dispersion <- 0.03 + 1 / base_mean                           # noisier at low counts, as in real data
counts <- matrix(rnbinom(G * 12, mu = base_mean * 2^log2_mu, size = 1 / dispersion), G)
rownames(counts) <- paste0("gene", seq_len(G))
colnames(counts) <- rownames(coldata) <- paste(coldata$genotype, coldata$treatment, rep(1:n, 4), sep = "_")
counts[c(1, 4300, 5801), ]
```

    ##          wt_ctrl_1 wt_ctrl_2 wt_ctrl_3 wt_stress_1 wt_stress_2 wt_stress_3
    ## gene1          292       386       344         273         288         453
    ## gene4300        14        32        17          26          34          58
    ## gene5801        60        95        67          43          96          88
    ##          mut_ctrl_1 mut_ctrl_2 mut_ctrl_3 mut_stress_1 mut_stress_2
    ## gene1           259        333        238          337          371
    ## gene4300         23         21         20           28           52
    ## gene5801         56         63         80           19           20
    ##          mut_stress_3
    ## gene1             305
    ## gene4300           56
    ## gene5801           28

The three rows printed are a gene with no response, a same-response gene and a wild-type-only gene.

### The common approach: two gene lists

Split the samples by genotype, run DESeq2 with `~ treatment` in each half, and compare the lists at an adjusted p-value of 0.05.

``` r
library(DESeq2)
de_within <- function(g) {
  keep <- coldata$genotype == g
  dds <- DESeqDataSetFromMatrix(counts[, keep], coldata[keep, ], design = ~ treatment)
  results(DESeq(dds, quiet = TRUE), name = "treatment_stress_vs_ctrl")
}
res_wt <- de_within("wt"); res_mut <- de_within("mut")
sig <- function(res) !is.na(res$padj) & res$padj < 0.05
sig_wt <- sig(res_wt); sig_mut <- sig(res_mut)
two_list_call <- ifelse(sig_wt & sig_mut, "both", ifelse(sig_wt, "wt only", ifelse(sig_mut, "mut only", "neither")))
table(two_list_call)
```

    ## two_list_call
    ##     both mut only  neither  wt only 
    ##      875      321     4500      304

304 genes respond "only in wild type" and 321 "only in the mutant". Now compare with the truth:

``` r
specific_2l <- two_list_call %in% c("wt only", "mut only")
table(truth = factor(truth, levels = c("none", "same", "different")), called_specific = specific_2l)
```

    ##            called_specific
    ## truth       FALSE TRUE
    ##   none       4109   91
    ##   same       1149  351
    ##   different   117  183

Of the 625 genes called genotype-specific, 351 respond identically in both genotypes and 91 do not respond at all, so 71% of the list is wrong. It also misses genes: of the 100 genes that go up in one genotype and down in the other, the most "genotype-dependent" kind there is, only 6 are on the list, because they are significant in both genotypes and land in "both".

Fig 1 shows three genes. The first is a same-response gene called "wt only": its true response is the same in both genotypes, but with three noisy replicates per cell the wild-type slope came out steeper and crossed the significance bar while the mutant's did not. The second really responds only in wild type. The third responds in opposite directions and is called "both".

![fig 1: log2 counts per million of three simulated genes; lines join the cell means of each genotype](:interaction-terms-difference-of-differences/examples-fig-1.png)

*fig 1: log2 counts per million of three simulated genes; lines join the cell means of each genotype*

### Why it happens

#### One gene: two p-values are not a test

Take the first gene in fig 1.

``` r
g <- ex_same
c(true_lfc_wt = lfc_wt[g], true_lfc_mut = lfc_mut[g])
```

    ##  true_lfc_wt true_lfc_mut 
    ##   -0.3367721   -0.3367721

``` r
signif(rbind(wt = unlist(res_wt[g, c("log2FoldChange", "lfcSE", "pvalue", "padj")]),
             mut = unlist(res_mut[g, c("log2FoldChange", "lfcSE", "pvalue", "padj")])), 3)
```

    ##     log2FoldChange lfcSE pvalue  padj
    ## wt          -1.090 0.372 0.0035 0.020
    ## mut         -0.501 0.362 0.1660 0.462

Both genotypes have a true log2 fold change of -0.34. The wild-type estimate overshoots to -1.09 (adjusted p = 0.02), which is how it got over the bar, and the mutant's is -0.5 (adjusted p = 0.46). The question we care about is whether the two fold changes differ. The two estimates come from different samples, so they are independent, and the variance of their difference is the sum of their variances:

$$
z = \frac{\hat\beta_{\text{mut}} - \hat\beta_{\text{wt}}}{\sqrt{\text{SE}_{\text{wt}}^2 + \text{SE}_{\text{mut}}^2}}
$$

``` r
z <- (res_mut$log2FoldChange[g] - res_wt$log2FoldChange[g]) / sqrt(res_wt$lfcSE[g]^2 + res_mut$lfcSE[g]^2)
c(z = z, p_difference = 2 * pnorm(-abs(z)))
```

    ##            z p_difference 
    ##    1.1259187    0.2601999

``` r
# the same test for every same-response gene the two lists called specific
summary(diff_p[truth == "same" & specific_2l])
```

    ##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ## 0.0000881 0.0977867 0.2616314 0.3174102 0.4705764 0.9976405

The difference has p = 0.26: no evidence that the responses differ. This gene was picked as a typical case: across all 351 same-response genes the two lists called specific, the median p-value for the difference is 0.26, and only 12% are below 0.05. This is the point of Gelman and Stern (2006): a significant result in one group and a non-significant one in another says almost nothing about whether the groups differ. Nieuwenhuis et al. (2011) found the same mistake in about half of the neuroscience papers that could have made it.

#### Many genes: the error is worst at moderate power

For a same-response gene, let $$p$$ be the power to detect its response in one genotype. The two tests use different samples, so the chance that exactly one of them is significant is

$$
P(\text{called specific}) = p(1 - p) + (1 - p)p = 2p(1 - p),
$$

which is close to 0 when the response is too small to see or so large that it is seen in both, and 50% when $$p = 0.5$$. More replicates do not fix it; they move the genes at risk to smaller effects.

Power depends on the fold change and on how noisy the gene is, so to check the formula we group the same-response genes by their signal-to-noise ratio: the true fold change divided by its standard error. For a negative binomial count with mean $$\mu$$ and dispersion $$\alpha$$ the variance of the log count is about $$1/\mu + \alpha$$, so with $$n$$ samples per group

$$
\text{SE}(\log_2 \text{FC}) \approx \frac{1}{\ln 2} \sqrt{\frac{1/\mu_{\text{ctrl}} + \alpha}{n} + \frac{1/\mu_{\text{stress}} + \alpha}{n}} .
$$

``` r
se_true <- sqrt((1 / base_mean + dispersion) / n + (1 / (base_mean * 2^lfc_wt) + dispersion) / n) / log(2)
snr <- abs(lfc_wt) / se_true
bins <- cut(snr[same], breaks = c(0, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, Inf))
power <- tapply((sig_wt[same] + sig_mut[same]) / 2, bins, mean)   # power in one genotype
observed <- tapply(specific_2l[same], bins, mean)
round(cbind(genes = table(bins), power, expected_2p1p = 2 * power * (1 - power), observed), 3)
```

    ##         genes power expected_2p1p observed
    ## (0,1]      25 0.060         0.113    0.120
    ## (1,1.5]    97 0.093         0.168    0.165
    ## (1.5,2]   171 0.161         0.270    0.251
    ## (2,2.5]   181 0.320         0.436    0.409
    ## (2.5,3]   177 0.531         0.498    0.531
    ## (3,3.5]   148 0.689         0.428    0.365
    ## (3.5,4]   152 0.852         0.252    0.270
    ## (4,5]     262 0.956         0.084    0.088
    ## (5,Inf]   287 0.995         0.010    0.010

![fig 2: same-response genes called genotype-specific by the two-lists approach (bars), by signal-to-noise; the red line is 2p(1 - p) from the observed power (dashed)](:interaction-terms-difference-of-differences/power-fig-1.png)

*fig 2: same-response genes called genotype-specific by the two-lists approach (bars), by signal-to-noise; the red line is 2p(1 - p) from the observed power (dashed)*

The bars follow $$2p(1-p)$$ closely (fig 2). Genes whose fold change is 2.5 to 3 times its standard error have 53% power in each genotype, and 53% of them are called genotype-specific. Only genes with a large signal-to-noise ratio are safe, and with three replicates 44% of the same-response genes in this simulation sit between 2 and 4, in the danger zone.

### Building the design matrix by hand

The fix is to put all twelve samples in one model and test $$\beta_3$$. To be sure what the software tests, let's build the design matrix ourselves. With treatment coding (R's default) each column is one term of the equation in the Background:

``` r
X <- cbind(intercept = 1, mut = as.numeric(is_mut), stress = as.numeric(is_stress),
           mut_x_stress = as.numeric(is_mut & is_stress))
rownames(X) <- rownames(coldata)
X
```

    ##              intercept mut stress mut_x_stress
    ## wt_ctrl_1            1   0      0            0
    ## wt_ctrl_2            1   0      0            0
    ## wt_ctrl_3            1   0      0            0
    ## wt_stress_1          1   0      1            0
    ## wt_stress_2          1   0      1            0
    ## wt_stress_3          1   0      1            0
    ## mut_ctrl_1           1   1      0            0
    ## mut_ctrl_2           1   1      0            0
    ## mut_ctrl_3           1   1      0            0
    ## mut_stress_1         1   1      1            1
    ## mut_stress_2         1   1      1            1
    ## mut_stress_3         1   1      1            1

``` r
X_r <- model.matrix(~ genotype * treatment, data = coldata)
all.equal(X, X_r, check.attributes = FALSE)
```

    ## [1] TRUE

`model.matrix()` builds the same matrix; it names the columns `genotypemut`, `treatmentstress` and `genotypemut:treatmentstress`. Now fit the first gene of fig 1 on the log2 CPM scale by least squares, $$\hat\beta = (X^T X)^{-1} X^T y$$, and compare with the difference of differences of the four cell means:

``` r
y <- logcpm[g, ]
beta <- solve(t(X) %*% X, t(X) %*% y)
cell <- tapply(y, list(coldata$genotype, coldata$treatment), mean)
round(cell, 3)
```

    ##      ctrl stress
    ## wt  4.583  3.454
    ## mut 4.243  3.783

``` r
dod <- (cell["mut", "stress"] - cell["mut", "ctrl"]) - (cell["wt", "stress"] - cell["wt", "ctrl"])
c(beta3 = beta[4], difference_of_differences = dod)
```

    ##                     beta3 difference_of_differences 
    ##                 0.6681962                 0.6681962

``` r
fit_lm <- lm(y ~ genotype * treatment, data = coldata)
all.equal(as.vector(beta), as.vector(coef(fit_lm)))
```

    ## [1] TRUE

All four coefficients can be read off the cell means: 4.583 is the wt control mean, -1.128 is the wild-type stress response, and $$\beta_3$$ = 0.668 is exactly the difference of the two responses.

#### Cell-means coding

The other common choice drops the intercept and gives each of the four groups its own column. Each coefficient is then a cell mean, and every comparison becomes an explicit contrast: a vector of weights on the cell means. The interaction is $$c = (1, -1, -1, 1)$$ on (wt ctrl, wt stress, mut ctrl, mut stress).

``` r
coldata$group <- factor(paste(coldata$genotype, coldata$treatment, sep = "_"),
                        levels = c("wt_ctrl", "wt_stress", "mut_ctrl", "mut_stress"))
X_cm <- model.matrix(~ 0 + group, data = coldata)
colnames(X_cm) <- levels(coldata$group)
beta_cm <- solve(t(X_cm) %*% X_cm, t(X_cm) %*% y)
contrast <- c(wt_ctrl = 1, wt_stress = -1, mut_ctrl = -1, mut_stress = 1)
c(cell_means = as.vector(beta_cm), interaction = sum(contrast * beta_cm))
```

    ## cell_means1 cell_means2 cell_means3 cell_means4 interaction 
    ##   4.5825501   3.4542065   4.2426968   3.7825493   0.6681962

Same number. The two codings are the same model written two ways: same fitted values, same residuals, same test. Treatment coding is convenient when the interaction is all you want (it is one coefficient); cell-means coding is easier to read when you want several comparisons from one fit.

#### The interaction costs precision

There is a reason people reach for the two lists: the interaction test finds fewer genes. Each cell mean has variance $$\sigma^2/n$$. A response within one genotype is a difference of two cell means, variance $$2\sigma^2/n$$; the interaction is a sum of four, variance $$4\sigma^2/n$$. Its standard error is $$\sqrt{2}$$ times larger, so the same difference needs to be bigger to be detected.

``` r
se <- summary(fit_lm)$coefficients[, "Std. Error"]
c(se_wt_response = se[["treatmentstress"]], se_interaction = se[["genotypemut:treatmentstress"]],
  ratio = se[["genotypemut:treatmentstress"]] / se[["treatmentstress"]])
```

    ## se_wt_response se_interaction          ratio 
    ##      0.2990422      0.4229095      1.4142136

That is the honest price of asking the right question. The two-lists approach does not get around it; it answers a different question.

#### The link to ANOVA

In the [one-way ANOVA post](/posts/2021-06-14-OneWay-ANOVA) the F test compared the variance between groups with the variance within them. A two-way ANOVA table splits the between-group variance into a genotype part, a treatment part and an interaction part. With two levels per factor the interaction has one degree of freedom, and its F statistic is the square of the t statistic for $$\beta_3$$:

``` r
tab <- anova(fit_lm)
tab
```

    ## Analysis of Variance Table
    ## 
    ## Response: y
    ##                    Df  Sum Sq Mean Sq F value   Pr(>F)   
    ## genotype            1 0.00010 0.00010  0.0007 0.978953   
    ## treatment           1 1.89248 1.89248 14.1083 0.005575 **
    ## genotype:treatment  1 0.33486 0.33486  2.4964 0.152762   
    ## Residuals           8 1.07311 0.13414                    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
all.equal(tab["genotype:treatment", "F value"], summary(fit_lm)$coefficients[4, "t value"]^2)
```

    ## [1] TRUE

### A better approach: test the interaction

#### Steps:

##### 1. Fit one model with all samples and the interaction term

In limma (with voom for counts) the interaction is coefficient 4 of the treatment-coded design:

``` r
library(limma)
dge <- calcNormFactors(DGEList(counts))
v <- voom(dge, X_r)
fit <- eBayes(lmFit(v, X_r))
colnames(fit$coefficients)
```

    ## [1] "(Intercept)"                 "genotypemut"                
    ## [3] "treatmentstress"             "genotypemut:treatmentstress"

``` r
tt_coef <- topTable(fit, coef = "genotypemut:treatmentstress", number = Inf, sort.by = "none")
head(tt_coef[order(tt_coef$P.Value), c("logFC", "AveExpr", "t", "adj.P.Val")], 4)
```

    ##              logFC  AveExpr         t    adj.P.Val
    ## gene5995  4.338884 7.625677  13.36786 1.018495e-26
    ## gene5905  4.220600 6.895451  12.48328 3.905604e-24
    ## gene5997  4.524310 6.271319  12.29327 1.074149e-23
    ## gene5922 -3.855528 7.393703 -11.88458 1.673288e-22

##### 2. Or write the difference of differences as a contrast

With the cell-means design, `makeContrasts()` lets us write the question in words. The other contrasts show what each treatment-coded coefficient was:

``` r
v_cm <- voom(dge, X_cm)
fit_cm <- lmFit(v_cm, X_cm)
cm <- makeContrasts(stress_in_wt  = wt_stress - wt_ctrl,
                    stress_in_mut = mut_stress - mut_ctrl,
                    interaction   = (mut_stress - mut_ctrl) - (wt_stress - wt_ctrl),
                    levels = X_cm)
cm
```

    ##             Contrasts
    ## Levels       stress_in_wt stress_in_mut interaction
    ##   wt_ctrl              -1             0           1
    ##   wt_stress             1             0          -1
    ##   mut_ctrl              0            -1          -1
    ##   mut_stress            0             1           1

``` r
fit_cm2 <- eBayes(contrasts.fit(fit_cm, cm))
tt_con <- topTable(fit_cm2, coef = "interaction", number = Inf, sort.by = "none")
all.equal(tt_con$t, tt_coef$t)
```

    ## [1] TRUE

Identical t statistics for all 6,000 genes. The `stress_in_wt` contrast is coefficient `treatmentstress` of the first fit, and `stress_in_mut` is `treatmentstress + genotypemut:treatmentstress`.

##### 3. The same in DESeq2

DESeq2 names the interaction coefficient after both factors, and `results(name = ...)` tests it. A list in `contrast` adds coefficients, which gives the mutant's stress response:

``` r
dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ genotype + treatment + genotype:treatment)
dds <- DESeq(dds, quiet = TRUE)
resultsNames(dds)
```

    ## [1] "Intercept"                   "genotype_mut_vs_wt"         
    ## [3] "treatment_stress_vs_ctrl"    "genotypemut.treatmentstress"

``` r
res_int <- results(dds, name = "genotypemut.treatmentstress")
res_wt_joint  <- results(dds, name = "treatment_stress_vs_ctrl")
res_mut_joint <- results(dds, contrast = list(c("treatment_stress_vs_ctrl", "genotypemut.treatmentstress")))
summary(res_int, alpha = 0.05)
```

    ## 
    ## out of 6000 with nonzero total read count
    ## adjusted p-value < 0.05
    ## LFC > 0 (up)       : 128, 2.1%
    ## LFC < 0 (down)     : 128, 2.1%
    ## outliers [1]       : 0, 0%
    ## low counts [2]     : 0, 0%
    ## (mean count < 2)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

With a cell-means design in DESeq2 the contrast is a numeric vector over `resultsNames()`. It gives the same answer:

``` r
dds_cm <- DESeqDataSetFromMatrix(counts, coldata, design = ~ 0 + group)
dds_cm <- DESeq(dds_cm, quiet = TRUE)
resultsNames(dds_cm)
```

    ## [1] "groupwt_ctrl"    "groupwt_stress"  "groupmut_ctrl"   "groupmut_stress"

``` r
res_int_cm <- results(dds_cm, contrast = c(1, -1, -1, 1))
c(log2FoldChange = all.equal(res_int$log2FoldChange, res_int_cm$log2FoldChange, tolerance = 1e-4),
  pvalue = all.equal(res_int$pvalue, res_int_cm$pvalue, tolerance = 1e-4))
```

    ## log2FoldChange         pvalue 
    ##           TRUE           TRUE

##### 4. Compare with the truth

``` r
score <- function(called) c(calls = sum(called),
                            different_found = sum(called & truth == "different"),
                            same_called = sum(called & truth == "same"),
                            none_called = sum(called & truth == "none"),
                            false_share = round(mean(truth[called] != "different"), 3))
calls <- list(two_lists_DESeq2 = specific_2l,
              interaction_limma = tt_coef$adj.P.Val < 0.05,
              interaction_DESeq2 = sig(res_int))
sc <- t(sapply(calls, score))
sc
```

    ##                    calls different_found same_called none_called false_share
    ## two_lists_DESeq2     625             183         351          91       0.707
    ## interaction_limma    248             239           3           6       0.036
    ## interaction_DESeq2   256             242           3          11       0.055

Testing the interaction found 242 (DESeq2) and 239 (limma) of the 300 genes that really respond differently, more than the two lists' 183, and only 6% and 4% of its calls were wrong, against 71% for the two lists. Fig 3 shows why: the two lists' calls (left) include a whole cloud of genes on the diagonal, where the response is the same in both genotypes; the interaction calls (right) are off the diagonal.

![fig 3: estimated stress log2 fold change in wild type and in the mutant for the genes each approach calls genotype-dependent, coloured by the truth](:interaction-terms-difference-of-differences/calls-scatter-1.png)

*fig 3: estimated stress log2 fold change in wild type and in the mutant for the genes each approach calls genotype-dependent, coloured by the truth*

### Does it hold on real data?

The `fission` data package (Leong et al. 2014) holds RNA-seq read counts for fission yeast, *Schizosaccharomyces pombe*: wild type and a deletion of the transcription factor gene *atf21*, at 0, 15, 30, 60, 120 and 180 minutes after osmotic stress with 1 M sorbitol, three replicates each (36 samples, 7,039 genes). It is the example the DESeq2 vignette uses for interactions in a time course. I downloaded the source tarball of the Bioconductor 3.13 release rather than installing the package; it holds a `RangedSummarizedExperiment` that `load()` reads.

``` r
f <- "data/fission_1.12.0.tar.gz"
if (!file.exists(f))
  download.file("https://bioconductor.org/packages/3.13/data/experiment/src/contrib/fission_1.12.0.tar.gz", f, mode = "wb")
if (!file.exists("data/fission/data/fission.RData")) untar(f, exdir = "data")
library(SummarizedExperiment)
load("data/fission/data/fission.RData")
fission_counts <- assay(fission)
fission_cd <- as.data.frame(colData(fission))
dim(fission_counts)
```

    ## [1] 7039   36

``` r
table(fission_cd$strain, fission_cd$minute)
```

    ##      
    ##       0 15 30 60 120 180
    ##   wt  3  3  3  3   3   3
    ##   mut 3  3  3  3   3   3

To match the 2 × 2 design, take the unstressed samples (minute 0) and one time point, and ask whether the stress response differs between wild type and *atf21Δ*. Rather than pick one time point, I run both approaches at each of the five, on the genes with at least 10 reads in at least 3 of the 12 samples.

{% capture text-capture %}

``` r
fit_timepoint <- function(minute) {
  keep <- fission_cd$minute %in% c("0", minute)
  cnt <- fission_counts[, keep]
  cd <- data.frame(genotype = relevel(factor(fission_cd$strain[keep]), "wt"),
                   treatment = factor(ifelse(fission_cd$minute[keep] == "0", "ctrl", "stress")))
  cnt <- cnt[rowSums(cnt >= 10) >= 3, ]
  within <- lapply(c("wt", "mut"), function(g) {
    i <- cd$genotype == g
    dds <- DESeqDataSetFromMatrix(cnt[, i], cd[i, ], design = ~ treatment)
    results(DESeq(dds, quiet = TRUE), name = "treatment_stress_vs_ctrl")
  })
  dds <- DESeq(DESeqDataSetFromMatrix(cnt, cd, design = ~ genotype + treatment + genotype:treatment), quiet = TRUE)
  X <- model.matrix(~ genotype * treatment, data = cd)
  fit <- eBayes(lmFit(voom(calcNormFactors(DGEList(cnt)), X), X))
  list(genes = rownames(cnt), wt = within[[1]], mut = within[[2]],
       int = results(dds, name = "genotypemut.treatmentstress"),
       limma = topTable(fit, coef = 4, number = Inf, sort.by = "none"))
}
cache <- "data/interaction-terms-difference-of-differences_fission.rds"
if (!file.exists(cache)) {
  fission_fits <- lapply(c("15", "30", "60", "120", "180"), fit_timepoint)
  names(fission_fits) <- c("15", "30", "60", "120", "180")
  saveRDS(fission_fits, cache)
}
fission_fits <- readRDS(cache)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fission-fit" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
summarise_fit <- function(r) {
  sw <- sig(r$wt); sm <- sig(r$mut)
  c(genes = length(r$genes), stress_wt = sum(sw), stress_mut = sum(sm),
    one_list_only = sum(xor(sw, sm)), interaction_DESeq2 = sum(sig(r$int)),
    interaction_limma = sum(r$limma$adj.P.Val < 0.05))
}
fission_tab <- t(sapply(fission_fits, summarise_fit))
fission_tab
```

    ##     genes stress_wt stress_mut one_list_only interaction_DESeq2
    ## 15   6024      1206       1575          1137                  1
    ## 30   6065      2033       2452          1131                  0
    ## 60   6070      1355       1055           870                  7
    ## 120  6033       438        568           434                  0
    ## 180  6010       336        391           363                  0
    ##     interaction_limma
    ## 15                  0
    ## 30                  0
    ## 60                  0
    ## 120                 0
    ## 180                 0

At every time point the two lists disagree on hundreds of genes, 363 to 1,137, while the interaction test finds between 0 and 7. At 30 minutes, the peak of the response, 1,131 genes are "significant in one strain only" and the interaction test finds 0 (DESeq2) and 0 (limma). Are those 1,131 genes atf21-dependent? Fig 4 plots their fold changes in the two strains.

![fig 4: stress response at 30 minutes in wild type and atf21 deletion, estimated separately in each strain; coloured genes are significant in one strain only](:interaction-terms-difference-of-differences/fission-scatter-1.png)

*fig 4: stress response at 30 minutes in wild type and atf21 deletion, estimated separately in each strain; coloured genes are significant in one strain only*

``` r
one <- xor(sig(r30$wt), sig(r30$mut))
c(genes = sum(one),
  same_direction = mean(sign(r30$wt$log2FoldChange[one]) == sign(r30$mut$log2FoldChange[one])),
  cor_fold_changes = cor(r30$wt$log2FoldChange[one], r30$mut$log2FoldChange[one]),
  median_abs_difference = median(abs(r30$wt$log2FoldChange[one] - r30$mut$log2FoldChange[one])),
  min_interaction_padj = min(r30$int$padj[one], na.rm = TRUE))
```

    ##                 genes        same_direction      cor_fold_changes 
    ##          1131.0000000             0.9531388             0.6999410 
    ## median_abs_difference  min_interaction_padj 
    ##             0.2771065             0.1976187

95% of them move in the same direction in both strains, their fold changes correlate at 0.7, and the median difference between strains is 0.28 log2 units. Fig 4 looks like the left panel of fig 3: genes sitting near the diagonal that crossed the threshold in one strain and just missed in the other.

#### What the interaction does find

The interaction test is not empty everywhere. At 60 minutes DESeq2 finds 7 genes; limma finds none, so I add its adjusted p-values for comparison:

``` r
r60 <- fission_fits[["60"]]
top_ids <- rownames(r60$int)[order(r60$int$pvalue)][1:fission_tab["60", "interaction_DESeq2"]]
data.frame(symbol = rowData(fission)[top_ids, "symbol"],
           baseMean = round(r60$int[top_ids, "baseMean"]),
           lfc_wt = round(r60$wt[top_ids, "log2FoldChange"], 2),
           lfc_mut = round(r60$mut[top_ids, "log2FoldChange"], 2),
           interaction = round(r60$int[top_ids, "log2FoldChange"], 2),
           padj_DESeq2 = signif(r60$int[top_ids, "padj"], 2),
           padj_limma = signif(r60$limma[top_ids, "adj.P.Val"], 2), row.names = top_ids)
```

    ##                    symbol baseMean lfc_wt lfc_mut interaction padj_DESeq2
    ## SPCC1281.04   SPCC1281.04       38   5.08    1.58       -3.49      0.0010
    ## SPAC1002.19          urg1      900   4.45    6.35        1.91      0.0010
    ## SPBC1773.06c SPBC1773.06c      521   3.20    1.97       -1.23      0.0011
    ## SPAC1002.18          urg3      805   1.21    2.11        0.90      0.0050
    ## SPCC1235.14          ght5      231  -0.37    0.70        1.06      0.0100
    ## SPAC1002.17c         urg2      656   3.92    5.48        1.56      0.0150
    ## SPCC61.03       SPCC61.03      679   0.87    0.07       -0.80      0.0380
    ##              padj_limma
    ## SPCC1281.04        0.51
    ## SPAC1002.19        1.00
    ## SPBC1773.06c       0.37
    ## SPAC1002.18        0.37
    ## SPCC1235.14        0.37
    ## SPAC1002.17c       1.00
    ## SPCC61.03          0.51

These are genes whose response really differs: SPCC1281.04 goes up 34-fold in wild type and 3-fold in the deletion strain. The two methods agree that the set is small and disagree on whether these borderline genes pass 5%, which is what we should expect with three replicates per cell and a test whose standard error is $$\sqrt{2}$$ times larger.

#### The whole time course in one test

Testing one time point at a time throws away most of the 36 samples. With six time points the "difference of differences" has five degrees of freedom: the strains may differ at any time after baseline. The DESeq2 vignette tests all of them at once with a likelihood ratio test that compares the full model with one that has no strain-by-time terms; in limma the same question is an F test on the five interaction coefficients. Both are the time-course version of the interaction F test in the ANOVA table above.

``` r
keep <- rowSums(fission_counts >= 10) >= 3
cache_lrt <- "data/interaction-terms-difference-of-differences_fission_lrt.rds"
if (!file.exists(cache_lrt)) {
  dds_tc <- DESeqDataSetFromMatrix(fission_counts[keep, ], fission_cd, design = ~ strain + minute + strain:minute)
  saveRDS(results(DESeq(dds_tc, test = "LRT", reduced = ~ strain + minute, quiet = TRUE)), cache_lrt)
}
res_lrt <- readRDS(cache_lrt)
X_tc <- model.matrix(~ strain * minute, data = fission_cd)
fit_tc <- eBayes(lmFit(voom(calcNormFactors(DGEList(fission_counts[keep, ])), X_tc), X_tc))
tt_tc <- topTable(fit_tc, coef = grep(":", colnames(X_tc)), number = Inf, sort.by = "none")
c(genes = sum(keep), LRT_DESeq2 = sum(sig(res_lrt)), F_limma = sum(tt_tc$adj.P.Val < 0.05),
  both = sum(sig(res_lrt) & tt_tc$adj.P.Val < 0.05))
```

    ##      genes LRT_DESeq2    F_limma       both 
    ##       6205          8          1          1

``` r
top_lrt <- rownames(res_lrt)[order(res_lrt$pvalue)][1:4]
data.frame(symbol = rowData(fission)[top_lrt, "symbol"], padj_DESeq2 = signif(res_lrt[top_lrt, "padj"], 2),
           padj_limma = signif(tt_tc[top_lrt, "adj.P.Val"], 2), row.names = top_lrt)
```

    ##              symbol padj_DESeq2 padj_limma
    ## SPBC2F12.09c  atf21     7.6e-16      0.440
    ## SPAC1002.18    urg3     1.0e-07      0.004
    ## SPAC1002.19    urg1     8.6e-05      0.650
    ## SPAC1002.17c   urg2     4.2e-04      0.580

![fig 5: the four genes with the strongest strain-dependent response over the time course (DESeq2 likelihood ratio test); normalised counts, lines join the strain means](:interaction-terms-difference-of-differences/fission-gene-fig-1.png)

*fig 5: the four genes with the strongest strain-dependent response over the time course (DESeq2 likelihood ratio test); normalised counts, lines join the strain means*

Using all 36 samples, DESeq2 finds 8 genes with a strain-dependent response somewhere in the time course and limma 1. DESeq2's top gene is *atf21* itself (fig 5). The deletion strain still has reads on the annotated *atf21* locus, so the deletion does not remove everything that is counted there; those reads peak at 30 minutes in both strains, but in wild type they are nearly gone by 60 minutes, while in the deletion strain they stay 6 times higher. The next three are *urg1*, *urg2* and *urg3*, neighbouring genes on chromosome I whose induction at 30 and 60 minutes is stronger in the deletion strain; all three were also among the 60-minute hits above.

The two methods disagree on which genes pass. limma's single gene, *urg3*, is also on DESeq2's list, but limma gives *atf21* an adjusted p-value of 0.44. For *atf21* the strain-by-time coefficients are all measured against a baseline of single-digit counts (4, 1, 4 reads in the three wild-type samples at time 0), and the two methods model such low counts differently: DESeq2 works on the counts, limma-voom on log-CPM with precision weights. I would not call either one wrong here. What they agree on is the point of this post: a handful of genes respond differently in the two strains, not the hundreds the two lists suggest.

### Conclusion

"Significant in genotype A, not significant in genotype B" is two separate tests, and the second one not rejecting tells us nothing. In the simulation, 71% of the genes called genotype-specific that way responded identically in both genotypes or not at all, and the approach missed genes that respond in opposite directions. The error is largest when power is moderate, exactly the situation of three replicates, and following $$2p(1-p)$$ it reached 53% of the same-response genes at moderate signal-to-noise. In the fission yeast data the two lists disagreed on 1,131 genes at 30 minutes while the interaction test found 0, and over the whole time course DESeq2 found 8 genes whose response depends on *atf21* and limma 1. The fix is a single model with all samples and an interaction term, $$\beta_3$$, which is the difference of the two responses. Whether it is written as a coefficient (treatment coding) or as the contrast $$(1, -1, -1, 1)$$ on the cell means, the test is the same, in limma and in DESeq2. It has a $$\sqrt{2}$$ larger standard error than a single response, and that is the real price of the question. A non-significant interaction is not proof that the responses are equal either; to argue that, show the confidence interval of $$\beta_3$$ and how narrow it is.

| Question                                    | Wrong way                              | Right way (limma)                                                                                                         | Right way (DESeq2)                                                                            |
|---------------------------------------------|----------------------------------------|---------------------------------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------------------------|
| does the response differ between genotypes? | significant in one list, not the other | `topTable(fit, coef = "genotypemut:treatmentstress")` or `makeContrasts((mut_stress - mut_ctrl) - (wt_stress - wt_ctrl))` | `results(dds, name = "genotypemut.treatmentstress")`                                          |
| what is the response in wild type?          |                                        | coefficient `treatmentstress`                                                                                             | `results(dds, name = "treatment_stress_vs_ctrl")`                                             |
| what is the response in the mutant?         |                                        | `treatmentstress + genotypemut:treatmentstress`                                                                           | `results(dds, contrast = list(c("treatment_stress_vs_ctrl", "genotypemut.treatmentstress")))` |
| does the response differ at any time point? | one list per time point                | `topTable()` on all strain:time coefficients (an F test)                                                                  | `DESeq(test = "LRT", reduced = ~ strain + minute)`                                            |

### References:

-   Gelman A, Stern H. 2006. The difference between "significant" and "not significant" is not itself statistically significant. The American Statistician 60:328–331. <https://doi.org/10.1198/000313006X152649>
-   Nieuwenhuis S, Forstmann BU, Wagenmakers EJ. 2011. Erroneous analyses of interactions in neuroscience: a problem of significance. Nature Neuroscience 14:1105–1107. <https://doi.org/10.1038/nn.2886>
-   Law CW, Zeglinski K, Dong X, Alhamdoosh M, Smyth GK, Ritchie ME. 2020. A guide to creating design matrices for gene expression experiments. F1000Research 9:1444. <https://doi.org/10.12688/f1000research.27893.1>
-   Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. <https://doi.org/10.1186/s13059-014-0550-8>
-   Ritchie ME, Phipson B, Wu D, et al. 2015. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47. <https://doi.org/10.1093/nar/gkv007>
-   Law CW, Chen Y, Shi W, Smyth GK. 2014. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biology 15:R29. <https://doi.org/10.1186/gb-2014-15-2-r29>
-   Robinson MD, Oshlack A. 2010. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biology 11:R25. <https://doi.org/10.1186/gb-2010-11-3-r25>
-   Leong HS, Dawson K, Wirth C, et al. 2014. A global non-coding RNA system modulates fission yeast protein levels in response to stress. Nature Communications 5:3947. <https://doi.org/10.1038/ncomms4947> (data: Bioconductor package `fission`, GEO GSE56761)
