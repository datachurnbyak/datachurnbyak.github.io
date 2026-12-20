---
lng_pair: id_mrna_protein_correlation_noise
title: "Why mRNA and protein barely correlate (and how much of that is just noise)"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "proteomics", "rna-seq", "measurement error", "correlation", "r"]
img: ":mrna-protein-correlation-noise/real-corrected-1.png"
date: 2024-05-09 09:00:00 -0600
meta_modify_date: 2024-05-09 09:00:00 -0600
meta_description: "Measurement error pulls every correlation towards zero. Spearman's correction for attenuation, checked by simulation, and applied to breast tumours measured twice at the RNA and twice at the protein level."
---

### Introduction

<!-- outline-start -->"mRNA levels explain only about 40% of the variation in protein levels" is one of the most quoted numbers in multi-omics, and the usual reading is biological: translation and degradation decide the rest. Part of that gap, though, is not biology at all. Every measurement has error, and error in either variable pulls a correlation towards zero.<!-- outline-end --> A gene whose protein follows its mRNA perfectly will still show a modest correlation if the proteomics is noisy.

> If mRNA and protein were perfectly correlated, what correlation would we observe with today's measurements? And how much of the observed gap can we put back?

In this post we derive the attenuation formula, check it by simulation, see how unstable the correction is with a realistic number of samples, and then apply it to breast tumours from TCGA that were measured twice at each level: RNA-seq and microarray for mRNA, mass spectrometry and antibody arrays for protein.

### Background

Write an observed measurement as the true value plus independent error, $$x = m + e_x$$ for mRNA and $$y = p + e_y$$ for protein. The **reliability** of a measurement is the share of its variance that is true signal:

$$
\lambda_x = \frac{\mathrm{var}(m)}{\mathrm{var}(m) + \mathrm{var}(e_x)} .
$$

Errors are independent of everything else, so they add variance but no covariance: $$\mathrm{cov}(x, y) = \mathrm{cov}(m, p)$$. Dividing by the observed standard deviations gives Spearman's (1904) attenuation formula:

$$
r_{xy} = \rho_{mp} \sqrt{\lambda_x \lambda_y} .
$$

If we measure each layer twice with independent errors, the correlation between the two replicates estimates the reliability, $$r_{x_1 x_2} = \lambda_x$$, so we can turn the formula around:

$$
\hat{\rho}_{mp} = \frac{r_{xy}}{\sqrt{r_{x_1 x_2}\, r_{y_1 y_2}}} .
$$

With two measurements per layer there are four cross-correlations ($$x_1 y_1$$, $$x_1 y_2$$, $$x_2 y_1$$, $$x_2 y_2$$), and we use their mean in the numerator.

#### Intuitive explanation of attenuation

Noise makes the observed values spread wider than the true ones, but the extra spread is random, so it does not line up with the other variable. The scatter plot gets fatter, not steeper, and the correlation drops. A protein assay with reliability 0.5 can show at most a correlation of $$\sqrt{0.5} \approx 0.71$$ with anything, even with a perfectly measured mRNA that drives it completely.

#### Two different correlations

"How well does mRNA predict protein" is asked in two ways. **Across genes**: take the average mRNA and protein level of every gene and correlate them. This asks whether abundant transcripts make abundant proteins, and since levels span several orders of magnitude it can be high. **Across samples**, for one gene: does the protein go up in the tumours where the mRNA goes up? That is the question that matters when we integrate omics layers across patients, and it is the one this post is about. TMT and antibody data are ratios or relative values, so the across-gene version cannot even be computed from them.

### Simulating genes with known noise

300 genes in 74 samples (the size of the real data below). For each gene the true mRNA and protein are correlated across samples at $$\rho$$, mostly high. mRNA is measured with reliability around 0.8, and protein with a reliability anywhere from 0.2 to 0.9. Each layer is measured twice, with independent errors.

``` r
set.seed(2024)
G <- 300; n <- 74
rho   <- rbeta(G, 8, 2)                                   # true mRNA-protein correlation per gene
lam_m <- rbeta(G, 8, 2)                                   # reliability of the mRNA measurement
lam_p <- runif(G, 0.2, 0.9)                               # reliability of the protein measurement
m <- matrix(rnorm(G * n), G)                              # true mRNA, genes in rows
p <- rho * m + sqrt(1 - rho^2) * matrix(rnorm(G * n), G)  # true protein
measure <- function(truth, lam) truth + sqrt((1 - lam) / lam) * matrix(rnorm(length(truth)), nrow(truth))
x1 <- measure(m, lam_m); x2 <- measure(m, lam_m)          # two mRNA measurements
y1 <- measure(p, lam_p); y2 <- measure(p, lam_p)          # two protein measurements
rowcor <- function(a, b) {                                # correlation of matching rows
  a <- a - rowMeans(a); b <- b - rowMeans(b)
  rowSums(a * b) / sqrt(rowSums(a^2) * rowSums(b^2))
}
summary(rho)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.4202  0.7067  0.8047  0.7904  0.8850  0.9974

The observed correlation and what the formula predicts:

``` r
r_obs <- rowcor(x1, y1)
round(c(true_median = median(rho), observed_median = median(r_obs),
        predicted_median = median(rho * sqrt(lam_m * lam_p))), 2)
```

    ##      true_median  observed_median predicted_median 
    ##             0.80             0.52             0.51

``` r
round(coef(lm(r_obs ~ I(rho * sqrt(lam_m * lam_p)))), 3)
```

    ##                  (Intercept) I(rho * sqrt(lam_m * lam_p)) 
    ##                        0.000                        0.999

A median true correlation of 0.8 is observed as 0.52. Squared, that is the difference between mRNA "explaining" 65% and 27% of protein variation, with no change in biology. The formula predicts the observed values well: the slope is close to 1 and the intercept close to 0.

#### Correcting with replicates

``` r
spearman_correct <- function(x1, x2, y1, y2) {
  cross <- (rowcor(x1, y1) + rowcor(x1, y2) + rowcor(x2, y1) + rowcor(x2, y2)) / 4
  rel_x <- rowcor(x1, x2); rel_y <- rowcor(y1, y2)
  data.frame(cross, rel_x, rel_y, corrected = cross / sqrt(ifelse(rel_x > 0, rel_x, NA) * ifelse(rel_y > 0, rel_y, NA)))
}
sim <- spearman_correct(x1, x2, y1, y2)
round(c(true_median = median(rho), corrected_median = median(sim$corrected, na.rm = TRUE),
        share_above_1 = mean(sim$corrected > 1, na.rm = TRUE),
        median_abs_error_observed = median(abs(r_obs - rho)),
        median_abs_error_corrected = median(abs(sim$corrected - rho), na.rm = TRUE),
        worst_10pct_error_corrected = unname(quantile(abs(sim$corrected - rho), 0.9, na.rm = TRUE))), 2)
```

    ##                 true_median            corrected_median 
    ##                        0.80                        0.83 
    ##               share_above_1   median_abs_error_observed 
    ##                        0.07                        0.26 
    ##  median_abs_error_corrected worst_10pct_error_corrected 
    ##                        0.07                        0.18

![fig 1: true against estimated mRNA-protein correlation for 300 simulated genes, before and after the correction](:mrna-protein-correlation-noise/sim-fig-1.png)

*fig 1: true against estimated mRNA-protein correlation for 300 simulated genes, before and after the correction*

On average the correction works: the median goes back to 0.83, close to the true 0.8 (fig 1). For the typical gene the error drops from 0.26 to 0.07. But the worst tenth of genes are off by 0.18 or more, and 7% of the corrected values are above 1, which is impossible for a correlation. They come from genes with low protein reliability: the estimated reliability sits in the denominator, and with 74 samples it is itself a noisy number. The correction is good for the typical gene and for summaries over many genes; a single gene's corrected value deserves less trust.

#### When the replicates share their errors

The correction removes only the noise that differs between the two replicates. If both measurements share part of their error, for example because they were made from the same RNA extract or the same tissue piece, the replicates agree more than the truth would justify, the reliability is overestimated, and the correction falls short. Here half of the mRNA error variance is shared by both mRNA measurements:

``` r
shared <- sqrt(0.5 * (1 - lam_m) / lam_m) * matrix(rnorm(G * n), G)
own_err <- function() sqrt(0.5 * (1 - lam_m) / lam_m) * matrix(rnorm(G * n), G)
x1s <- m + shared + own_err(); x2s <- m + shared + own_err()
sim_shared <- spearman_correct(x1s, x2s, y1, y2)
round(c(true_median = median(rho), corrected_independent = median(sim$corrected, na.rm = TRUE),
        corrected_shared_error = median(sim_shared$corrected, na.rm = TRUE),
        mRNA_reliability_true = median(lam_m), mRNA_reliability_estimated = median(sim_shared$rel_x)), 2)
```

    ##                true_median      corrected_independent 
    ##                       0.80                       0.83 
    ##     corrected_shared_error      mRNA_reliability_true 
    ##                       0.78                       0.83 
    ## mRNA_reliability_estimated 
    ##                       0.92

With shared error the estimated mRNA reliability is 0.92 instead of 0.83, and the corrected median comes out at 0.78 instead of 0.83. The shortfall is small here because mRNA is the more reliable layer; the same sharing in the protein measurements would cost more. "Replicate" has to mean independent at the level of the noise we want to remove. The opposite also happens: if the two protein measurements come from different pieces of a tumour, real differences between the pieces count as noise and the correction goes too far.

### Does it hold on real data?

TCGA breast tumours are unusually well suited to this. The same tumours were profiled by RNA-seq and by Agilent microarrays, by reverse-phase protein arrays (RPPA, antibody-based) and, for a subset, by mass spectrometry with iTRAQ labelling in the CPTAC study of Mertins et al. (2016). I use the cBioPortal datahub tables at a commit from January 2024.

{% capture text-capture %}

``` r
library(data.table)
repo <- paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/",
               "407b2a42eea676dc19d09a5e3c5dc4e1ce6d6e30/public/brca_tcga/")
files <- c(seq = "data_mrna_seq_v2_rsem.txt", array = "data_mrna_agilent_microarray.txt",
           ms = "data_protein_quantification.txt", rppa = "data_rppa.txt")
tabs <- lapply(files, function(f) {
  dest <- file.path("data", paste0("brca_tcga_", f))
  if (!file.exists(dest)) download.file(paste0(repo, f), dest)
  fread(dest)
})
to_matrix <- function(d, id, drop) {
  x <- as.matrix(d[, -drop, with = FALSE]); rownames(x) <- id
  x[!duplicated(id) & id != "", , drop = FALSE]
}
RNAseq <- log2(to_matrix(tabs$seq, tabs$seq$Hugo_Symbol, 1:2) + 1)   # RSEM, logged here
ARRAY  <- to_matrix(tabs$array, tabs$array$Hugo_Symbol, 1:2)        # already log ratios
MS     <- to_matrix(tabs$ms, sub("\\|.*", "", tabs$ms$Composite.Element.REF), 1)
rppa_id <- tabs$rppa$Composite.Element.REF
total <- !grepl("_p[STY0-9]", rppa_id) & !grepl(" ", sub("\\|.*", "", rppa_id))  # one gene, not phospho
RPPA <- to_matrix(tabs$rppa[total], sub("\\|.*", "", rppa_id[total]), 1)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
sapply(list(RNAseq = RNAseq, array = ARRAY, MS = MS, RPPA = RPPA), dim)
```

    ##      RNAseq array    MS RPPA
    ## [1,]  20514 17793 10600  162
    ## [2,]   1100   529    74  892

``` r
tumours <- Reduce(intersect, lapply(list(RNAseq, ARRAY, MS, RPPA), colnames))
length(tumours)
```

    ## [1] 74

74 tumours have all four. For the RPPA I keep only antibodies against the total protein of a single gene, not the phosphorylated forms.

#### The whole proteome, mRNA noise only

For most genes we have two mRNA measurements but only one protein measurement. That is still enough to correct for the mRNA part of the noise, $$r_{xy} / \sqrt{\lambda_x}$$:

``` r
genes_ms <- Reduce(intersect, list(rownames(RNAseq), rownames(ARRAY), rownames(MS)))
complete <- function(X, g) g[rowSums(is.na(X[g, tumours])) == 0]
genes_ms <- complete(ARRAY, complete(MS, genes_ms))
genes_ms <- genes_ms[apply(RNAseq[genes_ms, tumours], 1, sd) > 0]
r_seq_ms <- rowcor(RNAseq[genes_ms, tumours], MS[genes_ms, tumours])
rel_rna <- rowcor(RNAseq[genes_ms, tumours], ARRAY[genes_ms, tumours])
round(c(genes = length(genes_ms), median_r = median(r_seq_ms), median_rna_reliability = median(rel_rna),
        median_r_mrna_corrected = median(r_seq_ms / sqrt(pmax(rel_rna, 0.05)))), 2)
```

    ##                   genes                median_r  median_rna_reliability 
    ##                 5929.00                    0.45                    0.81 
    ## median_r_mrna_corrected 
    ##                    0.52

Over 5,929 genes, RNA-seq and mass spectrometry correlate at a median of 0.45 across tumours. The two RNA platforms agree at a median of 0.81, so even mRNA, the "easy" layer, has a fair amount of noise, and removing it lifts the median to 0.52. Genes whose mRNA is measured more reproducibly also correlate better with their protein:

``` r
bins <- cut(rel_rna, quantile(rel_rna, 0:4 / 4), include.lowest = TRUE)
round(tapply(r_seq_ms, bins, median), 2)
```

    ## [-0.182,0.699]  (0.699,0.812]  (0.812,0.886]  (0.886,0.991] 
    ##           0.33           0.43           0.48           0.57

![fig 2: RNA-seq against mass-spectrometry correlation across tumours for every gene, by how well its two mRNA measurements agree](:mrna-protein-correlation-noise/genome-fig-1.png)

*fig 2: RNA-seq against mass-spectrometry correlation across tumours for every gene, by how well its two mRNA measurements agree*

In fig 2 the dashed line is $$\sqrt{\lambda_x}$$, the most a gene could reach if its protein were measured perfectly and followed its mRNA exactly. Genes with poorly reproducible mRNA cannot have a high mRNA–protein correlation, whatever the biology. The points above the line are not exceptions; with 74 tumours the reliability estimate is noisy too, and some genes simply got a low one by chance.

#### Genes measured four ways

For the genes on the RPPA panel we also have a second protein measurement and can apply the full correction.

``` r
genes4 <- Reduce(intersect, list(genes_ms, rownames(RPPA)))
genes4 <- complete(RPPA, genes4)
four <- spearman_correct(RNAseq[genes4, tumours], ARRAY[genes4, tumours],
                         MS[genes4, tumours], RPPA[genes4, tumours])
rownames(four) <- genes4
four$raw <- rowcor(RNAseq[genes4, tumours], MS[genes4, tumours])
round(sapply(four[, c("raw", "cross", "rel_x", "rel_y", "corrected")], median, na.rm = TRUE), 2)
```

    ##       raw     cross     rel_x     rel_y corrected 
    ##      0.57      0.44      0.85      0.43      0.82

``` r
c(genes = length(genes4), above_1 = sum(four$corrected > 1, na.rm = TRUE),
  protein_assays_below_0.2 = sum(four$rel_y < 0.2), not_correctable = sum(is.na(four$corrected)))
```

    ##                    genes                  above_1 protein_assays_below_0.2 
    ##                      107                       13                       27 
    ##          not_correctable 
    ##                        4

For these 107 genes the raw RNA-seq–mass spectrometry correlation has a median of 0.57. The two protein assays agree at a median of only 0.43, much less than the two mRNA platforms (0.85). After the correction the median is 0.82. As in the simulation, single genes are unstable: 13 are above 1, and for 27 genes the two protein assays barely agree at all (below 0.2); for 4 of them they disagree in sign and no correction is possible.

How sure are we of that median? Resampling the tumours with replacement and redoing everything:

``` r
set.seed(1)
boot_median <- replicate(500, {
  b <- sample(tumours, replace = TRUE)
  median(spearman_correct(RNAseq[genes4, b], ARRAY[genes4, b], MS[genes4, b], RPPA[genes4, b])$corrected,
         na.rm = TRUE)
})
round(quantile(boot_median, c(0.025, 0.5, 0.975)), 2)
```

    ##  2.5%   50% 97.5% 
    ##  0.78  0.83  0.88

![fig 3: mRNA-protein correlation for genes measured by RNA-seq, microarray, mass spectrometry and RPPA, before and after correcting for the noise in both layers](:mrna-protein-correlation-noise/real-corrected-1.png)

*fig 3: mRNA-protein correlation for genes measured by RNA-seq, microarray, mass spectrometry and RPPA, before and after correcting for the noise in both layers*

The 95% bootstrap interval for the corrected median is 0.78 to 0.88. Squared, the share of protein variation across tumours that mRNA "explains" goes from about 32% to about 68% for the typical gene in this set (fig 3).

That number needs some caveats. The RPPA panel is not a random set of genes: its targets were chosen for their role in cancer signalling, and an antibody stays on the panel only if it gives a clear signal across samples, which favours proteins that vary and helps every correlation. The correction assumes that mass spectrometry and the antibody measure the same molecule; an antibody that also binds a related protein lowers their agreement for reasons other than noise, and the correction then overshoots, which is one reason some genes land above 1. The mass spectrometry and the RPPA were run in different labs; if they used different portions of a tumour, real differences between the portions are counted as noise. Pushing the other way, the two mRNA platforms probably started from the same RNA extract, so some of their error is shared and, as in the simulation, the correction falls a little short. The safe conclusion is not "the true correlation is 0.82" but that measurement noise alone takes away a large part of the correlation we observe, of the same order as the part we usually blame on translation and degradation.

### Conclusion

Every correlation between two noisy measurements is the true correlation shrunk by the square root of both reliabilities. In simulation the correction with replicate measurements recovered the typical true correlation, but gene by gene it was noisy and sometimes above 1, and replicates that share their errors leave it incomplete. In TCGA breast tumours, the two mRNA platforms agreed at a median of 0.81 and the two protein assays at only 0.43; correcting for both lifted the typical mRNA–protein correlation from 0.57 to 0.82. Before reading a low mRNA–protein correlation as post-transcriptional regulation, ask how reproducible each measurement of that gene is; if you plan a study where that question matters, budget for replicates.

| Quantity | Simulation | TCGA breast (genes measured four ways) |
|------------------------|------------------------|------------------------|
| true correlation (median) | 0.8 | unknown |
| observed correlation (median) | 0.52 | 0.57 |
| corrected with independent replicates | 0.83 | 0.82 (95% CI 0.78–0.88) |
| corrected, replicates sharing half the mRNA error | 0.78 | — |
| corrected values above 1 | 7% of genes | 13 of 107 genes |

### References:

- Spearman C. 1904. The proof and measurement of association between two things. American Journal of Psychology 15:72–101. <https://doi.org/10.2307/1412159>
- Schwanhäusser B, Busse D, Li N, et al. 2011. Global quantification of mammalian gene expression control. Nature 473:337–342. <https://doi.org/10.1038/nature10098>
- Vogel C, Marcotte EM. 2012. Insights into the regulation of protein abundance from proteomic and transcriptomic analyses. Nature Reviews Genetics 13:227–232. <https://doi.org/10.1038/nrg3185>
- Csárdi G, Franks A, Choi DS, Airoldi EM, Drummond DA. 2015. Accounting for experimental noise reveals that mRNA levels, amplified by post-transcriptional processes, largely determine steady-state protein levels in yeast. PLOS Genetics 11:e1005206. <https://doi.org/10.1371/journal.pgen.1005206>
- Liu Y, Beyer A, Aebersold R. 2016. On the dependency of cellular protein levels on mRNA abundance. Cell 165:535–550. <https://doi.org/10.1016/j.cell.2016.03.014>
- Upadhya SR, Ryan CJ. 2022. Experimental reproducibility limits the correlation between mRNA and protein abundances in tumor proteomic profiles. Cell Reports Methods 2:100288. <https://doi.org/10.1016/j.crmeth.2022.100288>
- Cancer Genome Atlas Network. 2012. Comprehensive molecular portraits of human breast tumours. Nature 490:61–70. <https://doi.org/10.1038/nature11412>
- Mertins P, Mani DR, Ruggles KV, et al. 2016. Proteogenomics connects somatic mutations to signalling in breast cancer. Nature 534:55–62. <https://doi.org/10.1038/nature18003>
- Cerami E, Gao J, Dogrusoz U, et al. 2012. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discovery 2:401–404. <https://doi.org/10.1158/2159-8290.CD-12-0095> (data: <https://github.com/cBioPortal/datahub>)
