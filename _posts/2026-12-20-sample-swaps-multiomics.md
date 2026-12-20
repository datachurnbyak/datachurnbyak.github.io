---
lng_pair: id_sample_swaps_multiomics
title: "Is this the same patient? Catching sample swaps across omics layers"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "proteomics", "rna-seq", "quality control", "sample swaps", "r"]
img: ":sample-swaps-multiomics/heat-sim-1.png"
date: 2026-12-20 09:10:00 -0600
meta_modify_date: 2026-12-20 09:10:00 -0600
meta_description: "A mislabelled sample quietly weakens every integrative result. How to score whether RNA and protein come from the same person, why the gene means must go first, and a test on CPTAC colon cancer."
---

### Introduction

<!-- outline-start -->In a multi-omics study the same patient's tissue goes through several labs, tubes, plates and spreadsheets before it becomes a column in an RNA matrix and a column in a protein matrix. Somewhere along the way labels get swapped. A swapped sample does not crash anything; it just pairs one person's RNA with another person's protein, and every integrative result gets a little weaker.<!-- outline-end --> When CPTAC and precisionFDA ran a challenge on this (Boja et al. 2018), mislabelling turned out to be common enough in real proteogenomic studies to need its own tools.

> If two patients' protein labels were swapped, would your pipeline notice? What would you even compare?

The idea is simple: a patient's RNA should look more like their own protein than like anyone else's. In this post we build that score, see why the obvious version does not work, plant swaps in simulated data where we know the answer, ask how many genes we need, and then run it on the CPTAC colon cancer study, first as it is and then with planted swaps.

### Background

We have $$G$$ genes measured as mRNA and as protein in $$n$$ samples. $$x_{gi}$$ is the mRNA of gene $$g$$ in sample $$i$$ and $$y_{gj}$$ the protein of gene $$g$$ in sample $$j$$. For every pair of an RNA sample $$i$$ and a protein sample $$j$$ we want a score $$S_{ij}$$ that is high when they come from the same person. The natural choice is the correlation of the two profiles across genes. Before that, each gene is standardised across samples in each layer:

$$
\tilde{x}_{gi} = \frac{x_{gi} - \bar{x}_g}{s_{x,g}}, \qquad
\tilde{y}_{gj} = \frac{y_{gj} - \bar{y}_g}{s_{y,g}}, \qquad
S_{ij} = \mathrm{cor}_g(\tilde{x}_{\cdot i}, \tilde{y}_{\cdot j}) ,
$$

where $$\bar{x}_g$$ and $$s_{x,g}$$ are the mean and standard deviation of gene $$g$$ over the RNA samples (and the same for protein). $$S$$ is an $$n \times n$$ matrix; if the labels are right, each sample's own score $$S_{ii}$$ is the largest in its row and in its column.

#### Intuitive explanation of the centring

Without the centring, a sample's profile is mostly "which genes are highly expressed in general": ribosomal proteins high, transcription factors low. That is the same in every person, so every RNA sample correlates with every protein sample, and the small part that is specific to one person is buried. Subtracting each gene's mean across samples leaves only how this person differs from the others, and that is what should agree between their RNA and their protein. Dividing by the standard deviation stops a few highly variable genes from dominating.

### Simulating patients with known swaps

60 patients and 2,000 genes. Each gene has a typical level that both layers share. Each patient has their own deviation for each gene, which the RNA shows fully and the protein shows only partly: how strongly protein follows mRNA ("concordance") differs between genes, from almost not at all to almost fully. Each layer also has its own technical factor that varies from sample to sample, like RNA quality or a labelling batch.

``` r
set.seed(2024)
n <- 60; G <- 2000
base <- rnorm(G, 8, 2)                                    # typical level of each gene
conc <- rbeta(G, 2, 3)                                    # how well protein follows mRNA, gene by gene
U <- matrix(rnorm(G * n), G)                              # each patient's own deviations
tech_r <- outer(rnorm(G), rnorm(n, 0, 1))                 # RNA-only technical factor
load_p <- rnorm(G); tech_score <- rnorm(n, 0, 1)
tech_p <- outer(load_p, tech_score)                       # protein-only technical factor
RNA  <- base + U + tech_r + matrix(rnorm(G * n, 0, 0.5), G)
PROT <- 0.8 * base + rnorm(G, 0, 1) + conc * U + sqrt(1 - conc^2) * matrix(rnorm(G * n), G) + tech_p
colnames(RNA) <- colnames(PROT) <- sprintf("P%02d", 1:n)
summary(conc)
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ## 0.003817 0.247639 0.389982 0.401897 0.544892 0.949597

Now the mistakes. The protein labels of P05 and P06 are swapped, and so are P20 and P33. P47's protein is replaced by a sample from someone who is not in the study at all, which is what a mix-up with another project's tube looks like.

``` r
PROT[, c("P05", "P06")] <- PROT[, c("P06", "P05")]
PROT[, c("P20", "P33")] <- PROT[, c("P33", "P20")]
PROT[, "P47"] <- 0.8 * base + rnorm(G, 0, 1) + conc * rnorm(G) + sqrt(1 - conc^2) * rnorm(G)
planted <- c("P05", "P06", "P20", "P33", "P47")
```

#### The obvious score, and the centred one

``` r
own_is_best <- function(S) apply(S, 1, which.max) == seq_len(nrow(S))
centre <- function(X) t(scale(t(X)))                      # standardise each gene across samples
S_raw <- cor(RNA, PROT)
S_cen <- cor(centre(RNA), centre(PROT))
rbind(raw = c(own_median = median(diag(S_raw)), other_median = median(S_raw[row(S_raw) != col(S_raw)]),
              own_is_best = mean(own_is_best(S_raw))),
      centred = c(median(diag(S_cen)), median(S_cen[row(S_cen) != col(S_cen)]), mean(own_is_best(S_cen))))
```

    ##         own_median other_median own_is_best
    ## raw      0.6272027  0.575301842   0.5833333
    ## centred  0.2456033 -0.004115544   0.9166667

Only 55 of the 60 samples are labelled correctly, so the best possible "own is best" rate is 91.7%. The centred score reaches it. The raw score finds the right partner for 58% of samples: every pair correlates at about 0.58 because of the shared gene levels, and a sample's own partner is only 0.05 higher. Where do the raw best matches go?

``` r
raw_best <- head(sort(table(colnames(PROT)[apply(S_raw, 1, which.max)]), decreasing = TRUE), 4)
raw_best
```

    ## 
    ## P57 P34 P06 P48 
    ##  10   6   3   3

``` r
noise_rank <- rank(abs(tech_score))                       # 1 = smallest technical factor
names(noise_rank) <- colnames(RNA)
noise_rank[c("P05", "P06", "P20", "P33")] <- noise_rank[c("P06", "P05", "P33", "P20")]   # follow the swapped proteins
noise_rank[names(raw_best)]
```

    ## P57 P34 P06 P48 
    ##  11   1   3  20

A handful of protein samples are the "best match" for many RNA samples. Their technical factors rank 11, 1, 3, 20 out of 60 from the smallest: all in the cleanest third of the protein samples, whose profile is closest to the shared gene levels. With the raw score the best match is the cleanest sample, not the right one.

![fig 1: matching scores between every RNA sample (rows) and protein sample (columns) in the simulation; with correct labels the diagonal should stand out](:sample-swaps-multiomics/heat-sim-1.png)

*fig 1: matching scores between every RNA sample (rows) and protein sample (columns) in the simulation; with correct labels the diagonal should stand out*

In the centred matrix (fig 1, right) the diagonal is clear, and the two swaps show up as small off-diagonal crosses where the diagonal goes pale: P05 with P06 and P20 with P33. P47 shows a pale diagonal point with no partner anywhere.

#### Flagging and fixing

A sample is flagged when its own score is not the best in its row or in its column. To propose a fix we can ask for the one-to-one assignment of RNA to protein samples with the largest total score. This is the assignment problem, solved exactly by the Hungarian method (Kuhn 1955); `clue::solve_LSAP()` implements it.

``` r
flagged <- colnames(RNA)[!own_is_best(S_cen) | !own_is_best(t(S_cen))]
flagged
```

    ## [1] "P05" "P06" "P20" "P33" "P47"

``` r
library(clue)
assign <- as.integer(solve_LSAP(S_cen - min(S_cen), maximum = TRUE))   # needs non-negative scores
moved <- which(assign != seq_len(n))
data.frame(rna = colnames(RNA)[moved], best_protein = colnames(PROT)[assign[moved]],
           own_score = round(diag(S_cen)[moved], 2), new_score = round(S_cen[cbind(moved, assign[moved])], 2))
```

    ##     rna best_protein own_score new_score
    ## P05 P05          P06     -0.05      0.36
    ## P06 P06          P05      0.00      0.25
    ## P20 P20          P33      0.01      0.30
    ## P33 P33          P20     -0.01      0.28

All five planted problems are flagged and nothing else is. The assignment puts both swaps back. For P47 it changes nothing, because its true partner is not in the data; a flagged sample that the assignment leaves alone is the signature of a sample that belongs to someone else.

#### How many genes do we need?

The own score is roughly the average concordance of the genes used, and the noise in it shrinks with more genes. So the answer depends on both. Here are random subsets of genes (50 draws each) and the genes with the highest true concordance:

``` r
own_rate <- function(g, R = RNA, P = PROT, ok = setdiff(colnames(RNA), planted)) {
  S <- cor(centre(R[g, ]), centre(P[g, ]))
  mean(own_is_best(S)[colnames(R) %in% ok])
}
set.seed(1)
gene_counts <- c(10, 25, 50, 100, 250, 500, 1000)
sim_curve <- sapply(gene_counts, function(k) mean(replicate(50, own_rate(sample(G, k)))))
top_conc <- order(-conc)
sim_top <- sapply(gene_counts, function(k) own_rate(top_conc[1:k]))
setNames(as.data.frame(round(rbind(random = sim_curve, most_concordant = sim_top), 2)), gene_counts)
```

    ##                   10   25   50  100  250  500 1000
    ## random          0.08 0.21 0.36 0.61 0.87 0.96 0.99
    ## most_concordant 0.53 0.84 0.91 1.00 1.00 1.00 1.00

![fig 2: share of correctly labelled samples whose own score is the best, by number of genes (simulation)](:sample-swaps-multiomics/n-genes-fig-1.png)

*fig 2: share of correctly labelled samples whose own score is the best, by number of genes (simulation)*

With random genes, 100 genes find the right partner for 61% of samples and it takes about 500 to get close to all of them. Using the genes whose protein follows their mRNA best, 100 genes are enough (fig 2). In real data we do not know the concordance, but we can estimate it from the data itself, as we will do below.

### Does it work on real data?

The CPTAC colon cancer study (Vasaikar et al. 2019) measured RNA-seq and TMT proteomics on prospectively collected tumours. I use the processed tables from cBioPortal's public datahub at a commit from December 2023: RNA as log2 RSEM, protein as log2 ratios to the TMT reference channel, and the clinical table with sex.

{% capture text-capture %}

``` r
library(data.table)
repo <- paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/",
               "2277f47493eb9936ab1184912508d07c2118086a/public/coad_cptac_2019/")
files <- c("data_mrna_seq_v2_rsem.txt", "data_protein_quantification.txt", "data_clinical_patient.txt")
for (f in files) {
  dest <- file.path("data", paste0("coad_cptac_", f))
  if (!file.exists(dest)) download.file(paste0(repo, f), dest)
}
r <- fread("data/coad_cptac_data_mrna_seq_v2_rsem.txt")
p <- fread("data/coad_cptac_data_protein_quantification.txt")
clin <- fread("data/coad_cptac_data_clinical_patient.txt", skip = 4)
Rall <- as.matrix(r[, -(1:2)]); rownames(Rall) <- r$Hugo_Symbol
Rall <- Rall[!duplicated(rownames(Rall)), ]
Pall <- as.matrix(p[, -1]); rownames(Pall) <- sub("\\|.*", "", p$Composite.Element.REF)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
samples <- intersect(colnames(Rall), colnames(Pall))
genes <- intersect(rownames(Rall), rownames(Pall))
c(rna_samples = ncol(Rall), protein_samples = ncol(Pall), both = length(samples), genes_in_both = length(genes))
```

    ##     rna_samples protein_samples            both   genes_in_both 
    ##             106              97              96            7570

``` r
R <- Rall[genes, samples]; P <- Pall[genes, samples]
complete <- rowSums(is.na(P)) == 0 & apply(R, 1, sd) > 0      # keep genes measured in every sample
R <- R[complete, ]; P <- P[complete, ]
dim(R)
```

    ## [1] 4230   96

96 tumours have both RNA and protein, and 4230 genes are quantified in all of them at both levels. First the concordance of each gene across the tumours, which tells us how much signal there is to work with:

``` r
gene_conc <- sapply(seq_len(nrow(R)), function(g) cor(R[g, ], P[g, ], method = "spearman"))
names(gene_conc) <- rownames(R)
summary(gene_conc)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ## -0.3029  0.1988  0.3616  0.3621  0.5275  0.9086

The median gene has an mRNA–protein correlation of 0.36 across tumours, a little below the simulation's 0.39, which was low on purpose. (Why it is this low is a story for another post.)

#### The study as published

``` r
S_raw_r <- cor(R, P)
S_r <- cor(centre(R), centre(P))
top200 <- names(sort(gene_conc, decreasing = TRUE))[1:200]
S_r200 <- cor(centre(R[top200, ]), centre(P[top200, ]))
c(raw = mean(own_is_best(S_raw_r)), centred_all_genes = mean(own_is_best(S_r)),
  centred_top200 = mean(own_is_best(S_r200)))
```

    ##               raw centred_all_genes    centred_top200 
    ##         0.4062500         0.9166667         0.9791667

Same picture as the simulation: raw profiles find the own sample for 41% of tumours, centred profiles for 92% with all 4230 genes and for 98% with the 200 most concordant ones. Which tumours do not find themselves?

``` r
own <- diag(S_r200)
best_other <- sapply(seq_along(samples), function(i) max(S_r200[i, -i]))
best_other_id <- sapply(seq_along(samples), function(i) colnames(S_r200)[-i][which.max(S_r200[i, -i])])
real_flag <- samples[!own_is_best(S_r200) | !own_is_best(t(S_r200))]
partner <- best_other_id[match(real_flag, samples)]
data.frame(sample = real_flag, own = round(own[real_flag], 2),
           best_other = round(best_other[match(real_flag, samples)], 2),
           best_other_protein = partner, its_own_score = round(own[partner], 2))
```

    ##          sample  own best_other best_other_protein its_own_score
    ## 05CO002 05CO002 0.24       0.59            16CO003          0.76
    ## 09CO019 09CO019 0.17       0.47            05CO035          0.72

``` r
summary(own)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.1669  0.7566  0.8005  0.7776  0.8386  0.8992

![fig 3: CPTAC colon tumours, score with their own protein against the best score with any other tumour's protein (200 most concordant genes)](:sample-swaps-multiomics/real-scatter-1.png)

*fig 3: CPTAC colon tumours, score with their own protein against the best score with any other tumour's protein (200 most concordant genes)*

Two tumours, 05CO002 and 09CO019, score 0.24 and 0.17 with their own protein, against a median of 0.8 for the rest (fig 3). Their RNA matches another tumour's protein better, but only weakly, and each of those other tumours matches its own RNA well (0.76 and 0.72). So the matches are not mutual, and this is not a swap between two tumours in the study. It looks like P47 in the simulation: RNA and protein that do not come from the same tissue, with the partner nowhere in the data. It could be a mix-up with a sample outside this set, RNA and protein made from different pieces of tumour, or a failed measurement in one layer. The public tables cannot tell us which. In a study of my own this is the point to go back to the sample sheets; for an integrative analysis of these data I would leave both tumours out.

#### The sex check, and what it cannot see

The usual first check for swaps is sex: XIST is expressed from the inactive X, so it is high in female samples and near zero in male ones. In this table the Y-chromosome genes are not included and the proteomics quantified none of the usual Y-chromosome proteins (RPS4Y1, DDX3Y, EIF1AY, KDM5D, UTY), so the check only works on the RNA side:

``` r
sex <- clin$SEX[match(samples, clin$PATIENT_ID)]
xist <- Rall["XIST", samples]
tapply(xist, sex, median)
```

    ##   Female     Male 
    ## 13.73035  2.56465

``` r
sex_odd <- samples[(sex == "Female" & xist < 8) | (sex == "Male" & xist > 8)]
data.frame(sample = sex_odd, sex = sex[match(sex_odd, samples)], XIST = round(xist[sex_odd], 1),
           own_score = round(own[sex_odd], 2))
```

    ##          sample    sex XIST own_score
    ## 05CO011 05CO011   Male  9.9      0.76
    ## 20CO003 20CO003 Female  1.6      0.84

``` r
p_cross <- 2 * sum(sex == "Female") * sum(sex == "Male") / (length(sex) * (length(sex) - 1))
p_cross
```

    ## [1] 0.4912281

Two tumours do not fit their recorded sex: 05CO011 is recorded as male with XIST at 9.9, and 20CO003 as female with XIST at 1.6. Neither is flagged by the cross-omics score (own scores 0.76 and 0.84), so their RNA and protein come from the same tissue. That leaves a clinical record that does not belong to the tissue, or biology: tumours can lose XIST expression, and a few male tumours gain it. Without Y-chromosome genes we cannot separate the two. And the two tumours flagged above were not caught by the sex check at all. That is expected: a swap between two random tumours in this study crosses sex with probability 0.49, so the sex check is blind to about half of all swaps.

#### Planting swaps in the real data

Now we can measure how well the check works on real tumours. From the tumours that were not flagged, we pick two random pairs, swap their protein labels, rerun the check and record whether the four swapped tumours are flagged and how many others are. The gene set is either the most concordant genes or random genes. 200 repetitions per setting.

``` r
ok_samples <- setdiff(samples, real_flag)
plant_test <- function(gene_set) {
  sw <- matrix(sample(ok_samples, 4), 2)
  Pp <- P[gene_set, ]
  Pp[, c(sw[, 1], sw[, 2])] <- Pp[, c(sw[, 2], sw[, 1])]   # swap the two pairs
  S <- cor(centre(R[gene_set, ]), centre(Pp))
  fl <- samples[!own_is_best(S) | !own_is_best(t(S))]
  fix <- samples[as.integer(solve_LSAP(S - min(S), maximum = TRUE))]
  names(fix) <- samples
  c(found = mean(as.vector(sw) %in% fl), other_flags = sum(!fl %in% c(sw, real_flag)),
    fixed = mean(fix[sw[, 1]] == sw[, 2] & fix[sw[, 2]] == sw[, 1]))
}
conc_order <- names(sort(gene_conc, decreasing = TRUE))
set.seed(2024)
real_counts <- c(25, 50, 100, 200, 500, 1000)
real_curve <- do.call(rbind, lapply(real_counts, function(k) {
  top <- rowMeans(replicate(200, plant_test(conc_order[1:k])))
  rnd <- rowMeans(replicate(200, plant_test(sample(rownames(R), k))))
  data.frame(genes = k, top_found = top[["found"]], top_fixed = top[["fixed"]], top_false_flags = top[["other_flags"]],
             random_found = rnd[["found"]], random_fixed = rnd[["fixed"]], random_false_flags = rnd[["other_flags"]])
}))
round(real_curve, 2)
```

    ##   genes top_found top_fixed top_false_flags random_found random_fixed
    ## 1    25         1      1.00            2.90            1         0.11
    ## 2    50         1      1.00            1.89            1         0.40
    ## 3   100         1      1.00            0.00            1         0.66
    ## 4   200         1      1.00            0.00            1         0.84
    ## 5   500         1      1.00            0.96            1         0.92
    ## 6  1000         1      0.97            2.90            1         0.95
    ##   random_false_flags
    ## 1              69.04
    ## 2              51.15
    ## 3              34.94
    ## 4              24.25
    ## 5              18.54
    ## 6              17.41

![fig 4: planted swaps in the CPTAC colon data, by number and choice of genes (two swapped pairs, 200 repetitions per point)](:sample-swaps-multiomics/real-plant-fig-1.png)

*fig 4: planted swaps in the CPTAC colon data, by number and choice of genes (two swapped pairs, 200 repetitions per point)*

Flagging alone caught every swapped tumour in every setting, even with 25 random genes, but that number is misleading: with random genes it also flagged 35 other tumours on average at 100 genes and still 17 at 1,000 (fig 4, right). With the most concordant genes, 100 or 200 genes flagged nothing else, and the assignment put 100% of the swaps back. Random genes needed about 1,000 to fix 95% of them. For the concordant list, going past a few hundred genes makes things slightly worse, because the genes added next have low concordance and bring more noise than signal.

There is a catch in choosing genes by concordance from the same data we are checking: the selection sees the labels. It works against us, though. A swap lowers a gene's apparent concordance, so it can only push the best genes out of the list, never pull in genes that favour the wrong labels. With a large study the safer route is to pick the genes from a different study of the same tissue.

### Conclusion

A sample's RNA should resemble its own protein more than anyone else's, but only after each gene's typical level is removed; on raw profiles the best match is whichever sample is cleanest. With genes centred and scaled, and with the genes whose protein follows their mRNA, 100 to 200 genes were enough to flag and fix every planted swap, in simulated data and in real tumours, and the assignment step tells a swap within the study (it gets a partner) from a sample that belongs to someone outside it (it does not). The sex check is a useful first look but sees only swaps between a man and a woman, about half of them, and tumours can lose XIST. Running the cross-omics check takes a few lines of R and should come before any integration.

| Check | Catches | Misses |
|------------------------|------------------------|------------------------|
| sex genes (XIST, Y genes) against the clinical record | swaps between sexes, in one layer at a time | swaps within a sex (about half); tumours that lost XIST look like swaps |
| raw sample–sample correlation across layers | very little | nearly everything: the cleanest sample wins |
| centred correlation across layers, own score best in row and column | swaps within the study and samples from outside it | needs enough concordant genes; samples with poor data look like swaps |
| plus the assignment problem (`clue::solve_LSAP`) | proposes the corrected labels for swaps | cannot fix a sample whose partner is not in the data |

### References:

- Boja E, Težak Ž, Zhang B, et al. 2018. Right data for right patient—a precisionFDA NCI–CPTAC Multi-omics Mislabeling Challenge. Nature Medicine 24:1301–1302. <https://doi.org/10.1038/s41591-018-0180-x>
- Yoo S, Shi Z, Wen B, et al. 2021. A community effort to identify and correct mislabeled samples in proteogenomic studies. Patterns 2:100245. <https://doi.org/10.1016/j.patter.2021.100245>
- Westra HJ, Jansen RC, Fehrmann RSN, et al. 2011. MixupMapper: correcting sample mix-ups in genome-wide datasets increases power to detect small genetic effects. Bioinformatics 27:2104–2111. <https://doi.org/10.1093/bioinformatics/btr323>
- Vasaikar S, Huang C, Wang X, et al. 2019. Proteogenomic analysis of human colon cancer reveals new therapeutic opportunities. Cell 177:1035–1049. <https://doi.org/10.1016/j.cell.2019.03.030>
- Cerami E, Gao J, Dogrusoz U, et al. 2012. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discovery 2:401–404. <https://doi.org/10.1158/2159-8290.CD-12-0095> (data: <https://github.com/cBioPortal/datahub>)
- Kuhn HW. 1955. The Hungarian method for the assignment problem. Naval Research Logistics Quarterly 2:83–97. <https://doi.org/10.1002/nav.3800020109>
- Hornik K. 2005. A CLUE for CLUster Ensembles. Journal of Statistical Software 14(12). <https://doi.org/10.18637/jss.v014.i12>
