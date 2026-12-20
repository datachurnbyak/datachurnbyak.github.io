---
lng_pair: id_metabolite_enrichment_background
title: "Metabolite pathway enrichment is only as good as your background list"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "metabolomics", "pathway analysis", "enrichment", "r"]
img: ":metabolite-enrichment-background/null-hist-1.png"
date: 2026-12-20 09:06:00 -0600
meta_modify_date: 2026-12-20 09:06:00 -0600
meta_description: "Over-representation analysis of metabolites against the whole KEGG database finds pathways in random lists. A worked hypergeometric test, a null simulation and a real colorectal cancer dataset."
---

### Introduction

<!-- outline-start -->Over-representation analysis (ORA) is the most common way to turn a list of significant metabolites into a list of pathways: for each pathway it asks whether more of its metabolites are on our list than we would expect by chance. "Expected by chance" depends entirely on the background, the set of metabolites that could have been on the list. A common default is every compound in the pathway database, yet an untargeted platform measures a few hundred of them.<!-- outline-end --> With the wrong background, pathways that happen to be well covered by the platform look enriched in any list, including a random one.

> If you hand an enrichment tool a list of metabolites picked at random, how many pathways should come back significant? And how many do?

In this post we work through the hypergeometric test by hand, show where the background enters, run ORA on random metabolite lists with two backgrounds, and then repeat it on a public colorectal cancer stool metabolomics study.

### Background

ORA treats the background as an urn. It holds $$N$$ metabolites, of which $$K$$ belong to the pathway. Our list of significant metabolites is a draw of $$n$$ from the urn, and $$k$$ of them are in the pathway. If the list has nothing to do with the pathway, $$k$$ follows a hypergeometric distribution:

$$
P(X = x) = \frac{\binom{K}{x}\binom{N - K}{n - x}}{\binom{N}{n}}
$$

and the ORA p-value is the chance of seeing at least $$k$$ by luck, $$P(X \ge k) = \sum_{x = k}^{\min(K, n)} P(X = x)$$.

#### Intuitive explanation of the background

The expected number of pathway metabolites in a random list is $$n K / N$$: the list size times the share of the urn that belongs to the pathway. Both $$K$$ and $$N$$ come from the background. If the background is the whole database, $$N$$ is huge and $$K$$ counts pathway compounds that our instrument never measured and that can therefore never be on our list. The expected count is too small, so the observed count looks surprising.

#### A small example by hand

20 measured metabolites, 5 of them in a pathway, 6 on our significant list, and 3 of those 6 in the pathway.

``` r
N <- 20; K <- 5; n <- 6; k <- 3
by_hand <- sum(sapply(k:min(K, n), function(x) choose(K, x) * choose(N - K, n - x) / choose(N, n)))
with_phyper <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
with_fisher <- fisher.test(matrix(c(k, n - k, K - k, N - K - (n - k)), 2),
                           alternative = "greater")$p.value
c(by_hand = by_hand, phyper = with_phyper, fisher = with_fisher)
```

    ##   by_hand    phyper    fisher 
    ## 0.1313209 0.1313209 0.1313209

The three agree: the one-sided Fisher exact test is the same test. Note `phyper(k - 1, ...)` with `lower.tail = FALSE`, which gives $$P(X > k - 1) = P(X \ge k)$$; using `k` instead of `k - 1` is a common off-by-one mistake. Now the same list, but with the background inflated to 2,000 compounds of which 40 are in the pathway, as if we had used a database where only a fraction of each pathway can be measured:

``` r
c(expected_measured = n * K / N, expected_database = n * 40 / 2000,
  p_measured = with_phyper, p_database = phyper(k - 1, 40, 2000 - 40, n, lower.tail = FALSE))
```

    ## expected_measured expected_database        p_measured        p_database 
    ##       1.500000000       0.120000000       0.131320949       0.000142324

Same three hits, a p-value 923 times smaller.

### The data: a real platform and real pathways

To make the simulation realistic I use a real measured-metabolite list and real pathway definitions, both from the code and data that Wieder et al. (2021) published with their study of ORA in metabolomics:

- **pathways**: compounds of the 340 KEGG human pathways, as downloaded for that study;
- **platform**: the metabolites measured in the stool metabolomics study of Yachida et al. (2019), 616 people from healthy to stage III/IV colorectal cancer.

{% capture text-capture %}

``` r
repo <- "https://raw.githubusercontent.com/cwieder/metabolomics-ORA"
files <- c("data/KEGG_human_pathways_compounds.csv" = "298505823a21c3f82480ec6337567651533ae12a",
           "example_data/yachida_abundance.csv"     = "61dfc7b59c980f1c753618c59dd2f070047c524e")
for (p in names(files)) {
  f <- file.path("data", basename(p))
  if (!file.exists(f)) download.file(paste(repo, files[[p]], p, sep = "/"), f)
}
kegg <- read.csv("data/KEGG_human_pathways_compounds.csv", check.names = FALSE, na.strings = c("", "NA"))
sets <- lapply(seq_len(nrow(kegg)), function(i) {
  v <- unlist(kegg[i, -(1:2)]); unique(v[!is.na(v)])
})
names(sets) <- kegg[[1]]
pathway_name <- setNames(sub(" - Homo sapiens \\(human\\)", "", kegg$Pathway_name), kegg[[1]])
short <- function(x) ifelse(nchar(x) > 34, paste0(substr(x, 1, 32), ".."), x)   # for printing

raw <- read.csv("data/yachida_abundance.csv", header = FALSE, stringsAsFactors = FALSE)
group <- unlist(raw[2, -1])
abund <- apply(as.matrix(raw[-(1:5), -1]), 2, as.numeric)
kegg_id <- sub("_.*", "", raw[-(1:5), 1])
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
length(sets)
```

    ## [1] 340

``` r
summary(lengths(sets))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    0.00    3.00    8.00   18.81   24.25  323.00

``` r
dim(abund)
```

    ## [1] 450 616

``` r
table(group)
```

    ## group
    ##           HS      Healthy           MP      Stage_0 Stage_III_IV   Stage_I_II 
    ##           34          149           45           30           68           80

How much of KEGG does the platform see?

``` r
database <- unique(unlist(sets))                       # every compound in a human pathway
measured <- intersect(unique(kegg_id), database)       # measured and in at least one pathway
c(database = length(database), measured = length(measured))
```

    ## database measured 
    ##     3373      312

``` r
coverage <- sapply(sets, function(s) length(intersect(s, measured)))
cov_tab <- data.frame(pathway = pathway_name, size = lengths(sets), measured = coverage,
                      share = round(coverage / lengths(sets), 2))
head(cov_tab[order(-cov_tab$measured), ], 8)
```

    ##                                           pathway size measured share
    ## hsa01240                Biosynthesis of cofactors  323       71  0.22
    ## hsa01230              Biosynthesis of amino acids  128       53  0.41
    ## hsa00230                        Purine metabolism   95       34  0.36
    ## hsa01200                        Carbon metabolism  108       29  0.27
    ## hsa00240                    Pyrimidine metabolism   65       28  0.43
    ## hsa00270       Cysteine and methionine metabolism   63       27  0.43
    ## hsa01210          2-Oxocarboxylic acid metabolism  134       27  0.20
    ## hsa00260 Glycine, serine and threonine metabolism   50       26  0.52

The platform measures 312 of the 3373 compounds (9%), but unevenly: amino acid, nucleotide and central carbon pathways are covered well, lipid and xenobiotic pathways barely.

### ORA with two backgrounds on random lists

The test, written once with the background as an argument. Pathways with fewer than 3 metabolites in the background are skipped, and p-values are adjusted with Benjamini-Hochberg.

``` r
ora <- function(hits, background, sets, min_size = 3) {
  hits <- intersect(hits, background)
  res <- t(sapply(sets, function(s) {
    s_bg <- intersect(s, background)
    k <- length(intersect(hits, s_bg)); K <- length(s_bg)
    c(K = K, k = k, expected = length(hits) * K / length(background),
      p = phyper(k - 1, K, length(background) - K, length(hits), lower.tail = FALSE))
  }))
  res <- as.data.frame(res)[res[, "K"] >= min_size, ]
  res$q <- p.adjust(res$p, "BH")
  res
}
```

Now the experiment. We draw 40 metabolites at random from the measured ones, which is a list with no biology in it at all, run ORA against the database background and against the measured background, and count the pathways with q &lt; 0.05. Repeat 1,000 times.

``` r
set.seed(2023)
null_counts <- t(replicate(1000, {
  hits <- sample(measured, 40)
  c(database = sum(ora(hits, database, sets)$q < 0.05),
    measured = sum(ora(hits, measured, sets)$q < 0.05))
}))
summary(null_counts)
```

    ##     database         measured    
    ##  Min.   : 0.000   Min.   :0.000  
    ##  1st Qu.: 1.000   1st Qu.:0.000  
    ##  Median : 4.000   Median :0.000  
    ##  Mean   : 5.113   Mean   :0.012  
    ##  3rd Qu.: 7.000   3rd Qu.:0.000  
    ##  Max.   :40.000   Max.   :2.000

``` r
colMeans(null_counts > 0)     # share of random lists with at least one "significant" pathway
```

    ## database measured 
    ##    0.829    0.011

With the database as background, a list of 40 metabolites picked at random returns a median of 4 significant pathways and up to 40, and 83% of the random lists return at least one (fig 1). With the measured metabolites as background, 1.1% of the random lists return any, below the 5% that the Benjamini-Hochberg correction allows when nothing is real.

![fig 1: number of significant pathways (q &lt; 0.05) for 1,000 random lists of 40 measured metabolites, by background](:metabolite-enrichment-background/null-hist-1.png)

*fig 1: number of significant pathways (q &lt; 0.05) for 1,000 random lists of 40 measured metabolites, by background*

Which pathways come up in random lists? The ones the platform covers best:

``` r
set.seed(2023)
hit_freq <- rowMeans(replicate(300, {
  r <- ora(sample(measured, 40), database, sets)
  names(sets) %in% rownames(r)[r$q < 0.05]
}))
names(hit_freq) <- names(sets)
top <- order(-hit_freq)[1:8]
data.frame(pathway = short(pathway_name[top]), measured = cov_tab$share[top],
           called_in_random = pct(hit_freq[top]))
```

    ##                                     pathway measured called_in_random
    ## hsa01230        Biosynthesis of amino acids     0.41              44%
    ## hsa05230 Central carbon metabolism in can..     0.80              37%
    ## hsa01240          Biosynthesis of cofactors     0.22              27%
    ## hsa00260 Glycine, serine and threonine me..     0.52              21%
    ## hsa00240              Pyrimidine metabolism     0.43              20%
    ## hsa00410            beta-Alanine metabolism     0.62              20%
    ## hsa00230                  Purine metabolism     0.36              19%
    ## hsa00270 Cysteine and methionine metabolism     0.43              17%

``` r
cor(hit_freq, cov_tab$share, method = "spearman", use = "complete.obs")   # empty pathways have no share
```

    ## [1] 0.7625569

The pathways that come up most often are the ones with a large share of their compounds measured: across all pathways, the share measured and the frequency of false calls have a rank correlation of 0.76. "Central carbon metabolism in cancer" has 80% of its compounds on this platform and comes up in 37% of random lists. In a cancer study, that is a result that would be easy to believe.

### Does it matter on real data?

Now a real comparison from the same study: stool metabolites in people with stage III/IV colorectal cancer against healthy controls. The values are relative abundances with many zeros, so I use a Wilcoxon rank-sum test per metabolite and keep those with q &lt; 0.05.

``` r
keep_g <- group %in% c("Healthy", "Stage_III_IV")
cases <- group[keep_g] == "Stage_III_IV"
p_met <- apply(abund[, keep_g], 1, function(v)
  suppressWarnings(wilcox.test(v[cases], v[!cases])$p.value))
q_met <- p.adjust(p_met, "BH")
sig_ids <- unique(kegg_id[!is.na(q_met) & q_met < 0.05])
c(tested = sum(!is.na(p_met)), significant = sum(q_met < 0.05, na.rm = TRUE),
  significant_in_a_pathway = length(intersect(sig_ids, measured)))
```

    ##                   tested              significant significant_in_a_pathway 
    ##                      431                       38                       32

``` r
r_db <- ora(sig_ids, database, sets); r_ms <- ora(sig_ids, measured, sets)
c(database = sum(r_db$q < 0.05), measured = sum(r_ms$q < 0.05))
```

    ## database measured 
    ##       13        2

``` r
show <- function(r) {
  r <- r[order(r$p), ][1:10, ]
  data.frame(pathway = short(pathway_name[rownames(r)]), k = r$k, K = r$K,
             expected = round(r$expected, 1), q = signif(r$q, 2))
}
show(r_db)
```

    ##                                     pathway  k   K expected       q
    ## hsa01230        Biosynthesis of amino acids 14 128      1.2 4.3e-10
    ## hsa00970        Aminoacyl-tRNA biosynthesis  8  52      0.5 1.9e-06
    ## hsa05230 Central carbon metabolism in can..  5  30      0.3 5.7e-04
    ## hsa01210    2-Oxocarboxylic acid metabolism  8 134      1.3 1.5e-03
    ## hsa00220              Arginine biosynthesis  4  23      0.2 2.7e-03
    ## hsa00360           Phenylalanine metabolism  5  60      0.6 8.9e-03
    ## hsa00290 Valine, leucine and isoleucine b..  3  23      0.2 4.4e-02
    ## hsa02010                   ABC transporters  5  93      0.9 4.7e-02
    ## hsa00250 Alanine, aspartate and glutamate..  3  28      0.3 4.7e-02
    ## hsa01240          Biosynthesis of cofactors  9 323      3.1 4.7e-02

``` r
show(r_ms)
```

    ##                                     pathway  k  K expected     q
    ## hsa01230        Biosynthesis of amino acids 14 53      5.4 0.017
    ## hsa00970        Aminoacyl-tRNA biosynthesis  8 21      2.2 0.024
    ## hsa01210    2-Oxocarboxylic acid metabolism  8 27      2.8 0.110
    ## hsa00130 Ubiquinone and other terpenoid-q..  3  4      0.4 0.110
    ## hsa00220              Arginine biosynthesis  4 12      1.2 0.480
    ## hsa00280 Valine, leucine and isoleucine d..  3  7      0.7 0.480
    ## hsa04071     Sphingolipid signaling pathway  2  3      0.3 0.480
    ## hsa00564     Glycerophospholipid metabolism  3  8      0.8 0.550
    ## hsa00360           Phenylalanine metabolism  5 20      2.1 0.550
    ## hsa04740             Olfactory transduction  2  4      0.4 0.630

32 of the significant metabolites map to a pathway. Against the database, 13 pathways come out significant; against the measured background, 2. The `expected` column shows why. With the database background, "Biosynthesis of amino acids" expects 1.2 of our metabolites and sees 14. With the measured background it expects 5.4, because only 53 of its 128 compounds are measured. It is still significant, so this one looks real, but the evidence is far weaker (q = 0.017 instead of 4.3^{-10}).

How do the pathways found with the database background behave in random lists?

``` r
sig_db <- rownames(r_db)[r_db$q < 0.05]
data.frame(pathway = short(pathway_name[sig_db]), k = r_db[sig_db, "k"], K_db = r_db[sig_db, "K"],
           random = pct(hit_freq[sig_db]),
           measured_bg = sig_db %in% rownames(r_ms)[r_ms$q < 0.05])
```

    ##                                     pathway  k K_db random measured_bg
    ## hsa00220              Arginine biosynthesis  4   23     7%       FALSE
    ## hsa00250 Alanine, aspartate and glutamate..  3   28    11%       FALSE
    ## hsa00290 Valine, leucine and isoleucine b..  3   23     4%       FALSE
    ## hsa00360           Phenylalanine metabolism  5   60     8%       FALSE
    ## hsa00970        Aminoacyl-tRNA biosynthesis  8   52     9%        TRUE
    ## hsa01210    2-Oxocarboxylic acid metabolism  8  134     2%       FALSE
    ## hsa01230        Biosynthesis of amino acids 14  128    44%        TRUE
    ## hsa01240          Biosynthesis of cofactors  9  323    27%       FALSE
    ## hsa02010                   ABC transporters  5   93     5%       FALSE
    ## hsa04740             Olfactory transduction  2    8     1%       FALSE
    ## hsa04744                  Phototransduction  2    8     0%       FALSE
    ## hsa04974   Protein digestion and absorption  3   29     7%       FALSE
    ## hsa05230 Central carbon metabolism in can..  5   30    37%       FALSE

Only 2 of the 13 survive with the measured background. Several of the others come up in a large share of random lists, "Central carbon metabolism in cancer" among them; their significance says more about the platform than about colorectal cancer. Others, like olfactory transduction and phototransduction, have only a few compounds (`K_db`), and a couple of hits against an expected count close to zero is enough.

### Conclusion

ORA compares our list with a random draw from the background, so the background must be the set our list could have been drawn from: the metabolites we measured and could map to a pathway. With the whole database as background, the expected counts are too small for every pathway the platform covers well, and random lists come out "enriched", most often in pathways that look plausible. On real data the database background turned 2 pathways into 13. Check which background your tool uses, upload your measured list as the reference when it lets you, and stay suspicious of well-covered pathways even then: a test with random lists like the one above takes a minute.

| Background | Expected hits per pathway | Use it? |
|------------------------|------------------------|------------------------|
| every compound in the database | too low for well-measured pathways | no: random lists come out "enriched" |
| measured metabolites that map to a pathway | right | yes, the default to use |
| measured metabolites, including unmapped ones | slightly too high | acceptable, a little conservative |

### References:

- Wieder C, Frainay C, Poupin N, et al. 2021. Pathway analysis in metabolomics: recommendations for the use of over-representation analysis. PLOS Computational Biology 17:e1009105. <https://doi.org/10.1371/journal.pcbi.1009105> (code and data: <https://github.com/cwieder/metabolomics-ORA>)
- Yachida S, Mizutani S, Shiroma H, et al. 2019. Metagenomic and metabolomic analyses reveal distinct stage-specific phenotypes of the gut microbiota in colorectal cancer. Nature Medicine 25:968–976. <https://doi.org/10.1038/s41591-019-0458-7>
- Kanehisa M, Goto S. 2000. KEGG: Kyoto Encyclopedia of Genes and Genomes. Nucleic Acids Research 28:27–30. <https://doi.org/10.1093/nar/28.1.27>
- Rivals I, Personnaz L, Taing L, Potier MC. 2007. Enrichment or depletion of a GO category within a class of genes: which test? Bioinformatics 23:401–407. <https://doi.org/10.1093/bioinformatics/btl633>
