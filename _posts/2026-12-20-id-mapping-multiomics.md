---
lng_pair: id_id_mapping_multiomics
title: "Lost in translation: how many features survive mapping genes, proteins and metabolites"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["multi-omics", "annotation", "gene-ids", "metabolomics", "enrichment", "r"]
img: ":id-mapping-multiomics/funnel-fig-1.png"
date: 2026-12-20 09:16:00 -0600
meta_modify_date: 2026-12-20 09:16:00 -0600
meta_description: "Every multi-omics integration starts by mapping identifiers between layers. Gene symbols age, aliases collide, metabolites go unnamed and duplicates inflate pathway tests. A step-by-step count of what survives, on TCGA, CPTAC and IBD stool data."
---

### Introduction

<!-- outline-start -->Before two omics layers can be compared, their features have to be put on the same identifiers: transcripts to genes, genes to proteins, mass spectrometry peaks to compounds, compounds to pathways. Each step looks like bookkeeping, and each one quietly drops some features, merges others and duplicates a few. Nobody reports these steps in a methods section, yet they decide which features are in the analysis at all.<!-- outline-end -->

> When I join two layers by gene name, how many features do I lose, and can the mapping itself change the result?

In this post we first simulate the one mapping problem that changes a statistical result (duplicated features in a pathway test), then follow real feature lists through each mapping step: TCGA breast RNA-seq and CPTAC proteomics to current gene identifiers, and an IBD stool metabolome from peaks to KEGG pathways.

### Background

A mapping between two identifier systems can do four things to a feature:

| Mapping | Example | What it does to the data |
|------------------------|------------------------|------------------------|
| one-to-one | an Entrez ID to its current gene symbol | nothing |
| one-to-many | a symbol that is an alias of two genes; a compound with several peaks | duplicates the feature, or forces a choice |
| many-to-one | two old symbols now merged into one gene; two isoforms to one gene | needs a collapse rule (mean, max, most abundant) |
| one-to-none | a withdrawn locus; an unnamed peak | the feature leaves the analysis |

Gene symbols are the weakest identifiers because they are made for people. HGNC changes symbols when a gene is better understood or when a name causes problems (Bruford et al. 2020), and an old symbol can later become an alias of a different gene. Stable numeric identifiers (HGNC ID, Entrez, Ensembl) survive renaming. Spreadsheets add their own damage by reading symbols such as SEPT2 or MARCH1 as dates (Ziemann et al. 2016; Abeysooriya et al. 2021).

### Simulating duplicated features in a pathway test

Untargeted metabolomics often measures one compound several times: in positive and negative mode, as different adducts or on two columns. After mapping peaks to compound IDs, those copies carry the same answer, and if they are not collapsed, a pathway test counts the same evidence several times.

The simulation: 300 compounds, 20 pathways of 15 compounds each, and no real enrichment anywhere: each compound is a "hit" with probability 0.3, at random. The compounds of pathway 1 are measured by `dup` peaks each, every other compound by one. Copies of a compound agree, except that 10% of copies flip, as real duplicates sometimes disagree.

``` r
ora_p <- function(items, hit, set) {            # one-sided hypergeometric test for one pathway
  m <- items %in% set
  phyper(sum(m & hit) - 1, sum(m), length(items) - sum(m), sum(hit), lower.tail = FALSE)
}
sim_ora <- function(dup, n_comp = 300, n_pw = 20, pw_size = 15, p_hit = 0.3, flip = 0.1) {
  pws <- replicate(n_pw, sample(n_comp, pw_size), simplify = FALSE)
  hit <- runif(n_comp) < p_hit                   # no pathway is enriched
  copies <- rep(1, n_comp); copies[pws[[1]]] <- dup
  feat <- rep(seq_len(n_comp), copies)           # compound measured by each peak
  feat_hit <- hit[feat]
  extra <- duplicated(feat)
  feat_hit[extra] <- xor(feat_hit[extra], runif(sum(extra)) < flip)
  c(per_peak = ora_p(feat, feat_hit, pws[[1]]), per_compound = ora_p(seq_len(n_comp), hit, pws[[1]]))
}
```

``` r
set.seed(2025)
dups <- 1:4
type1 <- t(sapply(dups, function(d) rowMeans(replicate(4000, sim_ora(d)) < 0.05)))
data.frame(peaks_per_compound = dups, type1)
```

    ##   peaks_per_compound per_peak per_compound
    ## 1                  1  0.03225      0.03225
    ## 2                  2  0.11200      0.03225
    ## 3                  3  0.16025      0.02525
    ## 4                  4  0.20800      0.02900

![fig 1: false positive rate of the pathway test for a pathway whose compounds are each measured by several peaks, with no real enrichment, counting every peak or collapsing to one value per compound (4,000 simulations each)](:id-mapping-multiomics/sim-fig-1.png)

*fig 1: false positive rate of the pathway test for a pathway whose compounds are each measured by several peaks, with no real enrichment, counting every peak or collapsing to one value per compound (4,000 simulations each)*

With one peak per compound both counts are the same and below the nominal 5% (the hypergeometric test is conservative with small sets). With two peaks per compound, counting every peak gives a false positive rate of 11.2%; with four, 20.8% (fig 1). The test assumes every item is an independent draw; copies of one compound are not, so the pathway looks larger and its overlap with the hits looks more surprising than it is. Collapsing to one value per compound keeps the test where it should be.

### Does it hold on real data?

#### Genes: TCGA symbols against today's nomenclature

The TCGA breast RNA-seq table from cBioPortal comes with a gene symbol and an Entrez ID per row, assigned when the data were processed, many years before the reference used here. The proteomics of 74 of those tumours (CPTAC, Mertins et al. 2016) comes with symbols only. As the reference I use the HGNC complete set of 7 October 2025, from HGNC's monthly archive.

{% capture text-capture %}

``` r
library(data.table)
datahub <- paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/",
                  "407b2a42eea676dc19d09a5e3c5dc4e1ce6d6e30/public/brca_tcga/")
for (f in c("data_mrna_seq_v2_rsem.txt", "data_protein_quantification.txt")) {
  dest <- file.path("data", paste0("brca_tcga_", f))
  if (!file.exists(dest)) download.file(paste0(datahub, f), dest)
}
hgnc_file <- "data/hgnc_complete_set_2025-10-07.txt"
if (!file.exists(hgnc_file))
  download.file(paste0("https://storage.googleapis.com/public-download-files/hgnc/archive/archive/",
                       "monthly/tsv/hgnc_complete_set_2025-10-07.txt"), hgnc_file)
hgnc <- fread(hgnc_file, quote = "", select = c("hgnc_id", "symbol", "prev_symbol", "alias_symbol", "entrez_id"))
rna  <- fread("data/brca_tcga_data_mrna_seq_v2_rsem.txt", select = c("Hugo_Symbol", "Entrez_Gene_Id"))
prot <- fread("data/brca_tcga_data_protein_quantification.txt", select = 1)
prot_sym <- sub("\\|.*", "", prot[[1]])
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

HGNC lists, for each current gene, its approved symbol, its previous symbols and its aliases. A symbol can be matched at three levels, and an old symbol or alias that points to more than one current gene cannot be resolved at all.

``` r
explode <- function(col) {
  l <- strsplit(gsub('"', "", hgnc[[col]]), "|", fixed = TRUE)
  unique(data.table(hgnc_id = rep(hgnc$hgnc_id, lengths(l)), sym = unlist(l))[sym != ""])
}
prev <- explode("prev_symbol"); alias <- explode("alias_symbol")
n_genes <- function(tab, s) { n <- tab[, uniqueN(hgnc_id), by = sym]; v <- n$V1[match(s, n$sym)]; ifelse(is.na(v), 0L, v) }
classify <- function(s) {
  appr <- s %in% hgnc$symbol; np <- n_genes(prev, s); na <- n_genes(alias, s)
  factor(fifelse(appr, "approved symbol", fifelse(np == 1, "previous symbol", fifelse(np > 1, "ambiguous",
         fifelse(na == 1, "alias", fifelse(na > 1, "ambiguous", "not found"))))),
         levels = c("approved symbol", "previous symbol", "alias", "ambiguous", "not found"))
}
unique_hit <- function(tab, s) { u <- tab[!sym %in% tab[duplicated(sym), sym]]; u$hgnc_id[match(s, u$sym)] }
by_symbol <- function(s) {                      # approved first, then a unique previous symbol, then a unique alias
  id <- hgnc$hgnc_id[match(s, hgnc$symbol)]
  id[is.na(id)] <- unique_hit(prev, s[is.na(id)])
  id[is.na(id)] <- unique_hit(alias, s[is.na(id)])
  id
}
rna[, class := classify(Hugo_Symbol)]
table(rna$class)
```

    ## 
    ## approved symbol previous symbol           alias       ambiguous       not found 
    ##           18187            1633             482               6             223

Of 20,531 TCGA symbols, 18,187 (89%) are still approved symbols. 1,633 are old symbols of one current gene, for example:

``` r
rna[Hugo_Symbol %in% c("C20orf22", "SEPT2", "MARCH1", "SEPT4", "SEPTIN4"),
    .(TCGA = Hugo_Symbol, Entrez_Gene_Id, class, now = hgnc$symbol[match(by_symbol(Hugo_Symbol), hgnc$hgnc_id)])]
```

    ##        TCGA Entrez_Gene_Id           class     now
    ##      <char>          <int>          <fctr>  <char>
    ## 1: C20orf22          26090 previous symbol  ABHD12
    ## 2:  SEPTIN4           5414 approved symbol SEPTIN4
    ## 3:   MARCH1          55016 previous symbol MARCHF1
    ## 4:    SEPT2           4735 previous symbol SEPTIN2
    ## 5:    SEPT4           5414 previous symbol SEPTIN4

Open reading frames get real names once their function is known (C20orf22 is now ABHD12), and the SEPT and MARCH genes were renamed SEPTIN and MARCHF in 2020 because spreadsheets turned them into dates. A plain join on symbols would lose all of these. The table even has a SEPT4 row and a SEPTIN4 row with the same Entrez ID; mapped to current genes they become one gene, and one of them has to go.

#### A reference file with damaged symbols

Of the 223 symbols that are not found at all, many are withdrawn LOC entries and old clone names (FLJ, DKFZ), but some are ordinary, well-known genes such as ARL2, BOP1 and CYP2E1. They are missing because the reference file itself is damaged:

``` r
nbsp <- "\xc2\xa0"                              # the bytes of a non-breaking space
damaged <- grepl(nbsp, hgnc$symbol, useBytes = TRUE)
hgnc[, shown := gsub(nbsp, " ", symbol, useBytes = TRUE)]   # printable version
sum(damaged)
```

    ## [1] 53

``` r
hgnc[damaged, .(hgnc_id, symbol = shown, entrez_id)][c(1, 13, 14, 51)]
```

    ##       hgnc_id   symbol entrez_id
    ##        <char>   <char>     <int>
    ## 1: HGNC:20472 LSM 1.00     27257
    ## 2:   HGNC:457 AMD 1.00       262
    ## 3:   HGNC:692 ARL 1.00       400
    ## 4: HGNC:16942 ERN 2.00     10595

``` r
rna[class == "not found", .(not_found = .N, LOC = sum(grepl("^LOC", Hugo_Symbol)),
                            damaged_in_reference = sum(Entrez_Gene_Id %in% hgnc$entrez_id[damaged]))]
```

    ##    not_found   LOC damaged_in_reference
    ##        <int> <int>                <int>
    ## 1:       223   123                   43

In this snapshot 53 approved symbols look like the output of a spreadsheet that read "ARL1" as text followed by a number: a non-breaking space and a decimal, and CYP2E1 read as scientific notation ("2E1" = 20). The HGNC IDs and Entrez IDs on those rows are intact, so only matching by symbol is affected, and it accounts for 43 of the TCGA symbols that were not found. It is a reminder that a reference file can be wrong too, and that a symbol is text that anything along the way can change.

It is also worse than a lost row. ARL1 is still listed as an alias of another gene, so a careful mapping that falls back to aliases maps it to the wrong gene without any warning:

``` r
rna[, id_symbol := by_symbol(Hugo_Symbol)]
rna[, id_entrez := hgnc$hgnc_id[match(as.character(Entrez_Gene_Id), as.character(hgnc$entrez_id))]]
disagree <- rna[!is.na(id_symbol) & !is.na(id_entrez) & id_symbol != id_entrez]
disagree[, .(TCGA = Hugo_Symbol, Entrez_Gene_Id,
             via_symbol = hgnc$shown[match(id_symbol, hgnc$hgnc_id)],
             via_entrez = hgnc$shown[match(id_entrez, hgnc$hgnc_id)])]
```

    ##      TCGA Entrez_Gene_Id via_symbol via_entrez
    ##    <char>          <int>     <char>     <char>
    ## 1:   ARL1            400    AKR1B10   ARL 1.00
    ## 2:  FRA3B           2272      FRA3B       FHIT
    ## 3:   NPR2           4882      NPRL2   NPR 2.00
    ## 4:   SIT1          27240    SLC6A20   SIT 1.00

The Entrez ID says ARL1 is the ARF-like GTPase; the symbol route says it is AKR1B10, an aldo-keto reductase. NPR2 and SIT1 go wrong the same way, and FRA3B, a fragile site in the TCGA table, carries the Entrez ID of FHIT, the gene that spans it. Every resolved row on which the two routes disagree is a silent error in one of them.

#### Counting what survives

Four ways to map the RNA-seq rows to current genes:

``` r
routes <- with(rna, list(
  `exact symbol`            = hgnc$hgnc_id[match(Hugo_Symbol, hgnc$symbol)],
  `symbol with history`     = id_symbol,
  `Entrez ID`               = id_entrez,
  `Entrez, then symbol`     = fifelse(is.na(id_entrez), id_symbol, id_entrez)))
route_tab <- data.frame(route = names(routes),
  mapped = sapply(routes, function(v) sum(!is.na(v))),
  genes = sapply(routes, function(v) uniqueN(na.omit(v))),
  merged_rows = sapply(routes, function(v) sum(duplicated(na.omit(v)))), row.names = NULL)
route_tab
```

    ##                 route mapped genes merged_rows
    ## 1        exact symbol  18187 18178           9
    ## 2 symbol with history  20302 20243          59
    ## 3           Entrez ID  20310 20284          26
    ## 4 Entrez, then symbol  20376 20320          56

![fig 2: how TCGA RNA-seq and CPTAC protein symbols match the HGNC set of October 2025](:id-mapping-multiomics/funnel-fig-1.png)

*fig 2: how TCGA RNA-seq and CPTAC protein symbols match the HGNC set of October 2025*

An exact join on symbols keeps 18,187 of the 20,531 rows. Allowing previous symbols and aliases recovers 2,115 more, and using the Entrez ID first and the symbol only when the Entrez ID is retired keeps 20,376 (99.2%). The Entrez route alone misses 221 rows, 105 of them LOC entries and the rest genes whose Entrez ID has been withdrawn or replaced since, which is why the combination does best. A few rows also merge: 56 rows map to a gene that another row already has, and need a collapse rule.

The protein table has only symbols, so the RNA–protein match depends on how both are mapped:

``` r
prot_id <- by_symbol(prot_sym)
c(proteins = length(prot_sym), protein_symbols_mapped = sum(!is.na(prot_id)),
  matched_by_raw_symbol = length(intersect(prot_sym, rna$Hugo_Symbol)),
  matched_by_hgnc_id = length(intersect(na.omit(prot_id), na.omit(routes$`Entrez, then symbol`))))
```

    ##               proteins protein_symbols_mapped  matched_by_raw_symbol 
    ##                  10600                  10551                   9730 
    ##     matched_by_hgnc_id 
    ##                  10494

Matching the 10,600 proteins to RNA by the symbols the two tables came with finds 9,730 pairs; mapping both to HGNC IDs first finds 10,494, 764 (7.9%) more. The two tables were annotated at different times, so the same gene often carries a different symbol in each. Any analysis of mRNA–protein agreement that joins on raw symbols silently drops those genes.

#### Metabolites: from peaks to pathways

The stool metabolome of Franzosa et al. (2019) has 220 samples from people with Crohn's disease, ulcerative colitis and controls, measured by four LC-MS methods. I use the curated copy and its feature annotation from the microbiome–metabolome data collection of Muller et al. (2022), and the KEGG human pathway table from an [earlier post](/posts/2026-12-20-metabolite-enrichment-background).

{% capture text-capture %}

``` r
repo <- paste0("https://raw.githubusercontent.com/borenstein-lab/microbiome-metabolome-curated-data/",
               "c0a50b9cbf14f1ca9c039cde13b35b564b161425/data/processed_data/FRANZOSA_IBD_2019/")
for (f in c("mtb.tsv", "mtb.map.tsv", "metadata.tsv")) {
  dest <- file.path("data", paste0("franzosa_", f))
  if (!file.exists(dest)) download.file(paste0(repo, f), dest)
}
kegg_file <- "data/KEGG_human_pathways_compounds.csv"
if (!file.exists(kegg_file))
  download.file(paste0("https://raw.githubusercontent.com/cwieder/metabolomics-ORA/",
                       "298505823a21c3f82480ec6337567651533ae12a/data/KEGG_human_pathways_compounds.csv"), kegg_file)
ann  <- fread("data/franzosa_mtb.map.tsv")
meta <- fread("data/franzosa_metadata.tsv")
mtb  <- fread("data/franzosa_mtb.tsv"); M <- as.matrix(mtb[, -1]); rownames(M) <- mtb$Sample
kegg <- read.csv(kegg_file, check.names = FALSE, na.strings = c("", "NA"))
pathways <- lapply(seq_len(nrow(kegg)), function(i) unique(na.omit(unlist(kegg[i, -(1:2)]))))
names(pathways) <- sub(" - Homo sapiens \\(human\\)", "", kegg$Pathway_name)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-load-mtb" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
has <- function(x) !is.na(x) & x != ""
kfeat <- ann[has(KEGG)]
funnel <- c(`LC-MS features` = nrow(ann), `with a compound name` = sum(has(ann$Compound.Name)),
            `with an HMDB ID` = sum(has(ann$HMDB)), `with a KEGG ID` = nrow(kfeat),
            `distinct KEGG compounds` = uniqueN(kfeat$KEGG),
            `in a human KEGG pathway` = sum(unique(kfeat$KEGG) %in% unlist(pathways)))
funnel
```

    ##          LC-MS features    with a compound name         with an HMDB ID 
    ##                    8848                     466                     272 
    ##          with a KEGG ID distinct KEGG compounds in a human KEGG pathway 
    ##                     237                     174                     131

``` r
sort(table(kfeat$KEGG), decreasing = TRUE)[1:3]
```

    ## 
    ## C00695 C00599 C00219 
    ##      8      6      5

![fig 3: Franzosa et al. stool metabolome, features and compounds left after each annotation step (log scale)](:id-mapping-multiomics/mtb-fig-1.png)

*fig 3: Franzosa et al. stool metabolome, features and compounds left after each annotation step (log scale)*

Of 8,848 features, 466 (5.3%) have a name, and only 131 distinct compounds reach a KEGG pathway (fig 3). That is normal for untargeted metabolomics: most peaks are never identified. The step that matters for the statistics is the next one: the 237 KEGG-mapped features are only 174 compounds, because amino acids, bile acids and fatty acids are seen by more than one method or adduct.

Now a pathway test, Crohn's disease against controls, with the hits being features with BH q &lt; 0.05 by a Wilcoxon test, and three ways to treat the copies: count every feature, keep the most abundant feature of each compound, or call a compound a hit if any of its features is.

``` r
X <- log2(M[, kfeat$Compound] + 1)
grp <- meta$Study.Group[match(rownames(X), meta$Sample)]
sel <- grp %in% c("CD", "Control")
kfeat[, q := p.adjust(apply(X[sel, ], 2, function(v) wilcox.test(v ~ grp[sel], exact = FALSE)$p.value), "BH")]
kfeat[, abundance := colMeans(X)]
ora <- function(ids, hit) {                       # background: the measured compounds that are in any pathway
  keep <- ids %in% unlist(pathways); ids <- ids[keep]; hit <- hit[keep]
  res <- t(sapply(pathways, function(s) c(size = sum(ids %in% s), hits = sum(ids %in% s & hit), p = ora_p(ids, hit, s))))
  as.data.frame(res)[res[, "size"] >= 3, ]
}
most_abundant <- kfeat[order(-abundance)][!duplicated(KEGG)]
any_feature <- kfeat[, .(hit = any(q < 0.05)), by = KEGG]
rules <- list(every_feature = ora(kfeat$KEGG, kfeat$q < 0.05),
              most_abundant = ora(most_abundant$KEGG, most_abundant$q < 0.05),
              any_feature = ora(any_feature$KEGG, any_feature$hit))
sapply(rules, function(r) c(pathways_tested = nrow(r), p_below_0.05 = sum(r$p < 0.05)))
```

    ##                 every_feature most_abundant any_feature
    ## pathways_tested            89            55          55
    ## p_below_0.05                7             2           2

``` r
top <- rownames(rules$every_feature)[rules$every_feature$p < 0.05]
data.frame(pathway = top,
           every_feature = with(rules$every_feature[top, ], sprintf("%d/%d, p = %.2g", hits, size, p)),
           most_abundant = sapply(top, function(t) if (t %in% rownames(rules$most_abundant))
             with(rules$most_abundant[t, ], sprintf("%d/%d, p = %.2g", hits, size, p)) else "fewer than 3"),
           row.names = NULL)
```

    ##                                pathway      every_feature  most_abundant
    ## 1       Primary bile acid biosynthesis 18/18, p = 0.00022 6/6, p = 0.035
    ## 2                          Ferroptosis     8/8, p = 0.027  3/3, p = 0.19
    ## 3                          Necroptosis     9/9, p = 0.017   fewer than 3
    ## 4 Retrograde endocannabinoid signaling     7/7, p = 0.043   fewer than 3
    ## 5                 Long-term depression     7/7, p = 0.043   fewer than 3
    ## 6                       Bile secretion     9/9, p = 0.017   fewer than 3
    ## 7     Vitamin digestion and absorption     8/8, p = 0.027 6/6, p = 0.035

Counting every feature, 7 pathways have p &lt; 0.05; after collapsing to compounds, 2 do, with either rule. Primary bile acid biosynthesis is enriched under all three, but its evidence shrinks from 18 features to 6 compounds. Four of the others are there only because cholate (8 features), arachidonic acid (5) and sphingosine (4) were each measured several times: necroptosis, for example, is arachidonic acid and sphingosine. After collapsing, those pathways have fewer than three measured compounds and are not tested at all.

The two collapse rules agree here because the copies of a compound usually agree: of the 39 compounds with more than one feature, 6 have copies that disagree. With weaker differences between groups, the choice between "most abundant" and "any" would matter more, and "any" leans towards calling compounds hits.

### Conclusion

Mapping identifiers is where multi-omics integration quietly loses and duplicates features. Matching TCGA symbols exactly to the October 2025 HGNC set kept 88.6% of the rows; using the Entrez ID with the symbol history as a fallback kept 99.2%, and mapping both layers to HGNC IDs gave 764 more RNA–protein pairs than joining on raw symbols. The reference itself had 53 damaged symbols, and one of them, through an alias, sent ARL1 to the wrong gene without a warning. On the metabolite side only 131 of 8,848 features reached a pathway, and counting duplicated features instead of compounds turned 2 enriched pathways into 7; the simulation shows why: copies are not independent evidence.

In practice: map on stable IDs (HGNC, Entrez, Ensembl) and use symbols only as a fallback, with their history; date the reference you use and keep it with the analysis; report a mapping table (kept, recovered, merged, lost) for each layer; check the two routes against each other where you have both; and collapse to one value per gene or compound, with a stated rule, before any test that counts features.

| Step | What goes wrong | Check |
|------------------------|------------------------|------------------------|
| symbol to gene | renamed genes, aliases shared by two genes, damaged text | map on stable IDs; compare the symbol and ID routes |
| layer to layer | same gene, different symbols in each table | join on HGNC/Entrez/Ensembl IDs, not raw symbols |
| many-to-one | two rows become one gene | state the collapse rule (mean, max, most abundant) |
| peak to compound | several peaks per compound | collapse before enrichment; report how many duplicates |
| compound to pathway | most peaks unnamed | use the mapped compounds as the background |

### References:

- Bruford EA, Braschi B, Denny P, et al. 2020. Guidelines for human gene nomenclature. Nature Genetics 52:754–758. <https://doi.org/10.1038/s41588-020-0669-3>
- Seal RL, Braschi B, Gray K, et al. 2023. Genenames.org: the HGNC resources in 2023. Nucleic Acids Research 51:D1003–D1009. <https://doi.org/10.1093/nar/gkac888>
- Ziemann M, Eren Y, El-Osta A. 2016. Gene name errors are widespread in the scientific literature. Genome Biology 17:177. <https://doi.org/10.1186/s13059-016-1044-7>
- Abeysooriya M, Soria M, Kasu MS, Ziemann M. 2021. Gene name errors: lessons not learned. PLOS Computational Biology 17:e1008984. <https://doi.org/10.1371/journal.pcbi.1008984>
- Cancer Genome Atlas Network. 2012. Comprehensive molecular portraits of human breast tumours. Nature 490:61–70. <https://doi.org/10.1038/nature11412>
- Mertins P, Mani DR, Ruggles KV, et al. 2016. Proteogenomics connects somatic mutations to signalling in breast cancer. Nature 534:55–62. <https://doi.org/10.1038/nature18003>
- Cerami E, Gao J, Dogrusoz U, et al. 2012. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discovery 2:401–404. <https://doi.org/10.1158/2159-8290.CD-12-0095> (data: <https://github.com/cBioPortal/datahub>)
- Franzosa EA, Sirota-Madi A, Avila-Pacheco J, et al. 2019. Gut microbiome structure and metabolic activity in inflammatory bowel disease. Nature Microbiology 4:293–305. <https://doi.org/10.1038/s41564-018-0306-4>
- Muller E, Algavi YM, Borenstein E. 2022. The gut microbiome-metabolome dataset collection: a curated resource for integrative meta-analysis. npj Biofilms and Microbiomes 8:79. <https://doi.org/10.1038/s41522-022-00345-5> (data: <https://github.com/borenstein-lab/microbiome-metabolome-curated-data>)
- Kanehisa M, Goto S. 2000. KEGG: Kyoto Encyclopedia of Genes and Genomes. Nucleic Acids Research 28:27–30. <https://doi.org/10.1093/nar/28.1.27>
