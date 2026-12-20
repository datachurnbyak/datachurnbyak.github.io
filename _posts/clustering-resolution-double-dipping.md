---
lng_pair: id_clustering_resolution_double_dipping
title: "Choosing a clustering resolution, and why DE between your clusters is always significant"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["single-cell", "rna-seq", "clustering", "differential expression", "count splitting", "r"]
img: ":clustering-resolution-double-dipping/pval-hist-1.png"
date: 2025-06-11 09:00:00 -0600
meta_modify_date: 2025-06-11 09:00:00 -0600
meta_description: "Louvain finds clusters in cells of one type, and Wilcoxon then finds hundreds of markers. How to pick a resolution, and how count splitting gives honest marker p-values."
---

### Introduction

<!-- outline-start -->Every single-cell RNA-seq analysis has a step where someone picks a number, the clustering resolution, and the number of cell types follows from it. Then markers are found by testing each cluster against the rest, and the p-values come out tiny. They would come out tiny even if there were only one kind of cell in the dish, because the clusters were made to be different and the test then asks whether they are different.<!-- outline-end --> The questions people ask on forums are about the first half: what resolution should I use, how many neighbours, why does a small change in resolution add three clusters? The second half is asked less often, and it matters more.

> If I cluster cells that are all the same type, do I get one cluster? And if I don't, how many "markers" will the Wilcoxon test find between them?

We will simulate cells from five known types (in three lineages) and score every resolution against the truth, then see what silhouette width and subsampling stability say when there is no truth to compare with. Then we simulate cells of a single type, cluster them anyway, and count markers. We will see why the p-values are wrong, fix them with count splitting, run into a second problem that count splitting does not fix on its own, and finish on the 10x PBMC 3k data.

### Background

The usual graph-based clustering (Seurat, scanpy) goes: normalize the counts, keep the highly variable genes, take the top principal components, connect each cell to its $$k$$ nearest neighbours, and split that graph into communities with the Louvain or Leiden algorithm. Both algorithms look for the partition with the highest modularity:

$$
Q(\gamma) = \frac{1}{2m}\sum_{i,j}\left(A_{ij} - \gamma\,\frac{k_i k_j}{2m}\right)\delta(c_i, c_j)
$$

where $$A_{ij}$$ is the weight of the edge between cells $$i$$ and $$j$$, $$k_i = \sum_j A_{ij}$$ is the total weight of cell $$i$$'s edges, $$m$$ is the total edge weight of the graph, $$c_i$$ is the cluster of cell $$i$$ and $$\delta(c_i, c_j)$$ is 1 when two cells share a cluster. The resolution is $$\gamma$$ (Reichardt and Bornholdt 2006).

To score a clustering against a known truth we use the adjusted Rand index (ARI; Hubert and Arabie 1985). Write $$n_{kl}$$ for the number of cells in true group $$k$$ and cluster $$l$$, $$a_k$$ and $$b_l$$ for the row and column totals of that table, and $$n$$ for the number of cells:

$$
\mathrm{ARI} = \frac{\sum_{kl}\binom{n_{kl}}{2} - E}{\frac{1}{2}\left[\sum_k\binom{a_k}{2} + \sum_l\binom{b_l}{2}\right] - E},
\qquad
E = \frac{\sum_k\binom{a_k}{2}\sum_l\binom{b_l}{2}}{\binom{n}{2}}
$$

The numerator counts the pairs of cells that both partitions put together, minus the number expected by chance; the ARI is 1 for identical partitions and about 0 for unrelated ones.

When there is no truth, the silhouette width of cell $$i$$ (Rousseeuw 1987) compares $$a(i)$$, its mean distance to cells in its own cluster, with $$b(i)$$, its mean distance to the cells of the nearest other cluster:

$$
s(i) = \frac{b(i) - a(i)}{\max\{a(i), b(i)\}}
$$

#### Intuitive explanation of the resolution

The term $$k_i k_j / 2m$$ is the edge weight we would expect between $$i$$ and $$j$$ if edges were placed at random. A cluster earns modularity when its cells are connected more than that. $$\gamma$$ scales the penalty: with $$\gamma$$ large, only very tightly connected groups beat the expectation, so the graph is cut into many small clusters; with $$\gamma$$ small, almost any connected group is worth keeping, so we get a few large ones. There is no value of $$\gamma$$ that means "the true number of cell types". It is a knob for how fine we want to look, and a kNN graph of noisy cells has structure at every scale.

### Simulating cells where we know the types

1,000 cells and 2,000 genes, with a hierarchy: three lineages (A, B, C), and lineages A and B each split into two types. Each lineage has 40 marker genes that are higher by about 3.3-fold; each of the four sub-types has 30 more marker genes, higher by about 2.7-fold. Every cell also gets its own sequencing depth (log-normal, standard deviation 0.4, so the 10% deepest cells have about 2.8 times the counts of the 10% shallowest), and counts are negative binomial around the cell's depth times its type's mean.

{% capture text-capture %}

``` r
set.seed(2025)
G <- 2000
sizes <- c(A1 = 300, A2 = 200, B1 = 200, B2 = 100, C = 200)
lineage_of <- c(A1 = "A", A2 = "A", B1 = "B", B2 = "B", C = "C")
base <- exp(rnorm(G, -1.5, 1.5))                       # mean count of each gene at typical depth
M <- matrix(base, G, 5, dimnames = list(NULL, names(sizes)))
for (l in c("A", "B", "C")) {                          # lineage markers, shared by the sub-types
  g <- sample(G, 40); cols <- names(lineage_of)[lineage_of == l]
  M[g, cols] <- M[g, cols] * exp(abs(rnorm(40, 1.2, 0.3)))
}
for (k in c("A1", "A2", "B1", "B2")) {                 # sub-type markers
  g <- sample(G, 30); M[g, k] <- M[g, k] * exp(abs(rnorm(30, 1.0, 0.2)))
}
type <- rep(names(sizes), sizes)
lineage <- lineage_of[type]
make_counts <- function(means, size = 10, depth_sd = 0.4) {
  s <- exp(rnorm(ncol(means), 0, depth_sd))           # each cell's sequencing depth
  X <- matrix(rnbinom(length(means), mu = t(t(means) * s), size = size), nrow(means))
  dimnames(X) <- list(sprintf("g%04d", seq_len(nrow(means))), sprintf("cell%04d", seq_len(ncol(means))))
  Matrix::Matrix(X, sparse = TRUE)
}
X <- make_counts(M[, type])
is_marker <- apply(M, 1, function(r) any(r != r[1]))
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-sim" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
list(genes_x_cells = dim(X), cells_per_type = table(type), counts_per_cell = summary(Matrix::colSums(X)),
     share_of_zeros = round(1 - Matrix::nnzero(X) / length(X), 3), marker_genes = sum(is_marker))
```

    ## $genes_x_cells
    ## [1] 2000 1000
    ## 
    ## $cells_per_type
    ## type
    ##  A1  A2  B1  B2   C 
    ## 300 200 200 100 200 
    ## 
    ## $counts_per_cell
    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##     425    1176    1530    1666    1989    6959 
    ## 
    ## $share_of_zeros
    ## [1] 0.697
    ## 
    ## $marker_genes
    ## [1] 231

### From counts to clusters, step by step

These are the same steps Seurat runs by default (`NormalizeData`, `FindVariableFeatures`, `ScaleData`, `RunPCA`, `FindNeighbors`, `FindClusters`), written out so we can see and change each one. Normalization divides each cell by its total and takes `log1p` of counts per 10,000. Variable genes are those whose variance is highest relative to genes of the same mean.

{% capture text-capture %}

``` r
library(Matrix)
library(igraph)
lognorm <- function(X) {                               # log1p(counts per 10,000)
  L <- X %*% Diagonal(x = 1e4 / colSums(X))
  L@x <- log1p(L@x)
  dimnames(L) <- dimnames(X)
  L
}
pick_hvg <- function(L, n) {                           # variance above the trend for genes of the same mean
  m <- rowMeans(L); v <- rowMeans(L^2) - m^2
  ok <- which(m > 0)
  r <- rep(-Inf, length(m))
  r[ok] <- residuals(loess(log(v[ok]) ~ log(m[ok]), span = 0.3))
  order(r, decreasing = TRUE)[1:n]
}
run_pca <- function(L, genes, npc = 10) {
  Z <- scale(t(as.matrix(L[genes, ])))
  Z[is.na(Z)] <- 0
  prcomp(Z, center = FALSE, rank. = npc)$x
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-pipeline-funs" button-text="See code for details" toggle-text=text-capture footer="done!" %}

The neighbour graph is the part with the knobs. Each cell's $$k = 20$$ nearest neighbours in PC space (itself included) are found, and two cells are joined with weight equal to the Jaccard overlap of their neighbour lists, $$s / (2k - s)$$ for $$s$$ shared neighbours. Edges below 1/15 are dropped. This is Seurat's shared nearest neighbour (SNN) graph.

``` r
snn_graph <- function(D, k = 20) {                     # D: full matrix of distances between cells
  n <- nrow(D)
  nn <- t(apply(D, 1, function(d) order(d)[1:k]))     # k nearest, the cell itself first
  A <- sparseMatrix(i = rep(1:n, k), j = as.vector(nn), x = 1, dims = c(n, n))
  S <- tcrossprod(A)                                   # shared neighbours of every pair
  S@x <- S@x / (2 * k - S@x)                           # Jaccard overlap
  S@x[S@x < 1/15] <- 0
  diag(S) <- 0
  graph_from_adjacency_matrix(drop0(S), mode = "undirected", weighted = TRUE)
}
L <- lognorm(X)
pcs <- run_pca(L, pick_hvg(L, 1000))
D <- as.matrix(dist(pcs))
g <- snn_graph(D)
c(cells = vcount(g), edges = ecount(g), mean_degree = round(2 * ecount(g) / vcount(g), 1))
```

    ##       cells       edges mean_degree 
    ##      1000.0     41582.0        83.2

![fig 1: the simulated cells on the first two principal components, coloured by their true type](:clustering-resolution-double-dipping/sim-pca-1.png)

*fig 1: the simulated cells on the first two principal components, coloured by their true type*

In fig 1 lineage A is far from the rest on PC1. B and C, and the sub-types within A and within B, overlap on these two components and separate only on later ones; the clustering uses 10.

Now Louvain over a range of resolutions. igraph's `cluster_louvain()` takes the same $$\gamma$$ as Seurat's `resolution` argument. Louvain starts from a random order of cells, so we set the seed before each run.

``` r
res <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.2, 1.5, 2, 2.5, 3)
fits <- lapply(res, function(r) { set.seed(1); membership(cluster_louvain(g, resolution = r)) })
names(fits) <- res
sapply(fits, max)                                      # number of clusters
```

    ## 0.05  0.1  0.2  0.3  0.4  0.5  0.6  0.8    1  1.2  1.5    2  2.5    3 
    ##    3    3    3    4    4    4    4    5    5    5    7    9   11   13

### Scoring each resolution against the truth

The ARI from its formula, then the same number from igraph's `compare()`:

``` r
ari <- function(a, b) {
  tab <- table(a, b)
  s_ij <- sum(choose(tab, 2))
  s_a <- sum(choose(rowSums(tab), 2)); s_b <- sum(choose(colSums(tab), 2))
  E <- s_a * s_b / choose(sum(tab), 2)
  (s_ij - E) / ((s_a + s_b) / 2 - E)
}
all.equal(ari(fits[["1"]], type), compare(fits[["1"]], factor(type), method = "adjusted.rand"))
```

    ## [1] TRUE

``` r
truth_scores <- data.frame(resolution = res, clusters = sapply(fits, max),
                           ARI_type = sapply(fits, ari, b = type),
                           ARI_lineage = sapply(fits, ari, b = lineage))
print(truth_scores, digits = 2, row.names = FALSE)
```

    ##  resolution clusters ARI_type ARI_lineage
    ##        0.05        3     0.63        1.00
    ##        0.10        3     0.63        1.00
    ##        0.20        3     0.63        1.00
    ##        0.30        4     0.85        0.73
    ##        0.40        4     0.85        0.73
    ##        0.50        4     0.84        0.73
    ##        0.60        4     0.84        0.73
    ##        0.80        5     0.91        0.64
    ##        1.00        5     0.91        0.64
    ##        1.20        5     0.91        0.64
    ##        1.50        7     0.84        0.55
    ##        2.00        9     0.68        0.43
    ##        2.50       11     0.55        0.33
    ##        3.00       13     0.44        0.26

Against the five types, the best resolutions are 0.8 to 1.2, which give 5 clusters (ARI up to 0.914). Against the three lineages it is anything from 0.05 to 0.2. Both are "right"; they answer different questions. Above resolution 1.5 the ARI falls for both. Lets look at what the extra clusters are at resolution 2:

``` r
cl2 <- fits[["2"]]
table(cluster = cl2, type)
```

    ##        type
    ## cluster  A1  A2  B1  B2   C
    ##       1 223   4   0   0   0
    ##       2  67   3   0   0   0
    ##       3   8 162   0   0   0
    ##       4   2  31   0   0   0
    ##       5   0   0  99   5   0
    ##       6   0   0  99  12   0
    ##       7   0   0   2  83   0
    ##       8   0   0   0   0  45
    ##       9   0   0   0   0 155

``` r
round(tapply(colSums(X), cl2, median))                 # median counts per cell in each cluster
```

    ##    1    2    3    4    5    6    7    8    9 
    ## 1718  925 1434 2854 1970 1156 1603 2452 1374

A1, A2, B1 and C are each cut in two, and within each pair one half has far more counts per cell than the other (the medians above): the extra cuts follow sequencing depth. The graph has real structure there; it just is not cell type.

### When the truth is unknown: silhouette and stability

With real data we cannot compute the ARI against the truth. Two common substitutes: the mean silhouette width on the PCs, and stability, where we cluster random 80% subsamples of the cells and ask how well each subsample's clustering agrees (ARI) with the clustering of all cells. A resolution whose clusters come back every time is at least not an accident of one run.

``` r
library(cluster)
truth_scores$silhouette <- sapply(fits, function(cl) mean(silhouette(as.integer(cl), D)[, "sil_width"]))
round(truth_scores$silhouette, 3)
```

    ##  [1] 0.261 0.261 0.261 0.211 0.211 0.212 0.211 0.185 0.183 0.183 0.143 0.121
    ## [13] 0.100 0.092

{% capture text-capture %}

``` r
stability <- function(D, fits, res, B = 20, frac = 0.8) {
  out <- matrix(NA, B, length(res), dimnames = list(NULL, res))
  for (b in 1:B) {
    set.seed(b)
    i <- sort(sample(nrow(D), round(frac * nrow(D))))
    gb <- snn_graph(D[i, i])                           # new graph on the subsample (same PCs)
    for (j in seq_along(res)) {
      cb <- membership(cluster_louvain(gb, resolution = res[j]))
      out[b, j] <- ari(cb, fits[[j]][i])
    }
  }
  out
}
f_stab <- "data/clustering-resolution-double-dipping_sim_stability.rds"
if (!file.exists(f_stab)) saveRDS(stability(D, fits, res), f_stab)
stab <- readRDS(f_stab)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-stability" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` r
truth_scores$stability <- colMeans(stab)
print(truth_scores, digits = 2, row.names = FALSE)
```

    ##  resolution clusters ARI_type ARI_lineage silhouette stability
    ##        0.05        3     0.63        1.00      0.261      1.00
    ##        0.10        3     0.63        1.00      0.261      1.00
    ##        0.20        3     0.63        1.00      0.261      1.00
    ##        0.30        4     0.85        0.73      0.211      0.90
    ##        0.40        4     0.85        0.73      0.211      0.99
    ##        0.50        4     0.84        0.73      0.212      0.98
    ##        0.60        4     0.84        0.73      0.211      0.98
    ##        0.80        5     0.91        0.64      0.185      0.90
    ##        1.00        5     0.91        0.64      0.183      0.94
    ##        1.20        5     0.91        0.64      0.183      0.93
    ##        1.50        7     0.84        0.55      0.143      0.81
    ##        2.00        9     0.68        0.43      0.121      0.82
    ##        2.50       11     0.55        0.33      0.100      0.76
    ##        3.00       13     0.44        0.26      0.092      0.69

![fig 2: four ways to score a resolution on the simulated cells; the ARI panels need the truth, silhouette and stability do not](:clustering-resolution-double-dipping/sweep-fig-1.png)

*fig 2: four ways to score a resolution on the simulated cells; the ARI panels need the truth, silhouette and stability do not*

Fig 2 puts them side by side. The silhouette is highest at 3 clusters (resolution 0.05): it rewards well-separated groups, so it picks the lineages, and it falls steadily as clusters are added even while the ARI against the five types is still going up. Stability is above 0.95 at resolutions 0.05, 0.1, 0.2, 0.4, 0.5, 0.6, the 3- and 4-cluster solutions. The 5-cluster solutions, the ones that match the truth best, score 0.9 to 0.94: the A1/A2 and B1/B2 boundaries are subtle, so some subsamples miss one of them. Past 5 clusters stability keeps falling, because cuts made through continuous variation such as depth land somewhere different in every subsample.

So neither score finds "the" resolution. Both lean coarse: a well-separated, reproducible split is easier to find than a subtle one, whether or not the subtle one is real. Stability is still useful for ruling out resolutions that are fragile. The practical approach is to scan resolutions, keep those that are stable, and decide between them with what is known about the cells: does a split come with marker genes that make biological sense? That last step is where the trouble starts, because those marker genes are tested on the same data that made the split.

### Double dipping: clusters in cells of one type

Now 1,000 cells of a single type: the same genes, same depth variation, same negative binomial noise, and no marker genes at all. There is nothing to find.

``` r
set.seed(7)
X0 <- make_counts(matrix(base, G, 1000))
L0 <- lognorm(X0)
pcs0 <- run_pca(L0, pick_hvg(L0, 1000))
g0 <- snn_graph(as.matrix(dist(pcs0)))
set.seed(1)
cl0 <- membership(cluster_louvain(g0, resolution = 0.8))   # Seurat's default resolution
res0 <- c(0.1, 0.2, 0.4, 0.6, 0.8, 1)
n_at <- setNames(sapply(res0, function(r) { set.seed(1); max(membership(cluster_louvain(g0, resolution = r))) }), res0)
list(cells_per_cluster = table(cl0), clusters_by_resolution = n_at)
```

    ## $cells_per_cluster
    ## cl0
    ##   1   2   3   4   5   6 
    ## 263 141 292 107 112  85 
    ## 
    ## $clusters_by_resolution
    ## 0.1 0.2 0.4 0.6 0.8   1 
    ##   1   1   2   3   6   8

Louvain returns 6 clusters at resolution 0.8. That is not a bug: the modularity of a graph can almost always be increased by cutting it somewhere, and only a low enough resolution stops it (here 0.1 and 0.2 give one cluster). On real data we cannot know which resolution is "low enough".

Next comes the step everyone does: test every gene in each cluster against all other cells with a Wilcoxon rank-sum test on the log-normalized values (Seurat's `FindAllMarkers` default), and adjust with Benjamini–Hochberg. Below is a version that does all genes at once, using the normal approximation with tie and continuity corrections, and a check against `wilcox.test()` on a few genes:

``` r
wilcox_markers <- function(L, cl) {                    # one column of p-values per cluster vs the rest
  L <- as.matrix(L); n <- ncol(L)
  R <- t(apply(L, 1, rank))
  ties <- apply(R, 1, function(r) { t <- table(r); sum(t^3 - t) })
  sapply(sort(unique(cl)), function(k) {
    grp <- cl == k; n1 <- sum(grp); n2 <- n - n1
    W <- rowSums(R[, grp, drop = FALSE]) - n1 * (n1 + 1) / 2
    sigma <- sqrt(n1 * n2 / 12 * ((n + 1) - ties / (n * (n - 1))))
    z <- (W - n1 * n2 / 2 - sign(W - n1 * n2 / 2) * 0.5) / sigma
    2 * pnorm(-abs(z))
  })
}
expressed0 <- rowSums(X0 > 0) >= 10                    # genes seen in at least 10 cells
P_naive <- wilcox_markers(L0[expressed0, ], cl0)
builtin <- sapply(1:3, function(j) wilcox.test(L0[which(expressed0)[j], cl0 == 1],
                                               L0[which(expressed0)[j], cl0 != 1], exact = FALSE)$p.value)
all.equal(P_naive[1:3, 1], builtin, check.attributes = FALSE)
```

    ## [1] TRUE

``` r
n_markers <- function(P) {
  Q <- apply(P, 2, p.adjust, method = "BH")
  c(per_cluster = colSums(Q < 0.05, na.rm = TRUE), any_cluster = sum(apply(Q < 0.05, 1, any), na.rm = TRUE))
}
summarise_p <- function(P) c(n_markers(P), share_p_below_0.05 = round(mean(P < 0.05, na.rm = TRUE), 3))
summarise_p(P_naive)                                   # the share should be 0.05 if nothing is going on
```

    ##       per_cluster1       per_cluster2       per_cluster3       per_cluster4 
    ##            871.000              2.000            422.000              1.000 
    ##       per_cluster5       per_cluster6        any_cluster share_p_below_0.05 
    ##              5.000             10.000           1012.000              0.215

In cells of one type, 1,012 of the 1,959 expressed genes are a "marker" of at least one cluster at 5% FDR, and 21% of all the p-values are below 0.05 instead of 5%.

### Why it happens

The clusters were chosen to make the cells in different clusters look different, on combinations of the same genes we then test. The test does not know that. Its null distribution assumes the two groups were fixed before anyone looked at the data.

The smallest example is one variable. Draw 100 values from a single normal distribution, split them into the low half and the high half (what any clustering of one variable will do), and t-test the halves. We can predict the $$t$$ statistic by hand. The halves of a standard normal have means $$\pm\sqrt{2/\pi} \approx \pm 0.80$$ and standard deviation $$\sqrt{1 - 2/\pi} \approx 0.60$$, so with 50 values per half

$$
t \approx \frac{2\sqrt{2/\pi}}{\sqrt{1 - 2/\pi}\,\sqrt{2/50}} \approx 13.2
$$

``` r
set.seed(3)
reps <- replicate(1000, {
  x <- rnorm(100); grp <- x > median(x)
  tt <- t.test(x[grp], x[!grp])
  c(t = unname(tt$statistic), p = tt$p.value)
})
c(t_by_hand = 2 * sqrt(2 / pi) / (sqrt(1 - 2 / pi) * sqrt(2 / 50)),
  t_mean_of_1000 = mean(reps["t", ]), share_p_below_0.05 = mean(reps["p", ] < 0.05))
```

    ##          t_by_hand     t_mean_of_1000 share_p_below_0.05 
    ##           13.23608           13.14807            1.00000

The formula gets the average $$t$$ right, and 100% of 1,000 repeats are "significant". The t statistic does not shrink toward zero as the sample grows; it grows like $$\sqrt{n}$$, because the difference between the halves is a fixed property of the split, not a fluke.

The correct p-value asks a different question: how unusual is this difference among datasets that would have produced the same clusters? Gao, Bien and Witten (2024) write it, for clusters $$\hat{G}_1$$ and $$\hat{G}_2$$ found in data $$X$$ and the difference between their mean expression profiles $$\bar{x}_{\hat{G}_1} - \bar{x}_{\hat{G}_2}$$, as

$$
p = P_{H_0}\left(\lVert \bar{X}_{\hat{G}_1} - \bar{X}_{\hat{G}_2} \rVert \ge \lVert \bar{x}_{\hat{G}_1} - \bar{x}_{\hat{G}_2} \rVert \;\middle|\; \hat{G}_1 \text{ and } \hat{G}_2 \text{ are clusters of } X\right)
$$

The conditioning removes the part of the difference that the clustering put there. It can be computed exactly for hierarchical and k-means clustering on Gaussian data, but not for a Louvain partition of a kNN graph built from counts. For single-cell data the practical fix is to make sure the clustering never sees the data the test uses.

### Count splitting

Splitting the cells in two does not work for this: the clusters found in one half of the cells have no labels in the other half until we assign them, and assigning them is clustering again. Neufeld et al. (2024) split the counts instead. Each count $$X_{ij}$$ (gene $$i$$, cell $$j$$) is thinned into two parts:

$$
X^{\text{train}}_{ij} \mid X_{ij} \sim \text{Binomial}(X_{ij}, \epsilon), \qquad X^{\text{test}}_{ij} = X_{ij} - X^{\text{train}}_{ij}
$$

If $$X_{ij} \sim \text{Poisson}(\mu_{ij})$$, then $$X^{\text{train}}_{ij} \sim \text{Poisson}(\epsilon\mu_{ij})$$ and $$X^{\text{test}}_{ij} \sim \text{Poisson}((1-\epsilon)\mu_{ij})$$, and the two are independent. Every cell is in both halves, with the same expected profile up to a factor, but the noise in the two halves is independent. Cluster on the training counts, test on the test counts, and the test no longer sees the noise the clusters were built from.

#### Steps:

##### 1. Split the counts, and check that the halves are independent

The `countsplit` package does this; it is one line in base R. With negative binomial counts the halves are not quite independent: the covariance is $$\epsilon(1-\epsilon)\mu^2/b$$ for dispersion parameter $$b$$ (the `size` in `rnbinom`), which goes to zero as $$b$$ grows toward the Poisson case. A quick check of that formula:

``` r
count_split <- function(X, eps = 0.5) {
  Xtr <- X
  Xtr@x <- as.numeric(rbinom(length(X@x), X@x, eps))  # thin the non-zero counts
  list(train = drop0(Xtr), test = drop0(X - Xtr))
}
set.seed(11)
mu <- 4
for (b in c(Inf, 10, 2)) {
  x <- if (is.finite(b)) rnbinom(2e5, mu = mu, size = b) else rpois(2e5, mu)
  tr <- rbinom(length(x), x, 0.5)
  cat("size =", b, " simulated cov:", round(cov(tr, x - tr), 3),
      " formula:", if (is.finite(b)) 0.25 * mu^2 / b else 0, "\n")
}
```

    ## size = Inf  simulated cov: 0.005  formula: 0 
    ## size = 10  simulated cov: 0.402  formula: 0.4 
    ## size = 2  simulated cov: 1.996  formula: 2

With $$b = 10$$, as in our simulation, the covariance is small next to the variance of each half (about 2.4 at this mean). Neufeld et al. also give a negative binomial version that thins with a beta-binomial and needs $$b$$; we stay with the binomial one.

##### 2. Cluster the training counts with the same pipeline

``` r
set.seed(12)
sp0 <- count_split(X0)
Ltr <- lognorm(sp0$train)
g_tr <- snn_graph(as.matrix(dist(run_pca(Ltr, pick_hvg(Ltr, 1000)))))
set.seed(1)
cl_tr <- membership(cluster_louvain(g_tr, resolution = 0.8))
table(cl_tr)
```

    ## cl_tr
    ##   1   2   3   4 
    ## 190 350 111 349

##### 3. Test the training clusters on the test counts

``` r
expressed_te <- rowSums(sp0$test > 0) >= 10
P_split_w <- wilcox_markers(lognorm(sp0$test)[expressed_te, ], cl_tr)
summarise_p(P_split_w)
```

    ##       per_cluster1       per_cluster2       per_cluster3       per_cluster4 
    ##            672.000            625.000              0.000              1.000 
    ##        any_cluster share_p_below_0.05 
    ##            957.000              0.278

That did not work. 957 markers, almost as many as before. The test half has independent noise, so this is not double dipping. Something real separates these clusters in the test counts, in cells that are all one type.

#### The second trap: sequencing depth

The only thing that differs between these cells, apart from noise, is how deeply each was sequenced. The depth is a property of the cell, so it is shared by both halves: a cell with many training counts also has many test counts.

``` r
depth_tr <- colSums(sp0$train); depth_te <- colSums(sp0$test)
list(cor_depth_train_test = round(cor(depth_tr, depth_te), 3),
     median_depth_by_cluster = round(cbind(train = tapply(depth_tr, cl_tr, median), test = tapply(depth_te, cl_tr, median))),
     cor_PC1_log_depth = round(cor(pcs0[, 1], log(colSums(X0))), 2))   # PC1 of the one-type data
```

    ## $cor_depth_train_test
    ## [1] 0.993
    ## 
    ## $median_depth_by_cluster
    ##   train test
    ## 1  1174 1159
    ## 2   517  518
    ## 3   671  661
    ## 4   824  816
    ## 
    ## $cor_PC1_log_depth
    ## [1] 0.94

![fig 3: cells of a single type, clustered at resolution 0.8; the first principal component of the log-normalized data is mostly sequencing depth, and the two largest clusters sit at its deep and shallow ends](:clustering-resolution-double-dipping/null-fig-1.png)

*fig 3: cells of a single type, clustered at resolution 0.8; the first principal component of the log-normalized data is mostly sequencing depth, and the two largest clusters sit at its deep and shallow ends*

PC1 of the log-normalized one-type data has a correlation of 0.94 with log depth (fig 3). Dividing by the total and taking `log1p` does not remove depth: for a gene with a low count, a shallow cell has a zero where a deep cell has a 1 or 2, and `log1p` of zero and `log1p` of a small number scaled to 10,000 counts are far apart. So the clusters line up with depth, and in the test half the log-normalized values of hundreds of genes really do differ between those clusters, for the same reason. Count splitting gave us an honest test of the wrong hypothesis.

The fix is a test whose null is "the same expected expression after allowing for depth". A Poisson model with the cell's depth $$s_j$$ as an offset says $$E[X_{ij}] = \lambda_i s_j$$ under the null. The score test for a cluster effect compares the counts in the cluster with what that model expects:

$$
U_i = \sum_{j \in C} X_{ij} - \hat{\lambda}_i \sum_{j \in C} s_j, \qquad \hat{\lambda}_i = \frac{\sum_j X_{ij}}{\sum_j s_j}, \qquad
\mathrm{Var}(U_i) = \phi_i\,\hat{\lambda}_i\, s_C \left(1 - \frac{s_C}{s_{\cdot}}\right)
$$

with $$s_C$$ the total depth of the cluster, $$s_{\cdot}$$ the total over all cells, and $$\phi_i$$ a quasi-Poisson dispersion estimated from the Pearson residuals (at least 1). With $$\phi_i = 1$$ this is exactly the Rao score test from `glm()`:

``` r
score_markers <- function(X, cl, s = colSums(X), quasi = TRUE) {   # s: counts per cell over all genes
  X <- as.matrix(X)
  lam <- rowSums(X) / sum(s)                           # rate per unit depth under the null
  phi <- 1
  if (quasi) { mu <- outer(lam, s); phi <- pmax(1, rowSums((X - mu)^2 / mu) / (ncol(X) - 1)) }
  sapply(sort(unique(cl)), function(k) {
    grp <- cl == k; sC <- sum(s[grp])
    U <- rowSums(X[, grp, drop = FALSE]) - lam * sC
    2 * pnorm(-abs(U / sqrt(phi * lam * sC * (1 - sC / sum(s)))))
  })
}
Xte <- as.matrix(sp0$test[expressed_te, ])
by_hand <- score_markers(Xte[1:3, ], cl_tr, s = depth_te, quasi = FALSE)[, 1]
off <- log(depth_te); in1 <- factor(cl_tr == 1)
builtin <- sapply(1:3, function(j) {
  fit0 <- glm(Xte[j, ] ~ offset(off), family = poisson)
  anova(fit0, update(fit0, . ~ . + in1), test = "Rao")[2, "Pr(>Chi)"]
})
all.equal(by_hand, builtin, check.attributes = FALSE, tolerance = 1e-6)   # glm() fits iteratively
```

    ## [1] TRUE

``` r
P_split_s <- score_markers(Xte, cl_tr, s = depth_te)
P_naive_s <- score_markers(X0[expressed0, ], cl0, s = colSums(X0))
grid <- list(`same data, Wilcoxon` = P_naive, `same data, depth-aware score test` = P_naive_s,
             `count split, Wilcoxon` = P_split_w, `count split, depth-aware score test` = P_split_s)
null_table <- t(sapply(grid, function(P) c(p_below_0.05 = round(mean(P < 0.05, na.rm = TRUE), 3),
                                           markers_5pct_FDR = unname(n_markers(P)["any_cluster"]))))
null_table
```

    ##                                     p_below_0.05 markers_5pct_FDR
    ## same data, Wilcoxon                        0.215             1012
    ## same data, depth-aware score test          0.068               15
    ## count split, Wilcoxon                      0.278              957
    ## count split, depth-aware score test        0.048                1

![fig 4: p-values for every gene and cluster in cells of a single type; only the right-bottom panel is flat, as p-values under a true null should be](:clustering-resolution-double-dipping/pval-hist-1.png)

*fig 4: p-values for every gene and cluster in cells of a single type; only the right-bottom panel is flat, as p-values under a true null should be*

The two problems are separate, and fig 4 shows both. Tested on the same counts, even the depth-aware test gives 6.8% of p-values below 0.05 and 15 markers: that is double dipping. It sits where we would expect, in the genes the clustering used:

``` r
in_hvg <- rownames(P_naive_s) %in% rownames(X0)[pick_hvg(L0, 1000)]
round(c(variable_genes = mean(P_naive_s[in_hvg, ] < 0.05), other_genes = mean(P_naive_s[!in_hvg, ] < 0.05)), 3)
```

    ## variable_genes    other_genes 
    ##          0.094          0.043

Split but tested with Wilcoxon on log-normalized values, 27.8% are below 0.05: that is depth, and it is the larger of the two problems here. Only count splitting together with a test that allows for depth gives 4.8% of p-values below 0.05 and a marker count of 1, which is what a dataset with nothing in it should give.

#### Does count splitting cost us the real markers?

Back to the five-type data, clustered at resolution 1. The truth has 231 marker genes. Sensitivity is the share of them that are called a marker of some cluster; false calls are genes called a marker that are not markers of anything.

``` r
set.seed(13)
sp <- count_split(X)                                   # five-type data
Ltr5 <- lognorm(sp$train)
set.seed(1)
cl5_tr <- membership(cluster_louvain(snn_graph(as.matrix(dist(run_pca(Ltr5, pick_hvg(Ltr5, 1000))))), resolution = 1))
keep5 <- rowSums(sp$test > 0) >= 10 & rowSums(X > 0) >= 10
called <- function(P) apply(apply(P, 2, p.adjust, method = "BH") < 0.05, 1, any)
P5_naive <- wilcox_markers(L[keep5, ], fits[["1"]])
P5_split <- score_markers(sp$test[keep5, ], cl5_tr, s = colSums(sp$test))
null_g <- !is_marker[keep5]
power_table <- t(sapply(list(`same data, Wilcoxon` = list(P5_naive, fits[["1"]]),
                             `count split, score test` = list(P5_split, cl5_tr)), function(a) {
  k <- called(a[[1]])
  c(clusters = ncol(a[[1]]), ARI_vs_type = round(ari(a[[2]], type), 3),
    sensitivity = round(mean(k[!null_g]), 3), false_calls = sum(k[null_g]),
    null_genes_p_below_0.05 = round(mean(a[[1]][null_g, ] < 0.05), 3))
}))
power_table
```

    ##                         clusters ARI_vs_type sensitivity false_calls
    ## same data, Wilcoxon            5       0.914       0.902          30
    ## count split, score test        4       0.616       0.778          19
    ##                         null_genes_p_below_0.05
    ## same data, Wilcoxon                       0.055
    ## count split, score test                   0.047

Splitting has a price, and here it is visible. With half the counts per cell the training clustering at resolution 1 finds 4 clusters instead of 5 (ARI 0.616): the subtle sub-types are the first thing lost. The test half then recovers 78% of the true markers against 90% for the usual approach. Both lists include a few genes that are markers of nothing (30 and 19); with several clusters each controlled at 5% FDR, some false calls are expected even with correct p-values. For the genes that are not markers, 4.7% of p-values are below 0.05 after splitting and 5.5% with the usual approach: when the clusters follow real, well-separated types, double dipping does little harm. It matters when the split itself is in doubt, which is exactly the situation when we subcluster. Neufeld et al. discuss choosing $$\epsilon$$ other than 0.5 to trade clustering quality against test power.

### Does it hold on real data?

The 10x Genomics PBMC 3k dataset: 2,700 peripheral blood mononuclear cells from one healthy donor, sequenced on the 10x Chromium (Zheng et al. 2017), the dataset of the Seurat and scanpy tutorials. We read the filtered matrix straight from 10x's files.

``` r
f <- "data/pbmc3k_filtered_gene_bc_matrices.tar.gz"
if (!file.exists(f)) download.file("https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz",
                                   f, mode = "wb")
d <- "data/pbmc3k/filtered_gene_bc_matrices/hg19"
if (!dir.exists(d)) untar(f, exdir = "data/pbmc3k")
Xp <- as(readMM(file.path(d, "matrix.mtx")), "CsparseMatrix")
genes <- read.delim(file.path(d, "genes.tsv"), header = FALSE)
dimnames(Xp) <- list(make.unique(genes$V2), readLines(file.path(d, "barcodes.tsv")))
dim(Xp)
```

    ## [1] 32738  2700

The same quality filters as the Seurat tutorial (200 to 2,500 detected genes, under 5% mitochondrial counts), then genes seen in at least 3 cells:

``` r
n_genes <- colSums(Xp > 0)
mito <- colSums(Xp[grep("^MT-", rownames(Xp)), ]) / colSums(Xp)
Xp <- Xp[, n_genes > 200 & n_genes < 2500 & mito < 0.05]
Xp <- Xp[rowSums(Xp > 0) >= 3, ]
dim(Xp)
```

    ## [1] 13656  2638

``` r
f_pc <- "data/clustering-resolution-double-dipping_pbmc_pcs.rds"
if (!file.exists(f_pc)) {
  Lp <- lognorm(Xp)
  saveRDS(run_pca(Lp, pick_hvg(Lp, 2000)), f_pc)
}
pcs_p <- readRDS(f_pc)
Dp <- as.matrix(dist(pcs_p))
gp <- snn_graph(Dp)
round(cor(pcs_p, log(colSums(Xp)))[, 1], 2)            # each PC vs log depth
```

    ##   PC1   PC2   PC3   PC4   PC5   PC6   PC7   PC8   PC9  PC10 
    ##  0.23 -0.16 -0.11 -0.15 -0.09  0.71 -0.10 -0.02  0.16 -0.12

``` r
res_p <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.2, 1.5, 2)
fits_p <- lapply(res_p, function(r) { set.seed(1); membership(cluster_louvain(gp, resolution = r)) })
names(fits_p) <- res_p
f_sp <- "data/clustering-resolution-double-dipping_pbmc_stability.rds"
if (!file.exists(f_sp)) saveRDS(stability(Dp, fits_p, res_p, B = 10), f_sp)
pbmc_scores <- data.frame(resolution = res_p, clusters = sapply(fits_p, max),
                          silhouette = sapply(fits_p, function(cl) mean(silhouette(as.integer(cl), Dp)[, "sil_width"])),
                          stability = colMeans(readRDS(f_sp)))
print(pbmc_scores, digits = 2, row.names = FALSE)
```

    ##  resolution clusters silhouette stability
    ##         0.1        4       0.49      0.97
    ##         0.2        5       0.49      0.96
    ##         0.3        9       0.32      0.78
    ##         0.4        9       0.31      0.87
    ##         0.5        9       0.34      0.91
    ##         0.6       10       0.33      0.85
    ##         0.8       11       0.31      0.84
    ##         1.0       12       0.27      0.81
    ##         1.2       12       0.28      0.79
    ##         1.5       16       0.23      0.67
    ##         2.0       20       0.16      0.71

![fig 5: PBMC 3k, number of clusters, mean silhouette and subsample stability by resolution](:clustering-resolution-double-dipping/pbmc-sweep-fig-1.png)

*fig 5: PBMC 3k, number of clusters, mean silhouette and subsample stability by resolution*

The same pattern as the simulation (fig 5): the silhouette and stability both prefer the coarse split (5 clusters at resolution 0.2, stability 0.96), the number of clusters keeps climbing with resolution, and among the 9-to-12-cluster solutions resolution 0.5 is the most stable (0.91). To name the clusters at resolution 0.5 we score each against well-known marker sets (each gene scaled across clusters) and give each cluster a different label so that the total score is highest, which is the assignment problem (`clue::solve_LSAP()`):

``` r
Lp <- lognorm(Xp)
cl_p <- fits_p[["0.5"]]
marker_sets <- list(`naive CD4 T` = c("IL7R", "CCR7"), `memory CD4 T` = c("IL7R", "S100A4"),
                    `CD8 T` = c("CD8A", "CD8B"), NK = c("GNLY", "NKG7"), B = c("MS4A1", "CD79A"),
                    `CD14 mono` = c("CD14", "LYZ"), `FCGR3A mono` = c("FCGR3A", "MS4A7"),
                    DC = c("FCER1A", "CST3"), platelet = c("PPBP", "PF4"))
avg <- sapply(split(seq_along(cl_p), cl_p), function(i) rowMeans(Lp[unlist(marker_sets), i, drop = FALSE]))
z <- t(scale(t(avg)))                                  # each gene scaled across clusters
set_score <- t(sapply(marker_sets, function(m) colMeans(z[m, , drop = FALSE])))   # label sets x clusters
best <- clue::solve_LSAP(set_score - min(set_score), maximum = TRUE)   # one label per cluster
labs_p <- character(ncol(set_score)); labs_p[as.integer(best)] <- rownames(set_score)
data.frame(cells = as.vector(table(cl_p)), label = labs_p, best_single_match = rownames(set_score)[apply(set_score, 2, which.max)])
```

    ##   cells        label best_single_match
    ## 1   712  naive CD4 T       naive CD4 T
    ## 2   345            B                 B
    ## 3   437 memory CD4 T       naive CD4 T
    ## 4   484    CD14 mono         CD14 mono
    ## 5   170           NK                NK
    ## 6   265        CD8 T             CD8 T
    ## 7   157  FCGR3A mono       FCGR3A mono
    ## 8    31           DC                DC
    ## 9    37     platelet          platelet

![fig 6: PBMC 3k clusters at resolution 0.5 and the marker genes used to name them (mean log-normalized expression)](:clustering-resolution-double-dipping/pbmc-dot-1.png)

*fig 6: PBMC 3k clusters at resolution 0.5 and the marker genes used to name them (mean log-normalized expression)*

Nine clusters that match the nine cell types of the Seurat tutorial (fig 6). Whether the memory and naive CD4 T cells are "two types" or one type with a gradient is exactly the kind of choice no score makes for us.

#### Subclustering one cell type

The common next step is to take one cluster and cluster it again, at default resolution, looking for subtypes. We take the naive CD4 T cells (chosen with all counts, which is fine for a lineage this obvious), cluster them with the same pipeline on all counts, and count markers with the usual Wilcoxon test. Then the honest version: split the counts of these cells, cluster the training half, and test with the depth-aware score test on the test half. To separate the cost of halving the counts from the effect of double dipping, we also run the Wilcoxon test on the training half with the training clusters (double dipping with half the counts).

``` r
naive_cd4 <- which(cl_p == which(labs_p == "naive CD4 T"))
Xs <- Xp[, naive_cd4]
Xs <- Xs[rowSums(Xs > 0) >= 10, ]
cluster_cells <- function(X, res = 0.8) {
  L <- lognorm(X)
  set.seed(1)
  membership(cluster_louvain(snn_graph(as.matrix(dist(run_pca(L, pick_hvg(L, 1000))))), resolution = res))
}
cs <- cluster_cells(Xs)
set.seed(21)
sps <- count_split(Xs)
cs_tr <- cluster_cells(sps$train)
keep_s <- rowSums(sps$test > 0) >= 10
lv <- 1:max(cs, cs_tr)
rbind(all_counts = table(factor(cs, levels = lv)), train_half = table(factor(cs_tr, levels = lv)))
```

    ##              1   2   3   4   5
    ## all_counts 114 221 170  64 143
    ## train_half 180 136  89 139 168

``` r
sub_grid <- list(`all counts, Wilcoxon (usual)` = wilcox_markers(lognorm(Xs)[keep_s, ], cs),
                 `train half, Wilcoxon (double dipping)` = wilcox_markers(lognorm(sps$train)[keep_s, ], cs_tr),
                 `count split, score test` = score_markers(sps$test[keep_s, ], cs_tr, s = colSums(sps$test)))
sub_table <- t(sapply(sub_grid, function(P) c(genes = nrow(P), clusters = ncol(P),
                                              markers = unname(n_markers(P)["any_cluster"]))))
sub_table
```

    ##                                       genes clusters markers
    ## all counts, Wilcoxon (usual)           5141        5     301
    ## train half, Wilcoxon (double dipping)  5141        5     172
    ## count split, score test                5141        5      69

``` r
Qs <- apply(sub_grid[[3]], 2, p.adjust, method = "BH")
te <- as.matrix(sps$test[keep_s, ]); s <- colSums(sps$test)
up <- sapply(seq_len(ncol(Qs)), function(k) {          # surviving markers higher in the cluster
  lfc <- log2((rowSums(te[, cs_tr == k]) / sum(s[cs_tr == k]) + 1e-6) / (rowSums(te[, cs_tr != k]) / sum(s[cs_tr != k]) + 1e-6))
  hits <- which(Qs[, k] < 0.05 & lfc > 0)
  paste(head(rownames(te)[hits[order(Qs[hits, k])]], 6), collapse = ", ")
})
data.frame(cluster = seq_along(up), cells = as.vector(table(cs_tr)), top_markers_up = up)
```

    ##   cluster cells                        top_markers_up
    ## 1       1   180            JUNB, RPL34, CXCR4, MT-CO2
    ## 2       2   136 CCL5, S100A4, NKG7, B2M, LGALS1, GZMA
    ## 3       3    89                                      
    ## 4       4   139                                ANGEL2
    ## 5       5   168                                 RPL32

The usual approach finds 301 marker genes among 5 subclusters of naive CD4 T cells. Double dipping on half the counts still finds 172; testing the same training clusters on the independent half leaves 69, 60% fewer. The comparison of the last two rows is the fair one, since both use half the counts. What survives is worth reading. Subcluster 2 keeps CCL5, S100A4, NKG7, B2M, LGALS1, GZMA: effector and memory genes, so these look like memory-like T cells that the coarse clustering put with the naive ones, a real subpopulation. Subcluster 1 keeps JUNB, RPL34, CXCR4, MT-CO2, which looks more like activation or handling stress than a cell type. The other subclusters keep almost nothing. Count splitting does not say which subclusters are biology and which are technical; it says which of their differences hold up in counts the clustering never saw.

### Conclusion

A kNN graph of noisy cells has structure at every resolution, so modularity-based clustering returns clusters even from cells of a single type, unless the resolution happens to be low enough. In our simulation the best resolution depended on whether we wanted the five types or the three lineages; silhouette width and subsample stability both favoured the coarser answer, and stability was most useful for ruling out fragile resolutions. Marker tests between those clusters are not valid p-values: in cells of one type, the usual Wilcoxon test found 1,012 "markers". Count splitting fixes the double dipping by clustering on half of each count and testing on the other half, but it is only honest about the hypothesis the test asks; with Wilcoxon on log-normalized values that hypothesis includes sequencing depth, and depth alone gave 957 markers. Count splitting plus a test with a depth offset gave 1. On PBMC 3k, subclustering naive CD4 T cells went from 301 markers to 69, and most of those that held up belong to one subcluster of memory-like cells.

What to do on Monday: scan a range of resolutions and keep the stable ones; treat the choice among them as a biological decision, not a statistical one; check whether any principal component or cluster follows counts per cell; and when the markers are the evidence that a cluster is real, split the counts before clustering and test on the held-out half with a model that includes depth.

| Step                        | Usual practice                        | Problem                                                  | Better                                                            |
|-----------------------------|---------------------------------------|----------------------------------------------------------|-------------------------------------------------------------------|
| choose resolution           | default 0.8, or the "best" silhouette | silhouette favours coarse clusters; default is arbitrary | scan resolutions, keep the stable ones, decide with known biology |
| check the clusters          | look at the UMAP                      | clusters can follow depth, not cell type                 | correlate PCs and clusters with counts per cell                   |
| markers between clusters    | Wilcoxon on the same data             | double dipping: markers even in one cell type            | count splitting: cluster on train, test on test                   |
| test on the held-out counts | Wilcoxon on log-normalized values     | depth differences remain in the test half                | Poisson or negative binomial model with a depth offset            |

### References:

-   Neufeld A, Gao LL, Popp J, Battle A, Witten D. 2024. Inference after latent variable estimation for single-cell RNA sequencing data. Biostatistics 25(1):270–287. <https://doi.org/10.1093/biostatistics/kxac047>
-   Gao LL, Bien J, Witten D. 2024. Selective inference for hierarchical clustering. Journal of the American Statistical Association 119(545):332–342. <https://doi.org/10.1080/01621459.2022.2116331>
-   Zhang JM, Kamath GM, Tse DN. 2019. Valid post-clustering differential analysis for single-cell RNA-seq. Cell Systems 9(4):383–392. <https://doi.org/10.1016/j.cels.2019.07.012>
-   Blondel VD, Guillaume JL, Lambiotte R, Lefebvre E. 2008. Fast unfolding of communities in large networks. Journal of Statistical Mechanics P10008. <https://doi.org/10.1088/1742-5468/2008/10/P10008>
-   Traag VA, Waltman L, van Eck NJ. 2019. From Louvain to Leiden: guaranteeing well-connected communities. Scientific Reports 9:5233. <https://doi.org/10.1038/s41598-019-41695-z>
-   Reichardt J, Bornholdt S. 2006. Statistical mechanics of community detection. Physical Review E 74:016110. <https://doi.org/10.1103/PhysRevE.74.016110>
-   Hubert L, Arabie P. 1985. Comparing partitions. Journal of Classification 2:193–218. <https://doi.org/10.1007/BF01908075>
-   Rousseeuw PJ. 1987. Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. Journal of Computational and Applied Mathematics 20:53–65. <https://doi.org/10.1016/0377-0427(87)90125-7>
-   Zheng GXY, Terry JM, Belgrader P, et al. 2017. Massively parallel digital transcriptional profiling of single cells. Nature Communications 8:14049. <https://doi.org/10.1038/ncomms14049> (data: <https://www.10xgenomics.com/datasets>, PBMC 3k)
