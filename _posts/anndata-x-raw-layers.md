---
lng_pair: id_anndata_x_raw_layers
title: "Where are my counts? AnnData's .X, .raw and layers, and what scanpy does to each"
author: "Amrit Koirala"
category: "Python"
tags: ["python", "scanpy", "anndata", "single-cell"]
img: ":anndata-x-raw-layers/lfc-truth.png"
date: 2026-07-15 09:00:00 -0600
meta_modify_date: 2026-07-15 09:00:00 -0600
meta_description: "scanpy changes adata.X in place, and .raw is not always the copy you think. A simulation with known DE genes shows which fold changes, gene lists and HVGs break; PBMC 3k confirms it."
---

### Introduction

<!-- outline-start -->Most scanpy functions change `adata.X` in place. After `normalize_total`, `log1p` and `scale`, the matrix called X holds something very different from the counts you loaded, while the functions that come later (`rank_genes_groups`, `highly_variable_genes`) each assume one particular kind of data. When the two do not match, nothing crashes: you get NaN fold changes, a DE list that quietly skipped most genes, or a different set of highly variable genes.<!-- outline-end --> Questions about this keep coming back on the scverse forum: whether to test all genes or only the highly variable ones, whether `.raw` holds the raw counts, and why log fold changes turn into NaN after `regress_out` or scaling.

> After `adata.raw = adata`, what exactly is in `.raw`? And what is in it five steps later?

In the [Python data structures post](/posts/2022-02-05-Python-Data-Structures) we compared Python's lists, dictionaries and arrays with R's. An AnnData object is a few of those glued together, and much of the confusion comes from one Python habit that R users do not expect: assigning an array to a new name does not copy it. Here we simulate cells of two types with known differentially expressed (DE) genes, walk them through the usual scanpy steps while printing what `.X`, `.raw` and `layers` hold after each one, then make the common mistakes on purpose and score each against the truth. At the end we repeat the checks on the PBMC 3k data.

### Background

An AnnData object stores a matrix of $$n$$ cells (rows, `obs`) by $$p$$ genes (columns, `var`) and a few things around it:

-   `.X`: the main matrix, $$n \times p$$. Most scanpy functions read it and overwrite it.
-   `.layers`: a dictionary of other matrices with the same shape as `.X`, e.g. `adata.layers["counts"]`.
-   `.raw`: meant as a frozen copy of `.X` and its gene table, taken when you write `adata.raw = ...`. It can keep **more** genes than `.X` after you subset to highly variable genes, and many functions read it by default when it exists.
-   `.obs`, `.var`: data frames with cell and gene annotations; `.uns`: anything else.

Let $$x_{ij}$$ be the count of gene $$j$$ in cell $$i$$. The standard steps do this to `.X`:

$$
\tilde{x}_{ij} = \frac{x_{ij}}{\sum_{k} x_{ik}} \cdot 10^4, \qquad
y_{ij} = \ln(1 + \tilde{x}_{ij}), \qquad
z_{ij} = \mathrm{clip}\left(\frac{y_{ij} - \bar{y}_j}{s_j},\ -10,\ 10\right),
$$

for `normalize_total`, `log1p` and `scale`, where $$\bar{y}_j$$ and $$s_j$$ are the mean and standard deviation of gene $$j$$ over all cells. `rank_genes_groups` tests each gene between a group of cells $$g$$ and a reference $$r$$ (by default all other cells) and reports a log fold change from the group means $$\bar{m}_{jg}$$ and $$\bar{m}_{jr}$$ of whatever matrix $$m$$ it was handed:

$$
\mathrm{LFC}_j = \log_2 \frac{e^{\bar{m}_{jg}} - 1 + 10^{-9}}{e^{\bar{m}_{jr}} - 1 + 10^{-9}} .
$$

#### Intuitive explanation of the fold change formula

The formula undoes a natural log: $$e^{\bar{m}} - 1$$ turns a mean of `log1p` values back to the normalized scale, and the ratio of two such values is a fold change. So it is only meaningful when the matrix holds $$y$$, the `log1p` of normalized counts. Hand it counts and $$e^{\bar{m}}$$ explodes. Hand it scaled data $$z$$ and the means can be negative, $$e^{\bar{m}} - 1$$ becomes negative, and the log of a negative ratio is NaN. The test statistic printed next to it can still be right, which is why the mistake is easy to miss. (Even on the right data, $$e^{\bar{y}} - 1$$ is a geometric-type mean, smaller than the mean of $$\tilde{x}$$, so these fold changes are pulled towards zero for lowly expressed genes.)

### Simulating cells where we know the answer

800 cells, half of type A and half of type B, and 2,000 genes. Each gene has a baseline mean count; 100 genes are DE, 50 higher and 50 lower in type B, with true log2 fold changes between 0.5 and 3 in size. Cells differ in sequencing depth, and counts are negative binomial, so most entries are zero as in droplet data.

``` python
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
sc.settings.verbosity = 0
pd.set_option("display.width", 120)
pd.set_option("display.max_columns", 10)

rng = np.random.default_rng(2026)
n_per, G = 400, 2000
cell_type = np.repeat(["A", "B"], n_per)
mu = np.exp(rng.normal(-1, 1.5, G))              # mean count of each gene in an average cell
true_lfc = np.zeros(G)
de = rng.choice(G, 100, replace=False)            # 50 genes up and 50 down in type B
true_lfc[de] = np.r_[rng.uniform(0.5, 3, 50), -rng.uniform(0.5, 3, 50)]
depth = np.exp(rng.normal(0, 0.4, 2 * n_per))     # cells differ in sequencing depth
means = np.outer(depth, mu) * 2.0 ** np.outer(cell_type == "B", true_lfc)
counts = rng.negative_binomial(4, 4 / (4 + means)).astype(np.float32)

obs = pd.DataFrame({"cell_type": pd.Categorical(cell_type), "total_counts": counts.sum(1)},
                   index=[f"cell{i}" for i in range(2 * n_per)])
var = pd.DataFrame({"base_mean": mu, "true_lfc": true_lfc, "is_de": true_lfc != 0}, index=[f"gene{j}" for j in range(G)])
adata = ad.AnnData(counts.copy(), obs=obs, var=var)
adata
```

    ## AnnData object with n_obs × n_vars = 800 × 2000
    ##     obs: 'cell_type', 'total_counts'
    ##     var: 'base_mean', 'true_lfc', 'is_de'

To follow the data we need a small helper that prints, for `.X`, `.raw.X` and every layer, the shape, the range and whether all values are whole numbers (counts are).

``` python
from scipy import sparse

def where(adata):
    slots = {"X": adata.X}
    if adata.raw is not None:
        slots["raw.X"] = adata.raw.X
    slots.update({f"layers['{k}']": v for k, v in adata.layers.items()})
    rows = []
    for name, m in slots.items():
        m = m.toarray() if sparse.issparse(m) else np.asarray(m)
        rows.append([name, f"{m.shape[0]} x {m.shape[1]}", round(float(m.min()), 2),
                     round(float(m.max()), 2), bool(np.all(m == np.round(m)))])
    return pd.DataFrame(rows, columns=["slot", "shape", "min", "max", "integers"]).set_index("slot")

where(adata)
```

    ##            shape  min     max  integers
    ## slot                                   
    ## X     800 x 2000  0.0  1752.0      True

``` python
tot = counts.sum(1)
st["tot_ratio"] = float(np.median(tot[cell_type == "B"]) / np.median(tot[cell_type == "A"]))
print("median counts per cell, A:", np.median(tot[cell_type == "A"]), " B:", np.median(tot[cell_type == "B"]),
      "\nfraction of zeros:", round(float((counts == 0).mean()), 2))
```

    ## median counts per cell, A: 2145.0  B: 2683.0 
    ## fraction of zeros: 0.63

``` python
adata.X[:3, :8]
```

    ## array([[0., 0., 0., 1., 1., 0., 1., 0.],
    ##        [0., 0., 0., 2., 0., 0., 0., 0.],
    ##        [0., 0., 0., 0., 1., 0., 0., 0.]], dtype=float32)

### Walking the data through scanpy

Now the usual preprocessing, one step at a time, with `where()` after each.

#### Keep the counts in a layer, then normalize

``` python
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
where(adata)
```

    ##                        shape  min      max  integers
    ## slot                                                
    ## X                 800 x 2000  0.0  3847.56     False
    ## layers['counts']  800 x 2000  0.0  1752.00      True

`.X` now holds counts per 10,000 and no longer whole numbers; the layer kept the counts. The first equation by hand gives the same matrix:

``` python
by_hand = counts / counts.sum(axis=1, keepdims=True) * 1e4
np.allclose(adata.X, by_hand, rtol=1e-5)
```

    ## True

The `.copy()` is not decoration. Without it the layer and `.X` are the same array in memory, and `normalize_total` divides that one array in place:

``` python
tmp = ad.AnnData(counts.copy())
tmp.layers["counts"] = tmp.X                      # no .copy()
sc.pp.normalize_total(tmp, target_sum=1e4)
print("layer is X:", tmp.layers["counts"] is tmp.X)
```

    ## layer is X: True

``` python
where(tmp)
```

    ##                        shape  min      max  integers
    ## slot                                                
    ## X                 800 x 2000  0.0  3847.56     False
    ## layers['counts']  800 x 2000  0.0  3847.56     False

#### log1p, then set .raw the way the tutorials do

``` python
sc.pp.log1p(adata)
adata.layers["lognorm"] = adata.X.copy()
adata.raw = adata
print("raw.X is X:", adata.raw.X is adata.X)
```

    ## raw.X is X: True

``` python
where(adata)
```

    ##                         shape  min      max  integers
    ## slot                                                 
    ## X                  800 x 2000  0.0     8.26     False
    ## raw.X              800 x 2000  0.0     8.26     False
    ## layers['counts']   800 x 2000  0.0  1752.00      True
    ## layers['lognorm']  800 x 2000  0.0     8.26     False

Keep an eye on that `True`. In this version of anndata, `adata.raw = adata` does not copy the matrix: `.raw.X` and `.X` are one array until some step replaces `.X` with a new one. Older anndata (0.8) copied here; the change was reported as anndata issue \#1139, and the anndata docs now write `adata.raw = adata.copy()`. We come back to what this does in mistake 2.

#### Highly variable genes, and subsetting to them

``` python
sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=500)
adata = adata[:, adata.var.highly_variable].copy()
print("raw.X is X:", adata.raw.X is adata.X)
```

    ## raw.X is X: False

``` python
st["de_in_hvg"] = int(adata.var.is_de.sum())
print("true DE genes still in .X:", st["de_in_hvg"], "of 100")
```

    ## true DE genes still in .X: 72 of 100

``` python
where(adata)
```

    ##                         shape  min      max  integers
    ## slot                                                 
    ## X                   800 x 500  0.0     8.26     False
    ## raw.X              800 x 2000  0.0     8.26     False
    ## layers['counts']    800 x 500  0.0  1752.00      True
    ## layers['lognorm']   800 x 500  0.0     8.26     False

`highly_variable_genes` only added columns to `.var`; the subsetting is what shrank `.X` and both layers from 2,000 to 500 genes, while `.raw` kept all 2,000. The `.copy()` also gave the new object its own `.X`, so `.raw` is now a separate array. 28 of the 100 true DE genes are no longer in `.X` or in the layers; we come back to that in mistake 3.

#### Regress out depth, then scale

``` python
sc.pp.regress_out(adata, ["total_counts"])
print("gene means after regress_out: from", adata.X.mean(0).min(), "to", adata.X.mean(0).max())
```

    ## gene means after regress_out: from -4.6864153e-07 to 2.0444394e-07

``` python
sc.pp.scale(adata, max_value=10)
where(adata)
```

    ##                         shape   min      max  integers
    ## slot                                                  
    ## X                   800 x 500 -7.64    10.00     False
    ## raw.X              800 x 2000  0.00     8.26     False
    ## layers['counts']    800 x 500  0.00  1752.00      True
    ## layers['lognorm']   800 x 500  0.00     8.26     False

`regress_out` already centred every gene (the regression has an intercept, so the residuals average to zero), and `scale` divided by the standard deviation and clipped at 10. `.X` is now centred and scaled, with negative values, and nothing in it is on a count or log scale any more. Fig 1 follows one DE gene through the four states.

{% capture text-capture %}

``` python
is_b = (adata.obs.cell_type == "B").values
gene = adata.var.query("is_de and true_lfc > 0 and base_mean > 0.5").true_lfc.idxmax()
j_all = adata.raw.var_names.get_loc(gene)
states = {"counts (layers['counts'])": adata.layers["counts"][:, adata.var_names.get_loc(gene)],
          "normalize_total": by_hand[:, j_all],
          "log1p (raw.X)": np.asarray(adata.raw.X[:, j_all]).ravel(),
          "scale (X)": adata.X[:, adata.var_names.get_loc(gene)]}
fig, axes = plt.subplots(1, 4, figsize=(10, 2.8))
for ax, (title, v) in zip(axes, states.items()):
    bins = np.histogram_bin_edges(v, 25)
    ax.hist(v[~is_b], bins=bins, color=OKABE[0], alpha=0.7, label="type A")
    ax.hist(v[is_b], bins=bins, color=OKABE[1], alpha=0.7, label="type B")
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("value")
axes[0].set_ylabel("cells")
axes[0].legend(frameon=False, fontsize=8)
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-steps" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 1: one DE gene (gene1649, true log2 fold change 3.0) after each step; the same cells, four different matrices](:anndata-x-raw-layers/steps.png)

*fig 1: one DE gene (gene1649, true log2 fold change 3.0) after each step; the same cells, four different matrices*

### Four mistakes, scored against the truth

#### 1. Fold changes from scaled data

The common call tests B against the rest. With `use_raw=False` it reads `.X`, which is now scaled; with `use_raw=True` (the default whenever `.raw` exists) it reads `.raw`, which holds `log1p` data for all 2,000 genes.

``` python
sc.tl.rank_genes_groups(adata, "cell_type", use_raw=False, key_added="on_scaled")
sc.tl.rank_genes_groups(adata, "cell_type", use_raw=True, key_added="on_raw")
on_scaled = sc.get.rank_genes_groups_df(adata, "B", key="on_scaled").set_index("names")
on_raw = sc.get.rank_genes_groups_df(adata, "B", key="on_raw").set_index("names")
top = on_scaled.index[:5]
pd.concat({"on scaled X": on_scaled.loc[top, ["scores", "logfoldchanges"]],
           "on .raw": on_raw.loc[top, ["scores", "logfoldchanges"]]}, axis=1).assign(true_lfc=adata.var.loc[top, "true_lfc"]).round(2)
```

    ##          on scaled X                   on .raw                true_lfc
    ##               scores logfoldchanges     scores logfoldchanges         
    ## names                                                                 
    ## gene1267   44.849998            NaN  50.189999           2.54     2.76
    ## gene1649   24.590000            NaN  26.750000           3.46     2.97
    ## gene1184   23.770000            NaN  25.650000           3.19     2.60
    ## gene668    23.010000            NaN  24.959999           3.59     2.83
    ## gene379    22.860001            NaN  24.690001           2.63     2.56

``` python
truth = adata.raw.var.true_lfc
de_genes = truth.index[truth != 0]
st["nan_scaled"] = int(on_scaled.logfoldchanges.isna().sum())
st["r_raw"] = float(np.corrcoef(on_raw.loc[de_genes, "logfoldchanges"], truth[de_genes])[0, 1])
print("NaN fold changes on scaled X:", st["nan_scaled"], "of", len(on_scaled),
      "\ncorrelation with the truth on .raw, 100 DE genes:", round(st["r_raw"], 3))
```

    ## NaN fold changes on scaled X: 498 of 500 
    ## correlation with the truth on .raw, 100 DE genes: 0.987

On the scaled matrix 498 of the 500 fold changes are NaN, while the ranking by score is much the same. On `.raw` the fold changes of the 100 DE genes follow the truth with a correlation of 0.99. The scores (t statistics, the default test) differ a little between the two because `regress_out` removed the depth effect before scaling; scaling by itself does not change a t statistic at all, as the next section shows.

#### Why the scaled fold changes are NaN

After centring, every gene has mean zero over all cells, so $$n_A \bar{z}_{jA} + n_B \bar{z}_{jB} = 0$$: the two group means always have opposite signs. Then one of $$e^{\bar{z}} - 1$$ is negative, the ratio is negative, and its log is NaN. By hand:

``` python
Z = adata.X
zA, zB = Z[~is_b].mean(0), Z[is_b].mean(0)
ratio = (np.expm1(zB) + 1e-9) / (np.expm1(zA) + 1e-9)
print("genes with group means of opposite sign:", int((np.sign(zA) != np.sign(zB)).sum()), "of", Z.shape[1],
      "\nnegative ratios:", int((ratio < 0).sum()),
      "\ngenes with a value clipped at 10:", int((Z.max(0) >= 10).sum()))
```

    ## genes with group means of opposite sign: 498 of 500 
    ## negative ratios: 498 
    ## genes with a value clipped at 10: 20

The two genes that escape are among those where clipping at 10 broke the exact centring. Scaling alone, without `regress_out` and clipping, leaves the t statistics exactly as they were and still turns every fold change into NaN:

``` python
chk = ad.AnnData(adata.layers["lognorm"].copy(), obs=adata.obs[["cell_type"]].copy())
chk.layers["scaled"] = chk.X.copy()
sc.pp.scale(chk, layer="scaled")                  # no clipping, no regress_out
sc.tl.rank_genes_groups(chk, "cell_type", key_added="log")
sc.tl.rank_genes_groups(chk, "cell_type", layer="scaled", use_raw=False, key_added="scaled")
s_log = sc.get.rank_genes_groups_df(chk, "B", key="log").set_index("names")
s_sc = sc.get.rank_genes_groups_df(chk, "B", key="scaled").set_index("names").loc[s_log.index]
print("largest score difference:", float(np.abs(s_log.scores - s_sc.scores).max()),
      "\nNaN fold changes:", int(s_log.logfoldchanges.isna().sum()), "on log1p,", int(s_sc.logfoldchanges.isna().sum()), "on scaled")
```

    ## largest score difference: 1.9073486328125e-06 
    ## NaN fold changes: 0 on log1p, 500 on scaled

The same fold change formula by hand on `.raw` gives what scanpy reported:

``` python
Y = adata.raw.X
yA, yB = Y[~is_b].mean(0), Y[is_b].mean(0)
lfc_hand = np.log2((np.expm1(yB) + 1e-9) / (np.expm1(yA) + 1e-9))
np.allclose(lfc_hand, on_raw.loc[adata.raw.var_names, "logfoldchanges"], atol=1e-4)
```

    ## True

{% capture text-capture %}

``` python
fig, axes = plt.subplots(1, 2, figsize=(9, 4))
d = on_raw.loc[truth.index, "logfoldchanges"]
de_mask = adata.raw.var.is_de.values
axes[0].scatter(truth[~de_mask], d[~de_mask], s=6, color=OKABE[7], alpha=0.5, label="not DE")
axes[0].scatter(truth[de_mask], d[de_mask], s=14, color=OKABE[1], label="true DE")
axes[0].plot([-3, 3], [-3, 3], color="black", lw=0.8, ls="--")
axes[0].set_ybound(-5, 5)                        # a few genes absent from one type sit far outside
axes[0].set_xlabel("true log2 fold change (B vs A)")
axes[0].set_ylabel("scanpy logfoldchanges on .raw")
axes[0].legend(frameon=False)
axes[1].scatter(zA, zB, s=8, color=OKABE[3], alpha=0.6)
lim = max(np.abs(zA).max(), np.abs(zB).max()) * 1.05
axes[1].plot([-lim, lim], [lim, -lim], color="black", lw=0.8, ls="--")
axes[1].axhline(0, color=OKABE[7], lw=0.5)
axes[1].axvline(0, color=OKABE[7], lw=0.5)
axes[1].set_xlabel("mean of scaled X in type A")
axes[1].set_ylabel("mean of scaled X in type B")
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-lfc" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 2: left, fold changes from .raw (log1p data) against the true fold changes (one non-DE gene with no counts in one type falls outside the plot, at -24.3, from the 1e-9 in the formula); right, the group means of scaled X sit on the line y = -x, so the formula gets a negative ratio](:anndata-x-raw-layers/lfc-truth.png)

*fig 2: left, fold changes from .raw (log1p data) against the true fold changes (one non-DE gene with no counts in one type falls outside the plot, at -24.3, from the 1e-9 in the formula); right, the group means of scaled X sit on the line y = -x, so the formula gets a negative ratio*

#### 2. A .raw that is not what you think

Because `adata.raw = adata` shares the array, `.raw` follows `.X` through every step that works in place. Two common versions. First, setting `.raw` at the start "to keep the raw counts":

``` python
early = ad.AnnData(counts.copy(), obs=obs.copy())
early.raw = early                                 # "keep the raw counts"
sc.pp.normalize_total(early, target_sum=1e4)
sc.pp.log1p(early)
where(early)
```

    ##             shape  min   max  integers
    ## slot                                  
    ## X      800 x 2000  0.0  8.26     False
    ## raw.X  800 x 2000  0.0  8.26     False

`.raw` holds `log1p` data, not counts. Anything that later takes counts from `.raw` (a pseudobulk export, a count-based HVG method) gets log values instead, without a warning. Second, keeping all genes and scaling them, so `.X` is never replaced by a copy:

``` python
full = ad.AnnData(counts.copy(), obs=obs.copy(), var=var.copy())
sc.pp.normalize_total(full, target_sum=1e4)
sc.pp.log1p(full)
full.raw = full
sc.pp.scale(full, max_value=10)
sc.tl.rank_genes_groups(full, "cell_type")      # use_raw defaults to True
full_df = sc.get.rank_genes_groups_df(full, "B").set_index("names")
st["nan_full"] = int(full_df.logfoldchanges.isna().sum())
print("NaN fold changes, computed on .raw:", st["nan_full"], "of", len(full_df))
```

    ## NaN fold changes, computed on .raw: 1989 of 2000

``` python
where(full)
```

    ##             shape   min   max  integers
    ## slot                                   
    ## X      800 x 2000 -7.66  10.0     False
    ## raw.X  800 x 2000 -7.66  10.0     False

This one does everything "right": `.raw` was set after `log1p`, and DE uses `.raw`. Yet `.raw` was scaled along with `.X`, and 1989 of the 2,000 fold changes are NaN. With sparse data `scale` happens to build a new dense array, so `.raw` survives that step, but `normalize_total` and `log1p` still change a shared sparse `.raw` in place. The fix is one word: `adata.raw = adata.copy()`. The same goes for layers: always `.copy()`.

#### 3. Testing only the highly variable genes

After subsetting, `.X` and every layer hold only the 500 HVGs. A DE call on them can only find DE genes that happened to be highly variable, and the multiple-testing correction runs over 500 genes instead of 2,000.

``` python
def score(df, var):
    hit = df[(df.pvals_adj < 0.05)].index
    return {"tested": len(df),
            "DE testable": int(var.loc[df.index, "is_de"].sum()),
            "DE found": int(var.loc[hit, "is_de"].sum()),
            "non-DE called": int((~var.loc[hit, "is_de"]).sum())}

sc.tl.rank_genes_groups(adata, "cell_type", layer="lognorm", use_raw=False, key_added="hvg_only")
hvg_only = sc.get.rank_genes_groups_df(adata, "B", key="hvg_only").set_index("names")
tab3 = pd.DataFrame({"layer 'lognorm' after subsetting": score(hvg_only, adata.raw.var),
                     ".raw (all genes)": score(on_raw, adata.raw.var)}).T
st["hvg_found"], st["raw_found"] = int(tab3.iloc[0, 2]), int(tab3.iloc[1, 2])
tab3
```

    ##                                   tested  DE testable  DE found  non-DE called
    ## layer 'lognorm' after subsetting     500           72        69             22
    ## .raw (all genes)                    2000          100        88             76

Same data, same test, same cells: the HVG-only call found 69 of the 100 DE genes and the call on all genes found 88. HVG selection is meant for the PCA and the neighbour graph, where it removes noise; for DE it throws away genes that are DE but not variable enough to make the cut, typically lowly expressed ones. (Both calls also flag some genes that are not DE. That is not an AnnData problem: type B cells carry 25% more counts, mostly from the up-regulated genes, so `normalize_total` pulls every other gene down a little in B. It is the composition bias that TMM-style normalization exists for, and it is the same in every row below.)

#### 4. Highly variable genes from the wrong input

Each HVG flavor expects a particular input. `seurat` and `cell_ranger` expect `log1p` data, while `seurat_v3` and the Pearson residual method expect counts. `seurat_v3` needs the optional scikit-misc package, so here we use the Pearson residual flavor (Lause et al. 2021), which also expects counts and runs with scanpy alone. We give each flavor both inputs and count how many of the 100 true DE genes land in the top 500.

``` python
hv = ad.AnnData(adata.raw.X.copy(), obs=obs.copy(), var=var.copy())
hv.layers["counts"] = counts.copy()               # .X holds log1p, the layer holds counts

def de_in_hvg(**kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            res = kw.pop("fun")(hv, n_top_genes=500, inplace=False, **kw)
        except Exception as e:
            return {"DE genes in top 500": None, "message": f"{type(e).__name__}: {e}"}
    msg = next((str(x.message) for x in w if "expects" in str(x.message)), "")
    return {"DE genes in top 500": int(hv.var.is_de[res.highly_variable.values].sum()), "message": msg}

tab4 = pd.DataFrame({
    "seurat on log1p (right)": de_in_hvg(fun=sc.pp.highly_variable_genes, flavor="seurat"),
    "seurat on counts (wrong)": de_in_hvg(fun=sc.pp.highly_variable_genes, flavor="seurat", layer="counts"),
    "pearson residuals on counts (right)": de_in_hvg(fun=sc.experimental.pp.highly_variable_genes, layer="counts"),
    "pearson residuals on log1p (wrong)": de_in_hvg(fun=sc.experimental.pp.highly_variable_genes)}).T
with pd.option_context("display.max_colwidth", 70, "display.width", 200):
    print(tab4)
```

    ##                                     DE genes in top 500                                                                message
    ## seurat on log1p (right)                              72                                                                       
    ## seurat on counts (wrong)                           None  ValueError: cannot specify integer `bins` when input data contains...
    ## pearson residuals on counts (right)                  52                                                                       
    ## pearson residuals on log1p (wrong)                   26  `flavor='pearson_residuals'` expects raw count data, but non-integ...

`seurat` on counts fails loudly: it takes `expm1` of its input, and counts above about 88 overflow in 32-bit floats. That is the lucky case. The Pearson residual flavor on `log1p` data only warns, then picks HVGs that contain 26 true DE genes instead of 52. If you pass `layer="counts"` you never have to think about what `.X` holds at that moment.

{% capture text-capture %}

``` python
labels = ["seurat\non log1p", "seurat\non counts", "Pearson resid.\non counts", "Pearson resid.\non log1p"]
vals = [v if v is not None else 0 for v in tab4["DE genes in top 500"]]
cols = [OKABE[2], OKABE[7], OKABE[2], OKABE[3]]
fig, ax = plt.subplots(figsize=(7, 3.6))
bars = ax.bar(labels, vals, color=cols)
for b, v, raw_v in zip(bars, vals, tab4["DE genes in top 500"]):
    ax.text(b.get_x() + b.get_width() / 2, v + 1.5, "error" if raw_v is None else str(v), ha="center")
ax.set_ylabel("true DE genes among 500 HVGs")
ax.set_ybound(0, 100)
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-hvg" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 3: true DE genes among the 500 HVGs, for two flavors each given the input it expects (green) and the other one (grey: error, red: silently worse)](:anndata-x-raw-layers/hvg-input.png)

*fig 3: true DE genes among the 500 HVGs, for two flavors each given the input it expects (green) and the other one (grey: error, red: silently worse)*

### A safer pattern

The fix is not a different method; it is being explicit about which matrix each step reads.

#### Steps:

##### 1. Copy the counts into a layer before anything else

##### 2. Normalize and log `.X`, and copy the result into a layer too (if you want `.raw`, set it from a copy)

##### 3. Pick HVGs from the input the flavor expects, and do not subset

##### 4. Scale into its own layer and run the PCA on that layer and the HVGs only

##### 5. Name the matrix in every DE call

``` python
safe = ad.AnnData(counts.copy(), obs=obs.copy(), var=var.copy())
safe.layers["counts"] = safe.X.copy()                                   # 1
sc.pp.normalize_total(safe, target_sum=1e4)                             # 2
sc.pp.log1p(safe)
safe.layers["lognorm"] = safe.X.copy()
sc.experimental.pp.highly_variable_genes(safe, n_top_genes=500, layer="counts")   # 3
safe.layers["scaled"] = safe.X.copy()                                   # 4
sc.pp.scale(safe, max_value=10, layer="scaled")
sc.pp.pca(safe, n_comps=20, layer="scaled", mask_var="highly_variable")
sc.tl.rank_genes_groups(safe, "cell_type", layer="lognorm", use_raw=False)      # 5
where(safe)
```

    ##                         shape   min      max  integers
    ## slot                                                  
    ## X                  800 x 2000  0.00     8.26     False
    ## layers['counts']   800 x 2000  0.00  1752.00      True
    ## layers['lognorm']  800 x 2000  0.00     8.26     False
    ## layers['scaled']   800 x 2000 -7.66    10.00     False

`.X` still holds `log1p` data for all genes, the counts are untouched, and the scaled matrix exists only where the PCA reads it. A cheap guard before any DE call catches the first two mistakes:

``` python
def looks_like_log1p(m):
    m = m.toarray() if sparse.issparse(m) else np.asarray(m)
    return bool(m.min() >= 0 and m.max() < 20 and not np.all(m == np.round(m)))

{"lognorm": looks_like_log1p(safe.layers["lognorm"]), "counts": looks_like_log1p(safe.layers["counts"]),
 "scaled": looks_like_log1p(safe.layers["scaled"])}
```

    ## {'lognorm': True, 'counts': False, 'scaled': False}

``` python
safe_df = sc.get.rank_genes_groups_df(safe, "B").set_index("names")

def row(df, var):
    lfc = df.logfoldchanges[df.index.isin(var.index[var.is_de])]      # fold changes of the true DE genes
    r = np.nan if lfc.isna().any() else round(float(np.corrcoef(lfc, var.loc[lfc.index, "true_lfc"])[0, 1]), 2)
    return {**score(df, var), "NaN LFC": int(df.logfoldchanges.isna().sum()), "cor with truth": r}

summary = pd.DataFrame({"scaled X": row(on_scaled, var), ".raw scaled along with X": row(full_df, var),
                        "lognorm layer, HVGs only": row(hvg_only, var), "safe pattern": row(safe_df, var)}).T
summary = summary.astype({c: int for c in summary.columns[:5]})
st["safe_found"], st["safe_fp"] = int(summary.iloc[3, 2]), int(summary.iloc[3, 3])
st["safe_r"] = float(summary.iloc[3, 5])
summary
```

    ##                           tested  DE testable  DE found  non-DE called  NaN LFC  cor with truth
    ## scaled X                     500           72        70             44      498             NaN
    ## .raw scaled along with X    2000          100        88             76     1989             NaN
    ## lognorm layer, HVGs only     500           72        69             22        0            0.99
    ## safe pattern                2000          100        88             76        0            0.99

The safe pattern tests every gene, finds 88 of the 100 DE genes, and the fold changes of the DE genes correlate 0.99 with the truth ("cor with truth" is computed over the true DE genes that were tested). The scaled `.X` finds as many DE genes as the HVG subset allows, but none of its fold changes can be used, and a `.raw` that was scaled along with `.X` is just as bad while looking like the textbook call.

### Does it hold on real data?

PBMC 3k is the 10x Genomics data set of 2,700 peripheral blood mononuclear cells from one healthy donor, used by the scanpy and Seurat tutorials. `sc.datasets.pbmc3k()` downloads it once (5.9 MB) as an h5ad file. We filter cells and genes with the tutorial's thresholds and then follow the tutorial: `.raw` after `log1p`, HVGs, subset, `regress_out`, `scale`, PCA, neighbours, Leiden clusters.

{% capture text-capture %}

``` python
sc.settings.datasetdir = "data/scanpy_datasets"
pb = sc.datasets.pbmc3k()
pb.var_names_make_unique()
sc.pp.filter_cells(pb, min_genes=200)
sc.pp.filter_genes(pb, min_cells=3)
pb.var["mt"] = pb.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(pb, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
pb = pb[(pb.obs.n_genes_by_counts < 2500) & (pb.obs.pct_counts_mt < 5)].copy()
pb.layers["counts"] = pb.X.copy()
sc.pp.normalize_total(pb, target_sum=1e4)
sc.pp.log1p(pb)
pb.layers["lognorm"] = pb.X.copy()
pb.raw = pb.copy()
pb_all = pb.copy()                                # all genes, for the HVG comparison
sc.pp.highly_variable_genes(pb, flavor="seurat", n_top_genes=2000)
pb = pb[:, pb.var.highly_variable].copy()
sc.pp.regress_out(pb, ["total_counts", "pct_counts_mt"])
sc.pp.scale(pb, max_value=10)
sc.pp.pca(pb, n_comps=50)
sc.pp.neighbors(pb, n_neighbors=10, n_pcs=40)
sc.tl.leiden(pb, resolution=0.8, flavor="igraph", n_iterations=2, directed=False, random_state=0)
sc.tl.umap(pb, random_state=0)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-pbmc-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` python
st["pb_genes"] = int(pb.raw.n_vars)
print(pb)
```

    ## AnnData object with n_obs × n_vars = 2638 × 2000
    ##     obs: 'n_genes', 'n_genes_by_counts', 'total_counts', 'total_counts_mt', 'pct_counts_mt', 'leiden'
    ##     var: 'gene_ids', 'n_cells', 'mt', 'n_cells_by_counts', 'mean_counts', 'pct_dropout_by_counts', 'total_counts', 'highly_variable', 'means', 'dispersions', 'dispersions_norm', 'mean', 'std'
    ##     uns: 'log1p', 'hvg', 'pca', 'neighbors', 'leiden', 'umap'
    ##     obsm: 'X_pca', 'X_umap'
    ##     varm: 'PCs'
    ##     layers: 'counts', 'lognorm'
    ##     obsp: 'distances', 'connectivities'

``` python
where(pb)
```

    ##                           shape   min     max  integers
    ## slot                                                   
    ## X                   2638 x 2000 -10.0   10.00     False
    ## raw.X              2638 x 13714   0.0    7.47     False
    ## layers['counts']    2638 x 2000   0.0  419.00      True
    ## layers['lognorm']   2638 x 2000   0.0    7.47     False

The PBMC matrix is sparse when loaded, but `where()` shows the same picture as in the simulation: counts in the layer, `log1p` in `.raw` for all 13714 genes, scaled values for the 2,000 HVGs in `.X`. To name the clusters, each one gets the canonical marker (from the Seurat tutorial's list) with the highest mean in that cluster relative to the other clusters.

``` python
markers = ["IL7R", "CCR7", "CD14", "LYZ", "MS4A1", "CD8A", "FCGR3A", "MS4A7", "GNLY", "NKG7", "FCER1A", "CST3", "PPBP"]
mk = pd.DataFrame(pb.raw[:, markers].X.toarray(), columns=markers, index=pb.obs_names)
cl_means = mk.groupby(pb.obs.leiden, observed=True).mean()
best = ((cl_means - cl_means.mean()) / cl_means.std()).idxmax(axis=1)
pd.DataFrame({"cells": pb.obs.leiden.value_counts().sort_index(), "top marker": best})
```

    ##         cells top marker
    ## leiden                  
    ## 0        1182       CCR7
    ## 1         341      MS4A1
    ## 2         194      MS4A7
    ## 3         436       CD14
    ## 4         430       GNLY
    ## 5          40     FCER1A
    ## 6          15       PPBP

{% capture text-capture %}

``` python
xy = pb.obsm["X_umap"]
fig, ax = plt.subplots(figsize=(6.5, 5))
for k, c in zip(pb.obs.leiden.cat.categories, OKABE * 2):
    m = (pb.obs.leiden == k).values
    ax.scatter(xy[m, 0], xy[m, 1], s=3, color=c)
    ax.text(*np.median(xy[m], axis=0), f"{k}: {best[k]}", fontsize=9, ha="center",
            bbox=dict(facecolor="white", alpha=0.7, lw=0, pad=1))
ax.set_xlabel("UMAP 1")
ax.set_ylabel("UMAP 2")
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-umap" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 4: PBMC 3k, Leiden clusters on the UMAP, each labelled with its strongest canonical marker](:anndata-x-raw-layers/pbmc-umap.png)

*fig 4: PBMC 3k, Leiden clusters on the UMAP, each labelled with its strongest canonical marker*

At this resolution the T cells form one large cluster and NK cells share one with cytotoxic T cells (fig 4). That is coarse, but all we need here is clear groups, in particular B cells and CD14 monocytes.

#### Fold changes: each cluster against the rest

``` python
sc.tl.rank_genes_groups(pb, "leiden", use_raw=False, key_added="scaled")
sc.tl.rank_genes_groups(pb, "leiden", use_raw=True, key_added="lognorm")
d_sc = sc.get.rank_genes_groups_df(pb, None, key="scaled")
d_ln = sc.get.rank_genes_groups_df(pb, None, key="lognorm")
st["pb_nan_sc"] = float(d_sc.logfoldchanges.isna().mean())
st["pb_nan_ln"] = float(d_ln.logfoldchanges.isna().mean())
st["pb_clipped"] = int((np.abs(pb.X) >= 10).any(axis=0).sum())
print("share of NaN fold changes, scaled X:", round(st["pb_nan_sc"], 3), "  .raw:", round(st["pb_nan_ln"], 3),
      "\nHVGs with a value clipped at -10 or 10:", st["pb_clipped"], "of", pb.n_vars)
```

    ## share of NaN fold changes, scaled X: 0.762   .raw: 0.0 
    ## HVGs with a value clipped at -10 or 10: 1332 of 2000

On real data with `regress_out` and `scale`, 76% of all cluster-versus-rest fold changes on `.X` are NaN, for the reason derived above. Sparse genes are clipped much more often than in the simulation (1332 of the 2,000 HVGs have a clipped value), and clipping is what lets the rest escape the NaN; those escapees are numbers, not fold changes.

#### Fold changes: B cells against CD14 monocytes

With a fixed reference cluster instead of "rest", the two group means are no longer forced to opposite signs, so some fold changes come out as numbers. Are they right?

``` python
b_cl = cl_means["MS4A1"].idxmax()
mono_cl = cl_means["CD14"].idxmax()
kw = dict(groups=[b_cl], reference=mono_cl)
sc.tl.rank_genes_groups(pb, "leiden", use_raw=False, key_added="pair_scaled", **kw)
sc.tl.rank_genes_groups(pb, "leiden", use_raw=True, key_added="pair_lognorm", **kw)
p_sc = sc.get.rank_genes_groups_df(pb, b_cl, key="pair_scaled").set_index("names")
p_ln = sc.get.rank_genes_groups_df(pb, b_cl, key="pair_lognorm").set_index("names").loc[p_sc.index]
ok = p_sc.logfoldchanges.notna()
fin = ok & (p_ln.logfoldchanges.abs() < 10)      # leave out genes absent from one cluster (LFC near +-22)
st["pair_nan"] = int((~ok).sum())
st["pair_absent"] = int((ok & ~fin).sum())
st["pair_r"] = float(np.corrcoef(p_sc.logfoldchanges[fin], p_ln.logfoldchanges[fin])[0, 1])
st["pair_flip"] = int((np.sign(p_sc.logfoldchanges[ok]) != np.sign(p_ln.logfoldchanges[ok])).sum())
print(f"B cells (cluster {b_cl}) vs CD14 monocytes (cluster {mono_cl}), 2,000 HVGs")
```

    ## B cells (cluster 1) vs CD14 monocytes (cluster 3), 2,000 HVGs

``` python
st["pair_ok"] = int(ok.sum())
print("NaN on scaled X:", st["pair_nan"], "\nnot NaN:", int(ok.sum()), "  opposite sign to .raw:", st["pair_flip"],
      "\ncorrelation with .raw, leaving out", st["pair_absent"], "genes absent from one cluster:", round(st["pair_r"], 2))
```

    ## NaN on scaled X: 1068 
    ## not NaN: 932   opposite sign to .raw: 705 
    ## correlation with .raw, leaving out 152 genes absent from one cluster: -0.21

``` python
pd.concat({"scaled X": p_sc.loc[["MS4A1", "CD79A", "LYZ", "S100A9"], ["scores", "logfoldchanges"]],
           ".raw": p_ln.loc[["MS4A1", "CD79A", "LYZ", "S100A9"], ["scores", "logfoldchanges"]]}, axis=1).round(2)
```

    ##          scaled X                      .raw               
    ##            scores logfoldchanges     scores logfoldchanges
    ## names                                                     
    ## MS4A1   34.689999            NaN  35.680000           6.54
    ## CD79A   49.130001            NaN  50.990002           7.89
    ## LYZ    -61.480000            NaN -67.910004          -6.90
    ## S100A9 -69.809998            NaN -76.470001          -8.42

{% capture text-capture %}

``` python
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.scatter(p_ln.logfoldchanges[fin], p_sc.logfoldchanges[fin], s=6, color=OKABE[1], alpha=0.5)
ax.axhline(0, color=OKABE[7], lw=0.5)
ax.axvline(0, color=OKABE[7], lw=0.5)
ax.plot([-6, 6], [-6, 6], color="black", lw=0.8, ls="--")
ax.set_xlabel("logfoldchanges from .raw (log1p)")
ax.set_ylabel("logfoldchanges from scaled X")
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-pair" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 5: PBMC 3k, B cells against CD14 monocytes: fold changes from scaled X against those from .raw, for the HVGs where scaled X gives a number (genes absent from one of the two clusters left out)](:anndata-x-raw-layers/pbmc-pair.png)

*fig 5: PBMC 3k, B cells against CD14 monocytes: fold changes from scaled X against those from .raw, for the HVGs where scaled X gives a number (genes absent from one of the two clusters left out)*

1068 of the 2,000 fold changes are still NaN, including the textbook markers in the table: MS4A1 and CD79A for B cells, LYZ and S100A9 for monocytes. Of the 932 that come out as numbers, 705 point the opposite way to the fold changes from `.raw`, and over the 780 genes detected in both clusters the two sets of fold changes correlate -0.21 (fig 5; the other 152 genes, not detected in one of the two clusters, get about ±22 on `.raw` from the $$10^{-9}$$ in the formula and are left out, a reminder that even the right fold change is meaningless for a gene that is absent from one group). Meanwhile the scores on scaled `.X` have the right sign and almost the right size, so a volcano plot or a ranked list from this call would look normal until someone reads the fold change column.

#### HVGs from the wrong input

The same comparison as in the simulation (minus `seurat` on counts, which fails), with the 13 canonical markers as a stand-in for the truth.

``` python
sets = {}
for name, fun, kw in [("seurat on log1p", sc.pp.highly_variable_genes, dict(flavor="seurat")),
                      ("pearson residuals on counts", sc.experimental.pp.highly_variable_genes, dict(layer="counts")),
                      ("pearson residuals on log1p", sc.experimental.pp.highly_variable_genes, {})]:
    res = fun(pb_all, n_top_genes=2000, inplace=False, **kw)
    sets[name] = set(pb_all.var_names[res.highly_variable.values])
ref = sets["pearson residuals on counts"]
st["pb_mk"] = {k: len(v & set(markers)) for k, v in sets.items()}
st["pb_shared"] = {k: len(v & ref) for k, v in sets.items()}
pd.DataFrame({k: {"markers among HVGs (of 13)": len(v & set(markers)), "shared with pearson on counts": len(v & ref)}
              for k, v in sets.items()}).T
```

    ##                              markers among HVGs (of 13)  shared with pearson on counts
    ## seurat on log1p                                       8                           1291
    ## pearson residuals on counts                          12                           2000
    ## pearson residuals on log1p                           10                            322

The Pearson residual flavor given counts keeps 12 of the 13 markers. Given `log1p` data it keeps 10, and only 322 of its 2,000 genes are the ones it picks from counts, so the same method with the wrong input is mostly a different gene list. Different flavors given their right inputs also disagree (`seurat` on `log1p` shares 1291 genes with Pearson residuals on counts and keeps 8 markers), but that is a choice of method, not an accident of which matrix happened to be in `.X`.

### Conclusion

scanpy's preprocessing functions overwrite `adata.X`, and in current anndata `adata.raw = adata` shares that array instead of copying it, so `.raw` can end up normalized, logged or even scaled without a single warning. Each downstream function assumes one kind of input: `rank_genes_groups` fold changes need `log1p` data (on scaled data they are NaN for nearly every gene tested against the rest, and wrong against a fixed reference), DE on the HVG subset silently skips genes, and count-based HVG flavors given log data pick a different gene set. In the simulation the safe pattern (counts and `log1p` in layers with `.copy()`, HVGs from the input the flavor expects, scaling only for the PCA, and `layer=` named in every DE call) found 88 of 100 DE genes with fold changes that track the truth, and PBMC 3k showed the same failures on real cells. On Monday: run `where()` (or just `adata.raw.X is adata.X`) on your object before the DE step.

| Step or function                      | Expects                 | Where to point it                                           | What goes wrong otherwise                                         |
|---------------------------------------|-------------------------|-------------------------------------------------------------|-------------------------------------------------------------------|
| `normalize_total`, `log1p`            | counts                  | `.X` (overwritten); copy counts to `layers["counts"]` first | counts are gone, and any un-copied layer or `.raw` changes too    |
| `adata.raw = ...`                     | a snapshot              | `adata.raw = adata.copy()`                                  | `.raw` shares `.X` and follows it through in-place steps          |
| HVGs, `seurat` / `cell_ranger`        | `log1p` data            | `.X` after `log1p`                                          | on counts: overflow error                                         |
| HVGs, `seurat_v3` / Pearson residuals | counts                  | `layer="counts"`                                            | on `log1p`: a warning and a different gene set                    |
| `scale`, `regress_out`                | `log1p` data            | a separate layer used only by the PCA                       | `.X` (and a shared `.raw`) become centred                         |
| `rank_genes_groups`                   | `log1p` data, all genes | `layer="lognorm", use_raw=False` (or a copied `.raw`)       | NaN or wrong fold changes; DE genes outside the HVGs never tested |

### References:

-   Wolf FA, Angerer P, Theis FJ. 2018. SCANPY: large-scale single-cell gene expression data analysis. Genome Biology 19:15. <https://doi.org/10.1186/s13059-017-1382-0>
-   Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. 2024. anndata: Access and store annotated data matrices. Journal of Open Source Software 9(101):4371. <https://doi.org/10.21105/joss.04371>
-   anndata issue \#1139, "AnnData raw is a reference when a copy is expected" (2023). <https://github.com/scverse/anndata/issues/1139>
-   Lause J, Berens P, Kobak D. 2021. Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data. Genome Biology 22:258. <https://doi.org/10.1186/s13059-021-02451-7>
-   Satija R, Farrell JA, Gennert D, Schier AF, Regev A. 2015. Spatial reconstruction of single-cell gene expression data. Nature Biotechnology 33:495–502. <https://doi.org/10.1038/nbt.3192>
-   Stuart T, Butler A, Hoffman P, et al. 2019. Comprehensive integration of single-cell data. Cell 177:1888–1902. <https://doi.org/10.1016/j.cell.2019.05.031>
-   Zheng GXY, Terry JM, Belgrader P, et al. 2017. Massively parallel digital transcriptional profiling of single cells. Nature Communications 8:14049. <https://doi.org/10.1038/ncomms14049>
-   Heumos L, Schaar AC, Lance C, et al. 2023. Best practices for single-cell analysis across modalities. Nature Reviews Genetics 24:550–572. <https://doi.org/10.1038/s41576-023-00586-w>
-   Traag VA, Waltman L, van Eck NJ. 2019. From Louvain to Leiden: guaranteeing well-connected communities. Scientific Reports 9:5233. <https://doi.org/10.1038/s41598-019-41695-z>
