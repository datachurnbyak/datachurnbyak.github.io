---
lng_pair: id_feature_selection_biomarker_ml
title: "Feature selection for gene-expression biomarkers: does it make the model better, or just cheaper?"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["machine learning", "feature selection", "biomarkers", "scikit-learn", "TCGA", "python"]
img: ":feature-selection-biomarker-ml/sim-accuracy.png"
date: 2026-12-12 09:00:00 -0600
meta_modify_date: 2026-12-12 09:00:00 -0600
meta_description: "Selecting genes before a classifier: what it does to accuracy, fitting time and the gene list, on a simulation with known truth and TCGA Luminal A vs B, and how selection before CV fakes accuracy."
---

### Introduction

<!-- outline-start -->A gene-expression data set has about 20,000 genes and a few hundred samples. Before training a classifier most of us cut the genes down to a few dozen: the model fits faster, and a short list is something a lab could actually measure in a clinical assay. But does throwing genes away make the classifier better, or only cheaper? And how often is the accuracy we report for the short list real?<!-- outline-end -->

> If I keep 20 genes out of 5,000, how much accuracy do I gain or lose, how much time do I save, and would the same 20 genes come back with different samples?

In an [earlier post](/posts/2026-12-20-overfit-multiomics-signature) we saw that selecting features on all samples and then cross-validating can make random numbers look like a signature. This post is the practical companion: what the common selection methods (filters, wrappers and embedded methods) do to accuracy, compute and the gene list, measured with scikit-learn. We first simulate 200 samples and 5,000 genes where we know which 20 genes matter, then repeat the comparison on TCGA breast tumours, separating Luminal A from Luminal B.

### Background

We have $$n$$ samples, each with a class label $$y_i \in \{0, 1\}$$ and expression values $$x_{ij}$$ for genes $$j = 1, \dots, p$$, with $$p \gg n$$. A feature-selection method returns a subset $$S$$ of the genes, of size $$k = \lvert S \rvert$$, and the classifier is trained on those columns only.

Why not reduce dimensions with PCA instead? A principal component is a weighted sum of every gene, $$t_i = \sum_{j=1}^{p} w_j x_{ij}$$, and the weights $$w_j$$ are almost never exactly zero (see the [PCA post](/posts/2022-02-15-PCA)). A classifier on the first 10 components is a small model, but to score a new patient we still need all $$p$$ genes measured to compute $$t_i$$. For a biomarker the goal is fewer genes to measure, so we need methods that keep some genes and drop the rest. They come in three families.

**Filters** score each gene on its own and keep the top $$k$$. Variance is the simplest and does not look at the labels. The one-way ANOVA F statistic compares the spread of the group means with the spread inside the groups. With $$G$$ groups, $$n_g$$ samples in group $$g$$, group mean $$\bar{x}_{gj}$$ and overall mean $$\bar{x}_j$$:

$$
F_j = \frac{\sum_{g=1}^{G} n_g (\bar{x}_{gj} - \bar{x}_j)^2 / (G - 1)}{\sum_{g=1}^{G} \sum_{i \in g} (x_{ij} - \bar{x}_{gj})^2 / (n - G)} .
$$

For two groups $$F_j = t_j^2$$, the square of the pooled-variance t statistic, so ranking by F is ranking by $$\lvert t \rvert$$. Mutual information, $$I(x_j; y) = \sum_{y} \int p(x_j, y) \log \frac{p(x_j, y)}{p(x_j)\, p(y)} \, dx_j$$, measures any kind of dependence, not only a shift in the mean, but it has to be estimated (scikit-learn uses nearest neighbours) and is noisier with a few hundred samples.

**Wrappers** use the classifier itself to judge subsets. Recursive feature elimination (RFE) fits the model on all candidate genes, drops the genes with the smallest weights $$\lvert \beta_j \rvert$$, refits on the rest, and repeats until $$k$$ genes remain.

**Embedded** methods select while fitting. The L1 (lasso) penalised logistic regression minimises

$$
-\sum_{i=1}^{n} \left[ y_i \log \pi_i + (1 - y_i) \log (1 - \pi_i) \right] + \lambda \sum_{j=1}^{p} \lvert \beta_j \rvert, \qquad \pi_i = \frac{1}{1 + e^{-(\beta_0 + x_i^T \beta)}},
$$

and the absolute-value penalty sets most $$\beta_j$$ to exactly zero; the genes with non-zero weight are the selection. Elastic net adds an L2 term $$\lambda_2 \sum_j \beta_j^2$$, which keeps groups of correlated genes together instead of picking one of them. A random forest ranks genes by importance, the total decrease in Gini impurity from all splits on gene $$j$$, averaged over trees; keeping the top $$k$$ by importance is another embedded filter. The usual L2 (ridge) logistic regression uses $$\lambda \sum_j \beta_j^2$$, which shrinks every weight but sets none to zero, so it does not select anything.

#### Intuitive explanation of the three families

A filter asks each gene alone "do you differ between the groups?". It is fast, but ten genes from the same pathway all answer yes, and the top of the list fills up with near copies of one signal. A wrapper asks "does the model still work without you?", which handles redundancy but costs many model fits. An embedded method lets the model's own fitting decide: the lasso keeps one or two genes of a correlated group because the rest add nothing once those are in.

#### What selection should save: compute

The cost of fitting grows with $$p$$ in different ways. Each gradient step of logistic regression computes $$X\beta$$ and $$X^T(\pi - y)$$, about $$n \times p$$ multiplications per iteration. A random forest looks at $$m = \sqrt{p}$$ random genes at each split, so its cost grows with $$\sqrt{p}$$, and most of those genes are noise. k-nearest neighbours (kNN) does no fitting at all, but predicting a new sample means computing its distance to every training sample over all $$p$$ genes.

kNN has a second problem. Take $$s$$ informative genes that differ between classes by $$\delta$$ and $$p - s$$ noise genes, all with within-class variance $$\sigma^2$$. The expected squared distance between two samples of the same class and of different classes is

$$
E\left[d^2_{\text{same}}\right] = 2 p \sigma^2, \qquad
E\left[d^2_{\text{different}}\right] = 2 p \sigma^2 + s \delta^2, \qquad
\frac{E\left[d^2_{\text{different}}\right]}{E\left[d^2_{\text{same}}\right]} = 1 + \frac{s \delta^2}{2 p \sigma^2} .
$$

#### Intuitive explanation of why kNN drowns

Every noise gene adds the same amount to every distance, so the class difference becomes a smaller and smaller part of the total. If every gene is informative the ratio is $$1 + \delta^2 / (2\sigma^2)$$ whatever $$p$$ is; with 20 informative genes out of 5,000 it is barely above 1, and the "nearest" neighbours are nearest by chance. Logistic regression and random forests can learn to give the noise genes little weight; kNN treats every gene the same. So selection should matter most for kNN.

### Simulating data where we know the answer

200 samples, 100 per class, and 5,000 genes. The first 20 genes carry the signal, in 4 blocks of 5. Each block has a shared factor (think of a pathway) that is shifted up or down in class 1, and its 5 genes follow that factor with a correlation of about 0.5 inside a class. The other 4,980 genes are independent noise.

``` python
import numpy as np
import pandas as pd
pd.set_option("display.width", 120)
pd.set_option("display.max_columns", 12)

def simulate(n=200, p=5000, n_blocks=4, block_size=5, shift=1.0, rho=0.5, seed=2026):
    """n samples x p genes; the first n_blocks * block_size genes carry the signal."""
    rng = np.random.default_rng(seed)
    y = np.repeat([0, 1], n // 2)
    X = rng.normal(size=(n, p))                              # noise genes: independent N(0, 1)
    for b in range(n_blocks):
        sign = 1 if b % 2 == 0 else -1                       # blocks 1 and 3 go up in class 1, 2 and 4 down
        z = rng.normal(size=n) + sign * shift * (y - 0.5)    # the block's shared factor
        cols = slice(b * block_size, (b + 1) * block_size)
        X[:, cols] = np.sqrt(rho) * z[:, None] + np.sqrt(1 - rho) * rng.normal(size=(n, block_size))
    return X, y, np.arange(n_blocks * block_size)

X, y, true_genes = simulate()
print(X.shape, np.bincount(y))
```

    ## (200, 5000) [100 100]

``` python
np.round(X[:4, [0, 1, 5, 6, 20, 21]], 2)
```

    ## array([[-0.82, -0.18,  1.41,  1.39, -0.48,  0.66],
    ##        [-0.71, -1.08,  0.64, -0.12, -0.74, -1.02],
    ##        [-0.76, -2.33,  2.64,  2.82,  0.06,  0.19],
    ##        [ 0.08,  0.24, -0.39,  0.18, -1.95,  0.28]])

How strong is the signal? The standardised difference between the class means (Cohen's d) for the first 10 genes, the largest one among the 4,980 noise genes, and the correlations inside block 1 within class 0:

``` python
d = (X[y == 1].mean(0) - X[y == 0].mean(0)) / X.std(0)
print("d, genes 1-10:   ", np.round(d[:10], 2))
```

    ## d, genes 1-10:    [ 0.83  0.72  0.88  1.05  0.84 -0.69 -0.71 -0.77 -0.59 -0.56]

``` python
print("largest |d| among noise genes:", round(float(np.abs(d[20:]).max()), 2))
```

    ## largest |d| among noise genes: 0.53

``` python
np.round(np.corrcoef(X[y == 0][:, :5], rowvar=False), 2)
```

    ## array([[1.  , 0.46, 0.48, 0.43, 0.46],
    ##        [0.46, 1.  , 0.65, 0.51, 0.52],
    ##        [0.48, 0.65, 1.  , 0.59, 0.59],
    ##        [0.43, 0.51, 0.59, 1.  , 0.55],
    ##        [0.46, 0.52, 0.59, 0.55, 1.  ]])

Each informative gene shifts by about 0.7 standard deviations on average, a moderate effect for a marker gene, and the best of the noise genes reaches 0.53 by chance. A filter should find most of the 20, but not with a big margin.

### Does selection make the model better? Accuracy and compute on the simulation

The three classifiers are an L2 logistic regression, a random forest of 500 trees and kNN with 15 neighbours, with the genes standardised for the two that need it. Each runs on all 5,000 genes and on the top $$k$$ genes by F, for $$k$$ from 10 to 1,000. The selection is the first step of a scikit-learn `Pipeline`, so in each cross-validation fold it sees only that fold's training samples (we come back to why in the next section). The helper below runs 5-fold cross-validation repeated 3 times and records, for every fold, the balanced accuracy (the mean of the accuracy in each class), the AUC, the time to fit and to predict, the size of the fitted model, and which genes were selected. Everything runs on one core (`n_jobs=1`) on an Apple M2 Max laptop; the seconds will differ on your machine, the ratios between them should not.

{% capture text-capture %}

``` python
import pickle
import time
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import balanced_accuracy_score, roc_auc_score

MODELS = {
    "logistic": lambda: LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced"),
    "random forest": lambda: RandomForestClassifier(n_estimators=500, n_jobs=1, random_state=1,
                                                    class_weight="balanced"),
    "kNN": lambda: KNeighborsClassifier(n_neighbors=15),
}

def make_pipe(model, k="all"):
    """optional top-k F filter -> standardise (not needed for the forest) -> classifier"""
    steps = [] if k == "all" else [("select", SelectKBest(f_classif, k=k))]
    if model != "random forest":
        steps.append(("scale", StandardScaler()))
    steps.append(("model", MODELS[model]()))
    return Pipeline(steps)

def selected_genes(pipe, p):
    """column indices of the genes the fitted pipeline uses"""
    idx = np.arange(p)
    for _, step in pipe.steps:
        if hasattr(step, "get_support"):
            idx = idx[step.get_support()]
    model = pipe.steps[-1][1]
    if getattr(model, "penalty", None) == "l1":
        idx = idx[model.coef_.ravel() != 0]
    return idx

def evaluate(make, X, y, cv, true=None):
    """cross-validate a pipeline; one row per fold"""
    rows = []
    for fold, (tr, te) in enumerate(cv.split(X, y)):
        pipe = make()
        t0 = time.perf_counter(); pipe.fit(X[tr], y[tr]); fit_s = time.perf_counter() - t0
        t0 = time.perf_counter(); prob = pipe.predict_proba(X[te])[:, 1]; pred_s = time.perf_counter() - t0
        sel = selected_genes(pipe, X.shape[1])
        rows.append({"fold": fold, "bal_acc": balanced_accuracy_score(y[te], pipe.predict(X[te])),
                     "auc": roc_auc_score(y[te], prob), "fit_s": fit_s, "predict_s": pred_s,
                     "genes": len(sel), "model_kb": len(pickle.dumps(pipe.steps[-1][1])) / 1024,
                     "true_found": np.nan if true is None else len(np.intersect1d(sel, true)),
                     "sel": sel})
    return pd.DataFrame(rows)

def mean_jaccard(sets):
    """average Jaccard index |A and B| / |A or B| over all pairs of gene sets"""
    sets = [set(s) for s in sets]
    return np.mean([len(a & b) / len(a | b) for i, a in enumerate(sets) for b in sets[i + 1:]])

def cached(path, compute):
    """run compute() once and keep the result on disk; later knits read the file"""
    if os.path.exists(path):
        with open(path, "rb") as fh:
            return pickle.load(fh)
    out = compute()
    with open(path, "wb") as fh:
        pickle.dump(out, fh)
    return out
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-toolkit" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` python
from sklearn.model_selection import RepeatedStratifiedKFold
cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=1)
ks = ["all", 10, 20, 50, 100, 500, 1000]

def run_sim():
    return pd.concat([evaluate(lambda: make_pipe(m, k), X, y, cv, true_genes).assign(model=m, k=str(k))
                      for m in MODELS for k in ks], ignore_index=True)

sim_res = cached("data/feature-selection-biomarker-ml_sim.pkl", run_sim)
sim_sum = sim_res.groupby(["model", "k"], sort=False)[["bal_acc", "auc", "fit_s", "predict_s", "model_kb",
                                                        "true_found"]].mean()
sim_sum.unstack("model")["bal_acc"][["logistic", "random forest", "kNN"]].loc[[str(k) for k in ks]].round(3)
```

    ## model  logistic  random forest    kNN
    ## k                                    
    ## all       0.650          0.762  0.513
    ## 10        0.830          0.822  0.822
    ## 20        0.842          0.840  0.842
    ## 50        0.778          0.842  0.808
    ## 100       0.740          0.845  0.798
    ## 500       0.693          0.813  0.660
    ## 1000      0.665          0.807  0.642

Balanced accuracy goes up with selection for all three models. kNN gains most, from 0.51 on all genes (a coin flip) to 0.84 on the top 20, as the distance argument predicted. Logistic regression goes from 0.65 to 0.84, and the random forest, which picks its own genes at every split, gains least, from 0.76 to 0.84. Fig 1 shows the whole curve: logistic regression and kNN peak near the true number of genes and fall back as $$k$$ grows and noise genes come back in, while the forest stays flat from 20 to 100 genes.

{% capture text-capture %}

``` python
kx = [10, 20, 50, 100, 500, 1000]
fig, ax = plt.subplots(figsize=(7, 4.2))
for c, m in zip([OKABE[1], OKABE[2], OKABE[3]], ["logistic", "random forest", "kNN"]):
    ax.plot(kx, [g(m, k, "bal_acc") for k in kx], "o-", color=c, label=m)
    ax.axhline(g(m, "all", "bal_acc"), color=c, ls="--", lw=1)
ax.axvline(20, color=OKABE[7], lw=0.8, ls=":")
ax.text(21, 0.47, "20 true genes", color=OKABE[7], fontsize=8)
ax.set_xscale("log")
ax.set_xlabel("genes kept (top k by F, selected inside each fold)")
ax.set_ylabel("cross-validated balanced accuracy")
_ = ax.set_ylim(0.45, 1.0)
ax.legend(frameon=False, title="dashed: all 5,000 genes", title_fontsize=8, fontsize=9)
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-sim-accuracy" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 1: simulation, balanced accuracy against the number of genes kept (5-fold CV repeated 3 times); dashed lines are the same model on all 5,000 genes](:feature-selection-biomarker-ml/sim-accuracy.png)

*fig 1: simulation, balanced accuracy against the number of genes kept (5-fold CV repeated 3 times); dashed lines are the same model on all 5,000 genes*

The logistic result is the surprise, because a penalised regression is supposed to cope with many genes. Was the penalty just badly chosen? `LogisticRegressionCV` tunes $$C = 1/\lambda$$ by an inner cross-validation, so we can check:

``` python
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.linear_model import LogisticRegressionCV
tuned = Pipeline([("scale", StandardScaler()),
                  ("model", LogisticRegressionCV(Cs=np.logspace(-4, 2, 13), cv=5, max_iter=5000,
                                                 scoring="balanced_accuracy"))])
outer = StratifiedKFold(5, shuffle=True, random_state=1)
st["lr_tuned"] = cached("data/feature-selection-biomarker-ml_sim_tuned.pkl",
                        lambda: float(cross_val_score(tuned, X, y, cv=outer, scoring="balanced_accuracy").mean()))
round(st["lr_tuned"], 3)
```

    ## 0.68

Tuned, it reaches 0.68 on all genes, so the penalty was not the problem. A ridge penalty shrinks every weight but drops none, and the small weights of 4,980 noise genes add up to a lot of noise. When the signal sits in a few genes, a filter helps even a penalised model; whether real expression data look like that is a question for the TCGA section.

The kNN result follows the formula from the Background. We can compute the ratio of mean squared distances between and within classes directly:

``` python
from scipy.spatial.distance import pdist, squareform
def distance_ratio(cols):
    D = squareform(pdist(X[:, cols], "sqeuclidean"))
    same = y[:, None] == y[None, :]
    off_diag = ~np.eye(len(y), dtype=bool)
    return D[~same].mean() / D[same & off_diag].mean()

delta2 = 1.0 ** 2 * 0.5          # squared class difference per true gene: shift^2 * rho; within-class variance is 1
rows = {}
for name, cols in {"20 true genes": true_genes, "20 true + 80 noise": np.arange(100),
                   "20 true + 980 noise": np.arange(1000), "all 5,000 genes": np.arange(X.shape[1])}.items():
    rows[name] = {"genes": len(cols), "observed": distance_ratio(cols), "formula": 1 + 20 * delta2 / (2 * len(cols))}
pd.DataFrame(rows).T.round(4)
```

    ##                       genes  observed  formula
    ## 20 true genes          20.0    1.3188    1.250
    ## 20 true + 80 noise    100.0    1.0606    1.050
    ## 20 true + 980 noise  1000.0    1.0059    1.005
    ## all 5,000 genes      5000.0    1.0012    1.001

On the 20 true genes, samples of different classes are 32% further apart (in squared distance) than samples of the same class, close to the 25% the formula predicts. Add the 4,980 noise genes and the difference shrinks to 0.12%. kNN's 15 nearest neighbours are then nearest mostly by chance.

#### What selection saves

Fit time, predict time and size of the fitted model (pickled), per fold; LR is the logistic regression and RF the random forest:

``` python
def col(m, c, scale=1): return [scale * g(m, k, c) for k in ks]
pd.DataFrame({"LR fit ms": col("logistic", "fit_s", 1000), "RF fit ms": col("random forest", "fit_s", 1000),
              "kNN predict ms": col("kNN", "predict_s", 1000), "LR model kB": col("logistic", "model_kb"),
              "RF model kB": col("random forest", "model_kb"), "kNN model kB": col("kNN", "model_kb")},
             index=pd.Index(ks, name="genes kept")).round(1)
```

    ##             LR fit ms  RF fit ms  kNN predict ms  LR model kB  RF model kB  kNN model kB
    ## genes kept                                                                              
    ## all               8.5     1247.6            10.8         39.8       1334.0        6251.9
    ## 10                6.7      250.0             1.0          0.8       1678.4          17.4
    ## 20                6.8      253.6             1.4          0.9       1579.0          26.9
    ## 50                6.8      286.2             1.4          1.1       1445.2          64.4
    ## 100               6.8      328.7             1.4          1.5       1413.5         126.9
    ## 500               7.5      522.4             1.6          4.6       1375.3         626.9
    ## 1000              8.3      658.8             1.9          8.5       1360.5        1251.9

Going from 5,000 to 20 genes made the random forest fit 4.9 times faster (1248 ms to 254 ms, the F test on all genes included). The logistic fit hardly changed, 8.5 ms against 6.8 ms: on 160 samples the solver needs a few milliseconds either way, and the F test costs about as much as it saves. kNN has nothing to fit; its cost is at prediction, which was 7.8 times faster, and its stored model (the training samples themselves) shrank from 6,252 kB to 27 kB. The forest is about the same size either way (a little larger with fewer genes), because it stores split points, not data. Fig 2 shows how the times scale with $$k$$; the TCGA section shows what this means at 17,000 genes.

{% capture text-capture %}

``` python
fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
for c, m in zip([OKABE[1], OKABE[2], OKABE[3]], ["logistic", "random forest", "kNN"]):
    for ax, col in zip(axes, ["fit_s", "predict_s"]):
        ax.plot(kx, [1000 * g(m, k, col) for k in kx], "o-", color=c, label=m)
        ax.axhline(1000 * g(m, "all", col), color=c, ls="--", lw=1)
for ax, lab in zip(axes, ["fit time per fold (ms)", "predict time per fold (ms)"]):
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("genes kept (top k by F)")
    ax.set_ylabel(lab)
axes[0].legend(frameon=False, fontsize=8, title="dashed: all 5,000 genes", title_fontsize=8)
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-sim-compute" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 2: simulation, time to fit (left, including the F filter) and to predict (right) against genes kept, log scales; dashed lines are all 5,000 genes](:feature-selection-biomarker-ml/sim-compute.png)

*fig 2: simulation, time to fit (left, including the F filter) and to predict (right) against genes kept, log scales; dashed lines are all 5,000 genes*

#### Did the filter find the right genes?

The number of the 20 true genes among the selected ones, averaged over the 15 folds (the selection step is the same for all three models):

``` python
rec = sim_sum.loc["logistic", "true_found"].loc[[str(k) for k in ks[1:]]]
pd.DataFrame({"genes kept": ks[1:], "true genes found (of 20)": rec.round(1).values,
              "noise genes kept": (np.array(ks[1:]) - rec.values).round(1)}).set_index("genes kept")
```

    ##             true genes found (of 20)  noise genes kept
    ## genes kept                                            
    ## 10                              10.0               0.0
    ## 20                              18.2               1.8
    ## 50                              19.8              30.2
    ## 100                             19.9              80.1
    ## 500                             20.0             480.0
    ## 1000                            20.0             980.0

With $$k = 20$$ the filter finds 18.2 of the 20 true genes on average, and by $$k = 50$$ it has 19.8. With $$k = 10$$ every gene kept is a true one, but it can only be half of them. This is the friendly case: independent noise and 20 genes of similar strength. On real data the signal is spread over many correlated genes, and we will see what that does to the list.

### The common mistake: choosing the genes before cross-validation

The pipeline above re-selects the genes inside each fold. The common shortcut is to rank the genes once on all samples, keep the top $$k$$, and then cross-validate the classifier on those columns. To see what that does we shuffle the labels, so that no gene has anything to do with the class and the true accuracy of any classifier is 0.5, and run both versions 20 times for several values of $$k$$.

``` python
def leaky_and_honest(X, y_perm, k, cv):
    keep = SelectKBest(f_classif, k=k).fit(X, y_perm).get_support()      # uses every sample, test folds too
    leaky = cross_val_score(make_pipe("logistic"), X[:, keep], y_perm, cv=cv, scoring="balanced_accuracy")
    honest = cross_val_score(make_pipe("logistic", k), X, y_perm, cv=cv, scoring="balanced_accuracy")
    return leaky.mean(), honest.mean()

def run_leak_sim():
    rows = []
    for s in range(20):
        y_perm = np.random.default_rng(s).permutation(y)
        cv5 = StratifiedKFold(5, shuffle=True, random_state=s)
        for k in [10, 20, 50, 100, 500]:
            rows.append((s, k, *leaky_and_honest(X, y_perm, k, cv5)))
    return pd.DataFrame(rows, columns=["shuffle", "k", "leaky", "honest"])

leak_sim = cached("data/feature-selection-biomarker-ml_leak_sim.pkl", run_leak_sim)
leak_sim.groupby("k")[["leaky", "honest"]].mean().round(3)
```

    ##      leaky  honest
    ## k                 
    ## 10   0.755   0.520
    ## 20   0.804   0.512
    ## 50   0.870   0.515
    ## 100  0.927   0.517
    ## 500  0.994   0.522

With labels that mean nothing, selecting 20 genes on all samples gives a cross-validated balanced accuracy of 0.80, 100 genes give 0.93, and 500 genes give 0.99. The pipeline that selects inside the folds stays between 0.51 and 0.52, as it should. Fig 3 shows every shuffle. The leak grows with $$k$$ here because the logistic regression on the selected genes can combine more chance differences, each of which was chosen because it separates the held-out samples too. The [overfitting post](/posts/2026-12-20-overfit-multiomics-signature) goes through this leak, and the permutation test that catches it, in more detail.

{% capture text-capture %}

``` python
fig, ax = plt.subplots(figsize=(7, 4))
ks_leak = sorted(leak_sim.k.unique())
pos = np.arange(len(ks_leak))
jit = np.random.default_rng(0).uniform(-0.12, 0.12, 20)
for i, k in enumerate(ks_leak):
    sub = leak_sim[leak_sim.k == k]
    ax.scatter(pos[i] - 0.18 + jit, sub.leaky, s=12, color=OKABE[3], alpha=0.7,
               label="selected on all samples, then CV" if i == 0 else None)
    ax.scatter(pos[i] + 0.18 + jit, sub.honest, s=12, color=OKABE[1], alpha=0.7,
               label="selected inside each fold (Pipeline)" if i == 0 else None)
ax.axhline(0.5, color=OKABE[7], ls="--", lw=1)
ax.set_xticks(pos, [str(k) for k in ks_leak])
ax.set_xlabel("genes kept (top k by F)")
ax.set_ylabel("balanced accuracy, shuffled labels")
_ = ax.set_ylim(0.3, 1.02)
ax.legend(frameon=False, fontsize=9, loc="upper left")
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-leak" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 3: simulation with shuffled labels (truth: 0.5), 20 shuffles per k; orange, genes ranked on all samples before 5-fold CV; blue, ranking repeated inside each training fold](:feature-selection-biomarker-ml/leak-sim.png)

*fig 3: simulation with shuffled labels (truth: 0.5), 20 shuffles per k; orange, genes ranked on all samples before 5-fold CV; blue, ranking repeated inside each training fold*

#### The F statistic by hand

What does the filter compute? For the gene that ranks first on one shuffled label vector, the F statistic from the formula in the Background, then scikit-learn's `f_classif`, then the squared t statistic from scipy:

``` python
from scipy import stats
y_perm = np.random.default_rng(0).permutation(y)
F_sk, p_sk = f_classif(X, y_perm)
j = int(np.argmax(F_sk))
x = X[:, j]
n, G = len(x), 2
groups = [x[y_perm == c] for c in (0, 1)]
between = sum(len(xg) * (xg.mean() - x.mean()) ** 2 for xg in groups) / (G - 1)
within = sum(((xg - xg.mean()) ** 2).sum() for xg in groups) / (n - G)
t = stats.ttest_ind(groups[1], groups[0]).statistic
print(f"gene {j}: by hand F = {between / within:.4f}, f_classif F = {F_sk[j]:.4f}, t^2 = {t ** 2:.4f}, p = {p_sk[j]:.2g}")
```

    ## gene 778: by hand F = 16.8559, f_classif F = 16.8559, t^2 = 16.8559, p = 5.9e-05

The same computation for all 5,000 genes at once, compared with `f_classif`:

``` python
means = np.array([X[y_perm == c].mean(0) for c in (0, 1)])
counts = np.bincount(y_perm)
between_all = (counts[:, None] * (means - X.mean(0)) ** 2).sum(0) / (G - 1)
within_all = sum(((X[y_perm == c] - means[c]) ** 2).sum(0) for c in (0, 1)) / (n - G)
np.allclose(between_all / within_all, F_sk)
```

    ## True

The best of 5,000 noise genes has F = 16.9 and a p-value of 5.9e-05, which would look convincing on its own. After a Bonferroni correction for 5,000 tests it is 0.29. A filter always returns $$k$$ genes; it never says that none of them are real.

### A better approach

#### Steps:

##### 1. Put the selector inside a Pipeline

Anything that looks at the labels (a filter, the lasso, RFE, tuning) has to be part of the object that `cross_val_score` refits in every fold. In scikit-learn that is a `Pipeline`:

``` python
pipe = make_pipe("logistic", 20)
print(pipe)
```

    ## Pipeline(steps=[('select', SelectKBest(k=20)), ('scale', StandardScaler()),
    ##                 ('model',
    ##                  LogisticRegression(class_weight='balanced', max_iter=5000))])

``` python
cross_val_score(pipe, X, y, cv=StratifiedKFold(5, shuffle=True, random_state=1), scoring="balanced_accuracy").round(3)
```

    ## array([0.85 , 0.8  , 0.875, 0.825, 0.875])

Unsupervised steps that ignore the labels, like removing genes with low expression or low variance, can be done once beforehand without leaking class information.

##### 2. Choose k with nested cross-validation

The number of genes is a tuning parameter. Picking the $$k$$ with the best cross-validated accuracy from fig 1 and reporting that accuracy is a smaller version of the same leak, so the choice goes in an inner loop: `GridSearchCV` picks $$k$$ on the training part of each outer fold, and the outer fold scores the result.

``` python
from sklearn.model_selection import GridSearchCV, cross_validate
inner = StratifiedKFold(5, shuffle=True, random_state=2)
search = GridSearchCV(make_pipe("logistic", 20), {"select__k": [10, 20, 50, 100, 500, 1000]},
                      cv=inner, scoring="balanced_accuracy")
nested = cached("data/feature-selection-biomarker-ml_nested.pkl",
                lambda: cross_validate(search, X, y, cv=outer, scoring="balanced_accuracy", return_estimator=True))
pd.DataFrame({"chosen k": [est.best_params_["select__k"] for est in nested["estimator"]],
              "inner CV score": [est.best_score_ for est in nested["estimator"]],
              "outer fold score": nested["test_score"]}).round(3)
```

    ##    chosen k  inner CV score  outer fold score
    ## 0        20           0.812             0.850
    ## 1        10           0.844             0.750
    ## 2        20           0.844             0.875
    ## 3        20           0.850             0.825
    ## 4        20           0.862             0.875

The outer folds average 0.83; this is the number to report for "logistic regression with the number of genes chosen by CV". The inner scores of the winning $$k$$ average 0.84, about the same here; with weaker signal or more candidate values of $$k$$ the best inner score drifts up, because it is the best of several tries.

##### 3. Check how stable the gene list is

A biomarker is a gene list, so the list should not change much when the samples change. The Jaccard index of two lists $$A$$ and $$B$$ is $$\lvert A \cap B \rvert / \lvert A \cup B \rvert$$: 1 for identical lists, 0 for disjoint ones. Averaged over all pairs of the 15 training folds from the simulation:

``` python
stab = {k: mean_jaccard(sim_res.query("model == 'logistic' and k == @k").sel) for k in ["10", "20", "50", "100"]}
pd.Series(stab, name="mean Jaccard across folds").round(2)
```

    ## 10     0.67
    ## 20     0.79
    ## 50     0.40
    ## 100    0.30
    ## Name: mean Jaccard across folds, dtype: float64

With $$k = 20$$ the lists agree with a Jaccard index of 0.79: 16 genes were chosen in all 15 folds, all of them true genes, and 35 different genes were chosen at least once. With $$k = 10$$ the index is lower although every gene kept is a true one: ten of twenty equally good genes are picked almost at random. With $$k$$ of 50 or more the lists are mostly noise genes, which change from fold to fold. A low Jaccard index does not have to mean the genes are wrong, only that they are interchangeable; that distinction matters on real data.

##### 4. Refit once on all samples for the final list

Cross-validation estimates how well the *procedure* works; it does not produce one gene list. The list we report comes from running the whole procedure, including the choice of $$k$$, once on all samples:

``` python
final = search.fit(X, y)
genes_final = selected_genes(final.best_estimator_, X.shape[1])
print("chosen k:", final.best_params_["select__k"], " true genes in the list:", len(np.intersect1d(genes_final, true_genes)))
```

    ## chosen k: 10  true genes in the list: 10

``` python
genes_final[:25]
```

    ## array([ 0,  1,  2,  3,  4,  7, 13, 15, 16, 19])

On all 200 samples the search chose $$k$$ = 10, and 10 of those genes are true ones. The accuracy to quote with this list is the nested CV estimate from step 2, not a score computed on the samples that chose it.

### Does it hold on real data? Luminal A vs Luminal B in TCGA breast cancer

Luminal A and Luminal B tumours are both oestrogen-receptor positive; Luminal B grows faster and has a worse prognosis, and telling them apart is the kind of task a gene panel is built for. The expression data are the TCGA breast cancer RNA-seq (RSEM) values from cBioPortal's `brca_tcga` study, 1,100 samples by 20,531 genes. The subtype labels are the PAM50 calls in the TCGA PanCanAtlas clinical table (study `brca_tcga_pan_can_atlas_2018`, column `SUBTYPE`), from the cBioPortal datahub on GitHub. We keep primary tumours (sample barcodes ending in `-01`), match them to the labels by the 12-character patient barcode, log2-transform, and drop genes with a mean log2 expression below 1. That last filter ignores the labels, so it can be done once on all samples.

{% capture text-capture %}

``` python
import urllib.request
DATAHUB = "https://media.githubusercontent.com/media/cBioPortal/datahub/"
f_expr = "data/brca_tcga_data_mrna_seq_v2_rsem.txt"
if not os.path.exists(f_expr):
    urllib.request.urlretrieve(DATAHUB + "2277f47493eb9936ab1184912508d07c2118086a/public/brca_tcga/"
                               "data_mrna_seq_v2_rsem.txt", f_expr)
f_lab = "data/feature-selection-biomarker-ml_pam50.tsv"
if not os.path.exists(f_lab):
    pd.read_csv(DATAHUB + "5825baf55337d6fbdca092065b056d5acc625a11/public/brca_tcga_pan_can_atlas_2018/"
                "data_clinical_patient.txt", sep="\t", comment="#",
                usecols=["PATIENT_ID", "SUBTYPE"]).to_csv(f_lab, sep="\t", index=False)

labels = pd.read_csv(f_lab, sep="\t").set_index("PATIENT_ID").SUBTYPE
rsem = pd.read_csv(f_expr, sep="\t").dropna(subset=["Entrez_Gene_Id"]).drop_duplicates("Entrez_Gene_Id")
rsem["Entrez_Gene_Id"] = rsem.Entrez_Gene_Id.astype(int)
symbol = rsem.set_index("Entrez_Gene_Id").Hugo_Symbol
keep = [s for s in rsem.columns[2:] if s[13:15] == "01" and labels.get(s[:12]) in ("BRCA_LumA", "BRCA_LumB")]
expr = np.log2(rsem.set_index("Entrez_Gene_Id")[keep] + 1)
expr = expr[expr.notna().all(axis=1) & (expr.mean(axis=1) >= 1)]
Xr = expr.T.values                                     # samples x genes
yr = np.array([labels[s[:12]] == "BRCA_LumB" for s in keep]).astype(int)
gene_ids = expr.index.values
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-real-load" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` python
print(Xr.shape, " Luminal A:", (yr == 0).sum(), " Luminal B:", (yr == 1).sum())
```

    ## (696, 16960)  Luminal A: 499  Luminal B: 197

``` python
show = {"ESR1": 2099, "PGR": 5241, "BCL2": 596, "MKI67": 4288, "CCNB1": 891, "AURKA": 6790}   # symbol: Entrez ID
cols = [list(gene_ids).index(e) for e in show.values()]
pd.DataFrame([Xr[yr == c][:, cols].mean(0) for c in (0, 1)], index=["Luminal A mean", "Luminal B mean"],
             columns=list(show)).round(2)
```

    ##                  ESR1    PGR   BCL2  MKI67  CCNB1  AURKA
    ## Luminal A mean  13.33  10.91  11.00   9.99   9.32   7.92
    ## Luminal B mean  13.56   9.33  10.42  11.34  10.43   9.48

That leaves 696 tumours (499 Luminal A, 197 Luminal B) and 16,960 genes. The classes are unbalanced, which is why we score balanced accuracy and weight the classes in the logistic regression and the forest.

For the biology check later we need the 50 PAM50 genes. They ship with the genefu R package (Gendoo et al. 2016) as an R data file, so this one chunk is R; Python reads the table through reticulate as `r.pam50_genes`. Matching is by Entrez ID, because the RSEM file uses older symbols for a few of them.

``` r
f <- "data/feature-selection-biomarker-ml_genefu_pam50.rda"
if (!file.exists(f)) download.file(paste0("https://raw.githubusercontent.com/bhklab/genefu/",
  "76fc3ca34eee4b55a01219d37da95b7faddaf28f/data/pam50.rda"), f, mode = "wb")
load(f)
pam50_genes <- pam50$centroids.map[, c("probe", "EntrezGene.ID")]
dim(pam50_genes)
```

    ## [1] 50  2

``` r
head(pam50_genes$probe, 12)
```

    ##  [1] "ACTR3B" "ANLN"   "BAG1"   "BCL2"   "BIRC5"  "BLVRA"  "CCNB1"  "CCNE1" 
    ##  [9] "CDC20"  "CDC6"   "CDCA1"  "CDH3"

#### Five ways to choose the genes

Each method below is one `Pipeline`, cross-validated with the same 5 folds:

- **all genes**: L2 logistic regression, random forest and kNN on all 16,960 genes;
- **F filter**: the top 50 genes by F, then each of the three models (50, to match the size of PAM50);
- **L1 logistic**: the lasso, with its penalty tuned by an inner 3-fold CV (`LogisticRegressionCV`); the genes with non-zero weights are the list;
- **RF importance**: a 500-tree forest on all genes, keep its 50 most important genes, then L2 logistic regression;
- **RFE**: the top 1,000 genes by F first, to keep each refit small, then RFE with logistic regression removing 100 genes per round (`step=0.1` is 10% of the starting number) down to 50, then L2 logistic regression.

{% capture text-capture %}

``` python
from sklearn.feature_selection import SelectFromModel, RFE
LR = MODELS["logistic"]
RF = MODELS["random forest"]
real_methods = {
    ("all genes", "logistic"): lambda: make_pipe("logistic"),
    ("all genes", "random forest"): lambda: make_pipe("random forest"),
    ("all genes", "kNN"): lambda: make_pipe("kNN"),
    ("F filter, top 50", "logistic"): lambda: make_pipe("logistic", 50),
    ("F filter, top 50", "random forest"): lambda: make_pipe("random forest", 50),
    ("F filter, top 50", "kNN"): lambda: make_pipe("kNN", 50),
    ("L1 logistic", "logistic (L1)"): lambda: Pipeline([
        ("scale", StandardScaler()),
        ("model", LogisticRegressionCV(Cs=np.logspace(-3, 0, 8), penalty="l1", solver="liblinear", cv=3,
                                       scoring="roc_auc", class_weight="balanced", random_state=1))]),
    ("RF importance, top 50", "logistic"): lambda: Pipeline([
        ("select", SelectFromModel(RF(), threshold=-np.inf, max_features=50)),
        ("scale", StandardScaler()), ("model", LR())]),
    ("RFE, 1,000 to 50", "logistic"): lambda: Pipeline([
        ("prefilter", SelectKBest(f_classif, k=1000)), ("scale", StandardScaler()),
        ("select", RFE(LR(), n_features_to_select=50, step=0.1)), ("model", LR())]),
}
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-real-methods" button-text="See code for details" toggle-text=text-capture footer="done!" %}

``` python
cv_real = StratifiedKFold(5, shuffle=True, random_state=1)
def run_real():
    return pd.concat([evaluate(make, Xr, yr, cv_real).assign(method=m, model=mod)
                      for (m, mod), make in real_methods.items()], ignore_index=True)

real_res = cached("data/feature-selection-biomarker-ml_real_cv.pkl", run_real)
real_sum = real_res.groupby(["method", "model"], sort=False).agg(
    bal_acc=("bal_acc", "mean"), bal_acc_sd=("bal_acc", "std"), auc=("auc", "mean"), fit_s=("fit_s", "mean"),
    predict_s=("predict_s", "mean"), genes=("genes", "mean"),
    jaccard=("sel", lambda s: mean_jaccard(s) if len(s.iloc[0]) < Xr.shape[1] else np.nan))
real_sum.round(3)
```

    ##                                      bal_acc  bal_acc_sd    auc  fit_s  predict_s    genes  jaccard
    ## method                model                                                                        
    ## all genes             logistic         0.882       0.027  0.969  0.298      0.005  16960.0      NaN
    ##                       random forest    0.835       0.062  0.967  8.945      0.014  16960.0      NaN
    ##                       kNN              0.620       0.030  0.909  0.043      0.045  16960.0      NaN
    ## F filter, top 50      logistic         0.840       0.021  0.924  0.048      0.003     50.0    0.719
    ##                       random forest    0.800       0.058  0.931  0.687      0.013     50.0    0.719
    ##                       kNN              0.816       0.043  0.914  0.043      0.004     50.0    0.719
    ## L1 logistic           logistic (L1)    0.914       0.019  0.976  3.277      0.006    138.0    0.211
    ## RF importance, top 50 logistic         0.881       0.024  0.959  8.873      0.073     50.0    0.571
    ## RFE, 1,000 to 50      logistic         0.903       0.017  0.976  0.144      0.004     50.0    0.202

`bal_acc_sd` is the standard deviation of balanced accuracy across the 5 folds, so differences of one or two points between rows are within the noise. Fig 4 (right) puts all the rows on one plot. Three things stand out.

With real labels, the 50-gene F filter does not make logistic regression or the forest better. Logistic regression drops from 0.88 on all genes to 0.84 (AUC 0.969 to 0.924), the forest from 0.83 to 0.80. Only kNN gains, from 0.62 to 0.82, as in the simulation.

The methods that choose genes jointly do as well as all genes or a little better: the lasso reaches 0.91 with 138 genes on average, and RFE 0.90 with 50 (both AUC 0.976). Picking the 50 most important genes of a forest and handing them to logistic regression gives 0.88, the same as all genes.

The compute savings are real. Fitting on 50 instead of 16,960 genes made logistic regression 6.2 times faster (0.30 s to 0.048 s, including the F test) and the forest 13.0 times faster (8.9 s to 0.69 s). But a selector has its own cost: RF importance needs a forest on all genes first, which makes it the slowest row (8.9 s), the lasso with its inner CV took 3.3 s, and RFE, working on the 1,000 genes the filter passed it, took 0.14 s.

#### More genes or fewer?

How does the filter curve from fig 1 look on the tumours? The same F filter for a range of $$k$$, with logistic regression and kNN:

``` python
def run_kcurve():
    rows = []
    for k in [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, "all"]:
        for m in ["logistic", "kNN"]:
            r = evaluate(lambda: make_pipe(m, k), Xr, yr, cv_real)
            rows.append({"k": str(k), "model": m, "bal_acc": r.bal_acc.mean(), "auc": r.auc.mean(),
                         "fit_s": r.fit_s.mean()})
    return pd.DataFrame(rows)

kcurve = cached("data/feature-selection-biomarker-ml_real_kcurve.pkl", run_kcurve)
kc = kcurve.pivot(index="k", columns="model", values=["bal_acc", "auc"]).loc[kcurve.k.unique()]
kc.columns = [f"{m} {c}" for c, m in kc.columns]
kc.round(3)
```

    ##       kNN bal_acc  logistic bal_acc  kNN auc  logistic auc
    ## k                                                         
    ## 10          0.810             0.851    0.915         0.928
    ## 20          0.809             0.852    0.920         0.934
    ## 50          0.816             0.840    0.914         0.924
    ## 100         0.824             0.855    0.924         0.924
    ## 200         0.847             0.888    0.951         0.964
    ## 500         0.855             0.926    0.961         0.980
    ## 1000        0.835             0.918    0.956         0.985
    ## 2000        0.819             0.914    0.953         0.983
    ## 5000        0.775             0.895    0.943         0.978
    ## all         0.620             0.882    0.909         0.969

Fig 4 (left) shows the curve. The picture differs from the simulation, where the best $$k$$ was the true 20. On the tumours, logistic regression is no better with 10 to 100 genes than with 50, and is best with 500 genes (0.93, AUC 0.980), a few points above all genes. kNN also peaks at 500 genes (0.85) and falls steeply after that. The Luminal A/B difference is spread over hundreds of genes, so a short list leaves information out, and a filter that removes the 16,000 least related genes still helps a little. Note that 0.93 is the best of ten values of $$k$$ on the same folds; to quote it we would need the nested CV of step 2.

{% capture text-capture %}

``` python
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
ax = axes[0]
kk = [k for k in kcurve.k.unique() if k != "all"]
for c, m in zip([OKABE[1], OKABE[3]], ["logistic", "kNN"]):
    sub = kcurve[kcurve.model == m].set_index("k")
    ax.plot([int(k) for k in kk], sub.loc[kk, "bal_acc"], "o-", color=c, label=m)
    ax.axhline(sub.loc["all", "bal_acc"], color=c, ls="--", lw=1)
ax.set_xscale("log"); ax.set_xlabel("genes kept (top k by F, inside each fold)")
ax.set_ylabel("balanced accuracy, LumA vs LumB")
ax.legend(frameon=False, fontsize=9, title=f"dashed: all {Xr.shape[1]:,} genes", title_fontsize=8)
ax = axes[1]
colors = {"logistic": OKABE[1], "random forest": OKABE[2], "kNN": OKABE[3], "logistic (L1)": OKABE[4]}
markers = {"all genes": "s", "F filter, top 50": "o", "L1 logistic": "D", "RF importance, top 50": "^",
           "RFE, 1,000 to 50": "v"}
for (m, mod), row in real_sum.iterrows():
    ax.scatter(row.fit_s, row.bal_acc, s=55, color=colors[mod], marker=markers[m], edgecolor="black", lw=0.4)
for m, mk in markers.items():
    ax.scatter([], [], marker=mk, color="white", edgecolor="black", label=m)
for mod, c in colors.items():
    ax.scatter([], [], marker="s", color=c, label=mod)
ax.set_xscale("log"); ax.set_xlabel("fit time per fold (s, log scale, one core)")
ax.set_ylabel("balanced accuracy, LumA vs LumB")
ax.legend(frameon=False, fontsize=7, loc="lower right", ncol=2)
fig.tight_layout()
plt.close(fig)
```

{% endcapture %}
{% include widgets/toggle-field-code.html toggle-name="toggle-fig-real" button-text="See code for details" toggle-text=text-capture footer="done!" %}

![fig 4: TCGA Luminal A vs B; left, balanced accuracy against genes kept by the F filter (dashed: all genes); right, accuracy against fit time per fold for every method and model](:feature-selection-biomarker-ml/real-accuracy-time.png)

*fig 4: TCGA Luminal A vs B; left, balanced accuracy against genes kept by the F filter (dashed: all genes); right, accuracy against fit time per fold for every method and model*

#### Are the gene lists stable, and do they look like PAM50?

The final list of each method comes from one fit on all 696 tumours (step 4). PAM50 genes that pass the expression filter, and how many of each list are PAM50 genes:

``` python
selectors = {"F filter, top 50": ("F filter, top 50", "logistic"), "L1 logistic": ("L1 logistic", "logistic (L1)"),
             "RF importance, top 50": ("RF importance, top 50", "logistic"),
             "RFE, 1,000 to 50": ("RFE, 1,000 to 50", "logistic")}
def run_final():
    return {name: gene_ids[selected_genes(real_methods[key]().fit(Xr, yr), Xr.shape[1])]
            for name, key in selectors.items()}

final_lists = cached("data/feature-selection-biomarker-ml_real_final.pkl", run_final)
pam50 = r.pam50_genes
pam50_ids = set(pam50["EntrezGene.ID"].astype(int)) & set(gene_ids)
pam50_symbol = dict(zip(pam50["EntrezGene.ID"].astype(int), pam50["probe"]))
print("PAM50 genes in the filtered data:", len(pam50_ids), "of 50")
```

    ## PAM50 genes in the filtered data: 50 of 50

``` python
overlap = pd.DataFrame({name: {"genes": len(ids), "PAM50 genes": len(pam50_ids & set(ids)),
                               "expected by chance": round(len(ids) * len(pam50_ids) / Xr.shape[1], 2),
                               "fold-to-fold Jaccard": round(real_sum.loc[selectors[name], "jaccard"], 2)}
                        for name, ids in final_lists.items()}).T
overlap
```

    ##                        genes  PAM50 genes  expected by chance  fold-to-fold Jaccard
    ## F filter, top 50        50.0          6.0                0.15                  0.72
    ## L1 logistic            150.0         10.0                0.44                  0.21
    ## RF importance, top 50   50.0          9.0                0.15                  0.57
    ## RFE, 1,000 to 50        50.0          5.0                0.15                  0.20

``` python
for name, ids in final_lists.items():
    print(f"{name}: " + ", ".join(sorted(pam50_symbol[i] for i in pam50_ids & set(ids))))
```

    ## F filter, top 50: CCNB1, CEP55, KNTC2, MELK, UBE2C, UBE2T
    ## L1 logistic: BCL2, CEP55, FOXC1, KNTC2, KRT17, MAPT, MIA, MYBL2, PGR, UBE2C
    ## RF importance, top 50: CDC6, CDCA1, CEP55, EXO1, KNTC2, KRT14, KRT5, MELK, UBE2T
    ## RFE, 1,000 to 50: CENPF, CEP55, FOXC1, KNTC2, MIA

``` python
F_all = f_classif(Xr, yr)[0]
top15 = gene_ids[np.argsort(-F_all)[:15]]
print("\nhighest F on all tumours:", ", ".join(symbol[top15].values))
```

    ## 
    ## highest F on all tumours: AURKA, CCNE2, SPAG5, TPX2, DSCC1, RACGAP1, NCAPG, FOXM1, CEP55, CENPE, UBE2T, CCNA2, GINS1, SGOL1, SKA1

Why does the 50-gene filter lose to RFE, which also keeps 50 genes, and to the lasso? The genes with the highest F are AURKA, CCNE2, SPAG5, TPX2, DSCC1 and more of the same: cell-cycle genes, which is expected, because Luminal B tumours proliferate faster. But the F filter judges each gene alone, so it keeps 50 versions of the same proliferation signal. A quick check is the average absolute correlation between the genes in each list, against 50 random genes:

``` python
def mean_abs_corr(ids):
    c = np.corrcoef(Xr[:, np.isin(gene_ids, ids)], rowvar=False)
    return np.abs(c[np.triu_indices_from(c, 1)]).mean()
random50 = np.random.default_rng(1).choice(gene_ids, 50, replace=False)
pd.Series({**{name: mean_abs_corr(ids) for name, ids in final_lists.items()}, "50 random genes": mean_abs_corr(random50)},
          name="mean |r| within the list").round(2)
```

    ## F filter, top 50         0.79
    ## L1 logistic              0.15
    ## RF importance, top 50    0.71
    ## RFE, 1,000 to 50         0.31
    ## 50 random genes          0.13
    ## Name: mean |r| within the list, dtype: float64

The genes of the F list are correlated at 0.79 on average, and the RF importance list, which also ranks genes one at a time, at 0.71. The RFE list is at 0.31 and the lasso list at 0.15, close to random genes (0.13). Methods that fit the genes jointly drop a gene when another one already carries its information, so their lists cover more than one signal. The PAM50 genes in the lasso list above show it: cell-cycle genes (CEP55, KNTC2, MYBL2, UBE2C) next to oestrogen-response genes (BCL2, PGR, MAPT).

The price is stability. The F list is the most stable (fold-to-fold Jaccard 0.72), RF importance is in between (0.57), and the two most accurate methods are the least stable: the lasso 0.21 and RFE 0.20. When dozens of correlated genes carry the same information, which one a multivariate method keeps depends on a few samples. Ein-Dor et al. (2005) showed the same for breast cancer outcome signatures: many different gene lists predict equally well. So an unstable list does not have to be a wrong list, but it does mean that no single gene in it should be read as "the" marker.

Each list contains between 5 and 10 PAM50 genes, where a random list of the same size would contain well under one. That looks like a biology check, but it is partly circular: the PAM50 labels we are predicting were assigned by correlating each tumour's expression of those same 50 genes with the subtype centroids. Any classifier of these labels is pulled towards the PAM50 genes and the genes correlated with them. The overlap says the methods found the signal that defined the labels; it is not independent evidence that the genes are the biology of Luminal B.

#### The leak on real data

Last, the shuffled-label check on the tumours: 10 shuffles, top 50 genes by F, logistic regression, selected on all samples before CV or inside the folds. And for comparison the leaky version with the real labels.

``` python
def run_real_leak():
    rows = []
    for s in range(10):
        y_perm = np.random.default_rng(s).permutation(yr)
        rows.append((s, *leaky_and_honest(Xr, y_perm, 50, StratifiedKFold(5, shuffle=True, random_state=s))))
    keep50 = SelectKBest(f_classif, k=50).fit(Xr, yr).get_support()
    real_leaky = evaluate(lambda: make_pipe("logistic"), Xr[:, keep50], yr, cv_real)
    return pd.DataFrame(rows, columns=["shuffle", "leaky", "honest"]), real_leaky

leak_real, real_leaky = cached("data/feature-selection-biomarker-ml_real_leak.pkl", run_real_leak)
print(leak_real[["leaky", "honest"]].agg(["mean", "min", "max"]).round(3))
```

    ##       leaky  honest
    ## mean  0.629   0.509
    ## min   0.614   0.462
    ## max   0.650   0.540

``` python
print("\nreal labels, top 50 chosen on all samples: balanced accuracy",
      round(real_leaky.bal_acc.mean(), 3), " AUC", round(real_leaky.auc.mean(), 3))
```

    ## 
    ## real labels, top 50 chosen on all samples: balanced accuracy 0.843  AUC 0.929

With shuffled labels, selecting the 50 genes on all tumours gives 0.63 on average, and selecting inside the folds 0.51. The leak is smaller than in the simulation (where 50 genes gave 0.87) because with 696 samples the chance differences between groups are smaller, but it is still well above the 0.5 that shuffled labels deserve. With the real labels the leaky version gives 0.84, about the same as the honest 0.84: the leak is invisible when the signal is strong, and large when the signal is weak, which is exactly when we rely on the number.

### Conclusion

Feature selection always made the models cheaper, and it made them better only some of the time. In the simulation, where 20 of 5,000 genes carried the signal, the top 20 genes by F lifted kNN from 0.51 to 0.84 balanced accuracy, logistic regression from 0.65 to 0.84 (a tuned ridge penalty did not close the gap) and the random forest from 0.76 to 0.84. On Luminal A versus B, where the difference is spread over hundreds of correlated genes, a 50-gene filter cost logistic regression 4 points of balanced accuracy and the forest 3, the lasso and RFE gained 3 and 2 points over logistic regression on all genes, and only kNN gained a lot. The cost fell every time it mattered: on the tumours, 50 genes fitted 6 times faster for logistic regression and 13 times for the forest, and left 50 genes instead of 16,960 to measure. The numbers are honest only when the selection runs inside the cross-validation: selecting on all samples first turned shuffled labels into 0.93 balanced accuracy with 100 genes in the simulation and 0.63 on the tumours. On Monday: put the selector in a `Pipeline`, choose $$k$$ by nested CV, report the fold-to-fold Jaccard index next to the accuracy, prefer a multivariate selector when the top of a univariate list is one pathway repeated, and do not expect a short list to beat a well-regularized model on all genes by much. The table summarises the TCGA comparison (5-fold CV, one core, Apple M2 Max laptop; the fit times will differ on other machines, the ratios less so). The last row is the leaky shortcut with the real labels; its accuracy looks fine here only because the signal is strong, and its fit time is left out because the selection happened outside the folds.

| Method | Model | Balanced accuracy | AUC | Fit time (s) | Genes kept | Stability (Jaccard) | Leakage-safe |
|:-----------------|:-------|---------:|---:|-------:|------:|----------:|:-------|
| all genes | logistic | 0.882 | 0.969 | 0.30 | 16,960 | \- | yes |
| all genes | random forest | 0.835 | 0.967 | 8.94 | 16,960 | \- | yes |
| all genes | kNN | 0.620 | 0.909 | 0.043 | 16,960 | \- | yes |
| F filter, top 50 | logistic | 0.840 | 0.924 | 0.048 | 50 | 0.72 | yes |
| F filter, top 50 | random forest | 0.800 | 0.931 | 0.69 | 50 | 0.72 | yes |
| F filter, top 50 | kNN | 0.816 | 0.914 | 0.043 | 50 | 0.72 | yes |
| L1 logistic | logistic (L1) | 0.914 | 0.976 | 3.28 | 138 | 0.21 | yes |
| RF importance, top 50 | logistic | 0.881 | 0.959 | 8.87 | 50 | 0.57 | yes |
| RFE, 1,000 to 50 | logistic | 0.903 | 0.976 | 0.14 | 50 | 0.20 | yes |
| F filter on all samples, then CV | logistic | 0.843 | 0.929 | \- | 50 | \- | no |

### References:

- Guyon I, Weston J, Barnhill S, Vapnik V. 2002. Gene selection for cancer classification using support vector machines. Machine Learning 46:389–422. <https://doi.org/10.1023/A:1012487302797>
- Tibshirani R. 1996. Regression shrinkage and selection via the lasso. Journal of the Royal Statistical Society B 58:267–288. <https://doi.org/10.1111/j.2517-6161.1996.tb02080.x>
- Zou H, Hastie T. 2005. Regularization and variable selection via the elastic net. Journal of the Royal Statistical Society B 67:301–320. <https://doi.org/10.1111/j.1467-9868.2005.00503.x>
- Breiman L. 2001. Random forests. Machine Learning 45:5–32. <https://doi.org/10.1023/A:1010933404324>
- Saeys Y, Inza I, Larrañaga P. 2007. A review of feature selection techniques in bioinformatics. Bioinformatics 23:2507–2517. <https://doi.org/10.1093/bioinformatics/btm344>
- Ambroise C, McLachlan GJ. 2002. Selection bias in gene extraction on the basis of microarray gene-expression data. PNAS 99:6562–6566. <https://doi.org/10.1073/pnas.102102699>
- Ein-Dor L, Kela I, Getz G, Givol D, Domany E. 2005. Outcome signature genes in breast cancer: is there a unique set? Bioinformatics 21:171–178. <https://doi.org/10.1093/bioinformatics/bth469>
- Kalousis A, Prados J, Hilario M. 2007. Stability of feature selection algorithms: a study on high-dimensional spaces. Knowledge and Information Systems 12:95–116. <https://doi.org/10.1007/s10115-006-0040-8>
- Parker JS, Mullins M, Cheang MCU, et al. 2009. Supervised risk predictor of breast cancer based on intrinsic subtypes. Journal of Clinical Oncology 27:1160–1167. <https://doi.org/10.1200/JCO.2008.18.8370>
- Cancer Genome Atlas Network. 2012. Comprehensive molecular portraits of human breast tumours. Nature 490:61–70. <https://doi.org/10.1038/nature11412>
- Hoadley KA, Yau C, Hinoue T, et al. 2018. Cell-of-origin patterns dominate the molecular classification of 10,000 tumors from 33 types of cancer. Cell 173:291–304. <https://doi.org/10.1016/j.cell.2018.03.022>
- Cerami E, Gao J, Dogrusoz U, et al. 2012. The cBio cancer genomics portal. Cancer Discovery 2:401–404. <https://doi.org/10.1158/2159-8290.CD-12-0095>
- Gendoo DMA, Ratanasirigulchai N, Schröder MS, et al. 2016. Genefu: an R/Bioconductor package for computation of gene expression-based signatures in breast cancer. Bioinformatics 32:1097–1099. <https://doi.org/10.1093/bioinformatics/btv693>
- Pedregosa F, Varoquaux G, Gramfort A, et al. 2011. Scikit-learn: machine learning in Python. Journal of Machine Learning Research 12:2825–2830. <https://www.jmlr.org/papers/v12/pedregosa11a.html>
