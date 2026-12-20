# Amrit's blog style guide (datachurnbyak.github.io)

Taken from the published posts in `_posts/` (PCA, simple linear regression, expected value, principle of inference,
Python for R users, matrices). Read 1–2 of those before writing; this file is the summary.

## Contents
1. The core idea: learn by experimenting
2. Post skeleton
3. Code and output
4. Math
5. Figures and hidden code (toggles)
6. Voice and wording
7. Length and density
8. Front matter
9. Multi-omics posts: extra rules
10. Checklist before showing a draft

---

## 1. The core idea: learn by experimenting

Every post answers "how does this really work?" by running it. The pattern, in order:

1. State the concept in 2–4 plain sentences.
2. Build the smallest example that shows it (a 5 × 2 matrix, 10 coin flips, 3 blocks of 50 features).
   When the post is about a failure, **simulate data where the truth is known**, so the reader can see the method
   miss or find it.
3. Compute it **step by step by hand** (matrix products, sums of squares, eigen decomposition).
4. Compute it again with the **built-in function** (`prcomp`, `lm`, `aov`, `cor.test`) and show the numbers agree
   (`all.equal`, side-by-side print).
5. Move to **real public data** and show the same thing happens there.
6. Conclude with a rule of thumb and a summary table.

The reader should be able to copy the chunks top to bottom into R and get the same output.

## 2. Post skeleton

```
### Introduction        <- outline markers around the first 2–4 sentences (blog list summary)
### Background          <- definitions, notation, equations
#### Intuitive explanation of <thing>
### <experiment sections, named by what they do>
#### Steps:
##### 1. <step>
##### 2. <step>
### Conclusion          <- one paragraph + summary table
### References:         <- link list
```

- Headings start at `###` (the theme shows the title as the page heading). `####` for subsections, `#####` for
  numbered steps.
- `<!-- outline-start -->…<!-- outline-end -->` wraps the opening summary, inside the first paragraph.
- A motivating blockquote of questions is welcome in the Introduction:
  `> What happens to the metabolite block when it is concatenated with 20,000 genes?`
- Section names describe what happens: "Simulating data where we know the answer",
  "Concatenated PCA on the simulated blocks", "Does it hold on real data?". Not "Results 1".

## 3. Code and output

- Code fences are ```` ``` r ```` (with the space, which is what knitr writes). Python posts use ```` ``` python ````.
- Output follows the chunk as indented lines starting with `##` (knitr `comment = "##"`):
  ```
      ##          PC1   PC2
      ## [1,] -1.23  0.45
  ```
- **Never type output by hand.** It comes from knitting `_rmd/<slug>.Rmd`. Numbers in the prose come from inline R
  (`` `r round(pve[1], 1)` ``) so text and output cannot disagree.
- One idea per chunk, 3–15 lines. Print the object at the end of the chunk so the reader sees it (`head(x)`, `dim(x)`,
  `round(cor(...), 2)`).
- `set.seed()` once at the start of every simulation chunk.
- Comments say why (`# scale so each block has equal weight`), not what.
- Show intermediate objects: dimensions after each step, the first rows of a matrix, a small table of results.
- Prefer base R and a few well-known packages; load packages in the chunk where they are first used so the reader
  sees where each function comes from (`library(FactoMineR)`), or use `pkg::fun()`.
- Compare with the built-in in a visible chunk:
  ```r
  manual <- X %*% eig$vectors
  all.equal(abs(manual[, 1]), abs(prcomp(X)$x[, 1]), check.attributes = FALSE)
  ```

## 4. Math

- MathJax with `$$`, both inline (`$$\lambda_1$$`) and display (blank line, `$$`, equation, `$$`).
  Never single `$`.
- No `|` inside math: kramdown reads it as a table column and the equation shows as raw text. Write absolute
  values and norms as `\lvert t \rvert`, `\lVert x \rVert`, and conditioning as `\mid`.
- Define every symbol the first time it appears ($$n$$ samples, $$p_k$$ features in block $$k$$).
- Display equations for the key quantity, then an "Intuitive explanation of …" subsection in words.
- Keep derivations short and tied to code: the next chunk computes the equation just shown.

## 5. Figures and hidden code (toggles)

- Figures are numbered in the text: "fig 1 shows …", and the chunk has `fig.cap = "fig 1: …"`.
- Long plotting or simulation code is hidden behind the theme's toggle, so the post reads well but stays
  reproducible:
  ```
  {% capture text-capture %}
  ```{r sim-blocks}
  ...long code...
  ```
  {% endcapture %}
  {% include widgets/toggle-field-code.html toggle-name="toggle-sim-blocks" button-text="See code for details" toggle-text=text-capture footer="done!" %}
  ```
  `toggle-name` must be unique in the post. Use toggles for code longer than ~15 lines or code that only draws.
  Keep the code that carries the idea visible. Toggles also hide **math proofs/derivations** that would break the
  flow (button text "proof here"); other button texts used in the posts: "code here", "click for code",
  "R code for plot".
- Plots: ggplot2 or base R, readable at 7 × 4.5 in, axis labels with units, no titles that repeat the caption.
  Colour-blind-safe palettes (Okabe-Ito, viridis). One message per figure.
- Figures are written by the knit script to `assets/img/posts/<slug>/` and linked as `:<slug>/<file>.png`.
  The `img:` front-matter field (thumbnail) points at the most telling figure.

## 6. Voice and wording

- First person, conversational, teaching a peer: "Lets see what happens when…", "We can see that…",
  "Eyeballing these plots, …", "Now the question is…". "We" for the reader and author working through it.
- Short sentences. Explain jargon once, in place.
- Honest about limits: say when a method does not apply or when the simulation is kinder than real data.
- No hype words ("powerful", "game-changing", "dive into"). No emoji.
- Comparisons with other tools or languages are welcome (R vs Python, by hand vs built-in).

## 7. Length and density

- 1,300–4,000 words of prose, 15–35 code chunks, 3–8 figures.
- Roughly half the scroll is code and output. Prose sits between chunks and interprets what was just printed:
  point to the specific number ("PC1 explains 62% of the variance, but the metabolite block contributes 0.4% of it").

## 8. Front matter

```yaml
lng_pair: id_<slug_with_underscores>
title: "<sentence that states the finding or question>"
author: "Amrit Koirala"
category: "Bioinformatics"            # or Statistics, R, Python, Data visualization
tags: ["multi-omics", "<method>", "<data type>", "r"]
img: ":<slug>/<figure>.png"
date: YYYY-MM-DD 09:00:00 -0600
meta_modify_date: YYYY-MM-DD 09:00:00 -0600
meta_description: "<~150 characters for search results and link previews>"
```

- Time zone is always `-0600`. The publish step (ak-blog `publish`, with `--date` for a planned past date) sets the
  date and file name.
- `output: md_document` stays in the Rmd only; the knit script removes it.

## 9. Multi-omics posts: extra rules

These posts exist to show understanding of multi-omics analysis to prospective employers.

- **Pick problems people struggle with**, not workflows: block scaling, missingness mechanisms, drift, background
  lists, compositionality, sample swaps, measurement error, leakage/overfitting, co-expression power, ID mapping.
  See `docs/blog-topics.md` for the backlog.
- **Show the failure first**, with the common approach run the common way. Then explain why with a little math.
  Then fix it. Then confirm on real data.
- **Quantify** against the known truth: bias, false positive rate, recovered correlation, variance explained per
  block. A table of methods × metrics is the usual payoff.
- **Real data must be public** and cited: TCGA via mixOmics `breast.TCGA`, MOFAdata, CPTAC, Metabolomics Workbench,
  PRIDE, published supplementary tables. Say where it comes from, its size, and how it was downloaded. Cache downloads
  in `_rmd/data/` (git-ignored).
- **Never** use BCM data, Metabolomics Core requests, patient-level private data, or unpublished results, even
  summarised. If an idea came from work, re-create it with simulated or public data and do not mention the project.
- Name the method's original paper in References (DOI links).
- End with practical advice a bioinformatician can apply on Monday (what to check, what default to change).

## 10. Checklist before showing a draft

- [ ] Every printed output and every number in the prose came from the knit (inline R for prose numbers).
- [ ] Simulation with known truth → common approach → why → fix → real data → conclusion table.
- [ ] Headings start at `###`; outline markers present; figures numbered "fig N".
- [ ] Math uses `$$` only; symbols defined.
- [ ] Toggles have unique `toggle-name`s; no curly quotes inside `{% %}` tags.
- [ ] Data is public and cited; nothing from BCM or private notes; privacy scan passes.
- [ ] Knit summary: words, chunks and figures within the ranges in section 7.
- [ ] Backdated post: every dataset, package function and reference existed before the post's date; no
      `sessionInfo()`.
- [ ] Draft previews correctly at `http://localhost:4001/posts/<slug>` (math renders, toggles open, images load).
