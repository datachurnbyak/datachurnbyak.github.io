---
name: ak-blog-writer
description: Write a new, script-driven blog post for Amrit's portfolio site datachurnbyak.github.io in his own style - a "learn by experimenting" R Markdown post (simulate data with known truth, show the common approach fail, derive why, fix it, confirm on public data) that is knitted so every code output, figure and number is real, then previewed as a Jekyll draft. Use this whenever the user asks to write, outline, draft, knit, or continue a blog post or tutorial for the site, picks a topic from docs/blog-topics.md, says "write the post on <topic>", "start topic 3", "draft a multi-omics post", "knit my post", or wants a post that showcases an analysis skill - even if they don't name the skill. For turning an existing ak-note into a post, use ak-blog instead; this skill writes posts from a topic.
---

# ak-blog-writer: new posts in Amrit's style, with real output

Amrit's posts teach by running code. A reader sees a small simulation, a by-hand calculation, the built-in function
agreeing with it, then real data, with every printed output under its chunk. The posts are his portfolio for
bioinformatics jobs, so two things matter most:

1. **Every output is real.** Code is written in an R Markdown source and knitted; nothing in an output block or a
   number in the prose is typed by hand. A hiring manager who copies a chunk must get the same numbers.
2. **It sounds and looks like his existing posts.** Read `references/style-guide.md` before writing anything,
   and skim one published post in `_posts/` (the PCA post `2022-02-15-PCA.md` is the closest model).

## Files

| Path | What it is |
|---|---|
| `references/style-guide.md` | structure, code/output conventions, math, toggles, voice, length, multi-omics rules, checklist |
| `assets/post-template.Rmd` | starting skeleton with front matter, outline markers, toggles, conclusion table |
| `scripts/knit_post.R` | knits `_rmd/<slug>.Rmd` into `_drafts/<slug>.md` with figures in `assets/img/posts/<slug>/` |
| `docs/blog-topics.md` (repo) | backlog of multi-omics topics with the experiment and data for each |

Sources live in `_rmd/<slug>.Rmd` (committed; Jekyll ignores `_` folders). Downloaded data goes in `_rmd/data/`
(git-ignored). R is at `/opt/homebrew/Caskroom/miniforge/base/bin/Rscript` if `Rscript` is not on the PATH.

## Workflow

### 1. Pin down the post (outline first)

From the topic (often an entry in `docs/blog-topics.md`), write a short outline and show it to the user before
writing code:

- working title (states the finding or question) and slug (lowercase-hyphens, short)
- the one-sentence takeaway
- the simulation: what is true signal, what is noise, sizes, what the common approach will get wrong
- the by-hand step and which built-in function confirms it
- the publication date (from `docs/blog-topics.md`; if it is in the past, follow "Posts with a past publication
  date" below)
- the public dataset (name, source, size, package or URL, and when it became public) and what it should show
- the summary table's rows and columns
- packages needed, marking any not installed

Check packages with `Rscript -e 'rownames(installed.packages())' | grep -i <pkg>`. **Ask before installing**
anything (Bioconductor installs can take long and change the user's library). If a package is heavy, prefer a few
lines of base R that do the same and say so.

Update the topic's **Status** in `docs/blog-topics.md` to `drafting`.

### 2. Write the Rmd

Copy `assets/post-template.Rmd` to `_rmd/<slug>.Rmd` and fill it in, following the style guide:

- `### Introduction` with outline markers; Background with `$$` math and an "Intuitive explanation of …" subsection.
- Simulation with `set.seed`, printed so the reader sees the data; long code inside a toggle with a unique
  `toggle-name`.
- The common approach, run the common way, and the specific numbers showing it fails.
- By hand, then built-in, then `all.equal` or a side-by-side print.
- The fix, as `#### Steps:` with `##### 1.` numbered steps.
- Real public data, cached to `_rmd/data/` on first run (`if (!file.exists(f)) download.file(...)`).
- Conclusion paragraph and table, References with DOI links. No `sessionInfo()` block: it adds nothing for the
  reader and prints the R version and knit date.
- Numbers in prose come from inline R: `` `r round(x, 1)` ``. Write the prose that interprets an output only after
  you have seen that output (step 3), and refer to specific values.

### 3. Knit, read the output, revise

```bash
Rscript .claude/skills/ak-blog-writer/scripts/knit_post.R _rmd/<slug>.Rmd
```

It prints the draft path, figure count, chunk count, output-line count, approximate words and knit time, and warns
about R errors in output or curly quotes in Liquid tags. Then **read `_drafts/<slug>.md` in full**:

- Does each output show what the prose claims? If the simulation does not produce the failure clearly, change the
  simulation (effect size, block sizes, n), not the words. If the real data disagree with the simulation, say so
  in the post; that is a finding, not a problem to hide.
- Look at every figure (Read the PNGs in `assets/img/posts/<slug>/`).
- Long outputs: print `head()`, round to 2–3 digits, or summarise; a reader should not scroll through 200 lines.
- Knit again after each change. Keep knit time reasonable (under ~5 minutes); cache slow steps to `_rmd/data/` as
  `.rds`.

### 4. Check and preview

```bash
python3 .claude/skills/ak-blog/scripts/note2post.py scan _drafts/<slug>.md     # privacy scan; no high findings
```

Start the `jekyll-drafts` preview from `.claude/launch.json` (port 4001; if the preview tool points elsewhere, run
`bundle _2.3.15_ exec jekyll serve --drafts --port 4001 --destination _site_drafts` in the background with
`PATH="$HOME/.gem/ruby/2.6.0/bin:$PATH"`) and open `http://localhost:4001/posts/<slug>`. Confirm math renders,
toggles open, images load, code blocks and output look like the published posts, and the excerpt shows on
`/tabs/blog/`. Go through the checklist at the end of the style guide.

### 5. Hand over; publish only when asked

Report: draft path, preview URL, knit stats, the main result in one or two sentences, anything you changed from the
outline and why, and open questions. Don't publish or commit unprompted.

When the user says publish: `python3 .claude/skills/ak-blog/scripts/note2post.py publish _drafts/<slug>.md`, then
commit the post, `_rmd/<slug>.Rmd` and `assets/img/posts/<slug>/` together on a branch (not `master`), mark the
topic `published` in `docs/blog-topics.md`, and leave pushing to the user unless they ask for it in so many words.
If you knit again after publishing, copy the new body into the `_posts/` file by hand, keeping its date.

## Posts with a past publication date

Some posts carry a planned date in the past (the date is listed per topic in `docs/blog-topics.md`). Then everything
in the post must have existed on that date. Fix the date in the outline (step 1) and check against it:

- **Data:** only datasets that were public before the date. Download from a pinned version or commit dated before
  it (GitHub: `raw.githubusercontent.com/<owner>/<repo>/<sha>/<path>`, with the sha from
  `api.github.com/repos/<owner>/<repo>/commits?path=<path>`). Record the source, version and its date in
  `docs/blog-topics.md`, not in the post.
- **Software:** only packages, functions and arguments released before the date. Check the package NEWS when
  unsure. Common traps:

  | Feature | First available |
  |---|---|
  | native pipe `\|>`, lambda `\(x)` | R 4.1.0, May 2021 |
  | ggplot2 `linewidth` (use `size` before) | ggplot2 3.4.0, Nov 2022 |
  | dplyr `.by`, `join_by()`, `reframe()` | dplyr 1.1.0, Jan 2023 |
  | ggplot2 3.5.0 legend and guide changes | Feb 2024 |
  | R 4.2.0 / 4.3.0 / 4.4.0 / 4.5.0 | Apr 2022 / Apr 2023 / Apr 2024 / Apr 2025 |

  Bioconductor releases come each April and October or November. Prefer base R and long-stable functions;
  they also make the post easier to rerun.
- **References:** only work published before the date (check the month, not only the year). No "recently",
  "as of <year>" or events after the date.
- **Output:** no `sessionInfo()` (it prints the current R version and date). Don't print package versions.
- **Publish** with `python3 .claude/skills/ak-blog/scripts/note2post.py publish _drafts/<slug>.md --date <date>`,
  which sets `date`, `meta_modify_date` and the file name.
- Only the post's date moves. Never write a false access date, version or provenance statement, and never rewrite
  git commit dates.

## Hard rules

- Only public data and simulations. No BCM data, Metabolomics Core requests, patient data, unpublished results or
  colleague names, even summarised or "anonymised". If an idea came from work, rebuild it from public data and don't
  mention where it came from.
- Never hand-edit an output block or invent a number. If something can't be run (package missing, data
  unreachable), stop and tell the user rather than writing plausible output.
- Python posts: same structure, ```` ``` python ```` fences; knit through `reticulate` in the Rmd, or run the script
  and paste its real output, saying which.
