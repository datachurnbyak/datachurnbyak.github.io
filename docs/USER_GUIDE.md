# User guide: updating and publishing datachurnbyak.github.io

How the site works now, where each piece of content lives, how to write posts and projects, and how to get changes
onto the live site. What changed and why is in [CHANGES.md](CHANGES.md).

---

## 0. The big picture

```
edit files on your Mac ──► preview at localhost:4000 ──► commit on a branch ──► push to GitHub
   (~/project_datachurnbyak)                                                        │
                                                                                     ▼
                      live at https://datachurnbyak.github.io  ◄── GitHub Pages rebuilds ◄── merge into master
                                                                    (1–2 minutes)
```

- **Repo on your Mac:** `~/project_datachurnbyak`. Keep it out of OneDrive; OneDrive and git don't mix.
- **On GitHub:** `datachurnbyak/datachurnbyak.github.io`. GitHub Pages builds the site from the `master` branch.
  Anything on `master` on GitHub is public within a couple of minutes; nothing else is.
- **Work on a branch, merge to `master` to publish.** Then a half-finished change is never live by accident.

You can do every step yourself with the commands below, or ask Claude in this project ("run the local server",
"blog my note on X", "commit this", "publish the site").

---

## 1. One-time setup

### 1.1 Ruby and the site's gems (already done on this Mac)

The site builds with the Mac's built-in Ruby and gems installed into `vendor/bundle` (git-ignored). Every
build command needs this line first in the terminal session:

```bash
export PATH="$HOME/.gem/ruby/2.6.0/bin:$PATH"
```

On a new Mac, once:

```bash
cd ~/project_datachurnbyak
gem install --user-install bundler:2.3.15
export PATH="$HOME/.gem/ruby/2.6.0/bin:$PATH"
bundle _2.3.15_ config set --local path vendor/bundle
bundle _2.3.15_ install
git config core.fileMode false
```

### 1.2 GitHub access (do this once you've set up the accounts)

Plan: turn the `datachurnbyak` account into an **organization** and make your personal account (`akoirala2000`)
its owner. Then you push with your personal account and never sign in as `datachurnbyak` again.

1. Sign in to github.com as **datachurnbyak** → Settings → Organizations → *Turn datachurnbyak into an
   organization* → choose `akoirala2000` as the owner. This can't be undone; the site URL stays the same.
2. On your Mac, let git use your personal account (GitHub CLI is the easiest way):

   ```bash
   brew install gh
   gh auth login              # choose GitHub.com, HTTPS, sign in as akoirala2000 in the browser
   gh auth setup-git          # git now uses that login for github.com
   ```

3. If the Mac still has the old `datachurnbyak` password saved, remove it: open **Keychain Access**, search
   `github.com`, delete the entry (the next push uses the `gh` login).
4. Test: `git push --dry-run origin master` should not ask for a password or say "403".

Commits are already made with your personal account's no-reply email, so GitHub shows them as yours.

---

## 2. Preview the site on your Mac

```bash
cd ~/project_datachurnbyak
export PATH="$HOME/.gem/ruby/2.6.0/bin:$PATH"
bundle _2.3.15_ exec jekyll serve --port 4000
```

Open <http://localhost:4000>. Leave it running: when you save a file it rebuilds in a few seconds; refresh the
browser. Stop it with `Ctrl+C`.

To also see drafts (posts in `_drafts/`), use port 4001 so it doesn't clash:

```bash
bundle _2.3.15_ exec jekyll serve --drafts --port 4001 --destination _site_drafts
```

A draft shows at `http://localhost:4001/posts/<file-name-without-.md>`.

Changes to `_config.yml` are the exception: stop the server and start it again to see them.

---

## 3. Where everything lives

| What you see on the site | File to edit |
|---|---|
| Homepage: name, role, one-line summary, buttons, bio, focus tags | `index.md` (front matter `hero:`, `focus_areas:`; the bio is the text below the front matter) |
| Homepage "Featured projects" | `featured: true` in a file in `_projects/` |
| Homepage "Latest posts" | automatic: the 3 newest posts |
| About page | `tabs/about.md` (text below the front matter) |
| Projects page header and category buttons | `_data/content/projects/en.yml` |
| Each project | `_projects/<name>.md` → page at `/projects/<name>/` |
| Blog posts | `_posts/YYYY-MM-DD-<name>.md` → page at `/posts/YYYY-MM-DD-<name>` |
| Post drafts (local only) | `_drafts/<name>.md` |
| R Markdown sources of knitted posts | `_rmd/<slug>.Rmd` (data cache `_rmd/data/`, not committed) |
| Blog topic ideas | `docs/blog-topics.md` |
| Package download trends (topic research, not on the site) | `_research/download-trends/` (see its README; data in `data/`, not committed) |
| Resources page (footer link) | `tabs/links.md` (front matter `page_data:`) |
| Side menu items and order | `_data/conf/main.yml` → `side_and_top_nav_buttons` |
| Menu labels, page titles, small texts | `_data/lang/en.yml` |
| Your name, contact icons (GitHub, email, LinkedIn, Twitter) | `_data/owner.yml` |
| Sidebar photo | `_data/conf/main.yml` → `side_nav_profile_img_path` |
| Comments, post pager, contents box | `_data/conf/posts.yml` |
| Images for posts | `assets/img/posts/<post-name>/` |
| Images for projects | `assets/img/projects/` |
| Images for About | `assets/img/about/` |
| Styles of the homepage | `assets/_scss/home/portfolio.scss` |
| Notes for yourself, never published | `docs/` |

Files whose names start with `_` (like `_layouts/`, `_includes/`) are the theme. You rarely need to touch them.

---

## 4. Write a blog post

### 4.1 From an ak-note, with Claude (recommended)

In Claude Code, in this project, say something like:

> blog my note on token-efficient multi-agent orchestration

or give the path to a note in `AK_Library/files/ak-notes/`. The **ak-blog** skill then:

1. finds and reads the note, and tells you if it's a poor fit for a public portfolio;
2. makes a draft in `_drafts/` (title, date, category, tags, summary as the opening paragraph, images copied);
3. scans for private details (IPs, paths, tokens, emails, BCM or patient terms). It generalizes personal details
   on its own and **asks you** about anything work-related, unpublished or about real people;
4. rewrites it for readers in your voice, without inventing numbers or results;
5. shows you the preview at `http://localhost:4001/posts/<name>`;
6. publishes only when you say so (moves it to `_posts/` with today's date) and commits on a branch.

Your note in AK_Library is never changed. To see what the script alone would do:

```bash
python3 .claude/skills/ak-blog/scripts/note2post.py draft "<path to note>" --dry-run
python3 .claude/skills/ak-blog/scripts/note2post.py scan _drafts/<name>.md        # privacy scan any file
python3 .claude/skills/ak-blog/scripts/note2post.py publish _drafts/<name>.md     # draft → _posts/, today's date
```

Which library category becomes which blog category is set in `.claude/skills/ak-blog/category_map.json`.

### 4.2 A new post from a topic, with real R output (ak-blog-writer)

For a new tutorial-style post (for example one from `docs/blog-topics.md`), say:

> write the post on topic 2 from blog-topics

The **ak-blog-writer** skill shows you an outline first (simulation, by-hand check, public dataset, packages), asks
before installing any package, then writes `_rmd/<slug>.Rmd` from the template and knits it. Knit it yourself any
time with:

```bash
Rscript .claude/skills/ak-blog-writer/scripts/knit_post.R _rmd/<slug>.Rmd
```

That writes `_drafts/<slug>.md` and the figures in `assets/img/posts/<slug>/`, and prints word, chunk and figure
counts. Every output block and every number in the text comes from that run, so edit the `.Rmd`, never the `.md`.
Preview and publish as in 4.1; commit the `.Rmd` with the post. Downloaded data goes in `_rmd/data/`, which git
ignores. The style rules the skill follows are in `.claude/skills/ak-blog-writer/references/style-guide.md`.

### 4.3 By hand

Create `_posts/2026-12-10-my-post-name.md` (date + short name, lowercase, hyphens; this becomes the URL):

```markdown
---
lng_pair: id_my-post-name
title: "A clear title that says what the reader gets"
author: "Amrit Koirala"
category: "Bioinformatics"
tags: ["rna-seq", "deseq2", "r"]
img: ":my-post-name/figure1.png"
date: 2026-12-10 09:00:00 -0600
meta_modify_date: 2026-12-10 09:00:00 -0600
meta_description: "One or two sentences for Google and link previews (about 150 characters)."
---

<!-- outline-start -->The first paragraph: the problem and what this post gives the reader. It is shown as the
summary on the blog list.<!-- outline-end -->

## Section heading

Text, code, figures...
```

Rules that save you trouble:

- **One category** per post. In use: Statistics, R, Python, Bioinformatics, Projects, Tools & workflows,
  Learning, Papers, Ideas, Notes (older posts also use Math).
- **Headings start at `##`.** The theme prints the title itself; don't repeat it as the first heading.
- **Images:** put them in `assets/img/posts/my-post-name/` and write `![Caption](:my-post-name/figure1.png)`.
  In posts, a path starting with `:` means "inside `assets/img/posts/`". `img:` in the front matter is the
  thumbnail on the blog list.
- **Math:** use `$$ ... $$`, also for inline math (`$$\sigma^2$$`).
- **Code containing `{{` or `{%`** (Jinja, GitHub Actions, R glue) breaks the build. Wrap that code block in
  `{% raw %}` … `{% endraw %}` lines.
- **A future date hides the post.** Jekyll doesn't publish posts dated after "now", so check the date if a new post
  doesn't appear.
- **R Markdown / Jupyter:** export to Markdown first (`rmarkdown::md_document(variant = "gfm")` or
  `jupyter nbconvert --to markdown`), then treat it like a note.

To update an existing post, edit its file and set `meta_modify_date` to today.

---

## 5. Add or update a project

Each project is one file in `_projects/`. Copy an existing one, e.g. `_projects/bioinformatics.md`:

```markdown
---
title: "Gene expression explorer (R Shiny)"
category: "id_R"                     # one of the type ids in _data/content/projects/en.yml
excerpt: "One or two sentences: what it does and for whom."
img: "/assets/img/projects/gene-exp-shiny.jpg"
img_title: "Screenshot of the app"
date: "2023-07-30"
order: 5                             # position on the Projects page (lower = higher)
featured: true                       # optional: show on the homepage
status: "In progress"                # optional: shows a badge; delete the line when it's done
---

## Problem
## Data
## Approach
## Result
![Main result](/assets/img/projects/gene-exp-shiny-result.png)
## My role and tools
## Links
- Code: <https://github.com/akoirala2000/GeneExp_Rshiny>
- Related post: [Title](/posts/2026-12-10-my-post-name)
```

- In project files, write **full image paths** (`/assets/img/projects/...`), not the `:` short form.
- A new category: add it under `category:` in `_data/content/projects/en.yml` (title, `type` id, button colour).
- Keep homepage features to 2–4 strong projects.

---

## 6. Publish to GitHub (make changes live)

### 6.1 The everyday way

```bash
cd ~/project_datachurnbyak
git switch master
git pull                                   # get anything already on GitHub
git switch -c update-about-page            # a new branch, named after the change

# ... edit files, preview at localhost:4000 ...

git status                                 # check what changed
git add -A
git commit -m "Add experience section to About page"
git push -u origin update-about-page
```

Then publish it, either way:

- **With a pull request (lets you review the change on GitHub first):**
  `gh pr create --fill`, open the link it prints, click **Merge pull request**.
- **Directly:**

  ```bash
  git switch master
  git merge update-about-page
  git push origin master
  ```

After the push to `master`, GitHub rebuilds the site in 1–2 minutes. Watch it on the repo's **Actions** tab
(or Settings → Pages). Then open the site and hard-refresh (`Cmd+Shift+R`).

### 6.2 First publish of the work done in December 2026

That work is on the branch `portfolio-homepage`. After the GitHub account setup (section 1.2):

```bash
cd ~/project_datachurnbyak
git switch portfolio-homepage
git status                     # commit anything left: git add -A && git commit -m "..."
git push -u origin portfolio-homepage
gh pr create --fill            # then review and merge on GitHub
```

This merge also deletes the old `_site/` and `.sass-cache/` folders from the GitHub repo (they were build leftovers); that's expected.

### 6.3 Undo

| Situation | Command |
|---|---|
| Throw away unsaved edits to one file | `git restore <file>` |
| Undo the last commit but keep the edits | `git reset --soft HEAD~1` |
| A published change was wrong | `git revert <commit>` then `git push origin master` (makes a new commit that undoes it) |
| Bring back a deleted image | `git checkout master -- <path>` |

---

## 7. Keep the portfolio current (job-hunt routine)

- **Monthly:** one new post or project (ak-blog makes this a 20-minute job from an existing note).
- **When something changes:** update `index.md` (role, summary), `tabs/about.md` (experience, publications) and
  your CV PDF together, then LinkedIn and your GitHub profile to match.
- **Before sending the link to someone:** open the site on your phone, click every homepage button, check the
  newest post date.

---

## 8. Troubleshooting

| Problem | Likely cause and fix |
|---|---|
| `bundle: command not found` or "Could not find bundler 2.3.15" | Run the `export PATH=...` line from section 1.1 first, and use `bundle _2.3.15_ ...` |
| Build error mentioning `Liquid` | `{{` or `{%` in a post's code: wrap it in `{% raw %}` / `{% endraw %}` |
| Build error mentioning `YAML` | Front matter typo: a `:` inside an unquoted title, or tabs. Put text values in `"double quotes"` |
| New post doesn't show | Its `date` is in the future, or the file name lacks the `YYYY-MM-DD-` prefix, or it's in `_drafts/` |
| Image doesn't show | Wrong path: in posts `:folder/file.png` = `assets/img/posts/folder/file.png`; in projects use the full `/assets/...` path; names are case-sensitive on GitHub |
| `git push` says 403 / permission denied | Git is using the wrong account: see section 1.2 (Keychain entry, `gh auth login`) |
| Pushed, but the site didn't change | Check the Actions tab for a failed build; wait 2 minutes; hard-refresh |
| Lots of files show as changed with no edits | OneDrive or permissions: work only in `~/project_datachurnbyak`, and `git config core.fileMode false` |
| Port 4000 already in use | A preview is already running; open <http://localhost:4000> or stop it (`Ctrl+C` in its terminal) |
