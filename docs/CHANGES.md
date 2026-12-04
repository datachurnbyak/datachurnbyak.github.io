# Changes to the site (December 2026)

This file records everything changed from the original repo while turning the "online library" into a job-hunt
portfolio. **Baseline:** `master` at commit `63ba353` ("PCA post", 2022-08-17), the version live at
<https://datachurnbyak.github.io> when this work started.

**Where the work is:** branch `portfolio-homepage` in `~/project_datachurnbyak`. All the work listed below is
committed on that branch (`git log master..portfolio-homepage`). Nothing has been pushed, so the live site is unchanged until
the branch is merged into `master` and pushed (see [USER_GUIDE.md](USER_GUIDE.md)).

To see every change yourself: `git diff master --stat` (or `git diff master -- <file>` for one file).

---

## 1. Repository location and housekeeping

| Change | Why | Files |
|---|---|---|
| Working copy moved out of OneDrive to `~/project_datachurnbyak` (the OneDrive copy was left as it was) | OneDrive kept files as cloud-only placeholders and changed file permissions, which made git slow and showed 304 files as "modified" | (whole repo) |
| `git config core.fileMode false` in this copy | ignore the executable-bit changes OneDrive made | `.git/config` |
| Added `.gitignore`; stopped tracking build output and junk (225 files) | `_site/`, `.sass-cache/`, `.DS_Store` are rebuilt or useless; GitHub Pages builds the site itself | `.gitignore` |
| Build now skips `vendor/`, `.bundle`, caches, `.claude`, `_site_drafts` | local gem install broke the build otherwise | `_config.yml` (`exclude:`) |
| Local Ruby gems installed into `vendor/bundle` with bundler 2.3.15 | to build and preview on the Mac | `Gemfile.lock` (adds Mac platforms) |
| Preview server configs for Claude | one-call local preview (`jekyll` on port 4000, `jekyll-drafts` on 4001) | `.claude/launch.json` |
| `docs/` folder with this file and the user guide | not published (`docs` is in the build's exclude list) | `docs/` |

## 2. Homepage (portfolio landing page)

- Replaced the "Data science has become a fad…" essay with a portfolio layout: hero (name, role, one-line
  summary, buttons: View projects, Read the blog, About me, Email), a short bio, focus-area tags, featured
  project cards and the 3 latest posts.
- All homepage text lives in the front matter of `index.md` (`hero:`, `focus_areas:`, `featured_title:`).
- The hero photo shows only on phones; on wider screens the sidebar already shows it.
- Files: `index.md`, `_layouts/home.md`, `assets/_scss/home/portfolio.scss` (new), `assets/css/main.scss` (import).
- Fix along the way: "Latest posts" was empty because a theme include overwrote the post list variable.

## 3. Branding: your name first

| Before | After | File |
|---|---|---|
| Brand "Data churn by AK" (sidebar, footer, tab titles) | "Amrit Koirala" | `_data/owner.yml` (`brand`) |
| Sidebar logo (test tubes) | your headshot `assets/img/about/profile_pic.jpg` | `_data/conf/main.yml` (`side_nav_profile_img_path`) |
| Tab title "Data churn by AK - About" | "About \| Amrit Koirala"; homepage "Amrit Koirala \| Bioinformatician" | `_includes/default/header/header.html`, `index.md` (`title`) |
| Sidebar subtitle "Data blogs" | "Bioinformatics & data science" | `_data/lang/en.yml` |
| Menu "Notes" / "Notebooks" | "Blog" (page title "Data churn blog") / "Projects" | `_data/lang/en.yml` |
| About subtitle "Bioinformatics and data science enthusiastic" | "Bioinformatician · Baylor College of Medicine" | `_data/lang/en.yml` |
| Link-preview image pointed to a missing `about.jpg` | your headshot | `_data/conf/main.yml` (`schema_markup_*_img`) |
| Footer "© 2022" | "© 2022 - 2026" (end year added automatically) | `_data/conf/main.yml` |

## 4. Navigation

- Side menu is now **Home, Blog, Archive, Projects, About**. "Links" was removed from the menu
  (`_data/conf/main.yml`, commented out, so easy to restore).
- The Links page still exists at `/tabs/links.html`, retitled **Resources**, and is linked from the footer
  (`_includes/default/footer.html`, `_data/lang/en.yml`).
- `tabs/links.md` also holds two links you had added before this work (ML book, ComplexHeatmap).

## 5. Projects: one page per project

- Projects moved from a long YAML list in `_data/content/projects/en.yml` to a Jekyll collection: one Markdown file
  per project in `_projects/`. Each gets its own URL, e.g. `/projects/statistics-the-intuitive-way/`.
- `_data/content/projects/en.yml` now only holds the Projects page header and the category list.
- New layout for a single project: `_layouts/project.md`. The Projects page (`_layouts/projects.md`) and the
  homepage's featured cards read from `_projects/`. New fields: `featured: true` (show on homepage), `status`
  (shows a badge), `order` (sort order).
- The 3 thin projects (Visualization in R, Python for R users, Bioinformatics) carry an "In progress" badge.
- Links inside project text were fixed for their new location (`../posts/…` → `/posts/…`); the broken DGCA link
  (`/posts/2022-07-01-html_insidemd`, a 404) became plain text.
- Project pages were added to the sitemap (`_layouts/xml/sitemap.liquid`) and `_config.yml` (`collections:`).
- Styles: `assets/_scss/projects/project-container.scss`.

## 6. Blog posts

- All 12 posts: time zone in `date`/`meta_modify_date` changed from the theme sample `+0900` to `-0600`
  (Houston). URLs did not change (they come from the file names).
- Removed the first heading where it repeated the post title (Expected value, Objects in R, PCA, Simple linear
  regression).
- Comments (Disqus) turned off: `_data/conf/posts.yml` `comments.enable: false`. This also removes the
  "0 Comments Comments" counters and the consent box.
- Every post now ends with "Questions or ideas about this post? Email me or connect on LinkedIn." and
  "← Older / Newer →" links with post titles, replacing the numbered pager
  (`_includes/post_common/post-footer.html` new, `_layouts/post.md`, `assets/_scss/post/post-footer.scss` new,
  `_data/conf/posts.yml` `pager_navigation_post`).
- The floating "Contents" box no longer covers the sidebar: it sits top-right on screens 1400 px and wider and is
  hidden on smaller ones (`assets/_scss/post/table-of-contents.scss`, `assets/js/_js/post/table-of-contents-init.js`).

## 7. Other settings

- Cookie consent banner turned off (`_data/conf/main.yml`): the site has no analytics, so it only added friction.
  Turn it back on if you add Google Analytics.
- Local drafts: `_drafts/` gets the post layout and the address `/posts/<slug>` in local previews only
  (`_config.yml` defaults); `_drafts/` is git-ignored and never published.

## 8. Images

| Change | Size |
|---|---|
| Project thumbnails `python.svg`, `R.svg`, `bioinformatics.svg` (SVG files wrapping large photos) replaced by JPEGs | 3.0 MB + 1.1 MB + 1.0 MB → 40 KB + 50 KB + 108 KB |
| `assets/img/posts/builtinPython.jpg` resized 3320 → 1600 px | 1.3 MB → 120 KB |
| Deleted unused images: `projects-heading.jpg`, `projects-headingOld.jpg`, `home-heading.jpg`, `home-headingOld.jpg`, `NCBIstat.svg`, `about_old.jpg`, `project1_thumb.jpg`, `project2_thumb.jpg` (plus the 3 SVGs above) | about 6 MB in total |

Deleted files are still in git history: `git checkout master -- <path>` brings one back.

## 9. Blog-writing skill (ak-blog)

A Claude Code skill in `.claude/skills/ak-blog/` turns an ak-note from `AK_Library/files/ak-notes/` into a post
draft: front matter from the note's header line, privacy scan, rewrite for readers, local preview, and publishing
only on request. Files: `SKILL.md` (instructions), `scripts/note2post.py` (the mechanical conversion and privacy
scan), `category_map.json` (library category → blog category). How to use it: [USER_GUIDE.md](USER_GUIDE.md).

A test draft made with it is waiting in `_drafts/token-efficient-multi-agent-orchestration.md` (local only).

## 10. Writing new posts from a topic (ak-blog-writer)

A second skill in `.claude/skills/ak-blog-writer/` writes new posts in the style of the published ones: simulate
data with a known answer, show the common method fail, explain why, fix it, check on public data. Posts are written
as R Markdown in `_rmd/<slug>.Rmd` and knitted by `scripts/knit_post.R` into `_drafts/<slug>.md`, with figures in
`assets/img/posts/<slug>/`, so every output in a post is real. `references/style-guide.md` describes the house
style; `assets/post-template.Rmd` is the starting skeleton. `docs/blog-topics.md` holds 10 multi-omics topic ideas.
`.gitignore` now skips `_rmd/data/` (downloaded data) and knit caches.

Drafts so far (sources in `_rmd/`, knitted drafts in `_drafts/`, figures in `assets/img/posts/<slug>/`):
topic 1 `concatenated-pca-multiomics` (test, real-data section still to do) and topic 2
`missing-values-proteomics-imputation` (complete draft, uses the public CPTAC study 6 spike-in data).

## 11. Research for posts lives outside this repo

Research materials for choosing and backing up posts are kept in `~/blog-research/`, a separate local git repository,
so nothing there can be published by accident. The first study, `download-trends/`, pulls the monthly download history
of 15 omics packages from Bioconductor (distinct IPs), CRAN, PyPI and conda. It was briefly in this repo as
`_research/download-trends/` (commit `d02a330`) and has been moved out. The topic backlog stays here in
`docs/blog-topics.md`, because the ak-blog-writer skill reads it.

## Not changed (still to do, needs your input)

- About page: Experience section (BCM), skills, CV download, publications with DOI links, the Socrates opening.
- CV PDF (`assets/files/cv.pdf`).
- Real case studies for projects (e.g. the GeneExp_Rshiny app, the 2021 *Microorganisms* nitrogenase paper).
- Twitter/X icon: keep or remove (`_data/owner.yml` `contacts`).
- GitHub profile: website link, profile README, pinned repos.
- GitHub accounts: convert `datachurnbyak` to an organization with your personal account as owner, so you can push.
