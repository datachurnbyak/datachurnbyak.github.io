---
name: ak-blog
description: Turn one of Amrit's ak-notes (Markdown notes in AK_Library/files/ak-notes, or any .md/.Rmd/.ipynb note) into a public blog post for datachurnbyak.github.io - converts the note's front matter and header line into Jekyll front matter, removes private details, rewrites it for readers, previews it, and publishes only on request. Use this whenever the user says "blog this", "post this note", "turn my note into a blog post", "write a post from my ak-note", "publish to datachurn", "add this to my blog / portfolio", names a note file and the blog in one breath, or asks to draft a post about something they already wrote a note on - even if they don't say "ak-note" or "skill".
---

# ak-blog: from an ak-note to a blog post

The notes are written for Amrit's future self: terse, full of private context (home server IPs, project nicknames,
work systems), and filed by a library category code. A post is for strangers: peers, students, hiring managers who
land on the portfolio. So this is a translation job with three parts, in this order of importance:

1. **Nothing private goes public.** A leaked IP, token or unpublished BCM result can't be taken back once pushed.
2. **Nothing gets invented.** Every number, command and claim in the post must come from the note (or the user).
3. **It reads well** for someone who never saw the note.

The site is a Jekyll site (Mr. Green theme) in the repo that contains this skill. The script
`scripts/note2post.py` does the mechanical part; you do the judgment.

## 1. Find the note

- The user gives a path, a title, or a topic. Notes live in
  `~/Library/CloudStorage/OneDrive-SouthDakotaStateUniversity-SDSU/learning_materials/AK_Library/files/ak-notes/`
  (names look like `2026-11-30-token-efficient-multi-agent-orchestration.md`). Search titles there with `grep -l`
  on the `title:` line. If several match, list them and ask which.
- OneDrive may keep a note cloud-only; reading it downloads it, which can take a moment.
- Read the whole note before doing anything else.
- **R Markdown / Jupyter:** convert first, then treat the `.md` as the note (its figure folder comes along):
  `Rscript -e 'rmarkdown::render("x.Rmd", output_format = rmarkdown::md_document(variant = "gfm", preserve_yaml = TRUE))'`
  or `jupyter nbconvert --to markdown x.ipynb`. Pass `--math` to the script for notes with equations.

**Fit check.** Some notes are personal plumbing (a home printer, the family server). Say plainly when a note looks
like a poor fit for a portfolio and why, and suggest what would make it work (e.g. "generalize it into 'driverless
printing on macOS'"). Go ahead if the user still wants it.

## 2. Make the draft

```bash
S=.claude/skills/ak-blog/scripts/note2post.py
python3 $S draft "<note path>" --dry-run                  # see the default slug, category and privacy hits first
python3 $S draft "<note path>" [--slug short-public-slug] [--category "R"] [--math]
```

It writes `_drafts/<slug>.md` and reports title, category, tags, thumbnail, word count and a privacy scan. What it
does, so you don't redo it:

- `title`/`created` → `title`/`date` (-0600); `lng_pair: id_<slug>`; author. A `# source note:` comment names the
  note file; `publish` removes it.
- Header line: `cat:` code → site category through `category_map.json` (edit that file to change the mapping);
  `#tags` → tags, with hyphens turned into spaces to match the older posts (`#multi-agent` → "multi agent");
  `##Shelf` → an extra tag.
- `## Summary` → the opening paragraph, wrapped in `<!-- outline-start -->…<!-- outline-end -->` (the theme uses
  that span as the excerpt on the blog list); its first paragraph also becomes `meta_description`.
- `**Failure/Diagnosis/Solution**` lines (4.x notes) → a Problem / Cause / Fix quote box.
- Local images → copied to `assets/img/posts/<slug>/`, paths rewritten to the theme's `:<slug>/file.png` form;
  the first one becomes the thumbnail. Missing images are listed.
- Code containing `{{` or `{%` is wrapped in `{% raw %}` (Jekyll would otherwise try to run it as Liquid).

Choose a short public slug up front when the note's title carries private or internal words, because the slug
becomes the URL (`/posts/<date>-<slug>`) and outlives later title edits.

## 3. Privacy pass (do this before polishing prose)

Start from the script's findings, then read the draft yourself: regexes miss names and context.

**Generalize without asking** (and list what you changed in your report):
- IPs, hostnames, usernames, ports of personal machines → `<server-ip>`, `user@server`, "a small Ubuntu box".
- Personal paths (`/Users/amritkoirala/...`) → `~/project/...`.
- Personal app or project nicknames that mean nothing to readers (Family Hot Pot, Code Quest) → a short description
  ("a family chores app", "a kids' coding book") unless the user wants to name them.

**Stop and ask** before keeping any of these, because only the user knows if they're public:
- Anything about BCM work: project names, datasets, collaborators, pipelines, results, unpublished findings.
- Patient, clinical or human-subject details of any kind.
- Names of real people other than published authors being cited.
- Security setup details beyond a generic how-to (which keys exist, what's exposed, sudo policy of a real machine).

**Never** publish secrets. A `high` finding (key, token, password) is removed, not generalized. The `publish`
command refuses to run while one is in the file.

## 4. Rewrite for readers

Edit `_drafts/<slug>.md` in place. Keep Amrit's voice: plain words, short sentences, first person, practical. Don't
make it salesy or add hype ("game-changer", "dive into").

Shape (adapt, don't force every heading):
- **Title**: what the reader gets, specific, no internal parentheticals.
  "Canon MF240 shows idle but prints nothing (PostScript driver)" → "When a network printer says 'idle' but prints
  nothing: driverless printing on macOS".
- **Opening** (inside the outline markers, 2–3 sentences): the problem and what the post gives the reader.
- **Context**: why this came up, in one short paragraph, with private specifics generalized.
- **The meat**: steps, code, tables, measurements, straight from the note. Keep commands and numbers exact.
- **Takeaways**: 3–5 bullets a reader can reuse.
- Optional **Further reading**: only links already in the note or on the site.

Rules that matter:
- Don't invent results, versions, citations or steps. If a reader would need something the note lacks, leave
  `<!-- TODO: ... -->` in the draft and ask the user.
- Cut what only helps the author: "paste this into the orchestrator brief", todo items, "the server currently lists
  2 keys".
- Headings are `##`/`###` (the theme prints the title as the H1). Tables, fenced code and `$$math$$` all work.
- Check `category` (one per post; the theme doesn't support several) and keep 3–6 lowercase tags. Categories the
  map produces: Statistics, R, Python, Bioinformatics, Projects, Tools & workflows, Learning, Papers, Ideas, Notes.
  The older posts also use Math.
- Link to related existing posts where it genuinely helps (`ls _posts`; links look like
  `[PCA](/posts/2022-02-15-PCA)`).
- **Thumbnail**: if the note has no figure, say so and suggest one the user could provide (a result plot, a diagram).
  Don't generate or download stock images. A post without `img:` still works; it just shows no picture in the list.

## 5. If it's a project result

When the note is a project or analysis result (category 1.x, or the user says so), offer to add a project page
too: a new file `_projects/<short-name>.md` (it gets its own page at `/projects/<short-name>/`). Copy the front
matter shape of an existing file there: `title`, `category` (one of the `type` ids listed in
`_data/content/projects/en.yml`), `excerpt`, `img` (a full path like `/assets/img/projects/x.jpg`), `date`, `order`,
and optionally `status: "In progress"`. The body is the case study: problem, data, method, one result figure, your
role, tools, and links to the post and the code. Add `featured: true` only if the user wants it on the homepage.

## 6. Check it

```bash
python3 .claude/skills/ak-blog/scripts/note2post.py scan _drafts/<slug>.md      # must have no high findings
export PATH="$HOME/.gem/ruby/2.6.0/bin:$PATH"
bundle _2.3.15_ exec jekyll build --drafts 2>&1 | grep -iE "error|warn|done in"
```

Then preview: start the `jekyll-drafts` server from `.claude/launch.json` (port 4001, builds with drafts into
`_site_drafts/`, about a minute) and open `http://localhost:4001/posts/<slug>`. `_config.yml` gives `_drafts` the
post layout and that URL; drafts are git-ignored and never reach the live site. Look at it as a reader: excerpt and thumbnail on
`/tabs/blog/`, code blocks, tables, math, images, links. Prefer `get_page_text` / `read_page` for checking text, and
one small screenshot for layout.

## 7. Hand over, then publish only when asked

Report briefly:
- the draft path and preview URL
- what you generalized or removed for privacy, and every question you need answered (the stop-and-ask items, TODOs)
- title, category, tags, thumbnail status

Publishing is the user's call. When they say so:

```bash
python3 .claude/skills/ak-blog/scripts/note2post.py publish _drafts/<slug>.md [--date YYYY-MM-DD]
```

That moves it to `_posts/<date>-<slug>.md` with today's date. Rebuild once to confirm, then commit just that post
(and its images under `assets/img/posts/<slug>/`) on a branch, not `master`. Don't push: pushing to the GitHub repo makes it live, so leave that to the user or do it only when
they ask in so many words.

The original note in AK_Library is never edited, moved or deleted.
