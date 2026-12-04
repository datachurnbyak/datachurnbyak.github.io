#!/usr/bin/env Rscript
# Knit a post's R Markdown source into a Jekyll draft for datachurnbyak.github.io.
#
#   Rscript knit_post.R _rmd/<slug>.Rmd [--site <site root>] [--dev png|svg] [--publish-check]
#
# - figures go to <site>/assets/img/posts/<slug>/ and are linked as :<slug>/<file> (the theme's short form)
# - writes <site>/_drafts/<slug>.md, with the R Markdown `output:` block removed from the front matter
# - keeps the house conventions: ``` r chunks, output lines prefixed "##", $$ math, Liquid toggle tags untouched
# Every number and output line in the post comes from this run. Nothing is typed by hand.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || args[1] %in% c("-h", "--help")) {
  cat("usage: Rscript knit_post.R _rmd/<slug>.Rmd [--site DIR] [--dev png|svg]\n"); quit(status = 2)
}
opt <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
default_site <- normalizePath(file.path(script_dir, "..", "..", "..", ".."))
site <- normalizePath(opt("--site", default_site))
dev <- opt("--dev", "png")
rmd <- normalizePath(args[1], mustWork = TRUE)
slug <- tools::file_path_sans_ext(basename(rmd))
if (!grepl("^[a-z0-9-]+$", slug)) stop("file name must be the slug: lowercase letters, digits and hyphens")
if (!file.exists(file.path(site, "_config.yml"))) stop("not a Jekyll site: ", site)

fig_dir <- file.path(site, "assets", "img", "posts", slug)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
old <- list.files(fig_dir, full.names = TRUE)
if (length(old)) invisible(file.remove(old))  # stale figures from earlier knits

work <- file.path(tempdir(), paste0("knit-", slug))
dir.create(work, showWarnings = FALSE)
out_md <- file.path(work, paste0(slug, ".md"))

fmt <- rmarkdown::md_document(
  variant = "markdown_strict+tex_math_dollars+pipe_tables+backtick_code_blocks+raw_html",
  md_extensions = "-smart-implicit_figures",  # straight quotes (Liquid needs them); images stay ![](...)
  preserve_yaml = TRUE,
  pandoc_args = c("--wrap=preserve") # keep each Liquid tag on one line
)
# chunk options go through the format: render() resets anything set with opts_chunk$set() beforehand.
# no fig.align: it makes knitr write raw <img> HTML instead of a Markdown image
fmt$knitr$opts_chunk <- modifyList(as.list(fmt$knitr$opts_chunk), list(
  comment = "##", fig.path = paste0(fig_dir, "/"), dev = dev, dpi = 150,
  fig.width = 7, fig.height = 4.5, message = FALSE, warning = FALSE
))
t0 <- Sys.time()
rmarkdown::render(rmd, output_format = fmt, output_file = out_md, intermediates_dir = work,
                  knit_root_dir = dirname(rmd), envir = new.env(), quiet = TRUE)
secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))

md <- readLines(out_md, warn = FALSE)

# front matter: drop the rmarkdown `output:` block (and anything indented under it)
if (length(md) && md[1] == "---") {
  end <- which(md == "---")[2]
  fm <- md[2:(end - 1)]
  keep <- rep(TRUE, length(fm)); in_out <- FALSE
  for (i in seq_along(fm)) {
    if (grepl("^output:", fm[i])) { in_out <- TRUE; keep[i] <- FALSE; next }
    if (in_out && grepl("^\\s+", fm[i])) { keep[i] <- FALSE; next }
    in_out <- FALSE
  }
  md <- c("---", fm[keep], md[end:length(md)])
}

# figure links -> :<slug>/<file>
esc <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", paste0(fig_dir, "/"))
md <- gsub(esc, paste0(":", slug, "/"), md)
md <- gsub("<!-- -->", "", md, fixed = TRUE)
# figures: a stand-alone image with fig.cap gets the caption shown under it in italics (alt text alone is invisible)
img_re <- "^!\\[(.+)\\]\\((:[^)]+)\\)\\s*$"
out <- character(0)
for (line in md) {
  out <- c(out, line)
  if (grepl(img_re, line)) out <- c(out, "", paste0("*", sub(img_re, "\\1", line), "*"))
}
md <- out

# pandoc puts <!-- outline-start --> in a paragraph of its own; rejoin it to the text it introduces
i <- which(trimws(md) == "<!-- outline-start -->")
for (k in rev(i)) {
  j <- k + 1
  while (j <= length(md) && md[j] == "") j <- j + 1
  if (j <= length(md)) { md[j] <- paste0("<!-- outline-start -->", md[j]); md <- md[-(k:(j - 1))] }
}

dest <- file.path(site, "_drafts", paste0(slug, ".md"))
dir.create(dirname(dest), showWarnings = FALSE)
writeLines(md, dest)

body <- md[(which(md == "---")[2] + 1):length(md)]
n_chunks <- sum(grepl("^``` r$", body))
n_out <- sum(grepl("^    ## ", body))
figs <- list.files(fig_dir)
words <- length(strsplit(paste(gsub("^(```.*|    ##.*)$", "", body), collapse = " "), "\\s+")[[1]])
cat(sprintf("draft: %s\nfigures: %d in %s\ncode chunks: %d   output lines: %d   words (approx): %d   knit: %ds\n",
            sub(paste0(site, "/"), "", dest), length(figs), sub(paste0(site, "/"), "", fig_dir),
            n_chunks, n_out, words, secs))
if (any(grepl("“|”", body[grepl("\\{%", body)]))) cat("WARNING: curly quotes inside a Liquid tag\n")
if (any(grepl("^## Error|^    ## Error", body))) cat("WARNING: an R error was printed in the output; check it\n")
