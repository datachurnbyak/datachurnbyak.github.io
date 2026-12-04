# Package download trends (topic research)

Monthly download history for 15 omics packages across Bioconductor, CRAN, PyPI and conda, used to see which tools
and data types are growing when choosing blog topics. Not part of the site: Jekyll skips folders starting with `_`.

## Run

```bash
pip install duckdb                      # only fetch_conda.py needs it
python3 fetch_conda.py                  # ~1 min, writes data/conda_monthly.csv
python3 fetch_downloads.py              # ~1 min, writes data/downloads_monthly.csv (includes conda if present)
```

Run `fetch_conda.py` first so the combined file includes conda. To change packages, edit `PKGS` in
`fetch_downloads.py`; `fetch_conda.py` uses the same list. `data/` is not committed: rerun to refresh.

## Output

`data/downloads_monthly.csv`: `month, repo, package, downloads`, complete months only.
`data/conda_monthly.csv`: same plus `channel` (bioconda, conda-forge, anaconda).

## Sources and what each number means

| Repo | Source | Starts | Counts |
|---|---|---|---|
| Bioconductor | `bioconductor.org/packages/stats/bioc/<pkg>/<pkg>_stats.tab` | 2009 | **distinct IPs** per month |
| CRAN | `cranlogs.r-pkg.org` API | Oct 2012 | downloads from the Posit (RStudio) mirror only |
| PyPI | ClickHouse public PyPI dataset (`sql-clickhouse.clickhouse.com`, user `demo`), from PyPI's BigQuery logs | 2016 | all pip downloads, CI included |
| conda | Anaconda public dataset, `s3://anaconda-package-data/conda/monthly/` | 2017 | downloads from defaults, conda-forge, bioconda |

Package names on conda: Bioconductor → `bioconductor-<lowercase>`, CRAN → `r-<lowercase>`, Python → same name.

## Caveats

- **Automated traffic.** In Aug–Sep 2025 downloads jumped 3–12x on Bioconductor, CRAN and PyPI at once while
  Bioconductor's distinct IPs stayed flat, so it is repeated downloads by machines. That is why Bioconductor uses
  distinct IPs. CRAN, PyPI and conda have no IP counts, so treat single-month spikes with suspicion.
- **Conda is inflated by pipelines.** nf-core pipelines and container builds install from bioconda on every run
  (limma and DESeq2 show bursts in 2023 and 2026).
- **Compare trends within a repo, not sizes across repos.** Each source counts something different.
