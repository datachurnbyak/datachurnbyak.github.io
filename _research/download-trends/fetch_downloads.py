"""Monthly lifetime download counts for omics packages on Bioconductor, CRAN and PyPI.

Sources
  Bioconductor  bioconductor.org/packages/stats/bioc/<pkg>/<pkg>_stats.tab   (since 2009; distinct IPs per month)
  CRAN          cranlogs.r-pkg.org daily API                                 (since Oct 2012, Posit/RStudio mirror only)
  PyPI          ClickHouse public PyPI dataset (sql-clickhouse.clickhouse.com, user demo), from PyPI's BigQuery logs
Writes data/downloads_monthly.csv: month, repo, package, downloads (complete months only).
If data/conda_monthly.csv exists (from fetch_conda.py), its rows are added as repo "conda", summed over channels.

Run:  python3 fetch_downloads.py        (standard library only)
"""
import csv, json, sys, urllib.request
from collections import defaultdict
from datetime import date
from pathlib import Path

PKGS = {
    "Bioconductor": ["limma", "DESeq2", "mixOmics", "MOFA2", "MSstats"],
    "CRAN": ["Seurat", "WGCNA", "FactoMineR", "pheatmap", "imputeLCMD"],
    "PyPI": ["scanpy", "anndata", "mudata", "mofapy2", "pyteomics"],
}
DATA = Path(__file__).resolve().parent / "data"
END = date.today().replace(day=1)  # first day of the current, incomplete month: excluded
MONTHS = {m: i for i, m in enumerate(
    "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split(), 1)}


def get(url, data=None):
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "download-trends-script"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read().decode()


def bioc(pkg):
    rows = csv.DictReader(get(f"https://bioconductor.org/packages/stats/bioc/{pkg}/{pkg}_stats.tab").splitlines(),
                          delimiter="\t")
    for r in rows:
        if r["Month"] in MONTHS:
            # distinct IPs, not Nb_of_downloads: from Aug 2025 downloads jump 3-12x from the same IPs (automated)
            yield date(int(r["Year"]), MONTHS[r["Month"]], 1), int(r["Nb_of_distinct_IPs"])


def cran(pkg):
    out = defaultdict(int)
    for start, end in [("2012-10-01", "2019-12-31"), ("2020-01-01", str(END))]:  # API limits range size
        for rec in json.loads(get(f"https://cranlogs.r-pkg.org/downloads/daily/{start}:{end}/{pkg}"))[0]["downloads"]:
            d = date.fromisoformat(rec["day"])
            out[d.replace(day=1)] += rec["downloads"]
    return out.items()


def pypi(pkg):
    sql = (f"SELECT month, sum(count) FROM pypi.pypi_downloads_per_month "
           f"WHERE project = '{pkg}' GROUP BY month ORDER BY month FORMAT TSV")
    for line in get("https://sql-clickhouse.clickhouse.com/?user=demo", sql.encode()).splitlines():
        m, n = line.split("\t")
        yield date.fromisoformat(m), int(n)


def conda_rows(path):
    """Conda totals per month and package, summed over channels."""
    totals = defaultdict(int)
    with open(path) as f:
        for r in csv.DictReader(f):
            totals[(r["month"], r["package"])] += int(r["downloads"])
    for (month, pkg), n in sorted(totals.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        yield [month, "conda", pkg, n]


FETCH = {"Bioconductor": bioc, "CRAN": cran, "PyPI": pypi}

if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else DATA / "downloads_monthly.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["month", "repo", "package", "downloads"])
        for repo, pkgs in PKGS.items():
            for pkg in pkgs:
                rows = sorted((d, n) for d, n in FETCH[repo](pkg) if d < END)
                # drop leading zero months (before the package existed)
                while rows and rows[0][1] == 0:
                    rows.pop(0)
                for d, n in rows:
                    w.writerow([d.isoformat(), repo, pkg, n])
                print(f"{repo:13s} {pkg:12s} {rows[0][0]} .. {rows[-1][0]}  total {sum(n for _, n in rows):>12,}")
        conda = DATA / "conda_monthly.csv"
        if conda.exists():
            w.writerows(conda_rows(conda))
            print(f"added conda rows from {conda.name}")
        else:
            print("no data/conda_monthly.csv: run fetch_conda.py first to include conda")
    print(f"wrote {out}")
