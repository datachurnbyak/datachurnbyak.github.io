"""Monthly conda downloads (defaults, conda-forge, bioconda) from Anaconda's public dataset.

Source: s3://anaconda-package-data/conda/monthly/YYYY/YYYY-MM.parquet (public, since 2017; each month is published a
few days after it ends), read over HTTPS with DuckDB so only the needed columns are fetched (about a minute).
Package list comes from fetch_downloads.py; conda names are bioconductor-<lower>, r-<lower>, or the PyPI name.
Writes data/conda_monthly.csv: month, repo, package, channel, downloads.

Run:  pip install duckdb   then   python3 fetch_conda.py
"""
import sys, urllib.error, urllib.request
from datetime import date
from pathlib import Path

import duckdb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fetch_downloads import PKGS, DATA  # noqa: E402  one package list for both scripts

PREFIX = {"Bioconductor": "bioconductor-", "CRAN": "r-", "PyPI": ""}
CONDA = {PREFIX[repo] + (p.lower() if PREFIX[repo] else p): p for repo, pkgs in PKGS.items() for p in pkgs}
BASE = "https://anaconda-package-data.s3.amazonaws.com/conda/monthly"
END = date.today().replace(day=1)  # current month is incomplete: excluded


def exists(url):
    try:
        urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=30)
        return True
    except urllib.error.HTTPError:
        return False


if __name__ == "__main__":
    months = [date(y, m, 1) for y in range(2017, END.year + 1) for m in range(1, 13) if date(y, m, 1) < END]
    urls = [f"{BASE}/{d.year}/{d:%Y-%m}.parquet" for d in months]
    missing = [u for u in urls if not exists(u)]
    urls = [u for u in urls if u not in missing]
    print("skipped (not published yet):", [u.rsplit("/", 1)[1] for u in missing])

    con = duckdb.connect()
    con.sql("INSTALL httpfs; LOAD httpfs; SET enable_progress_bar=false")
    names = ", ".join(f"'{v}'" for v in CONDA)
    url_list = ", ".join(f"'{u}'" for u in urls)
    rows = con.sql(f"""
        SELECT time || '-01' AS month, pkg_name, data_source AS channel, sum(counts) AS downloads
        FROM read_parquet([{url_list}], union_by_name = true)
        WHERE pkg_name IN ({names})
        GROUP BY ALL ORDER BY pkg_name, month, channel
    """).fetchall()

    out = Path(sys.argv[1]) if len(sys.argv) > 1 else DATA / "conda_monthly.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        f.write("month,repo,package,channel,downloads\n")
        for month, pkg, channel, n in rows:
            f.write(f"{month},conda,{CONDA[pkg]},{channel},{n}\n")
    print(con.sql(f"""SELECT package, min(month) AS first, max(month) AS last, sum(downloads) AS total
                      FROM read_csv('{out}') GROUP BY package ORDER BY total DESC"""))
    print(f"wrote {out}")
