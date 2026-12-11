#!/usr/bin/env python3
"""Download the images listed in data/manifest.csv from the public Cell Painting Gallery.

Without --execute this is a dry run: it asks S3 for every file's size and prints the total.
Downloads resume from partial files, skip files already complete, and check each file's size
against S3. Writes data/download_log.csv.

  python scripts/05_download.py             dry run
  python scripts/05_download.py --execute   download
"""
import argparse
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

import _setup  # noqa: F401
from jumpsub import DATA, ROOT
from jumpsub import s3 as S3

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--manifest", default=str(DATA / "manifest.csv"))
ap.add_argument("--execute", action="store_true")
ap.add_argument("--workers", type=int, default=8)
a = ap.parse_args()

man = pd.read_csv(a.manifest)
client = S3.client()
with ThreadPoolExecutor(a.workers) as ex:
    sizes = list(ex.map(lambda u: S3.head_size(client, u), man["s3_uri"]))
man["bytes"] = sizes
missing = man["bytes"].isna().sum()
have = [(ROOT / p).exists() and (ROOT / p).stat().st_size == s for p, s in zip(man["local_path"], sizes)]
print(f"{len(man)} images, {man['bytes'].sum() / 1e6:,.1f} MB; {sum(have)} already complete; "
      f"{missing} not found on S3")
if not a.execute:
    raise SystemExit("dry run: add --execute to download")


def fetch(row):
    if pd.isna(row.bytes):
        return "not found"
    try:
        return S3.download(client, row.s3_uri, ROOT / row.local_path, int(row.bytes))
    except Exception as e:  # report and carry on; a re-run resumes
        return f"failed: {e}"


with ThreadPoolExecutor(a.workers) as ex:
    man["status"] = list(ex.map(fetch, man.itertuples(index=False)))
man.to_csv(DATA / "download_log.csv", index=False)
print(man["status"].str.split(":").str[0].value_counts().to_string())
bad = ~man["status"].isin(["downloaded", "resumed", "skipped"])
if bad.any():
    raise SystemExit(f"{bad.sum()} image(s) not downloaded; see data/download_log.csv and re-run")
print("all images present and size-checked")
