#!/usr/bin/env python3
"""Search JUMP perturbations and see how many wells and plates each was imaged in.

Matches gene symbols (ORF and CRISPR), control names, compound InChIKeys and JCP2022 IDs.
The JUMP tables have no common names for most compounds: look up a compound's InChIKey
(for example on PubChem) and search for that.

  python scripts/02_find.py AMG900 DMSO
  python scripts/02_find.py PLK1 --exact
  python scripts/02_find.py JCP2022_037716
"""
import argparse

import duckdb
import pandas as pd

import _setup  # noqa: F401
from jumpsub import DB
from jumpsub.metadata import search

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("terms", nargs="+")
ap.add_argument("--exact", action="store_true", help="whole-name match instead of substring")
ap.add_argument("--limit", type=int, default=25)
a = ap.parse_args()

with duckdb.connect(str(DB), read_only=True) as con:
    hits = search(con, a.terms, exact=a.exact)
with pd.option_context("display.width", 200, "display.max_colwidth", 40):
    for term, df in hits.groupby("query", sort=False):
        print(f"\n{term}: {len(df)} match(es)")
        print(df.drop(columns="query").head(a.limit).to_string(index=False))
