#!/usr/bin/env python3
"""Download the JUMP metadata tables (about 16 MB) and build a local DuckDB database.

Each table is checked against the sha256 recorded in metadata_sources.tsv. NEWER means the
jump-cellpainting/datasets repository has updated that table since this repository was made;
the scripts still work, but well and plate counts can differ from the README.

  python scripts/01_get_metadata.py           fetch missing tables, check, build the database
  python scripts/01_get_metadata.py --force   re-download every table
"""
import argparse

import _setup  # noqa: F401
from jumpsub import DATA, DB, ROOT
from jumpsub.metadata import build_db, fetch_tables

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--force", action="store_true")
a = ap.parse_args()

tables = DATA / "metadata"
rows = fetch_tables(tables, ROOT / "metadata_sources.tsv", force=a.force)
for r in rows:
    print(f"{r['status']:<6} {r['file']:<26} {r['bytes']:>10,} bytes")
print(build_db(tables, DB).to_string(index=False))
print(f"\nDatabase: {DB.relative_to(ROOT)}")
