#!/usr/bin/env python3
"""Choose plate-matched wells for a set of perturbations.

Picks plates from one data source that contain every requested perturbation, then one well per
perturbation per plate, with a fixed seed. Writes data/selection.csv.

  python scripts/03_select_wells.py DMSO AMG900 --source source_4 --plate-type TARGET2 --plates 8
"""
import argparse

import duckdb

import _setup  # noqa: F401
from jumpsub import DATA, DB, ROOT
from jumpsub.metadata import plate_matched_wells, resolve

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("perturbations", nargs="+", help="control or gene names, or JCP2022 IDs")
ap.add_argument("--source", required=True, help="e.g. source_4")
ap.add_argument("--plate-type", help="e.g. TARGET2, COMPOUND, ORF, CRISPR")
ap.add_argument("--plates", type=int, default=8, help="number of plates to sample")
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--out", default=str(DATA / "selection.csv"))
a = ap.parse_args()

with duckdb.connect(str(DB), read_only=True) as con:
    jcps = resolve(con, a.perturbations)
    for k, v in jcps.items():
        print(f"{k:<20} {v}")
    sel = plate_matched_wells(con, jcps, a.source, a.plate_type, a.plates, a.seed)
sel.to_csv(a.out, index=False)
print(sel.to_string(index=False))
print(f"\nWrote {a.out.replace(str(ROOT) + '/', '')}: {len(sel)} wells")
