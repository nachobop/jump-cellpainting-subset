#!/usr/bin/env python3
"""Turn data/selection.csv into a per-image manifest of S3 URIs and local paths.

For each selected plate, fetches its load_data.csv (about 5 MB, cached under data/load_data/),
keeps the selected wells and fields of view, and lists one image per channel.
Writes data/manifest.csv. Downloads no images.

  python scripts/04_build_manifest.py                      DNA channel, sites 1-3
  python scripts/04_build_manifest.py --sites 1 2 3 4 5 6 7 8 9 --channels DNA RNA ER AGP Mito
"""
import argparse
from pathlib import Path

import pandas as pd

import _setup  # noqa: F401
from jumpsub import DATA, ROOT
from jumpsub import s3 as S3

CHANNELS = ["DNA", "RNA", "ER", "AGP", "Mito"]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--selection", default=str(DATA / "selection.csv"))
ap.add_argument("--sites", nargs="+", type=int, default=[1, 2, 3])
ap.add_argument("--channels", nargs="+", default=["DNA"], choices=CHANNELS)
ap.add_argument("--out", default=str(DATA / "manifest.csv"))
a = ap.parse_args()

sel = pd.read_csv(a.selection, dtype=str)
client = None
rows = []
for (source, batch, plate), wells in sel.groupby(["source", "batch", "plate"], sort=True):
    local = DATA / "load_data" / source / batch / plate / "load_data.csv"
    if not local.exists():
        client = client or S3.client()
        uri = f"s3://{S3.BUCKET}/{S3.load_data_key(source, batch, plate)}"
        print(f"fetch  {plate} load_data.csv")
        S3.download(client, uri, local)
    ld = pd.read_csv(local, dtype=str)
    ld = ld[ld["Metadata_Well"].isin(wells["well"]) & ld["Metadata_Site"].astype(int).isin(a.sites)]
    info = wells.set_index("well")
    for r in ld.itertuples(index=False):
        r = r._asdict()
        for ch in a.channels:
            uri = r.get(f"URL_Orig{ch}")
            if not isinstance(uri, str):  # older layout: folder + file name columns
                uri = f"{r[f'PathName_Orig{ch}'].rstrip('/')}/{r[f'FileName_Orig{ch}']}"
            name = uri.rsplit("/", 1)[-1]
            path = Path("data/images") / source / batch / plate / r["Metadata_Well"] / r["Metadata_Site"] / ch / name
            w = info.loc[r["Metadata_Well"]]
            rows.append({"perturbation": w["perturbation"], "jcp": w["jcp"], "source": source,
                         "batch": batch, "plate": plate, "well": r["Metadata_Well"],
                         "site": int(r["Metadata_Site"]), "channel": ch, "s3_uri": uri,
                         "local_path": path.as_posix()})

man = pd.DataFrame(rows).sort_values(["perturbation", "plate", "well", "site", "channel"])
man.to_csv(a.out, index=False)
print(man.groupby(["perturbation", "channel"]).size().rename("images").to_string())
print(f"\nWrote {Path(a.out).relative_to(ROOT)}: {len(man)} images")
