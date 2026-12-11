#!/usr/bin/env python3
"""Segment and measure nuclei in every downloaded DNA (Hoechst) image of data/manifest.csv.

Writes to outputs/:
  nuclei.csv       one row per nucleus: shape and DNA-intensity features, with plate/well/site
  images.csv       one row per field of view: nucleus count
  wells.csv        one row per well: median nucleus features
  comparison.csv   each perturbation against the first one in data/selection.csv, paired by plate
  crops/           one .npz per field: 64 x 64 single-nucleus crops (raw uint16) and their IDs
  overlays/        a few fields with nucleus outlines
  summary.png      example fields, single-nucleus crops and per-well nucleus area

  python scripts/06_segment_nuclei.py
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats

import _setup  # noqa: F401
from jumpsub import DATA, OUTPUTS, ROOT
from jumpsub import nuclei as N

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CROP = 64
FEATURES = ["area_px", "circularity", "solidity", "eccentricity", "dna_mean", "dna_integrated"]


def process(row: dict) -> tuple[dict, list[dict]]:
    dna = N.read_image(ROOT / row["local_path"])
    labels = N.segment(dna)
    nuc = N.measure_nuclei(labels, dna)
    stem = f"{row['plate']}_{row['well']}_s{row['site']}"
    crops = np.stack([N.crop(dna, n["centroid_y"], n["centroid_x"], CROP) for n in nuc]) if nuc \
        else np.zeros((0, CROP, CROP), np.float32)
    out = OUTPUTS / "crops" / row["perturbation"]
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / f"{stem}.npz", crops=crops.astype(np.uint16),
                        nucleus=np.array([n["nucleus"] for n in nuc], np.int32))
    if row["make_overlay"]:
        (OUTPUTS / "overlays").mkdir(parents=True, exist_ok=True)
        Image.fromarray(N.overlay(dna, labels)).save(OUTPUTS / "overlays" / f"{row['perturbation']}_{stem}.png")
    keys = {k: row[k] for k in ["perturbation", "jcp", "plate", "well", "site"]}
    return {**keys, "n_nuclei": len(nuc)}, [{**keys, **n} for n in nuc]


def compare(wells: pd.DataFrame, order: list[str]) -> pd.DataFrame:
    """Per plate: treatment well median / reference well median. Wilcoxon signed-rank on log ratios."""
    ref, rows = order[0], []
    for pert in order[1:]:
        for feat in ["area_px", "dna_integrated", "circularity"]:
            piv = wells[wells["perturbation"].isin([ref, pert])].pivot_table(
                index="plate", columns="perturbation", values=feat)
            piv = piv.dropna()
            ratio = piv[pert] / piv[ref]
            p = stats.wilcoxon(np.log(ratio)).pvalue if len(ratio) >= 5 else np.nan
            rows.append({"perturbation": pert, "reference": ref, "feature": f"median_{feat}",
                         "plates": len(ratio), "median_ratio": round(float(ratio.median()), 3),
                         "plates_ratio_gt_1": int((ratio > 1).sum()), "wilcoxon_p": p})
    return pd.DataFrame(rows)


def summary_figure(man, nuclei, wells, order, path):
    fig = plt.figure(figsize=(4 * len(order) + 4, 8.4), constrained_layout=True)
    gs = fig.add_gridspec(2, len(order) + 1, width_ratios=[1] * len(order) + [1.1])
    rng = np.random.default_rng(0)
    for i, pert in enumerate(order):
        # A: centre of one field with outlines
        first = sorted((OUTPUTS / "overlays").glob(f"{pert}_*.png"))
        ax = fig.add_subplot(gs[0, i])
        if first:
            a = np.asarray(Image.open(first[0]))
            h, w = a.shape[:2]
            ax.imshow(a[h // 4:3 * h // 4, w // 4:3 * w // 4])
            ax.set_title(f"{pert}: {first[0].stem.split('_', 1)[1]}", fontsize=10)
        ax.axis("off")
        # B: 6 x 6 random single-nucleus crops, each scaled to its own field's range
        tiles = []
        for f in sorted((OUTPUTS / "crops" / pert).glob("*.npz")):
            c = np.load(f)["crops"].astype(np.float32)
            if len(c):
                lo, hi = np.percentile(c, [1, 99.8])
                tiles += list(np.clip((c - lo) / max(hi - lo, 1), 0, 1))
        ax = fig.add_subplot(gs[1, i])
        if tiles:
            pick = rng.choice(len(tiles), size=min(36, len(tiles)), replace=False)
            grid = np.ones((6 * (CROP + 2), 6 * (CROP + 2)))
            for k, t in enumerate(pick):
                r, c = divmod(k, 6)
                grid[r * (CROP + 2):r * (CROP + 2) + CROP, c * (CROP + 2):c * (CROP + 2) + CROP] = tiles[t]
            ax.imshow(grid, cmap="gray", vmin=0, vmax=1)
        n = (nuclei["perturbation"] == pert).sum()
        ax.set_title(f"{pert}: random nuclei (n = {n:,})", fontsize=10)
        ax.axis("off")
    # C: per-well median nucleus area, lines join wells from the same plate
    ax = fig.add_subplot(gs[:, -1])
    piv = wells.pivot_table(index="plate", columns="perturbation", values="area_px")[order]
    for _, r in piv.iterrows():
        ax.plot(range(len(order)), r.values, color="0.75", lw=1, zorder=1)
    for i, pert in enumerate(order):
        ax.scatter(np.full(len(piv), i), piv[pert], s=28, zorder=2)
    ax.set_xticks(range(len(order)), order)
    ax.set_xlim(-0.5, len(order) - 0.5)
    ax.set_ylabel("median nucleus area per well (pixels)")
    ax.set_title("per-well medians; lines join wells on the same plate", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", default=str(DATA / "manifest.csv"))
    ap.add_argument("--selection", default=str(DATA / "selection.csv"))
    ap.add_argument("--overlays-per-perturbation", type=int, default=3)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    a = ap.parse_args()

    man = pd.read_csv(a.manifest)
    man = man[man["channel"] == "DNA"]
    present = man["local_path"].map(lambda p: (ROOT / p).exists())
    if not present.any():
        raise SystemExit("no DNA images found: run scripts/05_download.py --execute first")
    if (~present).any():
        print(f"skipping {(~present).sum()} DNA image(s) not downloaded")
    man = man[present].sort_values(["perturbation", "plate", "well", "site"]).copy()
    man["make_overlay"] = man.groupby("perturbation").cumcount() < a.overlays_per_perturbation
    order = list(dict.fromkeys(pd.read_csv(a.selection)["perturbation"])) if Path(a.selection).exists() \
        else sorted(man["perturbation"].unique())
    order = [p for p in order if p in set(man["perturbation"])]

    OUTPUTS.mkdir(exist_ok=True)
    with ProcessPoolExecutor(a.workers) as ex:
        results = list(ex.map(process, man.to_dict("records"), chunksize=4))
    images = pd.DataFrame([r[0] for r in results])
    nuclei = pd.DataFrame([n for r in results for n in r[1]])
    wells = nuclei.groupby(["perturbation", "jcp", "plate", "well"])[FEATURES].median().reset_index()
    wells = wells.merge(nuclei.groupby(["plate", "well"]).size().rename("n_nuclei").reset_index())
    images.to_csv(OUTPUTS / "images.csv", index=False)
    nuclei.to_csv(OUTPUTS / "nuclei.csv", index=False)
    wells.round(4).to_csv(OUTPUTS / "wells.csv", index=False)

    print(f"{len(images)} fields, {len(nuclei):,} nuclei")
    print(nuclei.groupby("perturbation")["area_px"].describe()[["count", "25%", "50%", "75%"]]
          .reindex(order).round(1).to_string())
    if len(order) > 1:
        comp = compare(wells, order)
        comp.to_csv(OUTPUTS / "comparison.csv", index=False)
        print("\n" + comp.to_string(index=False))
    summary_figure(man, nuclei, wells, order, OUTPUTS / "summary.png")
    print(f"\nWrote outputs/ (nuclei.csv, wells.csv, crops/, overlays/, summary.png)")


if __name__ == "__main__":
    main()
