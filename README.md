# jump-cellpainting-subset

J. Ignacio Gutierrez, PhD · [github.com/nachobop](https://github.com/nachobop)

Pull a small, well-defined subset of the JUMP Cell Painting images and segment nuclei, without downloading the whole dataset or needing an AWS account.

The JUMP dataset (Cell Painting Gallery, `cpg0016-jump`) holds images of U2OS cells under about 116,000 compounds and 22,000 gene perturbations, imaged in five channels by 12 data-generating centres. It is far too large to download for a focused question. These scripts go from a perturbation name to a plate-matched set of wells, the exact image files for those wells, checked downloads, and per-nucleus measurements.

## Steps

| Script | What it does |
|---|---|
| `01_get_metadata.py` | Downloads the JUMP metadata tables (16 MB) from [jump-cellpainting/datasets](https://github.com/jump-cellpainting/datasets) and loads them into a local DuckDB database. Each table is checked against the sha256 recorded in `metadata_sources.tsv`, so a later upstream change is reported rather than silently changing results. |
| `02_find.py` | Searches perturbations by gene symbol, control name, compound InChIKey or JCP2022 ID, and reports how many wells and plates each one was imaged in. |
| `03_select_wells.py` | Picks plates that contain every requested perturbation, then one well per perturbation per plate, with a fixed seed. Treated and control wells come from the same plates, so plate-to-plate variation does not pass for a treatment effect. |
| `04_build_manifest.py` | Fetches each selected plate's `load_data.csv` and lists the exact image file for every well, field of view and channel. |
| `05_download.py` | Dry run by default: asks S3 for every file's size and prints the total. With `--execute`, downloads in parallel, resumes partial files and checks every file's size. |
| `06_segment_nuclei.py` | Segments nuclei on the Hoechst (DNA) channel, measures shape and DNA content per nucleus, saves single-nucleus crops, summarises per well and compares each perturbation with the reference, paired by plate. |

## Example: DMSO against AMG900

AMG900 is an Aurora kinase inhibitor and one of JUMP's compound positive controls. Cells that fail to divide become large and polyploid, so their nuclei should be bigger and hold more DNA. That makes it a good check that the whole chain, from selection to segmentation, measures what it should.

The run below used 8 TARGET2 plates from source_4, with one DMSO and one AMG900 well per plate and 3 fields per well: 48 images and 5,464 nuclei. AMG900 wells had about a quarter as many nuclei per field (1,096 against 4,368), as expected when cells stop dividing.

| AMG900 against DMSO, per plate | Median ratio | Plates where AMG900 is higher | Wilcoxon p (8 plates) |
|---|---|---|---|
| Nucleus area | 1.97 | 8 of 8 | 0.008 |
| Integrated DNA intensity | 2.45 | 7 of 8 | 0.04 |
| Circularity | 0.88 | 0 of 8 | 0.008 |

With 8 paired plates, 0.008 is the smallest p-value the signed-rank test can give.

![DMSO and AMG900 fields with nucleus outlines, random single-nucleus crops, and per-well median nucleus area joined by plate](docs/example_dmso_amg900.png)

## Quick start

Python 3.12 or newer.

```
git clone https://github.com/nachobop/jump-cellpainting-subset.git
cd jump-cellpainting-subset
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python scripts/01_get_metadata.py
python scripts/02_find.py AMG900 DMSO
python scripts/03_select_wells.py DMSO AMG900 --source source_4 --plate-type TARGET2 --plates 8
python scripts/04_build_manifest.py
python scripts/05_download.py
python scripts/05_download.py --execute
python scripts/06_segment_nuclei.py
```

The example downloads 48 DNA images (about 110 MB). `04_build_manifest.py --channels DNA RNA ER AGP Mito` adds the other four Cell Painting channels, and `--sites` sets the fields of view per well.

## Outputs

| File | Contents |
|---|---|
| `data/selection.csv` | chosen wells: source, batch, plate, plate type, well, JCP2022 ID |
| `data/manifest.csv` | one row per image: S3 URI and local path |
| `data/download_log.csv` | download status per image |
| `outputs/nuclei.csv` | one row per nucleus: area, perimeter, circularity, eccentricity, solidity, DNA mean, integrated and CV, centroid |
| `outputs/wells.csv` | per-well medians and nucleus counts |
| `outputs/comparison.csv` | per-plate ratio of each perturbation to the reference, Wilcoxon signed-rank test across plates |
| `outputs/crops/` | 64 × 64 single-nucleus crops (raw 16-bit) per field, ready for a model |
| `outputs/overlays/`, `outputs/summary.png` | segmentation outlines and the summary figure |

## Limits

- Segmentation is classical (smoothing, Otsu threshold, distance-transform watershed) and needs no GPU. It was tuned on source_4 images (20×, about 0.6 µm per pixel). Very crowded fields or other sources may need the size limits adjusted, or a learned model such as Cellpose or StarDist.
- Single-nucleus crops are a fixed 64 pixels (about 38 µm). The largest polyploid nuclei extend past the crop edge; use a bigger crop for those.
- Apart from the controls, JUMP lists compounds by InChIKey, not by common name. Look up the InChIKey (for example on PubChem) and search for that.
- The metadata tables are read from the `main` branch of jump-cellpainting/datasets. `01_get_metadata.py` reports any table that has changed since the checksums here were recorded.

## Data and credit

- Images: Cell Painting Gallery, `cpg0016-jump`, on the Registry of Open Data on AWS, released under CC0 1.0. Chandrasekaran et al. (2023) JUMP Cell Painting dataset: morphological impact of 136,000 chemical and genetic perturbations. *bioRxiv* [doi:10.1101/2023.03.23.534023](https://doi.org/10.1101/2023.03.23.534023). Weisbart et al. (2024) Cell Painting Gallery: an open resource for image-based profiling. [arXiv:2402.02203](https://arxiv.org/abs/2402.02203).
- Metadata: [jump-cellpainting/datasets](https://github.com/jump-cellpainting/datasets).
- Code: MIT license (see `LICENSE`).
