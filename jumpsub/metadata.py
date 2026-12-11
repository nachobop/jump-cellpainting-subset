"""JUMP metadata: fetch the normalized tables from the jump-cellpainting/datasets repository,
load them into DuckDB, search perturbations and pick plate-matched wells."""
from __future__ import annotations

import csv
import hashlib
import time
import urllib.request
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

BASE_URL = "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/"
TABLES = {
    "plate": "plate.csv.gz",
    "well": "well.csv.gz",
    "compound": "compound.csv.gz",
    "compound_source": "compound_source.csv.gz",
    "orf": "orf.csv.gz",
    "crispr": "crispr.csv.gz",
    "perturbation_control": "perturbation_control.csv",
    "microscope_config": "microscope_config.csv",
    "microscope_filter": "microscope_filter.csv",
    "cellprofiler_version": "cellprofiler_version.csv",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _get(url: str, dest: Path) -> None:
    tmp = dest.with_name(dest.name + ".part")
    for attempt in range(1, 4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            tmp.replace(dest)
            return
        except OSError as e:
            print(f"   attempt {attempt} failed: {e}")
            time.sleep(3 * attempt)
    raise IOError(f"could not download {url}")


def fetch_tables(dest: Path, recorded: Path, force: bool = False) -> list[dict]:
    """Download missing tables and compare each with the checksum recorded in this repository.
    status: OK (same file as recorded), NEWER (upstream has changed since), NEW (nothing recorded)."""
    dest.mkdir(parents=True, exist_ok=True)
    known = {}
    if recorded.exists():
        known = {r["file"]: r["sha256"] for r in csv.DictReader(open(recorded), delimiter="\t")}
    rows = []
    for name in TABLES.values():
        path = dest / name
        if force or not path.exists():
            print(f"fetch  {name}")
            _get(BASE_URL + name, path)
        digest = sha256(path)
        status = "NEW" if name not in known else ("OK" if known[name] == digest else "NEWER")
        rows.append({"file": name, "bytes": path.stat().st_size, "sha256": digest, "status": status})
    return rows


def build_db(tables_dir: Path, db_path: Path) -> pd.DataFrame:
    """One DuckDB table per metadata file, all columns as text (identifiers keep leading zeros)."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    out = []
    with duckdb.connect(str(db_path)) as con:
        for table, name in TABLES.items():
            path = str((tables_dir / name).resolve()).replace("'", "''")
            con.execute(f"CREATE OR REPLACE TABLE {table} AS "
                        f"SELECT * FROM read_csv('{path}', header=true, all_varchar=true)")
            n = con.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
            out.append({"table": table, "rows": n})
    return pd.DataFrame(out)


PERTURBATIONS_SQL = """
    SELECT 'compound' AS modality, Metadata_JCP2022 AS jcp, NULL AS symbol,
           Metadata_InChIKey AS name FROM compound
    UNION ALL SELECT 'orf', Metadata_JCP2022, Metadata_Symbol, Metadata_Symbol FROM orf
    UNION ALL SELECT 'crispr', Metadata_JCP2022, Metadata_Symbol, Metadata_Symbol FROM crispr
    UNION ALL SELECT 'control:' || Metadata_pert_type, Metadata_JCP2022, NULL, Metadata_Name
              FROM perturbation_control
"""


def search(con, terms: list[str], exact: bool = False) -> pd.DataFrame:
    """Find perturbations by gene symbol, control name, InChIKey or JCP2022 ID, with the number of
    wells and plates in which each one was imaged. Compound names other than the controls are not
    in the JUMP tables; search compounds by InChIKey."""
    frames = []
    for term in terms:
        cond = "lower(p.name) = lower(?) OR lower(p.jcp) = lower(?)" if exact else \
               "lower(p.name) LIKE lower(?) OR lower(p.jcp) = lower(?)"
        arg = term if exact else f"%{term}%"
        df = con.execute(f"""
            WITH p AS ({PERTURBATIONS_SQL})
            SELECT ? AS query, p.modality, p.jcp, p.name,
                   count(w.Metadata_Well) AS n_wells,
                   count(DISTINCT w.Metadata_Plate) AS n_plates,
                   string_agg(DISTINCT w.Metadata_Source, ',' ORDER BY w.Metadata_Source) AS sources
            FROM p LEFT JOIN well w ON w.Metadata_JCP2022 = p.jcp
            WHERE {cond}
            GROUP BY p.modality, p.jcp, p.name
            ORDER BY n_wells DESC, p.jcp
        """, [term, arg, term]).df()
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def resolve(con, items: list[str]) -> dict[str, str]:
    """Map each item (a JCP2022 ID or an exact control/gene name) to one JCP2022 ID."""
    out = {}
    for item in items:
        hits = search(con, [item], exact=True)
        hits = hits[hits["n_wells"] > 0]
        if hits.empty:
            raise SystemExit(f"'{item}' matches no imaged perturbation; try scripts/02_find.py")
        if hits["jcp"].nunique() > 1:
            raise SystemExit(f"'{item}' is ambiguous; use a JCP2022 ID:\n{hits.to_string(index=False)}")
        out[item] = hits["jcp"].iloc[0]
    return out


def plate_matched_wells(con, jcps: dict[str, str], source: str, plate_type: str | None,
                        n_plates: int, seed: int) -> pd.DataFrame:
    """Pick n_plates plates (from one source) that contain every requested perturbation, then one
    well per perturbation per plate. Treatment and control wells then come from the same plates,
    so plate effects do not masquerade as perturbation effects."""
    ids = list(jcps.values())
    wells = con.execute(f"""
        SELECT w.Metadata_Source AS source, p.Metadata_Batch AS batch, w.Metadata_Plate AS plate,
               p.Metadata_PlateType AS plate_type, w.Metadata_Well AS well, w.Metadata_JCP2022 AS jcp
        FROM well w JOIN plate p USING (Metadata_Source, Metadata_Plate)
        WHERE w.Metadata_Source = ? AND w.Metadata_JCP2022 IN ({','.join('?' * len(ids))})
        {"AND p.Metadata_PlateType = ?" if plate_type else ""}
        ORDER BY plate, well
    """, [source, *ids] + ([plate_type] if plate_type else [])).df()
    per_plate = wells.groupby("plate")["jcp"].nunique()
    plates = sorted(per_plate[per_plate == len(set(ids))].index)
    if not plates:
        raise SystemExit("no plate in this source/plate type contains all requested perturbations")
    rng = np.random.default_rng(seed)
    chosen = sorted(rng.choice(plates, size=min(n_plates, len(plates)), replace=False))
    picks = []
    names = {v: k for k, v in jcps.items()}
    for plate in chosen:
        for jcp in ids:
            pool = wells[(wells["plate"] == plate) & (wells["jcp"] == jcp)]
            row = pool.iloc[int(rng.integers(len(pool)))].to_dict()
            picks.append({**row, "perturbation": names[jcp]})
    print(f"{len(plates)} eligible plates; picked {len(chosen)}")
    return pd.DataFrame(picks)
