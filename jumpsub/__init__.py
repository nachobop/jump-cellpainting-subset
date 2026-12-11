"""Fetch a small, well-defined subset of the JUMP Cell Painting images and segment nuclei."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUTPUTS = ROOT / "outputs"
DB = DATA / "jump_metadata.duckdb"
