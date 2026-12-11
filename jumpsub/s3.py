"""Anonymous, resumable access to the public Cell Painting Gallery bucket (JUMP, cpg0016)."""
from __future__ import annotations

import os
from pathlib import Path
from urllib.parse import urlparse

import boto3
from botocore import UNSIGNED
from botocore.config import Config

BUCKET = "cellpainting-gallery"
PREFIX = "cpg0016-jump"
CHUNK = 1 << 20


def client():
    """Unsigned S3 client: no AWS account needed. Set JUMP_NO_VERIFY_SSL=1 only if a corporate
    proxy breaks certificate checks."""
    verify = os.environ.get("JUMP_NO_VERIFY_SSL") != "1"
    cfg = Config(signature_version=UNSIGNED, retries={"max_attempts": 8, "mode": "standard"})
    return boto3.client("s3", config=cfg, verify=verify)


def split_uri(uri: str) -> tuple[str, str]:
    """s3://bucket/key or https://bucket.s3.amazonaws.com/key -> (bucket, key)."""
    p = urlparse(uri)
    if p.scheme == "s3":
        return p.netloc, p.path.lstrip("/")
    if p.scheme == "https":
        return p.netloc.split(".s3")[0], p.path.lstrip("/")
    raise ValueError(f"not an S3 URI: {uri}")


def load_data_key(source: str, batch: str, plate: str) -> str:
    """Per-plate table of image URLs and acquisition metadata."""
    return f"{PREFIX}/{source}/workspace/load_data_csv/{batch}/{plate}/load_data.csv"


def head_size(s3, uri: str) -> int | None:
    bucket, key = split_uri(uri)
    try:
        return int(s3.head_object(Bucket=bucket, Key=key)["ContentLength"])
    except Exception:  # missing object or network error: reported by the caller
        return None


def download(s3, uri: str, dest: Path, size: int | None = None) -> str:
    """Download to dest via dest.part, resuming a partial file with an HTTP Range request.
    Returns 'skipped', 'downloaded' or 'resumed'. Raises IOError if the final size is wrong."""
    bucket, key = split_uri(uri)
    if size is None:
        size = int(s3.head_object(Bucket=bucket, Key=key)["ContentLength"])
    if dest.exists() and dest.stat().st_size == size:
        return "skipped"
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    have = part.stat().st_size if part.exists() else 0
    if have > size:
        part.unlink()
        have = 0
    kw = {"Range": f"bytes={have}-"} if have else {}
    body = s3.get_object(Bucket=bucket, Key=key, **kw)["Body"]
    with open(part, "ab" if have else "wb") as f:
        for chunk in iter(lambda: body.read(CHUNK), b""):
            f.write(chunk)
    if part.stat().st_size != size:
        raise IOError(f"{dest.name}: got {part.stat().st_size} bytes, expected {size}")
    part.replace(dest)
    return "resumed" if have else "downloaded"
