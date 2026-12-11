"""Nucleus segmentation and measurement on the Hoechst (DNA) channel of Cell Painting images.

Classical and parameter-light: percentile normalization, Gaussian smoothing, Otsu threshold,
hole filling, distance-transform watershed to split touching nuclei, then size and border filters.
"""
from __future__ import annotations

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage import feature, filters, measure, morphology, segmentation

PROPS = ["label", "area", "perimeter", "eccentricity", "solidity", "centroid", "bbox",
         "mean_intensity", "max_intensity"]


def read_image(path) -> np.ndarray:
    with Image.open(path) as im:
        a = np.asarray(im)
    if a.ndim == 3:
        a = a.mean(axis=2)
    return a.astype(np.float32)


def normalize(image: np.ndarray, low: float = 1, high: float = 99.8) -> np.ndarray:
    lo, hi = np.percentile(image, [low, high])
    if hi <= lo:
        lo, hi = float(image.min()), float(image.max())
    if hi <= lo:
        return np.zeros(image.shape, np.float32)
    return np.clip((image - lo) / (hi - lo), 0, 1).astype(np.float32)


def segment(dna: np.ndarray, min_area: int = 250, max_area: int = 25_000,
            min_distance: int = 10) -> np.ndarray:
    """Label image of nuclei (0 = background). Nuclei touching the image border are dropped."""
    smooth = filters.gaussian(normalize(dna), sigma=1.5, preserve_range=True)
    mask = smooth > filters.threshold_otsu(smooth)
    mask = morphology.remove_small_objects(mask, max_size=min_area - 1)
    mask = ndi.binary_fill_holes(mask)
    mask = morphology.opening(mask, morphology.disk(1))
    mask = segmentation.clear_border(mask)

    distance = ndi.distance_transform_edt(mask)
    peaks = feature.peak_local_max(distance, min_distance=min_distance, labels=measure.label(mask),
                                   exclude_border=False)
    markers = np.zeros(mask.shape, np.int32)
    markers[tuple(peaks.T)] = np.arange(1, len(peaks) + 1)
    labels = segmentation.watershed(-distance, markers, mask=mask) if len(peaks) else measure.label(mask)

    out = np.zeros(labels.shape, np.int32)
    keep = 0
    for r in measure.regionprops(labels):
        r0, c0, r1, c1 = r.bbox
        on_border = r0 == 0 or c0 == 0 or r1 == labels.shape[0] or c1 == labels.shape[1]
        if min_area <= r.area <= max_area and not on_border:
            keep += 1
            out[r.slice][r.image] = keep
    return out


def measure_nuclei(labels: np.ndarray, dna: np.ndarray) -> list[dict]:
    """Shape and DNA-intensity features per nucleus (pixels and raw camera units)."""
    rows = []
    for r in measure.regionprops(labels, intensity_image=dna):
        vals = dna[r.slice][r.image]
        rows.append({
            "nucleus": r.label,
            "area_px": int(r.area),
            "perimeter_px": round(float(r.perimeter), 2),
            "circularity": round(float(4 * np.pi * r.area / max(r.perimeter, 1) ** 2), 4),
            "eccentricity": round(float(r.eccentricity), 4),
            "solidity": round(float(r.solidity), 4),
            "dna_mean": round(float(vals.mean()), 2),
            "dna_integrated": round(float(vals.sum()), 1),
            "dna_cv": round(float(vals.std() / max(vals.mean(), 1.0)), 4),
            "centroid_y": round(float(r.centroid[0]), 1),
            "centroid_x": round(float(r.centroid[1]), 1),
        })
    return rows


def crop(image: np.ndarray, cy: float, cx: float, size: int) -> np.ndarray:
    """size x size window centred on (cy, cx), zero-padded at the image edge."""
    half = size // 2
    padded = np.pad(image, half)
    y, x = int(round(cy)) + half, int(round(cx)) + half
    return padded[y - half:y - half + size, x - half:x - half + size]


def overlay(dna: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """RGB uint8: contrast-stretched DNA in grey with nucleus outlines in yellow."""
    g = (normalize(dna, 1, 99.5) * 255).astype(np.uint8)
    rgb = np.stack([g, g, g], axis=-1)
    edges = segmentation.find_boundaries(labels, mode="inner")
    rgb[edges] = (255, 215, 0)
    return rgb
