"""Propagation of boundary uncertainty into the distance and the contact label.

Two models are run because they answer different questions.

*Uniform shift* (protocol section 1.5) moves the whole boundary by +-k voxels. It describes a
systematic bias, such as one annotator tracing the cortical outline and another the lumen. For a
Euclidean structuring element dilation by r turns d into max(d - r, 0) exactly, so in the dilation
direction it repeats the threshold sweep; only erosion adds information.

*Random displacement* moves each boundary point by a smooth Gaussian field with a given SD and
correlation length. It describes annotator scatter and yields a contact probability per site.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import ndimage as ndi

from .config import PerturbConfig
from .distance import min_distance, signed_distance
from .site import Site
from .thresholds import in_contact


def shift_masks(mask: np.ndarray, voxels: tuple[int, ...], spacing: np.ndarray) -> dict[int, np.ndarray]:
    """Dilate (k > 0) or erode (k < 0) with a Euclidean ball of radius k voxel edges, for every k."""
    edge = float(np.min(spacing))
    shifted = {0: mask}
    if not mask.any():
        return dict.fromkeys(voxels, mask)
    if max(voxels) > 0:
        outside = ndi.distance_transform_edt(~mask, sampling=spacing)
        shifted |= {k: outside <= k * edge + 1e-6 for k in voxels if k > 0}
    if min(voxels) < 0:  # edge padding: a canal leaving the box is not eroded at the cut
        inside = ndi.distance_transform_edt(np.pad(mask, 1, mode="edge"), sampling=spacing)[1:-1, 1:-1, 1:-1]
        shifted |= {k: inside > -k * edge + 1e-6 for k in voxels if k < 0}
    return {k: shifted[k] for k in voxels}


def shift_rows(site: Site, config: PerturbConfig) -> list[dict[str, Any]]:
    spacing, origin = site.roi.spacing, site.roi.origin
    below_cervix = site.geometry.level > site.geometry.cervix_mm
    rows = []
    for target in config.targets:
        shifted = shift_masks(site.canal if target == "canal" else site.tooth, config.voxels, spacing)
        for k, mask in shifted.items():
            root, canal = (site.root, mask) if target == "canal" else (mask & below_cervix, site.canal)
            distance = min_distance(root, canal, spacing, origin)
            rows.append({"target": target, "voxels": k, "d_root_mm": distance})
    return rows


def noise_rows(
    site: Site,
    baseline_mm: float,
    config: PerturbConfig,
    conventions_mm: tuple[float, ...],
    seed: Any,
) -> list[dict[str, Any]]:
    """Monte Carlo distance under a correlated random displacement of the canal boundary.

    The distance between two surfaces is min over x of (distance to one + distance to the other),
    so the perturbed distance needs no new distance transform. The grid error of that estimator
    cancels by taking the change relative to the noise-free field.
    """
    if config.noise_replicates <= 0:
        return []
    spacing = site.roi.spacing
    to_root = np.maximum(signed_distance(site.root, spacing), 0)
    to_canal = signed_distance(site.canal, spacing)
    reach = baseline_mm + 1.0 + 4 * max(config.noise_sd_mm)
    index = np.argwhere(to_root + np.maximum(to_canal, 0) <= reach)
    pad = 2
    lo = np.maximum(index.min(axis=0) - pad, 0)
    hi = np.minimum(index.max(axis=0) + pad + 1, to_root.shape)
    box = tuple(slice(a, b) for a, b in zip(lo, hi, strict=True))
    to_root, to_canal = to_root[box], to_canal[box]
    reference = float((to_root + np.maximum(to_canal, 0)).min())

    rng = np.random.default_rng(seed)
    sigma = config.noise_length_mm / np.sqrt(2) / spacing
    distances = np.empty((len(config.noise_sd_mm), config.noise_replicates))
    for r in range(config.noise_replicates):
        field = smooth_field(rng, to_root.shape, sigma)
        for i, sd in enumerate(config.noise_sd_mm):
            moved = float((to_root + np.maximum(to_canal + sd * field, 0)).min())
            distances[i, r] = max(baseline_mm + moved - reference, 0.0)
    rows = []
    for sd, sample in zip(config.noise_sd_mm, distances, strict=True):
        row = {
            "noise_sd_mm": sd,
            "replicates": len(sample),
            "d_mean_mm": float(sample.mean()),
            "d_sd_mm": float(sample.std(ddof=1)) if len(sample) > 1 else 0.0,
        }
        for t in conventions_mm:
            row[f"p_contact_{t:g}mm"] = float(np.mean(in_contact(sample, t)))
        rows.append(row)
    return rows


def smooth_field(rng: np.random.Generator, shape: tuple[int, ...], sigma_vox: np.ndarray) -> np.ndarray:
    """Unit-variance Gaussian random field with a squared-exponential correlation."""
    pad = [int(np.ceil(3 * s)) for s in sigma_vox]
    white = rng.standard_normal([n + 2 * p for n, p in zip(shape, pad, strict=True)], dtype=np.float32)
    field = ndi.gaussian_filter(white, sigma_vox, mode="wrap", truncate=3.0)
    field = field[tuple(slice(p, p + n) for n, p in zip(shape, pad, strict=True))]
    gain = 1.0
    for s in sigma_vox:  # variance of white noise after a normalised discrete Gaussian
        x = np.arange(-int(3 * s + 0.5), int(3 * s + 0.5) + 1)
        w = np.exp(-(x**2) / (2 * s**2))
        gain *= np.sum((w / w.sum()) ** 2)
    return field / np.sqrt(gain)
