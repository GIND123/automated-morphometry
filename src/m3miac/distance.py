"""The four distance estimators reported for every site.

=============  ==========================================================================
``surface``    exact triangle-to-triangle distance between marching-cubes surfaces (primary)
``vertex``     nearest vertex pair, as written in the concept note; never below ``surface``
``smooth``     exact distance after Gaussian anti-aliasing of both masks (sub-voxel estimate)
``voxel``      centre-to-centre Euclidean distance minus one voxel edge
=============  ==========================================================================
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi

from .surface import Closest, extract_mesh, surface_distance, vertex_distance

SMOOTH_SIGMA_VOX = 0.7


@dataclass(frozen=True)
class DistanceSet:
    surface: Closest
    vertex: float
    smooth: float
    voxel: float


def measure_distances(
    tooth: np.ndarray, canal: np.ndarray, spacing: np.ndarray, origin: np.ndarray
) -> DistanceSet:
    tooth_mesh = extract_mesh(tooth, spacing, origin)
    canal_mesh = extract_mesh(canal, spacing, origin)
    smooth_tooth = extract_mesh(tooth, spacing, origin, SMOOTH_SIGMA_VOX)
    smooth_canal = extract_mesh(canal, spacing, origin, SMOOTH_SIGMA_VOX)
    smooth = np.nan
    if not (smooth_tooth.empty or smooth_canal.empty):
        smooth = surface_distance(smooth_tooth, smooth_canal).distance
    return DistanceSet(
        surface=surface_distance(tooth_mesh, canal_mesh),
        vertex=vertex_distance(tooth_mesh, canal_mesh).distance,
        smooth=float(smooth),
        voxel=voxel_distance(tooth, canal, spacing),
    )


def min_distance(a: np.ndarray, b: np.ndarray, spacing: np.ndarray, origin: np.ndarray) -> float:
    """Exact surface distance with overlap counted as 0; NaN when either mask is empty."""
    if not a.any() or not b.any():
        return float("nan")
    if np.any(a & b):
        return 0.0
    return surface_distance(extract_mesh(a, spacing, origin), extract_mesh(b, spacing, origin)).distance


def voxel_distance(tooth: np.ndarray, canal: np.ndarray, spacing: np.ndarray) -> float:
    to_canal = ndi.distance_transform_edt(~canal, sampling=spacing)
    return float(max(to_canal[tooth].min() - spacing.min(), 0.0))


def signed_distance(mask: np.ndarray, spacing: np.ndarray) -> np.ndarray:
    """Signed distance to the mask boundary in mm, negative inside, zero midway between voxels."""
    half = float(np.min(spacing)) / 2
    outside = ndi.distance_transform_edt(~mask, sampling=spacing)
    inside = ndi.distance_transform_edt(mask, sampling=spacing)
    return np.where(mask, half - inside, outside - half)
