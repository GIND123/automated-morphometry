"""Canal centreline and the length of canal lying within a distance of the tooth."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.graph import MCP_Geometric

from .surface import Mesh
from .thresholds import in_contact

_STEP = 0.3  # mm, centreline sampling


@dataclass(frozen=True)
class Centreline:
    points: np.ndarray  # (n, 3) mm, equally spaced
    arc: np.ndarray  # cumulative length, mm

    @property
    def length_mm(self) -> float:
        return float(self.arc[-1]) if len(self.arc) else 0.0

    def tangent(self, i: int, half_window: int = 5) -> np.ndarray:
        a, b = max(i - half_window, 0), min(i + half_window, len(self.points) - 1)
        vector = self.points[b] - self.points[a]
        norm = np.linalg.norm(vector)
        return vector / norm if norm > 0 else np.array([0.0, 1.0, 0.0])


def main_component(mask: np.ndarray, keep_fraction: float = 0.2) -> tuple[np.ndarray, int]:
    """Drop specks: keep components of at least ``keep_fraction`` of the largest one."""
    labelled, n = ndi.label(mask, structure=np.ones((3, 3, 3)))
    if n <= 1:
        return mask, n
    sizes = np.bincount(labelled.ravel())
    sizes[0] = 0
    return np.isin(labelled, np.flatnonzero(sizes >= keep_fraction * sizes.max())), n


def largest_component(mask: np.ndarray) -> tuple[np.ndarray, float]:
    """Largest 26-connected component and the mass fraction outside it."""
    labelled, n = ndi.label(mask, structure=np.ones((3, 3, 3)))
    if n == 0:
        return mask, 0.0
    sizes = np.bincount(labelled.ravel())
    sizes[0] = 0
    return labelled == np.argmax(sizes), float(1 - sizes.max() / sizes.sum())


def centreline(canal: np.ndarray, spacing: np.ndarray, origin: np.ndarray) -> Centreline:
    """Minimum-cost path between the two geodesically farthest ends, repelled from the walls."""
    component, _ = largest_component(canal)
    index = np.argwhere(component)
    lo = index.min(axis=0)
    box = np.pad(component[tuple(slice(a, b + 1) for a, b in zip(lo, index.max(axis=0), strict=True))], 1)
    depth = ndi.distance_transform_edt(box, sampling=spacing)
    cost = np.where(box, 1.0, -1.0)  # negative cost is impassable
    seed = tuple(np.unravel_index(np.argmax(depth), depth.shape))
    end_a = _farthest(cost, box, seed, spacing)
    end_b = _farthest(cost, box, end_a, spacing)
    weighted = np.where(box, 1.0 / (depth + 0.05) ** 2, -1.0)
    finder = MCP_Geometric(weighted, sampling=tuple(spacing))
    finder.find_costs([end_a], [end_b])
    path = np.array(finder.traceback(end_b), dtype=float)
    points = (path - 1 + lo + origin) * spacing
    if len(points) > 5:
        points = ndi.gaussian_filter1d(points, 2.0, axis=0, mode="nearest")
    return _resample(points)


def _farthest(cost: np.ndarray, box: np.ndarray, seed: tuple[int, ...], spacing: np.ndarray) -> tuple:
    reached, _ = MCP_Geometric(cost, sampling=tuple(spacing)).find_costs([seed])
    reached = np.where(box & np.isfinite(reached), reached, -1)
    return tuple(int(i) for i in np.unravel_index(np.argmax(reached), reached.shape))


def _resample(points: np.ndarray) -> Centreline:
    step = np.linalg.norm(np.diff(points, axis=0), axis=1)
    arc = np.concatenate([[0.0], np.cumsum(step)])
    keep = np.concatenate([[True], step > 1e-9])
    arc, points = arc[keep], points[keep]
    if len(points) < 2:
        return Centreline(points, np.zeros(len(points)))
    samples = np.linspace(0, arc[-1], max(round(arc[-1] / _STEP) + 1, 2))
    return Centreline(np.stack([np.interp(samples, arc, points[:, k]) for k in range(3)], 1), samples)


def distance_profile(line: Centreline, canal_mesh: Mesh, tooth_mesh: Mesh) -> np.ndarray:
    """Smallest tooth distance of the canal wall at each centreline sample (NaN where no wall maps)."""
    to_tooth, _ = cKDTree(tooth_mesh.vertices).query(canal_mesh.vertices)
    _, station = cKDTree(line.points).query(canal_mesh.vertices)
    profile = np.full(len(line.points), np.inf)
    np.minimum.at(profile, station, to_tooth)
    return np.where(np.isfinite(profile), profile, np.nan)


def apposition_length(line: Centreline, profile: np.ndarray, threshold_mm: float) -> float:
    """Arc length of canal whose wall comes within ``threshold_mm`` of the tooth."""
    if len(line.arc) < 2:
        return 0.0
    step = line.arc[1] - line.arc[0]
    return float(np.count_nonzero(in_contact(profile, threshold_mm)) * step)
