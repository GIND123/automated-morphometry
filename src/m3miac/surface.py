"""Marching-cubes surfaces and exact triangle-mesh distance.

A nearest-neighbour query over two *vertex* sets only bounds the surface distance from above. The
exact minimum between two triangulated surfaces is attained either vertex-to-face or edge-to-edge,
and both are evaluated here on the few triangle pairs that can still beat the vertex bound.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes


@dataclass(frozen=True)
class Mesh:
    vertices: np.ndarray  # (n, 3) mm
    faces: np.ndarray  # (m, 3) vertex indices

    @property
    def empty(self) -> bool:
        return len(self.faces) == 0


@dataclass(frozen=True)
class Closest:
    distance: float
    point_a: np.ndarray
    point_b: np.ndarray


def extract_mesh(
    mask: np.ndarray, spacing: np.ndarray, origin: np.ndarray, smooth_sigma_vox: float = 0.0
) -> Mesh:
    """Marching cubes at the 0.5 level; optional Gaussian anti-aliasing of the binary mask."""
    if not mask.any():
        return Mesh(np.empty((0, 3)), np.empty((0, 3), dtype=int))
    index = np.argwhere(mask)
    lo, hi = index.min(axis=0), index.max(axis=0) + 1
    pad = 1 + int(np.ceil(4 * smooth_sigma_vox))
    field = np.pad(mask[tuple(slice(a, b) for a, b in zip(lo, hi, strict=True))], pad).astype(np.float32)
    if smooth_sigma_vox > 0:
        field = ndi.gaussian_filter(field, smooth_sigma_vox)
        if field.max() <= 0.5:
            return Mesh(np.empty((0, 3)), np.empty((0, 3), dtype=int))
    vertices, faces, _, _ = marching_cubes(field, level=0.5)
    return Mesh((vertices - pad + lo + origin) * spacing, faces.astype(int))


def vertex_distance(a: Mesh, b: Mesh) -> Closest:
    """Nearest vertex pair, the estimator named in the protocol."""
    distance, nearest = cKDTree(b.vertices).query(a.vertices)
    i = int(np.argmin(distance))
    return Closest(float(distance[i]), a.vertices[i], b.vertices[nearest[i]])


def surface_distance(a: Mesh, b: Mesh, chunk: int = 20_000) -> Closest:
    """Exact minimum distance between two disjoint triangulated surfaces."""
    best = vertex_distance(a, b)
    if best.distance <= 1e-9:
        return Closest(0.0, best.point_a, best.point_b)
    tri_a, tri_b = a.vertices[a.faces], b.vertices[b.faces]
    cen_a, rad_a = _bounding_spheres(tri_a)
    cen_b, rad_b = _bounding_spheres(tri_b)
    reach = best.distance + rad_a.max() + rad_b.max()
    near_a = np.flatnonzero(cKDTree(cen_b).query(cen_a, distance_upper_bound=reach)[0] < np.inf)
    near_b = np.flatnonzero(cKDTree(cen_a).query(cen_b, distance_upper_bound=reach)[0] < np.inf)
    neighbours = cKDTree(cen_b[near_b]).query_ball_point(cen_a[near_a], reach)
    rows = np.repeat(near_a, [len(n) for n in neighbours])
    if len(rows) == 0:
        return best
    cols = near_b[np.concatenate([np.asarray(n, dtype=int) for n in neighbours])]
    bound = np.linalg.norm(cen_a[rows] - cen_b[cols], axis=1) - rad_a[rows] - rad_b[cols]
    order = np.argsort(bound)
    rows, cols, bound = rows[order], cols[order], bound[order]
    for start in range(0, len(rows), chunk):
        if bound[start] >= best.distance:
            break
        stop = start + chunk
        candidate = _triangle_pairs(tri_a[rows[start:stop]], tri_b[cols[start:stop]])
        if candidate.distance < best.distance:
            best = candidate
    return best


def _bounding_spheres(tri: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    centre = tri.mean(axis=1)
    return centre, np.linalg.norm(tri - centre[:, None], axis=2).max(axis=1)


def _triangle_pairs(ta: np.ndarray, tb: np.ndarray) -> Closest:
    best = Closest(np.inf, np.zeros(3), np.zeros(3))
    for k in range(3):
        foot = closest_on_triangle(ta[:, k], tb[:, 0], tb[:, 1], tb[:, 2])
        best = _keep(best, ta[:, k], foot)
        foot = closest_on_triangle(tb[:, k], ta[:, 0], ta[:, 1], ta[:, 2])
        best = _keep(best, foot, tb[:, k])
    for i in range(3):
        for j in range(3):
            p, q = closest_on_segments(ta[:, i], ta[:, (i + 1) % 3], tb[:, j], tb[:, (j + 1) % 3])
            best = _keep(best, p, q)
    return best


def _keep(best: Closest, p: np.ndarray, q: np.ndarray) -> Closest:
    squared = np.einsum("ij,ij->i", p - q, p - q)
    i = int(np.argmin(squared))
    distance = float(np.sqrt(squared[i]))
    return Closest(distance, p[i], q[i]) if distance < best.distance else best


def closest_on_triangle(p: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Closest point to ``p`` on triangle ``abc``, row-wise (Voronoi-region test)."""

    def dot(u: np.ndarray, v: np.ndarray) -> np.ndarray:
        return np.einsum("ij,ij->i", u, v)

    ab, ac = b - a, c - a
    ap, bp, cp = p - a, p - b, p - c
    d1, d2 = dot(ab, ap), dot(ac, ap)
    d3, d4 = dot(ab, bp), dot(ac, bp)
    d5, d6 = dot(ab, cp), dot(ac, cp)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2

    def ratio(num: np.ndarray, den: np.ndarray) -> np.ndarray:
        return np.divide(num, den, out=np.zeros_like(num), where=np.abs(den) > 1e-30)[:, None]

    out = a + ratio(vb, va + vb + vc) * ab + ratio(vc, va + vb + vc) * ac
    regions = [  # later entries win, so vertices override edges
        ((va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0), b + ratio(d4 - d3, (d4 - d3) + (d5 - d6)) * (c - b)),
        ((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + ratio(d2, d2 - d6) * ac),
        ((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + ratio(d1, d1 - d3) * ab),
        ((d6 >= 0) & (d5 <= d6), c),
        ((d3 >= 0) & (d4 <= d3), b),
        ((d1 <= 0) & (d2 <= 0), a),
    ]
    for region, value in regions:
        out = np.where(region[:, None], value, out)
    return out


def closest_on_segments(
    p1: np.ndarray, q1: np.ndarray, p2: np.ndarray, q2: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Closest points of segments ``p1q1`` and ``p2q2``, row-wise, degenerate segments included."""
    eps = 1e-30
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a = np.einsum("ij,ij->i", d1, d1)
    e = np.einsum("ij,ij->i", d2, d2)
    b = np.einsum("ij,ij->i", d1, d2)
    c = np.einsum("ij,ij->i", d1, r)
    f = np.einsum("ij,ij->i", d2, r)
    denom = a * e - b * b
    safe_a, safe_e = np.maximum(a, eps), np.maximum(e, eps)
    s = np.where(denom > 1e-12 * np.maximum(a * e, eps), (b * f - c * e) / np.where(denom == 0, 1, denom), 0)
    s = np.clip(s, 0, 1)
    t = (b * s + f) / safe_e
    s = np.where(t < 0, np.clip(-c / safe_a, 0, 1), np.where(t > 1, np.clip((b - c) / safe_a, 0, 1), s))
    t = np.clip(t, 0, 1)
    return p1 + s[:, None] * d1, p2 + t[:, None] * d2
