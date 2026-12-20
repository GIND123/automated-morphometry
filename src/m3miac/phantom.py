"""Digital phantoms with analytically known distances.

``capsule_pair``   a root-like and a canal-like capsule at a known gap, voxelised at a random
                   sub-voxel offset and rotation: measures the error the voxel grid alone causes.
``jaw_phantom``    a complete label volume (mandible, canals, teeth, pulps) for end-to-end tests,
                   writable in any axis orientation.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .distance import measure_distances
from .labels import LabelScheme
from .surface import closest_on_segments

ROOT_RADIUS_MM = 2.0
CANAL_RADIUS_MM = 1.3


def capsule(
    shape: tuple[int, ...], spacing: float, p: np.ndarray, q: np.ndarray, radius: float
) -> np.ndarray:
    grid = np.moveaxis(np.indices(shape), 0, -1) * spacing
    axis = q - p
    t = np.clip(((grid - p) @ axis) / (axis @ axis), 0, 1)
    return np.linalg.norm(grid - p - t[..., None] * axis, axis=-1) <= radius


def capsule_pair(
    gap_mm: float, rng: np.random.Generator, spacing: float = 0.3
) -> tuple[np.ndarray, np.ndarray, float]:
    """Root and canal masks whose true surface gap is ``gap_mm``. Returns the masks and that gap."""
    size = 48
    centre = np.full(3, size * spacing / 2) + rng.uniform(-spacing, spacing, 3)
    rotation = np.linalg.qr(rng.standard_normal((3, 3)))[0]
    canal_axis, gap_axis = rotation[0], rotation[1]
    angle = rng.uniform(np.radians(50), np.radians(90))
    root_axis = np.cos(angle) * canal_axis + np.sin(angle) * gap_axis
    half = 20.0
    apex = centre + gap_axis * (gap_mm + ROOT_RADIUS_MM + CANAL_RADIUS_MM)
    canal_ends = centre - canal_axis * half, centre + canal_axis * half
    root_ends = apex, apex + root_axis * half
    a, b = closest_on_segments(*(np.atleast_2d(x) for x in (*canal_ends, *root_ends)))
    truth = float(np.linalg.norm(a - b)) - ROOT_RADIUS_MM - CANAL_RADIUS_MM
    shape = (size,) * 3
    root = capsule(shape, spacing, *root_ends, ROOT_RADIUS_MM)
    canal = capsule(shape, spacing, *canal_ends, CANAL_RADIUS_MM)
    return root & ~canal, canal, truth


def discretisation_study(gaps_mm: np.ndarray, replicates: int, seed: int) -> pd.DataFrame:
    """Error of every distance estimator against the analytic gap."""
    rows = []
    rng = np.random.default_rng(seed)
    for gap in gaps_mm:
        for r in range(replicates):
            root, canal, truth = capsule_pair(float(gap), rng)
            d = measure_distances(root, canal, np.full(3, 0.3), np.zeros(3))
            rows.append(
                {
                    "gap_mm": float(gap),
                    "replicate": r,
                    "truth_mm": truth,
                    "surface": d.surface.distance,
                    "vertex": d.vertex,
                    "smooth": d.smooth,
                    "voxel": d.voxel,
                }
            )
    return pd.DataFrame(rows)


def summarise_study(study: pd.DataFrame) -> pd.DataFrame:
    """Bias, spread and contact misclassification at one voxel, per estimator."""
    rows = []
    for name in ("surface", "vertex", "smooth", "voxel"):
        error = study[name] - study["truth_mm"]
        near = study["truth_mm"].between(0.0, 0.6)
        wrong = (study.loc[near, name] <= 0.3 + 1e-6) != (study.loc[near, "truth_mm"] <= 0.3 + 1e-6)
        rows.append(
            {
                "estimator": name,
                "bias_mm": error.mean(),
                "sd_mm": error.std(ddof=1),
                "p2.5_mm": error.quantile(0.025),
                "p97.5_mm": error.quantile(0.975),
                "max_abs_mm": error.abs().max(),
                "misclassified_at_0.3mm": wrong.mean(),
            }
        )
    return pd.DataFrame(rows)


@dataclass(frozen=True)
class JawPhantom:
    labels: np.ndarray  # axes: left -> right of the label convention, anterior -> posterior, up -> down
    spacing: float
    gap_mm: dict[str, float]


def jaw_phantom(
    scheme: LabelScheme, gap_mm: dict[str, float] | None = None, buccal_shift_mm: float = 0.0
) -> JawPhantom:
    """Mandible with both canals, posterior teeth, incisors and two-rooted third molars.

    Each canal runs straight back, directly below the third-molar roots at the requested gap. The
    array mimics the pre-v02 release: the third axis points down although its header says "S".
    ``buccal_shift_mm`` moves both canals sideways, towards the cheek when positive.
    """
    gap_mm = gap_mm or {"38": 1.2, "48": 0.0}
    h = 0.3
    shape = (190, 160, 110)
    labels = np.zeros(shape, dtype=np.int16)
    size = np.array(shape) * h
    mid = size[0] / 2

    def paint(value: int, p: tuple, q: tuple, radius: float) -> None:
        p, q = np.array(p, float), np.array(q, float)
        lo = np.maximum(np.floor((np.minimum(p, q) - radius) / h).astype(int) - 1, 0)
        hi = np.minimum(np.ceil((np.maximum(p, q) + radius) / h).astype(int) + 2, shape)
        box = tuple(slice(a, b) for a, b in zip(lo, hi, strict=True))
        local = capsule(tuple(hi - lo), h, p - lo * h, q - lo * h, radius)
        labels[box][local] = value

    for sign in (-1, 1):
        x = mid + sign * 20.0
        paint(scheme.mandible, (x, 6, 22), (x, 42, 22), 5.5)
    # FDI position, antero-posterior level, distance medial of the molar line
    arch = ((1, 5, 17), (2, 6, 14), (3, 8, 10), (4, 11, 6), (5, 16, 3), (6, 22, 0), (7, 30, 0))
    for side, sign in (("38", -1), ("48", 1)):
        x = mid + sign * 20.0
        quadrant = scheme.quadrant(side)
        for position, y, dx in arch:
            fdi = quadrant * 10 + position
            tx = mid + sign * (20.0 - dx)
            paint(scheme.tooth[fdi], (tx, y, 7), (tx, y, 15), 2.2)
        crown_top, apex = 5.0, 21.0
        y = 39.0
        paint(scheme.tooth[int(side)], (x, y, crown_top + 3.5), (x, y, crown_top + 4.5), 3.5)
        for dy in (-2.2, 2.2):
            paint(scheme.tooth[int(side)], (x, y + dy, crown_top + 6), (x, y + dy, apex - 1.4), 1.4)
            paint(scheme.pulp[int(side)], (x, y + dy, crown_top + 7), (x, y + dy, apex - 2.2), 0.4)
        paint(scheme.pulp[int(side)], (x, y - 1.2, crown_top + 6.2), (x, y + 1.2, crown_top + 6.2), 1.0)
        depth = apex + gap_mm[side] + CANAL_RADIUS_MM
        tooth = np.isin(labels, (scheme.tooth[int(side)], scheme.pulp[int(side)]))
        kept = labels[tooth].copy()
        cx = x + sign * buccal_shift_mm
        paint(scheme.canal[side], (cx, 8, depth), (cx, 44, depth), CANAL_RADIUS_MM)
        labels[tooth] = kept
    return JawPhantom(labels, h, gap_mm)


def affine_for(codes: str, spacing: float) -> np.ndarray:
    """Axis-aligned affine with the given RAS-style axis codes, e.g. ``"LPS"``."""
    affine = np.zeros((4, 4))
    affine[3, 3] = 1
    for column, code in enumerate(codes):
        row = {"L": 0, "R": 0, "A": 1, "P": 1, "S": 2, "I": 2}[code]
        affine[row, column] = spacing * (1 if code in "RAS" else -1)
    return affine
