"""Long axis, crown-root partition, root count and apices of a third molar.

The dataset labels whole teeth, so "root" has to be derived. The tooth is resampled along its own
long axis and cut at the cervical level, taken as the level of the largest pulp cross-section: the
pulp chamber of molars lies at the level of the cemento-enamel junction (Krasner & Rankow 2004;
Deutsch & Musikant 2004). Orientation uses the tooth only, so horizontal and inverted impactions
are handled like any other.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage as ndi

from .config import ToothConfig

_STEP = 0.3  # mm, resampling step along the long axis


@dataclass(frozen=True)
class ToothGeometry:
    axis: np.ndarray  # unit vector, crown -> root
    length_mm: float
    cervix_mm: float  # distance of the cervical level from the crown tip
    cervix_source: str  # "pulp", "taper" or "fallback"
    crown_votes: tuple[int, int]  # cues agreeing / disagreeing with the chosen crown end
    elongation: float  # ratio of the two largest principal standard deviations
    n_roots: int
    furcation_mm: float  # from the crown tip; NaN for a single or fused root
    apices: np.ndarray  # (n_roots, 3) mm
    apical_pulp_mm2: float
    pulp_apex_gap_mm: float
    level: np.ndarray = field(repr=False)  # axial position of every ROI voxel, mm from the crown tip

    @property
    def root_mm(self) -> float:
        return self.length_mm - self.cervix_mm

    @property
    def root_crown_ratio(self) -> float:
        return self.root_mm / self.cervix_mm


def analyse_tooth(
    tooth: np.ndarray,
    pulp: np.ndarray,
    spacing: np.ndarray,
    origin: np.ndarray,
    superior: np.ndarray,
    config: ToothConfig,
) -> ToothGeometry:
    """``tooth`` is the filled tooth (hard tissue and pulp); ``pulp`` may be empty."""
    points = (np.argwhere(tooth) + origin) * spacing
    centre = points.mean(axis=0)
    values, vectors = np.linalg.eigh(np.cov((points - centre).T))
    axis = vectors[:, 2]
    elongation = float(np.sqrt(values[2] / values[1]))

    pulp_points = (np.argwhere(pulp) + origin) * spacing if pulp.any() else np.empty((0, 3))
    axis, votes = _orient_to_root(axis, points, pulp_points, centre, superior)

    along = (points - centre) @ axis
    start, stop = along.min(), along.max()
    length = float(stop - start + spacing.min())
    grid = np.indices(tooth.shape).reshape(3, -1).T
    level = (((grid + origin) * spacing - centre) @ axis - start).reshape(tooth.shape)

    tooth_box = _resample(tooth, spacing, origin, centre, axis, start, length)
    pulp_box = _resample(pulp, spacing, origin, centre, axis, start, length)
    area = tooth_box.sum(axis=(1, 2)) * _STEP**2
    pulp_area = pulp_box.sum(axis=(1, 2)) * _STEP**2
    cervix, source = _cervix(area, pulp_area, length, config)

    n_roots, furcation, apices = _roots(tooth_box, cervix, centre, axis, start, config)
    two_mm_up = max(int((length - 2.0) / _STEP), 0)
    gap = float(length - (pulp_points - centre).dot(axis).max() + start) if len(pulp_points) else np.nan
    return ToothGeometry(
        axis=axis,
        length_mm=length,
        cervix_mm=cervix,
        cervix_source=source,
        crown_votes=votes,
        elongation=elongation,
        n_roots=n_roots,
        furcation_mm=furcation,
        apices=apices,
        apical_pulp_mm2=float(pulp_area[two_mm_up : two_mm_up + 2].max(initial=0.0)),
        pulp_apex_gap_mm=gap,
        level=level,
    )


def _orient_to_root(
    axis: np.ndarray, points: np.ndarray, pulp: np.ndarray, centre: np.ndarray, superior: np.ndarray
) -> tuple[np.ndarray, tuple[int, int]]:
    """Point the axis from crown to root by majority of four cues; taper breaks ties."""
    t = (points - centre) @ axis
    lo, hi = t.min(), t.max()
    cues = []
    # 1 taper: the bulky end is the crown, so the centroid (t = 0) sits closer to the crown end
    cues.append(hi - abs(lo))
    # 2 end sections: mean area of the outer 15-35 % at either end
    span = hi - lo
    low = np.count_nonzero((t > lo + 0.15 * span) & (t < lo + 0.35 * span))
    high = np.count_nonzero((t > hi - 0.35 * span) & (t < hi - 0.15 * span))
    cues.append(low - high)
    # 3 pulp: thick enamel and dentine cap the crown end, canals run out almost to the apex
    if len(pulp):
        p = (pulp - centre) @ axis
        cues.append((p.min() - lo) - (hi - p.max()))
    # 4 eruption: roots point away from superior unless the tooth lies flat
    if abs(axis @ superior) > 0.3:
        cues.append(-(axis @ superior))
    signs = np.sign(cues)
    total = signs.sum()
    sign = np.sign(total) if total != 0 else (signs[0] or 1)
    agree = int(np.sum(signs == sign))
    return axis * sign, (agree, int(np.sum(signs == -sign)))


def _resample(
    mask: np.ndarray,
    spacing: np.ndarray,
    origin: np.ndarray,
    centre: np.ndarray,
    axis: np.ndarray,
    start: float,
    length: float,
) -> np.ndarray:
    """Nearest-neighbour resampling onto a grid whose first axis runs from crown tip to apex."""
    helper = np.eye(3)[np.argmin(np.abs(axis))]
    u = np.cross(axis, helper)
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    half = 12.0
    n_axial, n_side = int(np.ceil(length / _STEP)) + 1, int(2 * half / _STEP) + 1
    basis = np.stack([axis, u, v], axis=1) * _STEP  # columns map grid steps to mm
    corner = centre + axis * start - (u + v) * half
    matrix = basis / spacing[:, None]
    offset = corner / spacing - origin
    out = ndi.affine_transform(
        mask.astype(np.uint8), matrix, offset, output_shape=(n_axial, n_side, n_side), order=0
    )
    return out.astype(bool)


def _cervix(area: np.ndarray, pulp_area: np.ndarray, length: float, config: ToothConfig) -> tuple[float, str]:
    lo, hi = (round(f * length / _STEP) for f in config.cervix_bounds)
    hi = min(hi, len(area) - 1)
    window = slice(lo, hi + 1)
    pulp_smooth = ndi.gaussian_filter1d(pulp_area, 2.0)
    if pulp_area[window].max(initial=0) >= 1.0:
        return float((lo + np.argmax(pulp_smooth[window])) * _STEP), "pulp"
    slope = np.gradient(ndi.gaussian_filter1d(area, 2.0))[window]
    if len(slope) and slope.min() < 0:
        return float((lo + np.argmin(slope)) * _STEP), "taper"
    return config.cervix_fallback * length, "fallback"


def _roots(
    box: np.ndarray,
    cervix: float,
    centre: np.ndarray,
    axis: np.ndarray,
    start: float,
    config: ToothConfig,
) -> tuple[int, float, np.ndarray]:
    """Count roots that stay separate for ``root_min_length_mm`` and locate one apex per root."""
    first = int(cervix / _STEP)
    min_pixels = config.root_min_section_mm2 / _STEP**2
    min_levels = round(config.root_min_length_mm / _STEP)
    counts = np.zeros(len(box), dtype=int)
    for i in range(first, len(box)):
        labelled, n = ndi.label(box[i], structure=np.ones((3, 3)))
        if n:
            counts[i] = np.count_nonzero(np.bincount(labelled.ravel())[1:] >= min_pixels)
    n_roots = 1
    for n in (2, 3, 4):
        if np.count_nonzero(counts >= n) >= min_levels:
            n_roots = n
    furcation = float("nan")
    root_part = box.copy()
    root_part[:first] = False
    if n_roots > 1:
        split = int(np.flatnonzero(counts >= n_roots)[0])
        furcation = split * _STEP
        root_part[:split] = False
    labelled, n = ndi.label(root_part, structure=np.ones((3, 3, 3)))
    sizes = np.bincount(labelled.ravel())[1:]
    keep = np.argsort(sizes)[::-1][:n_roots] + 1
    helper = np.eye(3)[np.argmin(np.abs(axis))]
    u = np.cross(axis, helper)
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    apices = []
    for component in keep:
        index = np.argwhere(labelled == component)
        tip = index[index[:, 0] >= index[:, 0].max() - 1].mean(axis=0)
        a, b, c = tip * _STEP
        apices.append(centre + axis * (start + a) + u * (b - 12.0) + v * (c - 12.0))
    return n_roots, furcation, np.array(apices)
