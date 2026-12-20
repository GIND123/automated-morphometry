"""Assembly of one measurement site: a third molar, its canal and the geometry around them."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .canal import largest_component, main_component
from .config import Config
from .frame import LocalFrame, local_frame
from .labels import LabelScheme
from .orientation import Centroids, Orientation
from .tooth import ToothGeometry, analyse_tooth
from .volume import LabelVolume, Roi, crop_around, touched_faces


@dataclass(frozen=True)
class Site:
    side: str
    roi: Roi
    tooth: np.ndarray  # hard tissue and pulp, largest component
    canal: np.ndarray
    root: np.ndarray
    crown: np.ndarray
    geometry: ToothGeometry
    frame: LocalFrame
    canal_faces: list[tuple[int, int]]
    tooth_mm3: float
    canal_mm3: float
    tooth_secondary_fraction: float
    canal_components: int
    canal_paired_by_geometry: bool


class SiteError(ValueError):
    """The site cannot be measured; the message is the exclusion reason."""


def build_site(
    volume: LabelVolume,
    scheme: LabelScheme,
    stats: Centroids,
    orientation: Orientation,
    side: str,
    config: Config,
) -> Site:
    voxel = float(np.prod(volume.spacing))
    tooth_full = np.isin(volume.data, (scheme.third_molar(side), scheme.third_molar_pulp(side)))
    tooth_mm3 = float(tooth_full.sum() * voxel)
    if tooth_mm3 < config.eligibility.min_tooth_mm3:
        raise SiteError("tooth_fragment")
    canal_full = volume.data == scheme.canal[side]
    canal_mm3 = float(canal_full.sum() * voxel)
    if canal_mm3 < config.eligibility.min_canal_mm3:
        raise SiteError("canal_missing")

    tooth_full, secondary = largest_component(tooth_full)
    canal_full, n_components = main_component(canal_full)
    roi = _roi_with_canal(volume, tooth_full, canal_full, config.roi.margin_mm)
    box = tuple(slice(o, o + n) for o, n in zip(roi.origin, roi.labels.shape, strict=True))
    tooth, canal = tooth_full[box], canal_full[box]
    pulp = (roi.labels == scheme.third_molar_pulp(side)) & tooth

    frame = local_frame(volume, scheme, stats, orientation, side)
    geometry = analyse_tooth(tooth, pulp, roi.spacing, roi.origin, frame.superior, config.tooth)
    root = tooth & (geometry.level > geometry.cervix_mm)
    return Site(
        side=side,
        roi=roi,
        tooth=tooth,
        canal=canal,
        root=root,
        crown=tooth & ~root,
        geometry=geometry,
        frame=frame,
        canal_faces=touched_faces(canal_full, _whole(volume)),
        tooth_mm3=tooth_mm3,
        canal_mm3=canal_mm3,
        tooth_secondary_fraction=secondary,
        canal_components=n_components,
        canal_paired_by_geometry=_nearest_canal_is_own(scheme, stats, side),
    )


def _whole(volume: LabelVolume) -> Roi:
    shape = np.array(volume.shape)
    return Roi(volume.data, np.zeros(3, dtype=int), volume.spacing, shape)


def _roi_with_canal(volume: LabelVolume, tooth: np.ndarray, canal: np.ndarray, margin: float) -> Roi:
    """Grow the box until it provably contains the canal point nearest to the tooth."""
    tooth_mm = np.argwhere(tooth) * volume.spacing
    canal_mm = np.argwhere(canal) * volume.spacing
    lo, hi = tooth_mm.min(axis=0), tooth_mm.max(axis=0)
    to_box = np.linalg.norm(np.maximum(np.maximum(lo - canal_mm, canal_mm - hi), 0), axis=1)
    centre = (lo + hi) / 2
    reachable = np.linalg.norm(canal_mm[np.argmin(to_box)] - centre)
    return crop_around(volume, tooth, max(margin, min(reachable, 60.0) if to_box.min() > margin / 2 else 0))


def _nearest_canal_is_own(scheme: LabelScheme, stats: Centroids, side: str) -> bool:
    tooth = stats.get(scheme.third_molar(side))
    own = stats.get(scheme.canal[side])
    other = stats.get(scheme.canal[scheme.other_side(side)])
    if tooth is None or own is None or other is None:
        return True
    return bool(np.linalg.norm(tooth - own) < np.linalg.norm(tooth - other))
