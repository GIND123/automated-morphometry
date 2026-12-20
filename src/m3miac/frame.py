"""Mandible-aligned local frame at a third molar: superior, mesial and buccal unit vectors."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .labels import LOWER_TEETH, LabelScheme
from .orientation import Centroids, Orientation
from .volume import LabelVolume

_MAX_TILT_DEG = 30.0


@dataclass(frozen=True)
class LocalFrame:
    superior: np.ndarray
    mesial: np.ndarray
    buccal: np.ndarray
    superior_source: str  # "occlusal_plane" or "volume_axis"
    mesial_source: str  # "posterior_teeth" or "volume_axis"

    def components(self, vector: np.ndarray) -> tuple[float, float, float]:
        """(buccal, mesial, superior) components of a vector in mm."""
        return float(vector @ self.buccal), float(vector @ self.mesial), float(vector @ self.superior)


def local_frame(
    volume: LabelVolume, scheme: LabelScheme, stats: Centroids, orientation: Orientation, side: str
) -> LocalFrame:
    axis_up = orientation.unit(volume, "superior")
    superior, superior_source = _occlusal_normal(scheme, stats, axis_up)

    anterior = orientation.unit(volume, "anterior")
    posterior_teeth = [stats.get(i) for i in scheme.same_side_teeth(side, (4, 5, 6, 7))]
    points = np.array([p for p in posterior_teeth if p is not None])
    mesial, mesial_source = anterior, "volume_axis"
    if len(points) >= 2:
        centred = points - points.mean(axis=0)
        direction = np.linalg.svd(centred, full_matrices=False)[2][0]
        if abs(direction @ anterior) > 0.5:
            mesial, mesial_source = direction * np.sign(direction @ anterior), "posterior_teeth"
    mesial = _unit(mesial - (mesial @ superior) * superior)

    buccal = np.cross(superior, mesial)
    own, other = stats.get(scheme.canal[side]), stats.get(scheme.canal[scheme.other_side(side)])
    if own is not None and other is not None:
        lateral = own - other
    else:  # single canal in view: the arch midline is taken from the volume centre
        own = own if own is not None else stats.get(scheme.third_molar(side))
        lateral = np.zeros(3)
        centre = volume.shape[volume.axis_lr] * volume.spacing[volume.axis_lr] / 2
        lateral[volume.axis_lr] = own[volume.axis_lr] - centre
    buccal = buccal * (1.0 if buccal @ lateral >= 0 else -1.0)
    return LocalFrame(superior, mesial, _unit(buccal), superior_source, mesial_source)


def _occlusal_normal(scheme: LabelScheme, stats: Centroids, up: np.ndarray) -> tuple[np.ndarray, str]:
    """Normal of the plane through the erupted lower teeth, third molars excluded."""
    quadrants = {3: [], 4: []}
    for fdi in LOWER_TEETH:
        centre = stats.get(scheme.tooth[fdi]) if fdi % 10 != 8 else None
        if centre is not None:
            quadrants[fdi // 10].append(centre)
    if len(quadrants[3]) < 3 or len(quadrants[4]) < 3:
        return up, "volume_axis"
    points = np.array(quadrants[3] + quadrants[4])
    normal = np.linalg.svd(points - points.mean(axis=0), full_matrices=False)[2][2]
    normal = normal * np.sign(normal @ up)
    if normal @ up < np.cos(np.radians(_MAX_TILT_DEG)):
        return up, "volume_axis"
    return normal, "occlusal_plane"


def _unit(vector: np.ndarray) -> np.ndarray:
    return vector / np.linalg.norm(vector)
