"""Course of the canal relative to the roots: inter-radicular, inferior, buccal or lingual.

Three operational rules are evaluated, because the class depends on which one is used:

``course``           from the patch of root nearest to the canal to the canal *centre* (primary)
``vector rule``      from the nearest root point to the nearest canal point, as in the concept note;
                     this vector has zero length exactly when tooth and canal touch
``section rule``     from the centroid of the whole root section to the canal centre, closer to what
                     a reader does on one cross-sectional image

All give an angle in the buccolingual plane: 0 = canal directly inferior, +90 = buccal, -90 = lingual.
"Inferior" is the normal of the occlusal plane. A reader may instead take "below" to mean "beyond
the apex", along the tooth's own axis; ``tooth_angle_deg`` is the primary angle measured that way.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import Delaunay, QhullError, cKDTree

from .canal import Centreline
from .config import CourseConfig
from .frame import LocalFrame

CLASSES = ("inferior", "buccal", "lingual", "interradicular")
_PATCH_MM = 0.6  # root voxels this much farther than the nearest one still count as the nearest patch


@dataclass(frozen=True)
class Course:
    label: str
    angle_deg: float
    hull_length_mm: float
    vector_angle_deg: float  # NaN when the surfaces touch
    section_angle_deg: float
    tooth_angle_deg: float  # primary angle from the tooth axis; NaN when the tooth lies flat


def classify_course(
    root_points: np.ndarray,
    line: Centreline,
    closest_tooth: np.ndarray,
    closest_canal: np.ndarray,
    n_roots: int,
    tooth_axis: np.ndarray,
    frame: LocalFrame,
    config: CourseConfig,
) -> Course:
    station = int(np.argmin(cKDTree(root_points).query(line.points)[0]))
    centre = line.points[station]
    to_centre = np.linalg.norm(root_points - centre, axis=1)
    patch = root_points[to_centre <= to_centre.min() + _PATCH_MM].mean(axis=0)
    angle = _angle(centre - patch, frame)

    offset = np.abs((root_points - centre) @ line.tangent(station))
    section = root_points[offset <= config.slab_half_width_mm]
    anchor = section.mean(axis=0) if len(section) >= 20 else root_points.mean(axis=0)

    gap = closest_canal - closest_tooth
    vector_angle = _angle(gap, frame) if np.linalg.norm(gap) > 1e-6 else float("nan")

    hull_length = _length_in_hull(root_points, line)
    if n_roots > 1 and hull_length >= config.hull_length_mm:
        label = "interradicular"
    else:
        label = sector(angle, config.inferior_half_angle_deg)
    axis_angle = axis_tilt(tooth_axis, frame)
    tooth_angle = float((angle - axis_angle + 180) % 360 - 180)
    return Course(label, angle, hull_length, vector_angle, _angle(centre - anchor, frame), tooth_angle)


def axis_tilt(axis: np.ndarray, frame: LocalFrame, min_share: float = 0.5) -> float:
    """Crown-to-root axis in the buccolingual plane, as a course angle; NaN for a flat-lying tooth.

    Below ``min_share`` (the tooth more than 60 degrees from upright towards mesial or distal) the
    projection is too short to define a direction.
    """
    inplane = np.hypot(axis @ frame.buccal, axis @ frame.superior)
    return _angle(axis, frame) if inplane >= min_share else float("nan")


def sector(angle_deg: float, half_angle_deg: float) -> str:
    """Angular class. ``half_angle_deg`` is itself a free threshold and is swept in the analysis."""
    if np.isnan(angle_deg):
        return "undefined"
    if abs(angle_deg) <= half_angle_deg:
        return "inferior"
    return "buccal" if angle_deg > 0 else "lingual"


def _angle(vector: np.ndarray, frame: LocalFrame) -> float:
    return float(np.degrees(np.arctan2(vector @ frame.buccal, -(vector @ frame.superior))))


def _length_in_hull(points: np.ndarray, line: Centreline) -> float:
    """Length of canal centreline running inside the convex hull of the roots."""
    if len(points) < 10 or len(line.arc) < 2:
        return 0.0
    lo, hi = points.min(axis=0), points.max(axis=0)
    inside_box = np.all((line.points >= lo) & (line.points <= hi), axis=1)
    if not inside_box.any():
        return 0.0
    try:
        inside = Delaunay(points).find_simplex(line.points[inside_box]) >= 0
    except QhullError:
        return 0.0
    return float(np.count_nonzero(inside) * (line.arc[1] - line.arc[0]))
