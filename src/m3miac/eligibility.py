"""Exclusion criteria, evaluated automatically and kept as separate flags.

Nothing is dropped here: every labelled third molar gets a row, its flags and the first reason that
excludes it, so the inclusion flow can be recomputed under any other rule.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import EligibilityConfig
from .volume import Roi, gap_to_face, touched_faces

REASONS = (
    "tooth_fragment",
    "root_truncated",
    "canal_missing",
    "canal_truncated_near_tooth",
    "immature_root",
    "hardware_at_site",
)


@dataclass(frozen=True)
class Truncation:
    """What the field of view may be hiding.

    A canal that leaves the volume through face F continues beyond F, where every point is at least
    ``gap(tooth, F)`` away from the tooth. The smallest such gap, ``clearance_mm``, therefore bounds
    the unseen canal from below, whatever course it takes.
    """

    tooth_faces: int
    root_faces: int
    canal_faces: int
    clearance_mm: float  # infinite when the canal ends inside the volume

    def distance_certified(self, distance_mm: float) -> bool:
        """The measured minimum is the true minimum, not just an upper bound."""
        return self.clearance_mm >= distance_mm

    def labels_certified(self, distance_mm: float, up_to_mm: float) -> bool:
        """Every contact label at thresholds up to ``up_to_mm`` is settled.

        Demanding a certified *distance* instead would preferentially drop remote canals and inflate
        contact prevalence. A site at 6 mm with 3 mm clearance is non-contact at 2 mm for certain.
        """
        return self.clearance_mm >= min(distance_mm, up_to_mm)


def assess_truncation(
    tooth: np.ndarray, root: np.ndarray, roi: Roi, canal_faces: list[tuple[int, int]]
) -> Truncation:
    """``canal_faces`` are the faces the canal touches in the whole volume, not in the region."""
    clearance = min((gap_to_face(tooth, roi, f) for f in canal_faces), default=float("inf"))
    return Truncation(
        len(touched_faces(tooth, roi)), len(touched_faces(root, roi)), len(canal_faces), clearance
    )


def exclusion_reason(flags: dict[str, bool]) -> str:
    """First applicable reason in protocol order, or an empty string for an eligible site."""
    return next((r for r in REASONS if flags.get(r, False)), "")


def immature_root(root_crown_ratio: float, apical_pulp_mm2: float, config: EligibilityConfig) -> bool:
    return root_crown_ratio < config.min_root_crown_ratio or apical_pulp_mm2 > config.max_apical_pulp_mm2
