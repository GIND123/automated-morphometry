"""Anatomical direction signs recovered from the labels themselves.

The NIfTI header of the pre-v02 ToothFairy3 masks says array axis 3 runs superiorly; in every
volume it runs inferiorly. Anything that needs "up", "front" or "lateral" therefore asks the
anatomy, and the header is only audited against it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .labels import LOWER_TEETH, UPPER_TEETH, LabelScheme
from .volume import LabelVolume

# Labels smaller than this (54 mm³ at 0.3 mm) are fragments: network masks scatter stray specks of
# tooth, maxilla and sinus labels, and one such speck must not vote on the orientation of a volume.
_MIN_VOXELS = 2000


@dataclass(frozen=True)
class Orientation:
    """Unit steps (+1/-1 along the array axis) towards superior and anterior, with their evidence."""

    superior_sign: int
    anterior_sign: int
    superior_votes: tuple[int, int]  # (for, against)
    anterior_votes: tuple[int, int]
    header_superior_ok: bool
    header_anterior_ok: bool
    label38_on_header_left: bool | None

    def unit(self, volume: LabelVolume, which: str) -> np.ndarray:
        vector = np.zeros(3)
        if which == "superior":
            vector[volume.axis_si] = self.superior_sign
        elif which == "anterior":
            vector[volume.axis_ap] = self.anterior_sign
        else:
            raise ValueError(which)
        return vector


@dataclass(frozen=True)
class Centroids:
    """Per-label voxel counts and centroids (mm) of one volume."""

    count: np.ndarray
    centroid: np.ndarray

    def get(self, label: int) -> np.ndarray | None:
        if label >= len(self.count) or self.count[label] < _MIN_VOXELS:
            return None
        return self.centroid[label]


def label_centroids(volume: LabelVolume) -> Centroids:
    data = volume.data
    flat = data.ravel()
    n_labels = int(flat.max()) + 1
    count = np.bincount(flat, minlength=n_labels)
    centroid = np.zeros((n_labels, 3))
    for axis in range(3):
        planes = np.moveaxis(data, axis, 0).reshape(data.shape[axis], -1)
        for i, plane in enumerate(planes):
            centroid[:, axis] += np.bincount(plane, minlength=n_labels) * i
    with np.errstate(invalid="ignore", divide="ignore"):
        centroid = centroid / count[:, None] * volume.spacing
    return Centroids(count, centroid)


def infer_orientation(volume: LabelVolume, scheme: LabelScheme, stats: Centroids) -> Orientation:
    si, ap = volume.axis_si, volume.axis_ap
    position = {f: stats.get(i) for f, i in scheme.tooth.items()}
    position = {f: c for f, c in position.items() if c is not None}
    upper = [position[f] for f in UPPER_TEETH if f in position]
    lower = [position[f] for f in LOWER_TEETH if f in position]

    superior: list[float] = []
    if upper and lower:  # strongest single cue, counted three times
        superior += [np.mean([u[si] for u in upper]) - np.mean([t[si] for t in lower])] * 3
    for side in ("38", "48"):  # teeth lie superior to the canal at their own antero-posterior level
        superior += _teeth_above_canal(volume, scheme, side, position)
    jaw = stats.get(scheme.mandible)
    for label in scheme.upper_structures:  # maxilla and sinuses lie above the mandible
        above = stats.get(label)
        if above is not None and jaw is not None:
            superior.append(above[si] - jaw[si])

    anterior: list[float] = []
    for quadrant in (1, 2, 3, 4):
        front = [position[quadrant * 10 + p][ap] for p in (1, 2, 3) if quadrant * 10 + p in position]
        back = [position[quadrant * 10 + p][ap] for p in (6, 7, 8) if quadrant * 10 + p in position]
        if front and back:
            anterior.append(np.mean(front) - np.mean(back))
    if not anterior:  # premolars sit anterior to molars
        for quadrant in (1, 2, 3, 4):
            front = [position[quadrant * 10 + p][ap] for p in (4, 5) if quadrant * 10 + p in position]
            back = [position[quadrant * 10 + p][ap] for p in (7, 8) if quadrant * 10 + p in position]
            if front and back:
                anterior.append(np.mean(front) - np.mean(back))
    pharynx = stats.get(scheme.pharynx)
    if pharynx is not None and position:  # the airway lies behind the dentition, counted twice
        anterior += [np.mean([p[ap] for p in position.values()]) - pharynx[ap]] * 2

    codes = volume.header_codes
    sup_sign, sup_votes = _vote(superior, header_sign=1 if codes[si] == "S" else -1)
    ant_sign, ant_votes = _vote(anterior, header_sign=1 if codes[ap] == "A" else -1)
    left, right = stats.get(scheme.canal["38"]), stats.get(scheme.canal["48"])
    on_left = None
    if left is not None and right is not None:
        towards_left = (left - right)[volume.axis_lr] * (1 if codes[volume.axis_lr] == "L" else -1)
        on_left = bool(towards_left > 0)
    return Orientation(
        superior_sign=sup_sign,
        anterior_sign=ant_sign,
        superior_votes=sup_votes,
        anterior_votes=ant_votes,
        header_superior_ok=(codes[si] == "S") == (sup_sign > 0),
        header_anterior_ok=(codes[ap] == "A") == (ant_sign > 0),
        label38_on_header_left=on_left,
    )


def _teeth_above_canal(
    volume: LabelVolume, scheme: LabelScheme, side: str, position: dict[int, np.ndarray]
) -> list[float]:
    canal = np.argwhere(volume.data == scheme.canal[side]) * volume.spacing
    votes = []
    quadrant = scheme.quadrant(side)
    for fdi in (quadrant * 10 + p for p in (4, 5, 6, 7, 8)):
        if fdi not in position or len(canal) == 0:
            continue
        near = np.abs(canal[:, volume.axis_ap] - position[fdi][volume.axis_ap]) < 3.0
        if near.any():
            votes.append(position[fdi][volume.axis_si] - canal[near, volume.axis_si].mean())
    return votes


def _vote(evidence: list[float], header_sign: int) -> tuple[int, tuple[int, int]]:
    plus = sum(bool(e > 0) for e in evidence)
    minus = sum(bool(e < 0) for e in evidence)
    if plus == minus:  # no usable anatomy: fall back to the header, visible as a 0-0 vote
        return header_sign, (plus, minus)
    return (1, (plus, minus)) if plus > minus else (-1, (minus, plus))
