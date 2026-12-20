"""Label-map loading and region-of-interest handling.

Geometry is carried as ``index * spacing`` in array space. The affine contributes the voxel size
and the axis *families* (which array axis is left-right, antero-posterior, cranio-caudal). Its
*signs* are not trusted: see :mod:`m3miac.orientation`.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import nibabel as nib
import numpy as np


@dataclass(frozen=True)
class LabelVolume:
    data: np.ndarray
    spacing: np.ndarray  # mm per voxel, array order
    axis_lr: int
    axis_ap: int
    axis_si: int
    header_codes: str = ""

    @property
    def shape(self) -> tuple[int, ...]:
        return self.data.shape


def load_label_volume(path: str | Path) -> LabelVolume:
    image = nib.load(str(path))
    data = np.asarray(image.dataobj)
    if data.ndim != 3:
        raise ValueError(f"{path}: expected a 3-D label map, got shape {data.shape}")
    if data.min(initial=0) < 0:
        raise ValueError(f"{path}: label map holds negative values")
    if not np.issubdtype(data.dtype, np.integer):
        rounded = np.rint(data)
        if not np.allclose(data, rounded):
            raise ValueError(f"{path}: label map holds non-integer values")
        data = rounded
    codes = nib.aff2axcodes(image.affine)
    if None in codes:
        raise ValueError(f"{path}: affine does not map every array axis to an anatomical axis")
    # headers store 0.3 as float32 (0.30000001); rounding keeps "d <= 0.3" meaning what it says
    spacing = np.round(np.linalg.norm(image.affine[:3, :3], axis=0), 5)
    family = {axis: i for i, code in enumerate(codes) for axis in _family(code)}
    return LabelVolume(
        data=data.astype(np.uint8 if data.max(initial=0) < 256 else np.int16),
        spacing=spacing.astype(float),
        axis_lr=family["lr"],
        axis_ap=family["ap"],
        axis_si=family["si"],
        header_codes="".join(codes),
    )


def _family(code: str) -> tuple[str]:
    return ("lr",) if code in "LR" else ("ap",) if code in "AP" else ("si",)


@dataclass(frozen=True)
class Roi:
    """A box of the volume. ``origin`` is its first voxel, so mm coordinates stay global."""

    labels: np.ndarray
    origin: np.ndarray
    spacing: np.ndarray
    full_shape: np.ndarray

    def to_mm(self, index: np.ndarray) -> np.ndarray:
        return (np.asarray(index, dtype=float) + self.origin) * self.spacing

    def covers_volume(self) -> bool:
        return bool(np.all(self.origin == 0) and np.all(self.labels.shape == self.full_shape))


def crop_around(volume: LabelVolume, mask: np.ndarray, margin_mm: float) -> Roi:
    index = np.argwhere(mask)
    if len(index) == 0:
        raise ValueError("cannot crop around an empty mask")
    pad = np.ceil(margin_mm / volume.spacing).astype(int)
    lo = np.maximum(index.min(axis=0) - pad, 0)
    hi = np.minimum(index.max(axis=0) + pad + 1, volume.shape)
    box = tuple(slice(a, b) for a, b in zip(lo, hi, strict=True))
    return Roi(volume.data[box], lo, volume.spacing, np.array(volume.shape))


def touched_faces(mask: np.ndarray, roi: Roi) -> list[tuple[int, int]]:
    """Volume faces (axis, end) that the mask touches, with end 0 = first slice, 1 = last slice."""
    faces = []
    for axis in range(3):
        if roi.origin[axis] == 0 and mask.take(0, axis=axis).any():
            faces.append((axis, 0))
        last = roi.origin[axis] + mask.shape[axis] == roi.full_shape[axis]
        if last and mask.take(-1, axis=axis).any():
            faces.append((axis, 1))
    return faces


def gap_to_face(mask: np.ndarray, roi: Roi, face: tuple[int, int]) -> float:
    """Distance in mm from the mask's outermost voxel edge to a face of the full volume."""
    axis, end = face
    occupied = np.flatnonzero(mask.any(axis=tuple(a for a in range(3) if a != axis))) + roi.origin[axis]
    voxels = occupied[0] if end == 0 else roi.full_shape[axis] - 1 - occupied[-1]
    return float(voxels * roi.spacing[axis])
