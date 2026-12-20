from __future__ import annotations

from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

from m3miac.labels import FDI
from m3miac.phantom import affine_for, jaw_phantom


@pytest.fixture(scope="session")
def jaw():
    return jaw_phantom(FDI)


@pytest.fixture(scope="session")
def write_jaw(jaw, tmp_path_factory):
    """Write the phantom with its array axes flipped or permuted and any header on top."""

    def write(
        codes: str = "LPS", flip: tuple[int, ...] = (), order: tuple[int, ...] = (0, 1, 2), name="P_900"
    ) -> Path:
        data = np.flip(jaw.labels, axis=flip) if flip else jaw.labels
        data = np.transpose(data, order)
        path = tmp_path_factory.mktemp("jaw") / f"ToothFairy3{name}.nii.gz"
        nib.save(nib.Nifti1Image(data, affine_for(codes, jaw.spacing)), path)
        return path

    return write
