"""Label dictionaries for the two public encodings of ToothFairy3.

``fdi``        the official encoding (extended FDI ids, pulp = tooth + 100).
``mic_dkfz``   the consecutive 0-77 encoding of the MIC-DKFZ nnU-Net release.

Everything downstream works on *roles* (tooth, pulp, canal, hardware), never on raw ids, so the
same code runs on both encodings. Side is the FDI quadrant of the label ("38" or "48"); it is the
side *as labelled*, see docs/DATASET.md for the laterality caveat.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from functools import cached_property

import numpy as np

SIDES = ("38", "48")
UPPER_TEETH = tuple(range(11, 19)) + tuple(range(21, 29))
LOWER_TEETH = tuple(range(31, 39)) + tuple(range(41, 49))


@dataclass(frozen=True)
class LabelScheme:
    name: str
    mandible: int
    canal: dict[str, int]  # side -> inferior alveolar canal id
    hardware: dict[str, int]
    tooth: dict[int, int]  # FDI -> id
    pulp: dict[int, int]  # FDI -> id
    upper_structures: tuple[int, ...] = (2, 5, 6)  # maxilla and maxillary sinuses
    pharynx: int = 7

    def third_molar(self, side: str) -> int:
        return self.tooth[int(side)]

    def third_molar_pulp(self, side: str) -> int:
        return self.pulp[int(side)]

    @staticmethod
    def other_side(side: str) -> str:
        return "48" if side == "38" else "38"

    @staticmethod
    def quadrant(side: str) -> int:
        return int(side) // 10

    def same_side_teeth(self, side: str, positions: tuple[int, ...]) -> list[int]:
        """Label ids of the teeth at FDI ``positions`` in the quadrant of ``side``."""
        return [self.tooth[self.quadrant(side) * 10 + p] for p in positions]

    @cached_property
    def lookup_fdi(self) -> np.ndarray:
        """Lookup table label id -> FDI tooth number (0 for anything that is not a tooth)."""
        size = max([*self.tooth.values(), *self.pulp.values(), *self.hardware.values()]) + 1
        table = np.zeros(size, dtype=np.int16)
        for fdi, idx in self.tooth.items():
            table[idx] = fdi
        return table


_ALL = UPPER_TEETH + LOWER_TEETH

FDI = LabelScheme(
    name="fdi",
    mandible=1,
    canal={"38": 3, "48": 4},
    hardware={"bridge": 8, "crown": 9, "implant": 10},
    tooth={f: f for f in _ALL},
    pulp={f: 100 + f for f in _ALL},
)

MIC_DKFZ = LabelScheme(
    name="mic_dkfz",
    mandible=1,
    canal={"38": 3, "48": 4},
    hardware={"bridge": 8, "crown": 9, "implant": 10},
    tooth={f: 11 + i for i, f in enumerate(_ALL)},
    pulp={f: 46 + i for i, f in enumerate(_ALL)},
)

SCHEMES = {s.name: s for s in (FDI, MIC_DKFZ)}

# Scans the organisers removed in release v01 because they duplicate a retained scan. The retained
# twins were identified here from volume shape and reference voxel counts (docs/DATASET.md).
DUPLICATE_TWINS = {
    "P_120": "P_116",
    "P_121": "P_117",
    "P_262": "P_260",
    "P_263": "P_261",
    "P_378": "P_377",
}


_CASE = re.compile(r"([FPS])_?(\d+)(?:_0000)?(?:\.nii\.gz|\.nii|\.mha)?$")


def case_key(name: str) -> str:
    """Reduce any file or case name to ``<set>_<number>``, e.g. ``ToothFairy3P_001.nii.gz`` -> ``P_001``.

    The nnU-Net image channel suffix is dropped, but ``S_0000`` is itself a case.
    """
    match = _CASE.search(name)
    if match is None:
        raise ValueError(f"cannot parse a ToothFairy case id from {name!r}")
    return f"{match[1]}_{match[2]}"


def case_set(key: str) -> str:
    """Acquisition subset (A, B or C) from the case letter."""
    return {"P": "A", "F": "B", "S": "C"}[key[0]]


def is_removed_duplicate(key: str) -> bool:
    return key in DUPLICATE_TWINS
