"""Sampling frame of the expert annotation, read from public cross-validation metadata.

nnU-Net's ``summary.json`` lists, for every case and class, the number of voxels in the *reference*
(``n_ref``). That is enough to count the annotated third molars and canals without the images.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from .labels import DUPLICATE_TWINS, MIC_DKFZ, SIDES, case_key, case_set

VOXEL_MM3 = 0.3**3


def read_census(summary_path: str | Path) -> pd.DataFrame:
    """One row per volume side with reference and predicted voxel counts of tooth, pulp and canal."""
    cases = json.loads(Path(summary_path).read_text(encoding="utf-8"))["metric_per_case"]
    rows = []
    for case in cases:
        key = case_key(case["reference_file"])
        for side in SIDES:
            metrics = case["metrics"]
            tooth = metrics[str(MIC_DKFZ.third_molar(side))]
            canal = metrics[str(MIC_DKFZ.canal[side])]
            pulp = metrics[str(MIC_DKFZ.third_molar_pulp(side))]
            rows.append(
                {
                    "case": key,
                    "set": case_set(key),
                    "side": side,
                    "removed_duplicate": key in DUPLICATE_TWINS,
                    "ref_tooth_voxels": int(tooth["n_ref"]),
                    "ref_pulp_voxels": int(pulp["n_ref"]),
                    "ref_canal_voxels": int(canal["n_ref"]),
                    "pred_tooth_voxels": int(tooth["n_pred"]),
                    "pred_canal_voxels": int(canal["n_pred"]),
                    "dice_tooth": tooth["Dice"] if tooth["n_ref"] else float("nan"),
                    "dice_canal": canal["Dice"],
                }
            )
    return pd.DataFrame(rows).sort_values(["case", "side"], ignore_index=True)


def summarise_census(census: pd.DataFrame) -> pd.DataFrame:
    """Counts by release and acquisition set."""
    rows = []
    for release, table in (("v00 (532)", census), ("v02 (527)", census[~census["removed_duplicate"]])):
        for subset in ("all", "A", "B", "C"):
            part = table if subset == "all" else table[table["set"] == subset]
            labelled = part[(part["ref_tooth_voxels"] > 0) & (part["ref_canal_voxels"] > 0)]
            per_volume = labelled.groupby("case").size()
            rows.append(
                {
                    "release": release,
                    "set": subset,
                    "volumes": part["case"].nunique(),
                    "volumes_with_both_canals": int(
                        (part.groupby("case")["ref_canal_voxels"].min() > 0).sum()
                    ),
                    "third_molars": len(labelled),
                    "volumes_with_third_molar": len(per_volume),
                    "bilateral_volumes": int((per_volume == 2).sum()),
                    "side_38": int((labelled["side"] == "38").sum()),
                    "side_48": int((labelled["side"] == "48").sum()),
                }
            )
    return pd.DataFrame(rows)
