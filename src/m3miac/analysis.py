"""Study tables computed from the per-site geometry table. No image data is needed at this stage."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .config import Config
from .course import CLASSES, sector
from .run import read_table, write_table
from .stats import (
    ClusterBootstrap,
    group_effect,
    intraclass_correlation,
    precision_of_prevalence,
    side_difference,
    summarise,
)
from .thresholds import convention_agreement, in_contact, prevalence_curve, threshold_grid

CONTINUOUS = (
    "d_root_mm",
    "d_root_vertex_mm",
    "d_root_smooth_mm",
    "d_tooth_mm",
    "d_crown_mm",
    "d_apex_mm",
    "tooth_length_mm",
    "apposition_0.3mm",
    "apposition_0.5mm",
    "apposition_1mm",
    "apposition_2mm",
)


def analyse(config: Config) -> dict[str, Any]:
    out = Path(config.data.output_dir) / "tables"
    sites = read_table(out / "sites.csv")
    sites["eligible"] = sites["eligible"].astype(bool)
    eligible = sites[sites["eligible"]].reset_index(drop=True)
    if eligible.empty:
        raise ValueError("no eligible sites to analyse")
    boot = ClusterBootstrap(config.stats.bootstrap, config.stats.seed)
    grid = threshold_grid(config.thresholds)
    distance, cluster = eligible["d_root_mm"].to_numpy(), eligible["case"].to_numpy()

    flow = _flow(sites)
    curve = prevalence_curve(distance, cluster, grid, boot)
    smooth_curve = prevalence_curve(eligible["d_root_smooth_mm"].to_numpy(), cluster, grid, boot)
    conventions = convention_agreement(distance, config.thresholds.conventions_mm)
    continuous = pd.DataFrame(
        [{"measure": c, **summarise(eligible[c], eligible["case"], boot)} for c in CONTINUOUS]
    )
    course = _course_table(eligible, boot, config)
    estimators = _estimator_table(eligible, config)
    tables = {
        "flow": flow,
        "eligibility_sensitivity": _eligibility_table(sites, config),
        "prevalence_curve": curve,
        "prevalence_curve_smooth": smooth_curve,
        "conventions": conventions,
        "continuous": continuous,
        "course": course,
        "course_rules": _course_rules(eligible, config),
        "estimators": estimators,
    }
    if (out / "shifts.csv").exists():
        tables["uniform_shift"] = _shift_table(read_table(out / "shifts.csv"), eligible, boot, config)
    if (out / "noise.csv").exists():
        tables["random_noise"] = _noise_table(read_table(out / "noise.csv"), eligible, config)
    for name, table in tables.items():
        write_table(table, out / f"{name}.csv")

    summary = _headline(eligible, curve, tables, config)
    path = Path(config.data.output_dir) / "summary.json"
    path.write_text(json.dumps(summary, indent=2, default=_plain), encoding="utf-8", newline="\n")
    return summary


def _flow(sites: pd.DataFrame) -> pd.DataFrame:
    """Inclusion flow: labelled molars, sequential exclusions, eligible molars."""
    rows = [{"step": "labelled", "sites": len(sites), "volumes": sites["case"].nunique()}]
    for reason, part in sites[~sites["eligible"]].groupby("exclusion"):
        rows.append({"step": f"excluded: {reason}", "sites": len(part), "volumes": part["case"].nunique()})
    part = sites[sites["eligible"]]
    rows.append({"step": "eligible", "sites": len(part), "volumes": part["case"].nunique()})
    return pd.DataFrame(rows)


def _eligibility_table(sites: pd.DataFrame, config: Config) -> pd.DataFrame:
    """The main results under other inclusion rules, to show how much they hang on the exclusions."""
    measured = sites[sites["d_root_mm"].notna()]
    flags = measured.filter(like="flag_").astype(bool)
    primary = measured["eligible"]

    def ignoring(*names: str) -> pd.Series:
        return ~flags.drop(columns=[f"flag_{n}" for n in names]).any(axis=1)

    rules = {
        "primary": primary,
        "immature roots kept": ignoring("immature_root"),
        "hardware sites kept": ignoring("hardware_at_site"),
        "certified distances only": primary & measured["distance_certified"].astype(bool),
        "complete crowns only": primary & ~measured["crown_truncated"].astype(bool),
        "every measured site": primary | True,
    }
    rows = []
    for rule, keep in rules.items():
        part = measured[keep]
        row = {
            "rule": rule,
            "sites": len(part),
            "volumes": part["case"].nunique(),
            "median_d_root_mm": part["d_root_mm"].median(),
        }
        for t in config.thresholds.conventions_mm:
            row[f"contact_{t:g}mm"] = in_contact(part["d_root_mm"], t).mean()
        rows.append(row)
    return pd.DataFrame(rows)


def _course_table(eligible: pd.DataFrame, boot: ClusterBootstrap, config: Config) -> pd.DataFrame:
    rows = []
    total = len(eligible)
    for label in CLASSES:
        member = (eligible["course"] == label).to_numpy()
        lo, hi = boot.mean_interval(member[:, None], eligible["case"].to_numpy())
        part = eligible[member]
        row = {
            "course": label,
            "n": int(member.sum()),
            "share": member.sum() / total,
            "ci_low": lo[0],
            "ci_high": hi[0],
            "median_d_root_mm": part["d_root_mm"].median(),
        }
        for t in config.thresholds.conventions_mm:
            row[f"contact_{t:g}mm"] = float(in_contact(part["d_root_mm"], t).mean()) if len(part) else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def _course_rules(eligible: pd.DataFrame, config: Config) -> pd.DataFrame:
    """Class shares under each angle definition and each width of the inferior sector."""
    angles = {
        "nearest patch to canal centre (primary)": "course_angle_deg",
        "closest-approach vector (concept note)": "course_vector_angle_deg",
        "root section centroid to canal centre": "course_section_angle_deg",
        "nearest patch, measured from the tooth axis": "course_tooth_angle_deg",
    }
    inside = eligible["course"] == "interradicular"
    rows = []
    for rule, column in angles.items():
        for half_angle in config.course.swept_half_angles_deg:
            label = eligible[column].map(lambda a, h=half_angle: sector(a, h)).mask(inside, "interradicular")
            shares = label.value_counts(normalize=True)
            rows.append(
                {"rule": rule, "half_angle_deg": half_angle}
                | {c: shares.get(c, 0.0) for c in (*CLASSES, "undefined")}
            )
    return pd.DataFrame(rows)


def _estimator_table(eligible: pd.DataFrame, config: Config) -> pd.DataFrame:
    """Contact prevalence under each distance estimator, same sites and thresholds."""
    rows = []
    for name in ("d_root_mm", "d_root_vertex_mm", "d_root_smooth_mm", "d_root_voxel_mm", "d_tooth_mm"):
        row = {"estimator": name, "median_mm": eligible[name].median()}
        for t in config.thresholds.conventions_mm:
            row[f"contact_{t:g}mm"] = in_contact(eligible[name], t).mean()
        row["mean_excess_over_surface_mm"] = (eligible[name] - eligible["d_root_mm"]).mean()
        rows.append(row)
    return pd.DataFrame(rows)


def _shift_table(
    shifts: pd.DataFrame, eligible: pd.DataFrame, boot: ClusterBootstrap, config: Config
) -> pd.DataFrame:
    """Prevalence after moving a whole boundary, next to the equivalent threshold shift."""
    shifts = shifts[shifts["site_id"].isin(eligible["site_id"])]
    base = eligible.set_index("site_id")["d_root_mm"]
    rows = []
    for (target, k), part in shifts.groupby(["target", "voxels"]):
        distance = part["d_root_mm"]
        measured = distance.notna()
        lo, hi = boot.interval(distance[measured], part.loc[measured, "case"], np.median)
        row = {
            "target": target,
            "voxels": k,
            "n_sites": len(part),
            "n_vanished": int((~measured).sum()),
            "median_mm": distance.median(),
            "median_ci_low": lo,
            "median_ci_high": hi,
        }
        original = base.loc[part["site_id"]].to_numpy()
        for t in config.thresholds.conventions_mm:
            row[f"contact_{t:g}mm"] = in_contact(distance[measured], t).mean()
        for t in config.thresholds.conventions_mm:
            moved = t + 0.3 * k
            row[f"shifted_threshold_{t:g}mm"] = in_contact(original, moved).mean() if moved >= 0 else 0.0
        rows.append(row)
    return pd.DataFrame(rows)


def _noise_table(noise: pd.DataFrame, eligible: pd.DataFrame, config: Config) -> pd.DataFrame:
    """Expected prevalence and label instability under random boundary displacement."""
    merged = noise.merge(eligible[["site_id", "d_root_mm"]], on="site_id")
    rows = []
    for sd, part in merged.groupby("noise_sd_mm"):
        for t in config.thresholds.conventions_mm:
            p = part[f"p_contact_{t:g}mm"]
            label = in_contact(part["d_root_mm"], t)
            rows.append(
                {
                    "noise_sd_mm": sd,
                    "threshold_mm": t,
                    "n_sites": len(part),
                    "prevalence": label.mean(),
                    "expected_prevalence": p.mean(),
                    "label_flip_probability": np.where(label, 1 - p, p).mean(),
                    "ambiguous_share": ((p > 0.05) & (p < 0.95)).mean(),
                    "median_site_sd_mm": part["d_sd_mm"].median(),
                }
            )
    return pd.DataFrame(rows)


def _headline(
    eligible: pd.DataFrame, curve: pd.DataFrame, tables: dict[str, pd.DataFrame], config: Config
) -> dict[str, Any]:
    at = curve.set_index("threshold_mm")
    first, last = at.loc[0.3], at.loc[2.0]
    icc = intraclass_correlation(eligible, "d_root_mm")
    n, volumes = len(eligible), eligible["case"].nunique()
    seed = config.stats.seed
    summary: dict[str, Any] = {
        "label_source": config.data.source,
        "n_sites": n,
        "n_volumes": volumes,
        "d_root_mm": tables["continuous"].set_index("measure").loc["d_root_mm"].to_dict(),
        "prevalence_0.3mm": first[["prevalence", "ci_low", "ci_high"]].to_dict(),
        "prevalence_2mm": last[["prevalence", "ci_low", "ci_high"]].to_dict(),
        "fold_change_0.3_to_2mm": last["prevalence"] / first["prevalence"] if first["prevalence"] else np.inf,
        "course_share": eligible["course"].value_counts(normalize=True).to_dict(),
        "course_vector_undefined": float(eligible["course_vector_angle_deg"].isna().mean()),
        "icc_between_sides": icc,
        "side_difference": side_difference(eligible, "d_root_mm", config.stats.permutations, seed),
        "course_effect_on_distance": group_effect(eligible, "d_root_mm", "course"),
        "set_effect_on_distance": group_effect(eligible, "d_root_mm", "set"),
        "expected_half_width_at_p50": precision_of_prevalence(n, volumes, icc, 0.5),
        "root_is_nearest_part": float(np.mean(np.isclose(eligible["d_root_mm"], eligible["d_tooth_mm"]))),
    }
    if "uniform_shift" in tables:
        canal = tables["uniform_shift"].query("target == 'canal'").set_index("voxels")
        for t in config.thresholds.conventions_mm:
            column = canal[f"contact_{t:g}mm"]
            summary[f"one_voxel_swing_points_{t:g}mm"] = 100 * float(column.loc[1] - column.loc[-1])
    return summary


def _plain(value: Any) -> Any:
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value))
