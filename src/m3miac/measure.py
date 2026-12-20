"""All measurements of one volume: one row per labelled third molar, eligible or not."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from .canal import apposition_length, centreline, distance_profile
from .config import Config
from .course import axis_tilt, classify_course
from .distance import measure_distances, min_distance
from .eligibility import assess_truncation, exclusion_reason, immature_root
from .labels import SCHEMES, SIDES, LabelScheme, case_key, case_set, is_removed_duplicate
from .orientation import Orientation, infer_orientation, label_centroids
from .perturb import noise_rows, shift_rows
from .site import Site, SiteError, build_site
from .surface import extract_mesh
from .volume import LabelVolume, load_label_volume

Row = dict[str, Any]


@dataclass
class VolumeResult:
    sites: list[Row]
    shifts: list[Row]
    noise: list[Row]
    audit: Row


def measure_volume(path: str | Path, config: Config, perturb: bool = True) -> VolumeResult:
    key = case_key(str(path))
    scheme = SCHEMES[config.data.label_scheme]
    volume = load_label_volume(path)
    stats = label_centroids(volume)
    orientation = infer_orientation(volume, scheme, stats)
    result = VolumeResult([], [], [], _audit_row(key, volume, orientation))
    for side in SIDES:
        if scheme.third_molar(side) >= len(stats.count) or stats.count[scheme.third_molar(side)] == 0:
            continue
        base = {
            "site_id": f"{key}_{side}",
            "case": key,
            "set": case_set(key),
            "side": side,
            "label_source": config.data.source,
            "removed_duplicate": is_removed_duplicate(key),
        }
        try:
            site = build_site(volume, scheme, stats, orientation, side, config)
        except SiteError as reason:
            result.sites.append({**base, "eligible": False, "exclusion": str(reason)})
            continue
        row = measure_site(site, scheme, config)
        result.sites.append({**base, **row})
        if perturb:  # every measurable site, so that eligibility rules can change without a rerun
            ident = {"site_id": base["site_id"], "case": key}
            result.shifts += [{**ident, **r} for r in shift_rows(site, config.perturb)]
            result.noise += [
                {**ident, **r}
                for r in noise_rows(
                    site,
                    row["d_root_mm"],
                    config.perturb,
                    config.thresholds.conventions_mm,
                    seed=[config.stats.seed, *base["site_id"].encode()],
                )
            ]
    return result


def measure_site(site: Site, scheme: LabelScheme, config: Config) -> Row:
    spacing, origin = site.roi.spacing, site.roi.origin
    geometry, frame = site.geometry, site.frame
    root = measure_distances(site.root, site.canal, spacing, origin)
    d_tooth = min_distance(site.tooth, site.canal, spacing, origin)
    d_crown = min_distance(site.crown, site.canal, spacing, origin)

    canal_mesh = extract_mesh(site.canal, spacing, origin)
    root_mesh = extract_mesh(site.root, spacing, origin)
    line = centreline(site.canal, spacing, origin)
    profile = distance_profile(line, canal_mesh, root_mesh)
    closest = root.surface
    course = classify_course(
        (np.argwhere(site.root) + origin) * spacing,
        line,
        closest.point_a,
        closest.point_b,
        geometry.n_roots,
        geometry.axis,
        frame,
        config.course,
    )
    buccal, mesial, superior = frame.components(closest.point_b - closest.point_a)
    crown_direction = -geometry.axis
    apex = cKDTree(canal_mesh.vertices).query(geometry.apices)[0].min()
    hardware = _hardware_distance(site, scheme, (closest.point_a + closest.point_b) / 2)
    truncation = assess_truncation(site.tooth, site.root, site.roi, site.canal_faces)
    settled = truncation.labels_certified(closest.distance, config.thresholds.stop_mm)

    flags = {
        "tooth_fragment": site.tooth_secondary_fraction > config.eligibility.max_secondary_component,
        "root_truncated": truncation.root_faces > 0,
        "canal_truncated_near_tooth": not settled,
        "immature_root": immature_root(
            geometry.root_crown_ratio, geometry.apical_pulp_mm2, config.eligibility
        ),
        "hardware_at_site": hardware <= config.eligibility.hardware_radius_mm,
    }
    reason = exclusion_reason(flags)
    row: Row = {
        "eligible": reason == "",
        "exclusion": reason,
        "d_root_mm": closest.distance,
        "d_root_vertex_mm": root.vertex,
        "d_root_smooth_mm": root.smooth,
        "d_root_voxel_mm": root.voxel,
        "d_tooth_mm": d_tooth,
        "d_crown_mm": d_crown,
        "d_apex_mm": float(apex),
        "closest_root_level": _root_level(site, closest.point_a),
        "gap_buccal_mm": buccal,
        "gap_mesial_mm": mesial,
        "gap_superior_mm": superior,
        "gap_horizontal_mm": float(np.hypot(buccal, mesial)),
        "interposed_bone": _interposed_bone(site, scheme, closest.point_a, closest.point_b),
        "course": course.label,
        "course_angle_deg": course.angle_deg,
        "course_vector_angle_deg": course.vector_angle_deg,
        "course_section_angle_deg": course.section_angle_deg,
        "course_tooth_angle_deg": course.tooth_angle_deg,
        "canal_in_hull_mm": course.hull_length_mm,
        "n_roots": geometry.n_roots,
        "furcation_mm": geometry.furcation_mm,
        "tooth_length_mm": geometry.length_mm,
        "cervix_mm": geometry.cervix_mm,
        "cervix_source": geometry.cervix_source,
        "root_crown_ratio": geometry.root_crown_ratio,
        "apical_pulp_mm2": geometry.apical_pulp_mm2,
        "pulp_apex_gap_mm": geometry.pulp_apex_gap_mm,
        "axis_votes_for": geometry.crown_votes[0],
        "axis_votes_against": geometry.crown_votes[1],
        "elongation": geometry.elongation,
        "root_buccal_tilt_deg": axis_tilt(geometry.axis, frame),
        "angulation_deg": float(
            np.degrees(np.arctan2(crown_direction @ frame.mesial, crown_direction @ frame.superior))
        ),
        "tooth_mm3": site.tooth_mm3,
        "canal_mm3": site.canal_mm3,
        "tooth_secondary_fraction": site.tooth_secondary_fraction,
        "canal_components": site.canal_components,
        "canal_length_roi_mm": line.length_mm,
        "crown_truncated": truncation.tooth_faces > truncation.root_faces,
        "canal_faces_touched": truncation.canal_faces,
        "canal_clearance_mm": truncation.clearance_mm,
        "distance_certified": truncation.distance_certified(closest.distance),
        "hardware_mm": hardware,
        "canal_pairing_ok": site.canal_paired_by_geometry,
        "superior_source": frame.superior_source,
        "mesial_source": frame.mesial_source,
        **{f"flag_{name}": value for name, value in flags.items()},
    }
    for threshold in config.thresholds.apposition_mm:
        row[f"apposition_{threshold:g}mm"] = apposition_length(line, profile, threshold)
    return row


def _root_level(site: Site, point: np.ndarray) -> float:
    """Position of the closest approach along the root: 0 at the cervix, 1 at the apex."""
    index = np.rint(point / site.roi.spacing - site.roi.origin).astype(int)
    index = np.clip(index, 0, np.array(site.roi.labels.shape) - 1)
    along = site.geometry.level[tuple(index)] - site.geometry.cervix_mm
    return float(np.clip(along / site.geometry.root_mm, 0, 1))


def _hardware_distance(site: Site, scheme: LabelScheme, point: np.ndarray) -> float:
    hardware = np.isin(site.roi.labels, tuple(scheme.hardware.values()))
    if not hardware.any():
        return float("inf")
    return float(np.linalg.norm(site.roi.to_mm(np.argwhere(hardware)) - point, axis=1).min())


def _interposed_bone(site: Site, scheme: LabelScheme, a: np.ndarray, b: np.ndarray) -> float:
    """Share of the closest-approach segment labelled as mandibular bone (NaN below one voxel)."""
    if np.linalg.norm(a - b) < site.roi.spacing.min() - 1e-6:
        return float("nan")
    samples = a + np.linspace(0, 1, 50)[:, None] * (b - a)
    index = np.rint(samples / site.roi.spacing - site.roi.origin).astype(int)
    index = np.clip(index, 0, np.array(site.roi.labels.shape) - 1)
    values = site.roi.labels[tuple(index.T)]
    return float(np.mean(values == scheme.mandible))


def _audit_row(key: str, volume: LabelVolume, orientation: Orientation) -> Row:
    return {
        "case": key,
        "set": case_set(key),
        "shape": "x".join(map(str, volume.shape)),
        "spacing_mm": "x".join(f"{s:.4g}" for s in volume.spacing),
        "header_codes": volume.header_codes,
        "superior_votes_for": orientation.superior_votes[0],
        "superior_votes_against": orientation.superior_votes[1],
        "anterior_votes_for": orientation.anterior_votes[0],
        "anterior_votes_against": orientation.anterior_votes[1],
        "header_superior_ok": orientation.header_superior_ok,
        "header_anterior_ok": orientation.header_anterior_ok,
        "label38_on_header_left": orientation.label38_on_header_left,
    }
