"""End-to-end checks on a phantom jaw with known geometry."""

from __future__ import annotations

from dataclasses import replace
from itertools import pairwise

import nibabel as nib
import numpy as np
import pytest

from m3miac.config import Config, PerturbConfig
from m3miac.labels import FDI
from m3miac.measure import measure_volume
from m3miac.phantom import affine_for, jaw_phantom

FAST = replace(Config(), perturb=PerturbConfig(noise_replicates=4))
INVARIANT = (
    "d_root_mm",
    "d_root_vertex_mm",
    "d_tooth_mm",
    "gap_superior_mm",
    "tooth_length_mm",
    "cervix_mm",
    "apposition_1mm",
)


@pytest.fixture(scope="module")
def reference(write_jaw):
    result = measure_volume(write_jaw(), FAST)
    return result, {row["side"]: row for row in result.sites}


def test_both_molars_are_found_and_eligible(reference):
    _, sites = reference
    assert set(sites) == {"38", "48"}
    assert all(s["eligible"] for s in sites.values()), {k: v["exclusion"] for k, v in sites.items()}


def test_distance_recovers_the_designed_gap(reference, jaw):
    _, sites = reference
    for side, gap in jaw.gap_mm.items():
        # each voxelised surface is off by up to half a voxel, so the gap by up to one
        assert sites[side]["d_root_mm"] == pytest.approx(gap, abs=0.3 + 1e-6)
        assert sites[side]["d_tooth_mm"] <= sites[side]["d_root_mm"] + 1e-9


def test_geometry_of_the_designed_tooth(reference):
    _, sites = reference
    for site in sites.values():
        assert site["n_roots"] == 2
        assert site["tooth_length_mm"] == pytest.approx(16, abs=0.6)
        assert site["course"] == "inferior"
        assert abs(site["angulation_deg"]) < 8
        assert abs(site["root_buccal_tilt_deg"]) < 8
        assert site["course_tooth_angle_deg"] == pytest.approx(site["course_angle_deg"], abs=8)
        assert site["axis_votes_against"] == 0
        assert site["d_crown_mm"] > site["d_root_mm"] + 3


def test_contacting_site_has_no_defined_vector_course(reference):
    _, sites = reference
    if sites["48"]["d_root_mm"] == 0:
        assert np.isnan(sites["48"]["course_vector_angle_deg"])
        assert sites["48"]["course"] == "inferior"


def test_audit_reports_the_wrong_header(reference):
    audit = reference[0].audit
    assert audit["header_superior_ok"] is False  # the phantom mimics the release: "S" runs inferiorly
    assert audit["header_anterior_ok"] is True


@pytest.mark.parametrize(
    ("codes", "flip", "order"),
    [
        ("LPI", (), (0, 1, 2)),
        ("LPS", (2,), (0, 1, 2)),
        ("LAS", (1, 2), (0, 1, 2)),
        ("RPS", (0,), (0, 1, 2)),
        ("SPL", (), (2, 1, 0)),
        ("PLS", (), (1, 0, 2)),
    ],
)
def test_result_does_not_depend_on_array_layout_or_header(reference, write_jaw, codes, flip, order):
    _, expected = reference
    for row in measure_volume(write_jaw(codes, flip, order), FAST, perturb=False).sites:
        want = expected[row["side"]]
        for name in INVARIANT:
            assert row[name] == pytest.approx(want[name], abs=0.31), name
        assert row["course"] == want["course"]
        assert row["d_root_mm"] == pytest.approx(want["d_root_mm"], abs=0.05)


@pytest.mark.parametrize(("shift", "course"), [(3.5, "buccal"), (-3.5, "lingual")])
@pytest.mark.parametrize("flip", [(), (0,), (2,)])
def test_buccal_means_away_from_the_midline(tmp_path, shift, course, flip):
    phantom = jaw_phantom(FDI, {"38": -1.5, "48": -1.5}, buccal_shift_mm=shift)
    data = np.flip(phantom.labels, axis=flip) if flip else phantom.labels
    path = tmp_path / "ToothFairy3P_902.nii.gz"
    nib.save(nib.Nifti1Image(data, affine_for("LPS", phantom.spacing)), path)
    rows = measure_volume(path, FAST, perturb=False).sites
    assert len(rows) == 2
    for row in rows:
        assert row["course"] == course
        assert np.sign(row["gap_buccal_mm"]) == np.sign(shift)


def test_dilation_equals_a_threshold_shift_and_erosion_increases_distance(reference):
    result, sites = reference
    for side in ("38", "48"):
        rows = {
            r["voxels"]: r["d_root_mm"]
            for r in result.shifts
            if r["target"] == "canal" and r["site_id"].endswith(side)
        }
        ordered = [rows[k] for k in sorted(rows)]
        assert all(a >= b - 1e-9 for a, b in pairwise(ordered) if np.isfinite(a))
        for k in (1, 2, 3):
            assert rows[k] == pytest.approx(max(sites[side]["d_root_mm"] - 0.3 * k, 0), abs=0.2)


def test_noise_rows_are_reproducible(write_jaw, reference):
    again = measure_volume(write_jaw(), FAST)
    assert again.noise == reference[0].noise


def test_truncated_tooth_is_excluded(jaw, tmp_path):
    data = jaw.labels[:, : int(38 / 0.3)]  # cuts through both third molars
    path = tmp_path / "ToothFairy3P_901.nii.gz"
    nib.save(nib.Nifti1Image(data, affine_for("LPS", 0.3)), path)
    rows = measure_volume(path, FAST).sites
    assert {r["exclusion"] for r in rows} <= {"root_truncated", "tooth_fragment"}
    assert not any(r["eligible"] for r in rows)


def test_orientation_holds_with_only_the_third_molars_left(jaw, tmp_path):
    """Network masks of near-edentulous jaws keep little but the third molars and the canals."""
    labels = jaw.labels.copy()
    keep = (FDI.mandible, *FDI.canal.values(), 38, 48, FDI.pulp[38], FDI.pulp[48])
    labels[~np.isin(labels, keep)] = 0
    path = tmp_path / "ToothFairy3P_903.nii.gz"
    nib.save(nib.Nifti1Image(labels, affine_for("LPS", jaw.spacing)), path)
    result = measure_volume(path, FAST, perturb=False)
    assert result.audit["superior_votes_for"] >= 2
    assert result.audit["superior_votes_against"] == 0
    for row in result.sites:
        assert row["course"] == "inferior"
        assert row["gap_superior_mm"] <= 0
