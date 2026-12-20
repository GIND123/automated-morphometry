from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from m3miac.agreement import sides_swapped, swap_sides
from m3miac.config import ThresholdConfig, load_config
from m3miac.eligibility import assess_truncation, exclusion_reason
from m3miac.labels import DUPLICATE_TWINS, FDI, MIC_DKFZ, case_key, case_set
from m3miac.perturb import shift_masks, smooth_field
from m3miac.phantom import capsule_pair
from m3miac.stats import ClusterBootstrap, cohen_kappa, group_effect, intraclass_correlation, side_difference
from m3miac.thresholds import convention_agreement, in_contact, prevalence_curve, threshold_grid
from m3miac.volume import Roi, gap_to_face, touched_faces


@pytest.mark.parametrize(
    ("name", "key"),
    [
        ("ToothFairy3P_001.nii.gz", "P_001"),
        ("ToothFairy3P_001_0000.nii.gz", "P_001"),
        ("ToothFairy3S_0000.nii.gz", "S_0000"),
        ("ToothFairy3S_0000_0000.nii.gz", "S_0000"),
        (r"C:\data\ToothFairy3F_063.nii.gz", "F_063"),
    ],
)
def test_case_key(name, key):
    assert case_key(name) == key


def test_case_key_rejects_foreign_names():
    with pytest.raises(ValueError):
        case_key("scan_12.nii.gz")


def test_label_schemes_agree_on_roles():
    assert (FDI.third_molar("38"), FDI.third_molar_pulp("48")) == (38, 148)
    assert (MIC_DKFZ.third_molar("38"), MIC_DKFZ.third_molar("48")) == (34, 42)
    assert (MIC_DKFZ.third_molar_pulp("38"), MIC_DKFZ.third_molar_pulp("48")) == (69, 77)
    assert FDI.canal == MIC_DKFZ.canal == {"38": 3, "48": 4}
    assert [case_set(k) for k in ("P_1", "F_1", "S_1")] == ["A", "B", "C"]
    assert len(DUPLICATE_TWINS) == 5


def test_unknown_configuration_key_is_an_error(tmp_path):
    path = tmp_path / "c.yaml"
    path.write_text("roi:\n  margin: 3\n", encoding="utf-8")
    with pytest.raises(ValueError, match="margin"):
        load_config(path)


def test_threshold_is_inclusive_and_float_safe():
    assert in_contact(np.array([0.3 + 1e-8, 0.30002, np.nan]), 0.3).tolist() == [True, False, False]
    grid = threshold_grid(ThresholdConfig())
    assert len(grid) == 21 and grid[0] == 0 and grid[-1] == 2


def test_prevalence_curve_is_monotone_and_reclassification_is_its_increment():
    rng = np.random.default_rng(3)
    d = rng.exponential(1.0, 200)
    curve = prevalence_curve(
        d, np.repeat(np.arange(100), 2), threshold_grid(ThresholdConfig()), ClusterBootstrap(200)
    )
    assert curve["prevalence"].is_monotonic_increasing
    np.testing.assert_allclose(curve["reclassified"][1:], np.diff(curve["prevalence"]))
    assert (curve["ci_low"] <= curve["prevalence"]).all() and (curve["ci_high"] >= curve["prevalence"]).all()


def test_convention_agreement():
    table = convention_agreement(np.array([0.0, 0.4, 0.9, 3.0]), (0.0, 0.5, 1.0))
    first = table.iloc[0]
    assert (first["prevalence_a"], first["prevalence_b"], first["fold_change"]) == (0.25, 0.5, 2.0)
    assert first["reclassified"] == 0.25


def test_cluster_bootstrap_widens_with_duplicated_observations():
    rng = np.random.default_rng(4)
    x = rng.normal(size=100)
    doubled, clusters = np.repeat(x, 2), np.repeat(np.arange(100), 2)
    boot = ClusterBootstrap(1000, seed=1)
    width = lambda iv: iv[1] - iv[0]  # noqa: E731
    clustered = width(boot.interval(doubled, clusters, np.mean))
    naive = width(boot.interval(doubled, np.arange(200), np.mean))
    assert clustered > 1.2 * naive
    lo, hi = boot.mean_interval(doubled[:, None], clusters)
    assert (lo[0], hi[0]) == pytest.approx(boot.interval(doubled, clusters, np.mean))


def test_kappa():
    assert cohen_kappa([1, 1, 0, 0], [1, 1, 0, 0]) == 1
    assert cohen_kappa([1, 0, 1, 0], [1, 1, 0, 0]) == 0


def make_pairs(shift: float) -> pd.DataFrame:
    rng = np.random.default_rng(5)
    case = np.repeat([f"P_{i}" for i in range(80)], 2)
    base = np.repeat(rng.normal(5, 2, 80), 2) + rng.normal(0, 0.5, 160)
    side = np.tile(["38", "48"], 80)
    return pd.DataFrame({"case": case, "side": side, "d": base + shift * (side == "38")})


def test_side_and_group_tests_detect_only_a_real_shift():
    assert side_difference(make_pairs(0.0), "d", 999, 0)["p_value"] > 0.05
    assert side_difference(make_pairs(0.6), "d", 999, 0)["p_value"] < 0.01
    assert intraclass_correlation(make_pairs(0.0), "d") > 0.85
    assert group_effect(make_pairs(0.0), "d", "side")["p_value"] > 0.05
    assert group_effect(make_pairs(0.6), "d", "side")["p_value"] < 0.01


def test_truncation_certificate():
    labels = np.zeros((40, 30, 30), dtype=np.int16)
    tooth = np.zeros(labels.shape, bool)
    tooth[10:20, 10:20, 10:20] = True
    roi = Roi(labels, np.zeros(3, int), np.full(3, 0.3), np.array(labels.shape))
    canal = np.zeros(labels.shape, bool)
    canal[0:15, 24:27, 12:15] = True  # leaves through the first face of axis 0
    faces = touched_faces(canal, roi)
    assert faces == [(0, 0)]
    assert gap_to_face(tooth, roi, (0, 0)) == pytest.approx(3.0)
    state = assess_truncation(tooth, tooth, roi, faces)
    assert state.clearance_mm == pytest.approx(3.0)
    assert state.distance_certified(2.9) and not state.distance_certified(3.1)
    assert state.labels_certified(8.0, up_to_mm=2.0)  # distant canal: the label is settled anyway
    assert not state.labels_certified(8.0, up_to_mm=3.5)
    assert assess_truncation(tooth, tooth, roi, []).distance_certified(99.0)


def test_exclusion_reason_follows_protocol_order():
    assert exclusion_reason({"immature_root": True, "root_truncated": True}) == "root_truncated"
    assert exclusion_reason({"immature_root": False}) == ""


def test_shift_is_a_euclidean_ball():
    mask = np.zeros((15, 15, 15), bool)
    mask[7, 7, 7] = True
    spacing = np.full(3, 0.3)
    grown = shift_masks(mask, (2,), spacing)[2]
    expected = sum(
        i * i + j * j + k * k <= 4 for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3)
    )
    assert grown.sum() == expected
    assert shift_masks(grown, (-2, 0), spacing)[-2].sum() >= 1
    assert not shift_masks(mask, (-1,), spacing)[-1].any()


def test_smooth_field_has_unit_variance():
    field = smooth_field(np.random.default_rng(0), (60, 60, 60), np.full(3, 3.0))
    assert field.std() == pytest.approx(1, abs=0.08)


def test_capsule_pair_gap():
    _, _, truth = capsule_pair(0.8, np.random.default_rng(0))
    assert truth == pytest.approx(0.8, abs=1e-6)


def test_exchanged_side_names_are_detected_and_undone():
    rng = np.random.default_rng(5)
    table = make_pairs(0.0).assign(site_id=lambda t: t["case"] + "_" + t["side"])
    table["tooth_mm3"] = rng.uniform(400, 1200, len(table))
    other = table.assign(tooth_mm3=table["tooth_mm3"] * rng.normal(1, 0.02, len(table)))
    assert not sides_swapped(table, other)
    renamed = swap_sides(other)
    assert sides_swapped(table, renamed)
    pd.testing.assert_frame_equal(swap_sides(renamed), other)
