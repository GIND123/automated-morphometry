"""The documented command sequence, from label maps on disk to tables, figures and QC sheets."""

from __future__ import annotations

import json

import nibabel as nib
import pandas as pd
import pytest

from m3miac.cli import main
from m3miac.labels import FDI
from m3miac.phantom import affine_for, jaw_phantom

GAPS = {"P_001": (1.2, 0.0), "P_002": (0.3, 0.6), "F_001": (2.4, 1.5), "S_0000": (0.0, 3.0)}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    root = tmp_path_factory.mktemp("study")
    labels = root / "labelsTr"
    labels.mkdir()
    for case, (left, right) in GAPS.items():
        phantom = jaw_phantom(FDI, {"38": left, "48": right})
        image = nib.Nifti1Image(phantom.labels, affine_for("LPS", phantom.spacing))
        nib.save(image, labels / f"ToothFairy3{case}.nii.gz")
    config = root / "config.yaml"
    config.write_text(
        f"data:\n  labels_dir: {labels.as_posix()}\n  output_dir: {(root / 'out').as_posix()}\n"
        "  source: phantom\nperturb:\n  noise_replicates: 4\nstats:\n  bootstrap: 200\n",
        encoding="utf-8",
    )
    main(["measure", "--config", str(config), "--workers", "2"])
    main(["analyse", "--config", str(config)])
    return config, root / "out"


def test_measure_writes_every_site_and_a_manifest(run):
    _, out = run
    sites = pd.read_csv(out / "tables" / "sites.csv", dtype={"side": str})
    assert len(sites) == 2 * len(GAPS)
    assert sites["site_id"].is_unique
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["n_label_files"] == len(GAPS)
    assert manifest["failures"] == {}


def test_analysis_tables_are_consistent(run):
    _, out = run
    sites = pd.read_csv(out / "tables" / "sites.csv")
    curve = pd.read_csv(out / "tables" / "prevalence_curve.csv").set_index("threshold_mm")
    flow = pd.read_csv(out / "tables" / "flow.csv").set_index("step")
    rules = pd.read_csv(out / "tables" / "eligibility_sensitivity.csv").set_index("rule")
    n = int(sites["eligible"].sum())
    assert flow.loc["eligible", "sites"] == n == rules.loc["primary", "sites"]
    assert rules.loc["every measured site", "sites"] == sites["d_root_mm"].notna().sum()
    assert curve.loc[1.0, "prevalence"] == pytest.approx(rules.loc["primary", "contact_1mm"], abs=1e-5)
    shares = pd.read_csv(out / "tables" / "course_rules.csv").set_index(["rule", "half_angle_deg"])
    assert shares.sum(axis=1).round(4).eq(1).all()


def test_figures_and_qc_sheets(run):
    config, out = run
    main(["figures", "--config", str(config)])
    main(["qc", "--config", str(config), "--n", "2"])
    assert {p.stem for p in (out / "figures").glob("*.png")} == {
        "prevalence_curve",
        "distance_distribution",
        "canal_course",
        "course_rules",
        "uniform_shift",
    }
    assert (out / "qc" / "qc_01.png").exists()
    assert len(pd.read_csv(out / "qc" / "reading_form.csv")) == 2


def test_a_run_agrees_with_itself(run, tmp_path):
    _, out = run
    twin = tmp_path / "twin" / "tables"
    twin.mkdir(parents=True)
    (twin / "sites.csv").write_bytes((out / "tables" / "sites.csv").read_bytes())
    main(["compare", str(out), str(twin.parent), "--out", str(tmp_path / "agreement")])
    stats = pd.read_csv(tmp_path / "agreement" / "distance_agreement.csv").iloc[0]
    assert stats["bias_mm"] == 0
    assert stats["within_one_voxel"] == 1
