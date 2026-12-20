"""The data dictionary must describe every column the pipeline writes, and nothing else."""

from __future__ import annotations

import re
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

from m3miac.census import summarise_census
from m3miac.config import Config, PerturbConfig
from m3miac.measure import measure_volume

PAGE = Path(__file__).parents[1] / "docs" / "DATA_DICTIONARY.md"


def documented() -> dict[str, set[str]]:
    tables: dict[str, set[str]] = {}
    current = None
    for line in PAGE.read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            match = re.search(r"`(\w+)\.csv`", line)
            current = tables.setdefault(match[1], set()) if match else None
        elif current is not None and line.startswith("| `"):
            current.update(re.findall(r"`([^`]+)`", line.split("|")[1]))
    return tables


@pytest.fixture(scope="module")
def written(write_jaw):
    result = measure_volume(write_jaw(), replace(Config(), perturb=PerturbConfig(noise_replicates=2)))
    return {
        "sites": set(result.sites[0]),
        "shifts": set(result.shifts[0]),
        "noise": set(result.noise[0]),
        "audit": set(result.audit),
    }


@pytest.mark.parametrize("table", ["sites", "shifts", "noise", "audit"])
def test_every_column_is_documented(written, table):
    assert documented()[table] == written[table]


ROOT = Path(__file__).parents[1]
PAGES = [ROOT / "README.md", ROOT / "DATA_LICENSE.md", *sorted((ROOT / "docs").glob("*.md"))]


def anchors(page: Path) -> set[str]:
    """Heading anchors as GitHub builds them: link targets dropped, punctuation removed."""
    headings = re.findall(r"^#+ (.+)$", page.read_text(encoding="utf-8"), re.M)
    plain = [re.sub(r"\]\([^)]*\)|[\[`]", "", h).lower() for h in headings]
    return {re.sub(r"[^\w\- ]", "", h).replace(" ", "-") for h in plain}


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_relative_links_resolve(page):
    for target in re.findall(r"\]\(([^)\s]+)\)", page.read_text(encoding="utf-8")):
        if target.startswith("http"):
            continue
        name, _, anchor = target.partition("#")
        linked = (page.parent / name).resolve() if name else page
        assert linked.exists(), target
        if anchor:
            assert anchor in anchors(linked), target


def test_census_figures_quoted_in_the_docs():
    census = pd.read_csv(ROOT / "results" / "census" / "reference_census.csv", dtype={"side": str})
    summary = summarise_census(census)
    current = summary[(summary["release"] == "v02 (527)") & (summary["set"] == "all")].iloc[0]
    assert (current["volumes"], current["third_molars"], current["volumes_with_third_molar"]) == (
        527,
        579,
        354,
    )
