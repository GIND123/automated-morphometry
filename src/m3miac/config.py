"""Analysis configuration. Every tunable constant of the study lives here or in a YAML override."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields, is_dataclass
from pathlib import Path
from typing import Any

import yaml


@dataclass(frozen=True)
class DataConfig:
    labels_dir: str = "data/raw/ToothFairy3/labelsTr"
    label_scheme: str = "fdi"
    source: str = "expert"  # "expert" or "model": carried into every output table
    output_dir: str = "results/primary"
    drop_duplicates: bool = True


@dataclass(frozen=True)
class RoiConfig:
    margin_mm: float = 12.0  # padding around the tooth; enlarged automatically when the canal is farther


@dataclass(frozen=True)
class EligibilityConfig:
    min_tooth_mm3: float = 150.0  # below this the label is a fragment, not a measurable tooth
    min_canal_mm3: float = 50.0
    max_secondary_component: float = 0.05  # tooth mass allowed outside the main component
    hardware_radius_mm: float = 5.0  # crown, bridge or implant label this close to the closest approach
    min_root_crown_ratio: float = 1.0  # root length / crown height; below -> incomplete formation
    max_apical_pulp_mm2: float = 3.0  # pulp section 2 mm from the apex; above -> open apex


@dataclass(frozen=True)
class ToothConfig:
    cervix_bounds: tuple[float, float] = (0.25, 0.60)  # admissible cervical level, fraction of length
    cervix_fallback: float = 0.42
    root_min_section_mm2: float = 1.5
    root_min_length_mm: float = 1.5


@dataclass(frozen=True)
class CourseConfig:
    slab_half_width_mm: float = 1.0
    inferior_half_angle_deg: float = 45.0
    swept_half_angles_deg: tuple[float, ...] = (30.0, 45.0, 60.0)
    hull_length_mm: float = 1.5  # centreline inside the root hull before it counts as inter-radicular


@dataclass(frozen=True)
class ThresholdConfig:
    start_mm: float = 0.0
    stop_mm: float = 2.0
    step_mm: float = 0.1
    apposition_mm: tuple[float, ...] = (0.3, 0.5, 1.0, 2.0)
    conventions_mm: tuple[float, ...] = (0.0, 0.3, 0.5, 1.0, 2.0)


@dataclass(frozen=True)
class PerturbConfig:
    voxels: tuple[int, ...] = (-3, -2, -1, 0, 1, 2, 3)
    targets: tuple[str, ...] = ("canal", "tooth")
    noise_sd_mm: tuple[float, ...] = (0.1, 0.2, 0.3)
    noise_length_mm: float = 2.0  # correlation length of the random boundary displacement
    noise_replicates: int = 40


@dataclass(frozen=True)
class StatsConfig:
    bootstrap: int = 2000
    permutations: int = 5000
    seed: int = 20261220


@dataclass(frozen=True)
class Config:
    data: DataConfig = field(default_factory=DataConfig)
    roi: RoiConfig = field(default_factory=RoiConfig)
    eligibility: EligibilityConfig = field(default_factory=EligibilityConfig)
    tooth: ToothConfig = field(default_factory=ToothConfig)
    course: CourseConfig = field(default_factory=CourseConfig)
    thresholds: ThresholdConfig = field(default_factory=ThresholdConfig)
    perturb: PerturbConfig = field(default_factory=PerturbConfig)
    stats: StatsConfig = field(default_factory=StatsConfig)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _build(cls: type, values: dict[str, Any], path: str) -> Any:
    known = {f.name: f for f in fields(cls)}
    unknown = set(values) - set(known)
    if unknown:
        raise ValueError(f"unknown configuration key(s) under {path or 'root'}: {sorted(unknown)}")
    kwargs = {}
    for name, value in values.items():
        default = getattr(cls(), name)
        if is_dataclass(default):
            kwargs[name] = _build(type(default), value or {}, f"{path}{name}.")
        else:
            kwargs[name] = tuple(value) if isinstance(default, tuple) else value
    return cls(**kwargs)


def load_config(path: str | Path | None = None) -> Config:
    """Defaults, overridden by a YAML file. Unknown keys raise, so a typo cannot pass silently."""
    if path is None:
        return Config()
    return _build(Config, yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}, "")
