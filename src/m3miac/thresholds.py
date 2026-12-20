"""The contact label as a function of the distance threshold."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .config import ThresholdConfig
from .stats import ClusterBootstrap, cohen_kappa

TOLERANCE_MM = 1e-6  # so that a gap of exactly one 0.3 mm voxel satisfies "<= 0.3 mm"

# How "contact" has been operationalised in the literature (docs/LITERATURE.md).
CONVENTIONS = {
    0.0: "surfaces touch",
    0.3: "within one 0.3 mm voxel",
    0.5: "0.5 mm cut-off",
    1.0: "1.0 mm cut-off",
    2.0: "2.0 mm proximity cut-off",
}


def in_contact(distance_mm: np.ndarray, threshold_mm: float) -> np.ndarray:
    """Inclusive threshold rule; NaN distances are never in contact."""
    return np.asarray(distance_mm, dtype=float) <= threshold_mm + TOLERANCE_MM


def threshold_grid(config: ThresholdConfig) -> np.ndarray:
    n = round((config.stop_mm - config.start_mm) / config.step_mm)
    return np.round(config.start_mm + config.step_mm * np.arange(n + 1), 6)


def prevalence_curve(
    distance_mm: np.ndarray, clusters: np.ndarray, grid: np.ndarray, bootstrap: ClusterBootstrap
) -> pd.DataFrame:
    """Contact prevalence with a cluster-bootstrap interval at every threshold.

    ``reclassified`` is the share of sites whose label changes from the previous threshold. The
    label is monotone in the threshold, so this equals the increment of the prevalence curve.
    """
    labels = np.stack([in_contact(distance_mm, t) for t in grid], axis=1).astype(float)
    lo, hi = bootstrap.mean_interval(labels, clusters)
    prevalence = labels.mean(axis=0)
    return pd.DataFrame(
        {
            "threshold_mm": grid,
            "n_sites": len(labels),
            "n_contact": labels.sum(axis=0).astype(int),
            "prevalence": prevalence,
            "ci_low": lo,
            "ci_high": hi,
            "reclassified": np.diff(prevalence, prepend=np.nan),
        }
    )


def convention_agreement(distance_mm: np.ndarray, conventions_mm: tuple[float, ...]) -> pd.DataFrame:
    """Pairwise disagreement of the labels that published conventions give the same sites."""
    rows = []
    for i, a in enumerate(conventions_mm):
        for b in conventions_mm[i + 1 :]:
            la, lb = in_contact(distance_mm, a), in_contact(distance_mm, b)
            prevalence_a, prevalence_b = la.mean(), lb.mean()
            rows.append(
                {
                    "threshold_a_mm": a,
                    "threshold_b_mm": b,
                    "prevalence_a": prevalence_a,
                    "prevalence_b": prevalence_b,
                    "fold_change": prevalence_b / prevalence_a if prevalence_a > 0 else np.inf,
                    "reclassified": float(np.mean(la != lb)),
                    "cohen_kappa": cohen_kappa(la, lb),
                }
            )
    return pd.DataFrame(rows)
