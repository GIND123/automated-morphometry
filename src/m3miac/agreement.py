"""Disagreement between two delineations of the same sites, e.g. model vs expert or two networks."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .stats import ClusterBootstrap, cohen_kappa
from .thresholds import in_contact


def pair_sites(a: pd.DataFrame, b: pd.DataFrame, column: str = "d_root_mm") -> pd.DataFrame:
    """Sites eligible in both tables, with the two distances as ``d_a`` and ``d_b``."""
    left = a.loc[a["eligible"], ["site_id", "case", column]]
    right = b.loc[b["eligible"], ["site_id", column]]
    merged = left.merge(right, on="site_id", suffixes=("_a", "_b"))
    return merged.rename(columns={f"{column}_a": "d_a", f"{column}_b": "d_b"}).dropna(subset=["d_a", "d_b"])


def distance_agreement(pairs: pd.DataFrame, bootstrap: ClusterBootstrap) -> dict[str, float]:
    diff = (pairs["d_a"] - pairs["d_b"]).to_numpy()
    sd = diff.std(ddof=1)
    lo, hi = bootstrap.interval(np.abs(diff), pairs["case"].to_numpy(), np.median)
    return {
        "n_sites": len(diff),
        "bias_mm": float(diff.mean()),
        "sd_mm": float(sd),
        "loa_low_mm": float(diff.mean() - 1.96 * sd),
        "loa_high_mm": float(diff.mean() + 1.96 * sd),
        "median_abs_mm": float(np.median(np.abs(diff))),
        "median_abs_ci_low": lo,
        "median_abs_ci_high": hi,
        "p95_abs_mm": float(np.percentile(np.abs(diff), 95)),
        "within_one_voxel": float(np.mean(np.abs(diff) <= 0.3 + 1e-6)),
    }


def label_agreement(pairs: pd.DataFrame, grid: np.ndarray, bootstrap: ClusterBootstrap) -> pd.DataFrame:
    """Share of sites whose contact label differs between delineations, per threshold."""
    a = np.stack([in_contact(pairs["d_a"], t) for t in grid], axis=1)
    b = np.stack([in_contact(pairs["d_b"], t) for t in grid], axis=1)
    flips = (a != b).astype(float)
    lo, hi = bootstrap.mean_interval(flips, pairs["case"].to_numpy())
    return pd.DataFrame(
        {
            "threshold_mm": grid,
            "prevalence_a": a.mean(axis=0),
            "prevalence_b": b.mean(axis=0),
            "label_flip": flips.mean(axis=0),
            "ci_low": lo,
            "ci_high": hi,
            "cohen_kappa": [cohen_kappa(a[:, i], b[:, i]) for i in range(len(grid))],
        }
    )
