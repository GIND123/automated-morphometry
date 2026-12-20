"""Cluster-aware statistics. The volume is the sampling unit; both molars of a volume stay together."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import pandas as pd
import statsmodels.api as sm


@dataclass(frozen=True)
class ClusterBootstrap:
    replicates: int = 2000
    seed: int = 0
    level: float = 0.95

    def _weights(self, n_clusters: int) -> np.ndarray:
        """(replicates, n_clusters) multiplicities of clusters drawn with replacement."""
        rng = np.random.default_rng(self.seed)
        return rng.multinomial(n_clusters, np.full(n_clusters, 1 / n_clusters), size=self.replicates)

    def _interval(self, samples: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        tail = (1 - self.level) / 2 * 100
        lo, hi = np.nanpercentile(samples, [tail, 100 - tail], axis=0)
        return lo, hi

    def mean_interval(self, values: np.ndarray, clusters: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Percentile interval of the mean of each column of ``values`` (n, k)."""
        values = np.asarray(values, dtype=float)
        codes, unique = pd.factorize(np.asarray(clusters))
        sums = np.zeros((len(unique), values.shape[1]))
        np.add.at(sums, codes, values)
        sizes = np.bincount(codes)
        weights = self._weights(len(unique))
        return self._interval(weights @ sums / (weights @ sizes)[:, None])

    def interval(
        self, values: np.ndarray, clusters: np.ndarray, statistic: Callable[[np.ndarray], float]
    ) -> tuple[float, float]:
        """Percentile interval of any statistic of a 1-D sample."""
        values = np.asarray(values, dtype=float)
        codes, unique = pd.factorize(np.asarray(clusters))
        samples = np.array(
            [statistic(np.repeat(values, w[codes])) for w in self._weights(len(unique))], dtype=float
        )
        lo, hi = self._interval(samples)
        return float(lo), float(hi)


def cohen_kappa(a: np.ndarray, b: np.ndarray) -> float:
    a, b = np.asarray(a, dtype=bool), np.asarray(b, dtype=bool)
    observed = np.mean(a == b)
    expected = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return float("nan") if expected == 1 else float((observed - expected) / (1 - expected))


def summarise(values: pd.Series, clusters: pd.Series, bootstrap: ClusterBootstrap) -> dict[str, float]:
    """Median and quartiles with cluster-bootstrap intervals for the median."""
    keep = values.notna()
    x, c = values[keep].to_numpy(), clusters[keep].to_numpy()
    lo, hi = bootstrap.interval(x, c, np.median)
    q1, median, q3 = np.percentile(x, [25, 50, 75])
    return {
        "n": len(x),
        "median": float(median),
        "q1": float(q1),
        "q3": float(q3),
        "median_ci_low": lo,
        "median_ci_high": hi,
        "min": float(x.min()),
        "max": float(x.max()),
    }


def intraclass_correlation(table: pd.DataFrame, value: str) -> float:
    """ICC(1) between the two sides of bilaterally eligible volumes."""
    wide = table.pivot(index="case", columns="side", values=value).dropna()
    if len(wide) < 3:
        return float("nan")
    x = wide.to_numpy()
    between = 2 * np.var(x.mean(axis=1), ddof=1)
    within = np.mean((x[:, 0] - x[:, 1]) ** 2) / 2
    return float((between - within) / (between + within))


def side_difference(table: pd.DataFrame, value: str, permutations: int, seed: int) -> dict[str, float]:
    """Paired 38 minus 48 difference in bilateral volumes, sign-flip permutation test."""
    wide = table.pivot(index="case", columns="side", values=value).dropna()
    diff = (wide["38"] - wide["48"]).to_numpy()
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(permutations, len(diff)))
    null = np.abs((signs * diff).mean(axis=1))
    p = (1 + np.count_nonzero(null >= abs(diff.mean()) - 1e-12)) / (permutations + 1)
    return {
        "n_pairs": len(diff),
        "mean_difference": float(diff.mean()),
        "median_difference": float(np.median(diff)),
        "p_value": float(p),
    }


def group_effect(table: pd.DataFrame, value: str, group: str) -> dict[str, float]:
    """Cluster-robust omnibus test: GEE on ranks, exchangeable within volume, Wald test of the group."""
    data = table[[value, group, "case"]].dropna().sort_values("case")
    ranks = data[value].rank().to_numpy()
    design = pd.get_dummies(data[group], drop_first=True).astype(float)
    if design.shape[1] == 0:
        return {"n": len(data), "df": 0, "chi2": float("nan"), "p_value": float("nan")}
    exog = sm.add_constant(design)
    model = sm.GEE(ranks, exog, groups=pd.factorize(data["case"])[0], cov_struct=sm.cov_struct.Exchangeable())
    fit = model.fit()
    contrast = np.eye(exog.shape[1])[1:]
    test = fit.wald_test(contrast, scalar=True)
    return {
        "n": len(data),
        "df": design.shape[1],
        "chi2": float(test.statistic),
        "p_value": float(test.pvalue),
    }


def precision_of_prevalence(n_sites: int, n_clusters: int, icc: float, p: float) -> float:
    """Expected 95 % half-width of a prevalence under the design effect of unequal cluster sizes."""
    design_effect = 1 + (n_sites / n_clusters - 1) * max(icc, 0)
    return float(1.96 * np.sqrt(p * (1 - p) / n_sites * design_effect))
