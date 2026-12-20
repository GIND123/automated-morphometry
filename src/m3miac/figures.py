"""Study figures, drawn only from the released tables."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.ticker import PercentFormatter

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
NEUTRAL = "#c2c2c2"
RAMP = ("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e")  # ordered, light to dark
INK, SOFT_INK, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"

plt.rcParams.update(
    {
        "figure.dpi": 100,
        "savefig.dpi": 200,
        "font.family": "sans-serif",
        "font.size": 10,
        "text.color": INK,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": SOFT_INK,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "xtick.color": SOFT_INK,
        "ytick.color": SOFT_INK,
        "lines.linewidth": 2,
        "lines.solid_capstyle": "round",
        "legend.frameon": False,
    }
)


def save(figure: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, bbox_inches="tight", facecolor="white", metadata={"Software": None})
    plt.close(figure)


def _note(figure: plt.Figure, text: str) -> None:
    """Footnote a fixed distance below the lowest axes, clear of its tick and axis labels."""
    height = figure.get_figheight()
    bottom = min(ax.get_position().y0 for ax in figure.axes) * height
    figure.text(0.01, (bottom - 0.62) / height, text, color=SOFT_INK, fontsize=8, va="top")


def prevalence_figure(
    curve: pd.DataFrame, smooth: pd.DataFrame, conventions: tuple[float, ...], note: str, path: Path
) -> None:
    figure, ax = plt.subplots(figsize=(7, 4.2))
    x, y = curve["threshold_mm"], curve["prevalence"]
    ax.fill_between(x, curve["ci_low"], curve["ci_high"], color=BLUE, alpha=0.18, linewidth=0)
    ax.plot(x, y, color=BLUE, label="Binary surfaces (protocol)")
    ax.plot(x, smooth["prevalence"], color=ORANGE, label="Anti-aliased surfaces")
    marked = curve[np.isclose(curve["threshold_mm"].to_numpy()[:, None], conventions).any(axis=1)]
    ax.scatter(
        marked["threshold_mm"],
        marked["prevalence"],
        s=64,
        color=BLUE,
        edgecolor="white",
        linewidth=2,
        zorder=3,
    )
    for _, row in marked.iterrows():
        last = row["threshold_mm"] >= x.max() - 1e-9
        ax.annotate(
            f"{row['prevalence']:.0%}",
            (row["threshold_mm"], row["prevalence"]),
            xytext=(-4 if last else 7, 10 if last else -13),
            textcoords="offset points",
            ha="right" if last else "left",
            fontsize=10,
            color=INK,
        )
    ax.legend(loc="upper left", fontsize=9)
    _percent(ax)
    ax.set(xlabel="Contact threshold (mm)", ylabel="Sites labelled “contact”", xlim=(-0.03, x.max() + 0.05))
    ax.set_title("Contact prevalence depends on the threshold")
    _note(
        figure,
        f"Band: 95% bootstrap interval, binary surfaces. Dots: thresholds used in the literature. {note}",
    )
    save(figure, path)


def distance_figure(distance: pd.Series, note: str, path: Path, stop: float = 12.0) -> None:
    figure, ax = plt.subplots(figsize=(7, 3.6))
    bins = np.arange(0, stop + 0.3, 0.3) - 1e-6
    shown = np.minimum(distance, stop - 0.01)
    ax.hist(shown, bins=bins, color=BLUE, edgecolor="white", linewidth=1)
    median = distance.median()
    ax.axvline(median, color=SOFT_INK, linewidth=1.5, linestyle=(0, (6, 4)))
    ax.annotate(
        f"Median {median:.2f} mm",
        (median, ax.get_ylim()[1]),
        xytext=(5, -4),
        textcoords="offset points",
        va="top",
    )
    ax.grid(axis="x", visible=False)
    ax.set(xlabel="Minimum root–canal distance (mm), one bin per voxel", ylabel="Sites", xlim=(0, stop))
    ax.set_title("Distribution of the root–canal distance")
    _note(figure, f"Last bin collects values of {stop:g} mm or more. {note}")
    save(figure, path)


def shift_figure(shifts: pd.DataFrame, sites: pd.DataFrame, grid: np.ndarray, note: str, path: Path) -> None:
    """Prevalence curve after moving the canal wall by -2 ... +2 voxels."""
    from .thresholds import in_contact

    canal = shifts[(shifts["target"] == "canal") & shifts["site_id"].isin(sites["site_id"])]
    figure, ax = plt.subplots(figsize=(7, 4.2))
    ends = {}
    for k, color in zip((-2, -1, 0, 1, 2), RAMP, strict=True):
        distance = canal.loc[canal["voxels"] == k, "d_root_mm"].dropna()
        curve = [in_contact(distance, t).mean() for t in grid]
        ax.plot(grid, curve, color=color)
        ends["as annotated" if k == 0 else f"{k:+d} voxel{'s' if abs(k) > 1 else ''}".replace("-", "−")] = (
            curve[-1]
        )
    for name, (y, label_y) in _spread(ends, gap=0.035).items():
        ax.annotate(
            name,
            (grid[-1], y),
            xytext=(grid[-1] + 0.04, label_y),
            va="center",
            fontsize=9,
            annotation_clip=False,
        )
    _percent(ax)
    ax.set(xlabel="Contact threshold (mm)", ylabel="Sites labelled “contact”", xlim=(0, grid[-1] + 0.01))
    ax.set_title("Moving the canal wall by one voxel moves the whole curve")
    _note(figure, f"Positive: canal dilated; negative: canal eroded (1 voxel = 0.3 mm). {note}")
    save(figure, path)


def _spread(ends: dict[str, float], gap: float) -> dict[str, tuple[float, float]]:
    """Label heights for line ends, pushed apart to at least ``gap`` while staying centred."""
    names = sorted(ends, key=ends.get)
    placed = [ends[n] for n in names]
    for i in range(1, len(placed)):
        placed[i] = max(placed[i], placed[i - 1] + gap)
    shift = (np.mean([ends[n] for n in names]) - np.mean(placed)) if placed else 0.0
    return {n: (ends[n], y + shift) for n, y in zip(names, placed, strict=True)}


def course_figure(course: pd.DataFrame, note: str, path: Path) -> None:
    table = course.iloc[::-1]
    names = {"interradicular": "Inter-radicular"}
    labels = [names.get(c, c.capitalize()) for c in table["course"]]
    figure, ax = plt.subplots(figsize=(7, 2.5))
    ax.barh(labels, table["share"], height=0.5, color=BLUE)
    ax.hlines(labels, table["ci_low"], table["ci_high"], color=INK, linewidth=1.2)
    for label, share, high, n in zip(labels, table["share"], table["ci_high"], table["n"], strict=True):
        ax.annotate(
            f"{share:.1%}  (n = {n})", (high, label), xytext=(6, 0), textcoords="offset points", va="center"
        )
    ax.grid(axis="y", visible=False)
    ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set(xlabel="Share of eligible sites", xlim=(0, min(table["ci_high"].max() * 1.25, 1.15)))
    ax.set_title("Course of the canal relative to the roots")
    _note(figure, f"Whiskers: 95% cluster-bootstrap interval. {note}")
    save(figure, path)


def course_rules_figure(rules: pd.DataFrame, note: str, path: Path, primary_half_angle: float = 45.0) -> None:
    """Class shares of the same sites under each definition of the course: one 100 % bar per rule."""
    classes = {
        "inferior": ("Inferior", BLUE, "white"),
        "buccal": ("Buccal", ORANGE, INK),
        "lingual": ("Lingual", AQUA, INK),
        "interradicular": ("Inter-radicular", YELLOW, INK),
        "undefined": ("Undefined", NEUTRAL, INK),
    }
    primary = rules["rule"].iloc[0]
    by_rule = rules[np.isclose(rules["half_angle_deg"], primary_half_angle)]
    by_angle = rules[rules["rule"] == primary]
    panels = [
        (
            "Same sites, four definitions of the course (inferior = within 45° of straight down)",
            by_rule,
            "rule",
        ),
        ("Primary definition, three widths of the inferior sector", by_angle, "half_angle_deg"),
    ]
    heights = [len(by_rule), len(by_angle)]
    figure, axes = plt.subplots(
        2, 1, figsize=(8, 0.42 * sum(heights) + 1.9), gridspec_kw={"height_ratios": heights}
    )
    for ax, (title, table, key) in zip(axes, panels, strict=True):
        names = [
            f"± {v:g}°"
            if key == "half_angle_deg"
            else str(v).capitalize().replace(" (primary)", "\n(primary)")
            for v in table[key]
        ][::-1]
        left = np.zeros(len(table))
        for column, (label, colour, text) in classes.items():
            share = table[column].to_numpy()[::-1]
            ax.barh(
                names,
                share,
                left=left,
                height=0.62,
                color=colour,
                edgecolor="white",
                linewidth=1.4,
                label=label,
            )
            for y, (x0, w) in enumerate(zip(left, share, strict=True)):
                if w >= 0.07:
                    ax.text(x0 + w / 2, y, f"{w:.0%}", ha="center", va="center", fontsize=8.5, color=text)
            left += share
        ax.set_xlim(0, 1)
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.grid(False)
        ax.tick_params(axis="y", length=0, labelsize=8.5)
        ax.spines[["left", "bottom"]].set_visible(False)
        ax.set_title(title, fontsize=9.5, fontweight="normal", color=INK)
    axes[0].legend(ncols=5, loc="lower left", bbox_to_anchor=(0, 1.18), fontsize=8.5, handlelength=1.2)
    axes[1].set_xlabel("Share of eligible sites")
    figure.suptitle(
        "The canal's course depends on how it is defined", x=0.01, ha="left", fontsize=11, fontweight="bold"
    )
    figure.tight_layout()
    _note(figure, f"Undefined: surfaces touch (vector rule) or the tooth lies flat (tooth-axis rule). {note}")
    save(figure, path)


def agreement_figure(labels: dict[str, pd.DataFrame], note: str, path: Path) -> None:
    """Share of sites whose label flips between two delineations of the same scan."""
    figure, ax = plt.subplots(figsize=(7, 4))
    top = 0.0
    for (name, table), color in zip(labels.items(), (BLUE, ORANGE, AQUA), strict=False):
        ax.plot(table["threshold_mm"], table["label_flip"], color=color, label=name)
        top = max(top, table["label_flip"].max())
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set(
        xlabel="Contact threshold (mm)", ylabel="Sites whose label flips", ylim=(0, top * 1.25), xlim=(0, 2)
    )
    ax.legend(loc="upper right", ncols=3, fontsize=9)
    ax.set_title("Label instability between independent delineations")
    _note(figure, note)
    save(figure, path)


def discretisation_figure(study: pd.DataFrame, path: Path) -> None:
    """Error of the estimators on phantoms with a known gap, one panel per estimator."""
    names = {"surface": "Surface (primary)", "vertex": "Vertex pair", "smooth": "Anti-aliased surface"}
    figure, axes = plt.subplots(1, 3, figsize=(9, 3.2), sharey=True)
    for ax, (column, title) in zip(axes, names.items(), strict=True):
        error = study[column] - study["truth_mm"]
        grouped = error.groupby(study["gap_mm"])
        gap = np.array(sorted(study["gap_mm"].unique()))
        lo, hi = grouped.quantile(0.025).to_numpy(), grouped.quantile(0.975).to_numpy()
        ax.fill_between(gap, lo, hi, color=BLUE, alpha=0.18, linewidth=0)
        ax.plot(gap, grouped.mean().to_numpy(), color=BLUE)
        ax.axhline(0, color=SOFT_INK, linewidth=1)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("True gap (mm)")
    axes[0].set_ylabel("Measured − true (mm)")
    _note(
        figure, "Simulated capsule phantoms on a 0.3 mm grid. Line: mean error; band: central 95% of errors."
    )
    save(figure, path)


def bland_altman_figure(
    pairs: pd.DataFrame, stats: dict[str, float], title: str, note: str, path: Path
) -> None:
    figure, ax = plt.subplots(figsize=(7, 4))
    mean, diff = (pairs["d_a"] + pairs["d_b"]) / 2, pairs["d_a"] - pairs["d_b"]
    ax.scatter(mean, diff, s=18, color=BLUE, alpha=0.45, linewidth=0)
    for value, name in (
        (stats["bias_mm"], "bias"),
        (stats["loa_low_mm"], "lower limit"),
        (stats["loa_high_mm"], "upper limit"),
    ):
        ax.axhline(value, color=SOFT_INK, linewidth=1.5, linestyle=(0, (6, 4)))
        ax.annotate(
            f"{name} {value:+.2f}",
            (1, value),
            xycoords=("axes fraction", "data"),
            xytext=(4, 0),
            textcoords="offset points",
            va="center",
            fontsize=9,
        )
    limit = max(1.0, np.percentile(np.abs(diff), 99) * 1.2)
    hidden = int((np.abs(diff) > limit).sum())
    ax.set(xlabel="Mean of the two distances (mm)", ylabel="Difference (mm)", ylim=(-limit, limit))
    ax.set_title(title)
    _note(figure, f"{hidden} point(s) outside the axis range. {note}")
    save(figure, path)


def _percent(ax: Axes) -> None:
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_ylim(0, None)
