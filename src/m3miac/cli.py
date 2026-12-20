"""Command line: ``m3miac <command>``. Every command is a thin wrapper around one module."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from .config import Config, load_config


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="m3miac", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    def add(name: str, text: str, config: bool = True) -> argparse.ArgumentParser:
        sub = commands.add_parser(name, help=text, description=text)
        if config:
            sub.add_argument("--config", type=Path, help="YAML file; defaults describe the primary analysis")
        return sub

    sub = add("download-pilot", "fetch the public MIC-DKFZ held-out predictions (checksummed)", config=False)
    sub.add_argument("--target", type=Path, default=Path("data/external/mic_dkfz"))
    sub.add_argument("--variants", nargs="+", default=["unet", "resenc_m", "resenc_l"])

    sub = add("census", "count annotated third molars from public reference voxel counts", config=False)
    sub.add_argument("--summary", type=Path, default=Path("data/external/mic_dkfz/resenc_l_summary.json"))
    sub.add_argument("--out", type=Path, default=Path("results/census"))

    sub = add("measure", "measure every third molar: geometry, perturbations and orientation audit")
    sub.add_argument("--workers", type=int)
    sub.add_argument("--limit", type=int, help="first N volumes only")
    sub.add_argument("--no-perturb", action="store_true")

    add("analyse", "compute the study tables from sites.csv")
    add("figures", "draw the study figures from the tables")

    sub = add("qc", "contact sheets and reading form for a random subsample")
    sub.add_argument("--n", type=int, default=30)
    sub.add_argument("--out", type=Path)

    sub = add("compare", "agreement between two or more runs on the same scans", config=False)
    sub.add_argument("runs", nargs="+", type=Path, help="output directories of earlier runs")
    sub.add_argument("--out", type=Path, required=True)

    sub = add("phantom", "discretisation error of the distance estimators on analytic phantoms", config=False)
    sub.add_argument("--replicates", type=int, default=100)
    sub.add_argument("--seed", type=int, default=20261220)
    sub.add_argument("--out", type=Path, default=Path("results/phantom"))

    args = parser.parse_args(argv)
    globals()["_" + args.command.replace("-", "_")](args)


def _download_pilot(args: argparse.Namespace) -> None:
    from .download import download_predictions

    download_predictions(args.target, tuple(args.variants))


def _census(args: argparse.Namespace) -> None:
    from .census import read_census, summarise_census
    from .run import write_table

    args.out.mkdir(parents=True, exist_ok=True)
    census = read_census(args.summary)
    summary = summarise_census(census)
    write_table(census, args.out / "reference_census.csv")
    write_table(summary, args.out / "census_summary.csv")
    print(summary.to_string(index=False))


def _measure(args: argparse.Namespace) -> None:
    from .run import run_measurement

    tables = run_measurement(load_config(args.config), args.workers, not args.no_perturb, args.limit)
    print({name: len(table) for name, table in tables.items()})


def _analyse(args: argparse.Namespace) -> None:
    from .analysis import analyse

    print(json.dumps(analyse(load_config(args.config)), indent=2, default=float))


def _note(config: Config, n: int) -> str:
    kind = "expert annotation" if config.data.source == "expert" else "model masks, not expert annotation"
    return f"n = {n} sites; {kind}."


def _figures(args: argparse.Namespace) -> None:
    from . import figures
    from .run import read_table
    from .thresholds import threshold_grid

    config = load_config(args.config)
    root = Path(config.data.output_dir)
    tables = root / "tables"
    sites = read_table(tables / "sites.csv")
    sites = sites[sites["eligible"].astype(bool)]
    note = _note(config, len(sites))
    out = root / "figures"
    curve = read_table(tables / "prevalence_curve.csv")
    smooth = read_table(tables / "prevalence_curve_smooth.csv")
    figures.prevalence_figure(
        curve, smooth, config.thresholds.conventions_mm, note, out / "prevalence_curve.png"
    )
    figures.distance_figure(sites["d_root_mm"], note, out / "distance_distribution.png")
    figures.course_figure(read_table(tables / "course.csv"), note, out / "canal_course.png")
    figures.course_rules_figure(read_table(tables / "course_rules.csv"), note, out / "course_rules.png")
    if (tables / "shifts.csv").exists():
        grid = threshold_grid(config.thresholds)
        figures.shift_figure(read_table(tables / "shifts.csv"), sites, grid, note, out / "uniform_shift.png")
    print(f"figures written to {out}")


def _qc(args: argparse.Namespace) -> None:
    from .qc import contact_sheets
    from .run import read_table

    config = load_config(args.config)
    root = Path(config.data.output_dir)
    pages = contact_sheets(
        config, read_table(root / "tables" / "sites.csv"), args.n, config.stats.seed, args.out or root / "qc"
    )
    print(f"{len(pages)} pages written to {pages[0].parent}")


def _compare(args: argparse.Namespace) -> None:
    from itertools import combinations

    import pandas as pd

    from . import figures
    from .agreement import distance_agreement, label_agreement, pair_sites, sides_swapped, swap_sides
    from .run import read_table, write_table
    from .stats import ClusterBootstrap
    from .thresholds import threshold_grid

    config = Config()
    boot = ClusterBootstrap(config.stats.bootstrap, config.stats.seed)
    grid = threshold_grid(config.thresholds)
    sites = {run.name: read_table(run / "tables" / "sites.csv") for run in args.runs}
    for table in sites.values():
        table["eligible"] = table["eligible"].astype(bool)
    args.out.mkdir(parents=True, exist_ok=True)
    rows, flips = [], {}
    for a, b in combinations(sites, 2):
        swapped = sides_swapped(sites[a], sites[b])
        if swapped:
            print(f"note: 38 and 48 are exchanged between {a} and {b}; paired by tooth instead")
        pairs = pair_sites(sites[a], swap_sides(sites[b]) if swapped else sites[b])
        stats = distance_agreement(pairs, boot)
        rows.append({"a": a, "b": b, "sides_swapped": swapped, **stats})
        flips[f"{a} vs {b}"] = label_agreement(pairs, grid, boot)
        note = f"n = {len(pairs)} sites eligible in both runs."
        title = f"Root–canal distance: {a} minus {b}"
        figures.bland_altman_figure(
            pairs, stats, title, note, args.out / "figures" / f"bland_altman_{a}_{b}.png"
        )
    write_table(pd.DataFrame(rows), args.out / "distance_agreement.csv")
    write_table(pd.concat([t.assign(pair=k) for k, t in flips.items()]), args.out / "label_agreement.csv")
    if len(flips) <= 3:
        figures.agreement_figure(
            flips, "Same scans, different delineation.", args.out / "figures" / "label_flips.png"
        )
    print(pd.DataFrame(rows).to_string(index=False))


def _phantom(args: argparse.Namespace) -> None:
    from . import figures
    from .phantom import discretisation_study, summarise_study
    from .run import write_table

    args.out.mkdir(parents=True, exist_ok=True)
    study = discretisation_study(np.round(np.arange(0.05, 2.01, 0.15), 2), args.replicates, args.seed)
    summary = summarise_study(study)
    write_table(study, args.out / "discretisation.csv")
    write_table(summary, args.out / "discretisation_summary.csv")
    figures.discretisation_figure(study, args.out / "discretisation.png")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
