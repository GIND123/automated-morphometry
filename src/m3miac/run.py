"""Batch execution over a directory of label maps, with a manifest that makes the run auditable."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any

import pandas as pd

from .config import Config
from .labels import case_key, is_removed_duplicate
from .measure import VolumeResult, measure_volume

TABLES = ("sites", "shifts", "noise", "audit")


def find_label_files(config: Config) -> list[Path]:
    directory = Path(config.data.labels_dir)
    files = sorted(p for p in directory.glob("*") if p.name.endswith((".nii.gz", ".nii")))
    if not files:
        raise FileNotFoundError(f"no NIfTI label maps in {directory.resolve()}; see docs/DATASET.md")
    if config.data.drop_duplicates:
        files = [p for p in files if not is_removed_duplicate(case_key(p.name))]
    return files


def _job(path: Path, config: Config, perturb: bool) -> tuple[str, VolumeResult | None, str]:
    try:
        return path.name, measure_volume(path, config, perturb), ""
    except Exception as error:  # one unreadable volume must not lose the other 526
        return path.name, None, f"{type(error).__name__}: {error}"


def run_measurement(
    config: Config, workers: int | None = None, perturb: bool = True, limit: int | None = None
) -> dict[str, pd.DataFrame]:
    files = find_label_files(config)[:limit]
    out = Path(config.data.output_dir)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    workers = workers or min(max((os.cpu_count() or 2) - 2, 1), 6)  # about 1 GB per worker
    started = time.time()
    results: dict[str, VolumeResult] = {}
    failures: dict[str, str] = {}
    with ProcessPoolExecutor(workers) as pool:
        jobs = [pool.submit(_job, path, config, perturb) for path in files]
        for done, job in enumerate(as_completed(jobs), 1):
            name, result, error = job.result()
            if result is None:
                failures[name] = error
                print(f"FAILED {name}: {error}", flush=True)
            else:
                results[name] = result
            if done % 50 == 0 or done == len(files):
                print(f"{done}/{len(files)} volumes, {time.time() - started:.0f} s", flush=True)

    ordered = [results[p.name] for p in files if p.name in results]
    tables = {t: pd.DataFrame([row for r in ordered for row in _rows(r, t)]) for t in TABLES}
    for name, table in tables.items():
        if not table.empty:
            write_table(table, out / "tables" / f"{name}.csv")
    manifest = _manifest(config, files, failures, tables, time.time() - started)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8", newline="\n")
    return tables


def _rows(result: VolumeResult, table: str) -> list[dict[str, Any]]:
    return [result.audit] if table == "audit" else getattr(result, table)


def write_table(table: pd.DataFrame, path: Path) -> None:
    """CSV with fixed precision and line endings, so reruns are byte-identical across platforms."""
    table.to_csv(path, index=False, float_format="%.6g", lineterminator="\n")


def read_table(path: str | Path) -> pd.DataFrame:
    return pd.read_csv(path, dtype={"side": str}, keep_default_na=True)


def _manifest(
    config: Config,
    files: list[Path],
    failures: dict[str, str],
    tables: dict[str, pd.DataFrame],
    seconds: float,
) -> dict[str, Any]:
    digest = hashlib.sha256()
    for path in files:
        digest.update(path.name.encode())
        digest.update(hashlib.sha256(path.read_bytes()).digest())
    return {
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_commit": _git_commit(),
        "python": platform.python_version(),
        "packages": {p: version(p) for p in ("numpy", "scipy", "scikit-image", "nibabel", "pandas")},
        "n_label_files": len(files),
        "label_files_sha256": digest.hexdigest(),
        "failures": failures,
        "rows": {name: len(table) for name, table in tables.items()},
        "wall_seconds": round(seconds, 1),
        "config": config.to_dict(),
    }


def _git_commit() -> str:
    try:
        run = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
            cwd=Path(__file__).parent,
        )
        return run.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
