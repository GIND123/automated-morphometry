"""Verified download of the public MIC-DKFZ held-out predictions (about 140 MB per network).

ToothFairy3 itself sits behind a free registration and has to be fetched by hand; see
docs/DATASET.md. Nothing here works around that.
"""

from __future__ import annotations

import hashlib
import json
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

REPOSITORY = "MIC-DKFZ/nnUNet_toothfairy3"
REVISION = "ef35bd4739a4e2e90130355b6f9b1a559016b7a3"  # pinned; a moving branch is not reproducible
HOST = "https://huggingface.co"
VARIANTS = {
    "unet": "nnUNetTrainer_onlyMirror01_DASegOrd0__nnUNetPlans__3d_fullres",
    "resenc_m": "nnUNetTrainer_onlyMirror01_DASegOrd0__nnUNetResEncUNetMPlans__3d_fullres",
    "resenc_l": "nnUNetTrainer_onlyMirror01_DASegOrd0__nnUNetResEncUNetLPlans__3d_fullres",
}
SUMMARY = "crossval_results_folds_0_1_2_3_4/summary.json"


def list_files() -> list[dict[str, Any]]:
    url: str | None = f"{HOST}/api/models/{REPOSITORY}/tree/{REVISION}?recursive=true&limit=1000"
    files: list[dict[str, Any]] = []
    while url:
        with urllib.request.urlopen(url, timeout=60) as reply:
            files += json.load(reply)
            link = reply.headers.get("Link") or ""
        url = link.split("<")[1].split(">")[0] if 'rel="next"' in link else None
    return [f for f in files if f["type"] == "file"]


def download_predictions(target: Path, variants: tuple[str, ...], threads: int = 8) -> None:
    listing = list_files()
    for variant in variants:
        folder = f"/{VARIANTS[variant]}/"
        jobs = []
        for item in listing:
            if folder not in item["path"]:
                continue
            if "/validation/" in item["path"] and item["path"].endswith(".nii.gz"):
                jobs.append((item, target / variant / Path(item["path"]).name))
            elif item["path"].endswith(SUMMARY):
                jobs.append((item, target / f"{variant}_summary.json"))
        with ThreadPoolExecutor(threads) as pool:
            fetched = sum(pool.map(lambda job: _fetch(*job), jobs))
        print(f"{variant}: {len(jobs)} files present, {fetched} downloaded")


def _fetch(item: dict[str, Any], path: Path, attempts: int = 5) -> bool:
    if path.exists() and path.stat().st_size == item["size"]:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    expected = (item.get("lfs") or {}).get("oid")
    for attempt in range(attempts):
        try:
            url = f"{HOST}/{REPOSITORY}/resolve/{REVISION}/{item['path']}"
            with urllib.request.urlopen(url, timeout=120) as reply:
                content = reply.read()
            if len(content) != item["size"]:
                raise OSError("short read")
            if expected and hashlib.sha256(content).hexdigest() != expected:
                raise OSError("checksum mismatch")
            path.write_bytes(content)
            return True
        except OSError:
            if attempt == attempts - 1:
                raise
            time.sleep(2**attempt)
    return False
