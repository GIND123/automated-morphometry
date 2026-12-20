"""Contact sheets for the visual inspection of a random subsample (protocol section 1.2)."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy import ndimage as ndi

from .config import Config
from .labels import SCHEMES, case_key
from .orientation import infer_orientation, label_centroids
from .run import find_label_files
from .site import Site, build_site
from .surface import extract_mesh, surface_distance
from .volume import load_label_volume

# background, bone, other labels, crown, root, canal
_COLOURS = ListedColormap(["#ffffff", "#ececec", "#d4d4d4", "#b6d5f8", "#257de0", "#f47230"])
_HALF_MM = 15.0
_STEP = 0.2


def contact_sheets(
    config: Config, sites: pd.DataFrame, n: int, seed: int, out: Path, per_page: int = 6
) -> list[Path]:
    """Draw ``n`` random measured sites; each row shows the buccolingual and mesiodistal sections."""
    measured = sites[sites["d_root_mm"].notna()]
    chosen = measured.sample(min(n, len(measured)), random_state=seed).sort_values("site_id")
    files = {case_key(p.name): p for p in find_label_files(config)}
    out.mkdir(parents=True, exist_ok=True)
    pages = []
    for start in range(0, len(chosen), per_page):
        page = chosen.iloc[start : start + per_page]
        figure, axes = plt.subplots(len(page), 2, figsize=(7.2, 3.3 * len(page)), squeeze=False)
        for row, (_, record) in zip(axes, page.iterrows(), strict=True):
            draw_site(row, load_site(files[record["case"]], str(record["side"]), config), record)
        figure.text(
            0.5,
            0.08 / figure.get_figheight(),
            "light blue crown · blue root · orange canal · greys bone and other labels",
            ha="center",
            fontsize=8,
            color="#666666",
        )
        figure.tight_layout(rect=(0, 0.3 / figure.get_figheight(), 1, 1))
        path = out / f"qc_{start // per_page + 1:02d}.png"
        figure.savefig(path, dpi=110, facecolor="white", metadata={"Software": None})
        plt.close(figure)
        pages.append(path)
    template = chosen[["site_id", "d_root_mm", "course", "n_roots", "exclusion"]].copy()
    for question in ("roots_ok", "cervix_ok", "course_ok", "eligibility_ok", "reader", "comment"):
        template[question] = ""
    template.to_csv(out / "reading_form.csv", index=False, lineterminator="\n")
    return pages


def load_site(path: Path, side: str, config: Config) -> Site:
    scheme = SCHEMES[config.data.label_scheme]
    volume = load_label_volume(path)
    stats = label_centroids(volume)
    return build_site(volume, scheme, stats, infer_orientation(volume, scheme, stats), side, config)


def draw_site(axes: np.ndarray, site: Site, record: pd.Series) -> None:
    spacing, origin = site.roi.spacing, site.roi.origin
    closest = surface_distance(
        extract_mesh(site.root, spacing, origin), extract_mesh(site.canal, spacing, origin)
    )
    centre = (closest.point_a + closest.point_b) / 2
    classes = np.where(site.roi.labels == 1, 1, np.where(site.roi.labels > 0, 2, 0)).astype(np.uint8)
    classes[site.crown], classes[site.root], classes[site.canal] = 3, 4, 5
    frame = site.frame
    for ax, horizontal, name in ((axes[0], frame.buccal, "buccal"), (axes[1], frame.mesial, "mesial")):
        ticks = np.arange(-_HALF_MM, _HALF_MM + _STEP, _STEP)
        u, v = np.meshgrid(ticks, ticks)
        points = centre + u[..., None] * horizontal + v[..., None] * frame.superior
        index = np.moveaxis(points / spacing - origin, -1, 0)
        section = ndi.map_coordinates(classes, index, order=0, cval=0)
        ax.imshow(
            section,
            cmap=_COLOURS,
            vmin=0,
            vmax=5,
            origin="lower",
            interpolation="nearest",
            extent=(-_HALF_MM, _HALF_MM, -_HALF_MM, _HALF_MM),
        )
        ax.plot(0, 0, marker="+", color="#191919", markersize=10, markeredgewidth=1)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel(f"{name} →", fontsize=8, color="#666666")
    reason = (
        record["exclusion"] if isinstance(record["exclusion"], str) and record["exclusion"] else "eligible"
    )
    axes[0].set_title(
        f"{record['site_id']}   d = {record['d_root_mm']:.2f} mm   {record['course']}", fontsize=8, loc="left"
    )
    axes[1].set_title(f"{int(record['n_roots'])} root(s)   {reason}", fontsize=8, loc="left")
