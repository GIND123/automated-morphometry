from __future__ import annotations

import numpy as np
import pytest

from m3miac.distance import measure_distances, min_distance, signed_distance, voxel_distance
from m3miac.surface import closest_on_segments, closest_on_triangle, extract_mesh, surface_distance

H = np.full(3, 0.3)
ZERO = np.zeros(3)


def ball(shape, centre, radius):
    grid = np.moveaxis(np.indices(shape), 0, -1) * 0.3
    return np.linalg.norm(grid - np.array(centre), axis=-1) <= radius


def block(shape, lo, hi):
    mask = np.zeros(shape, dtype=bool)
    mask[tuple(slice(a, b) for a, b in zip(lo, hi, strict=True))] = True
    return mask


def test_triangle_projection_matches_dense_sampling():
    rng = np.random.default_rng(0)
    p, a, b, c = rng.normal(size=(4, 200, 3))
    foot = closest_on_triangle(p, a, b, c)
    u = np.linspace(0, 1, 81)
    w = np.array([(i, j) for i in u for j in u if i + j <= 1 + 1e-12])
    for k in range(200):
        dense = a[k] + w[:, :1] * (b[k] - a[k]) + w[:, 1:] * (c[k] - a[k])
        best = np.linalg.norm(dense - p[k], axis=1).min()
        exact = np.linalg.norm(foot[k] - p[k])
        assert exact <= best + 1e-9
        assert exact >= best - 0.06


def test_segment_distance_matches_dense_sampling():
    rng = np.random.default_rng(1)
    p1, q1, p2, q2 = rng.normal(size=(4, 200, 3))
    a, b = closest_on_segments(p1, q1, p2, q2)
    s = np.linspace(0, 1, 101)[:, None]
    for k in range(200):
        x, y = p1[k] + s * (q1[k] - p1[k]), p2[k] + s * (q2[k] - p2[k])
        best = np.linalg.norm(x[:, None] - y[None], axis=2).min()
        exact = np.linalg.norm(a[k] - b[k])
        assert best - 0.05 <= exact <= best + 1e-9


def test_parallel_and_degenerate_segments():
    a, b = closest_on_segments(*(np.array([v], float) for v in ([0, 0, 0], [4, 0, 0], [1, 1, 0], [3, 1, 0])))
    assert np.linalg.norm(a - b) == pytest.approx(1)
    a, b = closest_on_segments(*(np.array([v], float) for v in ([0, 0, 0], [0, 0, 0], [0, 2, 0], [0, 3, 0])))
    assert np.linalg.norm(a - b) == pytest.approx(2)


@pytest.mark.parametrize("gap", [0, 1, 2, 7])
def test_parallel_faces_give_the_exact_voxel_gap(gap):
    shape = (20, 20, 30)
    lower, upper = block(shape, (4, 4, 4), (16, 16, 9)), block(shape, (4, 4, 9 + gap), (16, 16, 28))
    d = measure_distances(lower, upper, H, ZERO)
    assert d.surface.distance == pytest.approx(0.3 * gap, abs=1e-6)
    assert d.vertex == pytest.approx(0.3 * gap, abs=1e-6)
    assert d.voxel == pytest.approx(0.3 * gap, abs=1e-6)


def test_vertex_estimate_never_falls_below_the_surface_distance():
    rng = np.random.default_rng(2)
    for _ in range(8):
        shape = (40, 40, 40)
        a, b = ball(shape, rng.uniform(3, 4.2, 3), 1.6), ball(shape, rng.uniform(7, 8.5, 3), 1.6)
        d = measure_distances(a, b, H, ZERO)
        assert d.vertex >= d.surface.distance - 1e-9
        assert np.linalg.norm(d.surface.point_a - d.surface.point_b) == pytest.approx(d.surface.distance)


def test_exact_distance_matches_brute_force_over_all_triangle_pairs():
    shape = (14, 14, 14)
    a, b = ball(shape, (1.2, 1.3, 1.1), 0.5), ball(shape, (2.7, 2.6, 2.9), 0.5)
    ma, mb = extract_mesh(a, H, ZERO), extract_mesh(b, H, ZERO)
    from m3miac.surface import _triangle_pairs

    ta, tb = ma.vertices[ma.faces], mb.vertices[mb.faces]
    i, j = (x.ravel() for x in np.indices((len(ta), len(tb))))
    assert surface_distance(ma, mb).distance == pytest.approx(_triangle_pairs(ta[i], tb[j]).distance)


def test_overlap_counts_as_zero_and_empty_as_nan():
    shape = (12, 12, 12)
    a, b = block(shape, (2, 2, 2), (6, 6, 6)), block(shape, (4, 4, 4), (9, 9, 9))
    assert min_distance(a, b, H, ZERO) == 0
    assert np.isnan(min_distance(a, np.zeros(shape, bool), H, ZERO))


def test_signed_distance_is_zero_at_the_voxel_interface():
    mask = block((10, 10, 10), (3, 3, 3), (7, 7, 7))
    phi = signed_distance(mask, H)
    assert phi[3, 5, 5] == pytest.approx(-0.15)
    assert phi[2, 5, 5] == pytest.approx(0.15)
    assert voxel_distance(mask, ~mask, H) == 0


def test_mesh_is_translated_by_the_roi_origin():
    mask = block((8, 8, 8), (2, 2, 2), (5, 5, 5))
    shifted = extract_mesh(mask, H, np.array([10, 0, -4]))
    base = extract_mesh(mask, H, ZERO)
    np.testing.assert_allclose(
        shifted.vertices - base.vertices, np.tile([3.0, 0, -1.2], (len(base.vertices), 1))
    )
