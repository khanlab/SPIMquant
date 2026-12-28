"""Tests for correcting template warps with landmarks (scripts/template_refine_lib.py)."""

import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(
    0, os.path.join(os.path.dirname(__file__), "..", "spimquant", "workflow", "scripts")
)
import template_refine_lib as R  # noqa: E402

AFF = np.diag([0.1, 0.1, 0.1, 1.0])
AFF[:3, 3] = -3
SHAPE = (60, 60, 60)
CENTRE = np.array([-1.0, -1.0, 0.0])


def grid():
    i = np.stack(np.meshgrid(*[np.arange(n) for n in SHAPE], indexing="ij"), -1)
    return i * 0.1 - 3


def bump(p):
    """The error to recover: up to 0.3 mm in y, around CENTRE."""
    r2 = ((p - CENTRE) ** 2).sum(-1)
    return np.exp(-r2 / (2 * 0.8**2))[..., None] * np.array([0.0, 0.3, 0.05])


@pytest.fixture
def warps():
    """A starting pair of warps: a constant shift and its inverse."""
    s = np.array([0.2, -0.1, 0.05])
    f = np.broadcast_to(s, SHAPE + (3,)).astype(np.float32)
    return R.Field(f.copy(), AFF), R.Field(-f.copy(), AFF)


@pytest.fixture
def points():
    rng = np.random.default_rng(0)
    return CENTRE + rng.uniform(-1.2, 1.2, (25, 3))


def test_recovers_a_smooth_error_at_left_out_points(warps, points):
    fwd, _ = warps
    placed = fwd(points) + bump(points)
    c, tried = R.fit(fwd, points[:20], placed[:20])
    before = np.linalg.norm(placed[20:] - fwd(points[20:]), axis=1)
    after = np.linalg.norm(placed[20:] - fwd(points[20:]) - c(points[20:]), axis=1)
    assert after.mean() < 0.35 * before.mean()
    assert tried["loo_um"].is_monotonic_increasing


def test_prefers_a_smaller_radius_of_similar_error(warps, points):
    fwd = warps[0]
    placed = fwd(points) + bump(points)
    c, tried = R.fit(fwd, points, placed)
    res = placed - fwd(points)
    best = tried.loc[tried["loo_um"].idxmin()]
    e = R.leave_one_out(points, res, best["radius_mm"], best["smoothing"])
    limit = e.mean() + e.std(ddof=1) / np.sqrt(len(e))
    ok = tried[tried["loo_um"] <= limit]
    assert c.radius == ok["radius_mm"].min()


def test_unchanged_beyond_the_radius(warps, points):
    fwd, inv = warps
    c = R.Correction(points, bump(points), 1.5, 0.01)
    far = np.linalg.norm(grid()[..., None, :] - points, axis=-1).min(-1) > 1.6
    new = R.apply_forward(fwd, c)
    assert np.array_equal(new.disp[far], fwd.disp[far])
    assert not np.allclose(new.disp, fwd.disp)
    new_inv, _ = R.apply_inverse(inv, fwd, c)
    corner = (slice(50, 60),) * 3  # about 3 mm from the landmarks
    assert np.allclose(new_inv.disp[corner], inv.disp[corner], atol=1e-6)


def test_inverse_round_trip(warps, points):
    fwd, inv = warps
    c, _ = R.fit(fwd, points, fwd(points) + bump(points))
    new = R.apply_forward(fwd, c)
    new_inv, last = R.apply_inverse(inv, fwd, c)
    assert last == 0  # converged everywhere
    rng = np.random.default_rng(1)
    p = rng.uniform(-2, 2, (500, 3))
    assert R.round_trip_um(new, new_inv, p).max() < 5


def test_file_round_trip_is_itk(tmp_path, warps):
    pytest.importorskip("zarrnii")
    import landmark_lib as L

    path = str(tmp_path / "w.nii.gz")
    warps[0].save(path)
    p = np.array([[0.3, -0.2, 0.1]])
    assert np.allclose(R.Field.load(path)(p), warps[0](p), atol=1e-5)
    assert np.allclose(L.Warp(path)(p), warps[0](p), atol=1e-5)


def test_folding_is_refused(warps):
    fwd, _ = warps
    # neighbours pushed past each other, as by swapped landmarks
    x = np.array([[0, 0, 0], [0.4, 0, 0], [0, 0.4, 0], [0.4, 0.4, 0]], float)
    placed = fwd(x) + np.array([[2, 0, 0], [-2, 0, 0], [2, 0, 0], [-2, 0, 0]], float)
    with pytest.raises(ValueError, match="folds"):
        R.fit(fwd, x, placed, smoothing=(0.003,))


def test_too_few_landmarks(warps, points):
    with pytest.raises(ValueError, match="at least 4"):
        R.fit(warps[0], points[:3], points[:3])


def test_average_placements_weights_raters_equally():
    def t(rater, xs):
        return pd.DataFrame(
            dict(landmark="a", rater=rater, x_mm=xs, y_mm=0.0, z_mm=0.0)
        )

    m = R.average_placements([t("A", [0.0, 0.0, 0.0]), t("B", [1.0])])
    assert m.loc["a", "placed"][0] == pytest.approx(0.5)
    assert m.loc["a", "spread_um"] == pytest.approx(500)
    assert m.loc["a", "raters"] == "A,B"
    one = R.average_placements([t("A", [0.0])])
    assert np.isnan(one.loc["a", "spread_um"])


def test_protocol_points(tmp_path):
    path = tmp_path / "p.json"
    p = dict(
        protocol="x",
        space="template",
        template="ABAv3",
        landmarks=[
            dict(id="a", template_mm=[1, 2, 3], use="check", aliases=["old_a"]),
            dict(id="b", template_mm=[0, 0, 0]),
        ],
    )
    path.write_text(json.dumps(p))
    _, pts = R.load_protocol_points(path, "ABAv3")
    assert pts["old_a"][0] == "a" and pts["a"][2] == "check"
    assert pts["b"][2] == "fit"  # the default
    with pytest.raises(ValueError, match="not a protocol of template"):
        R.load_protocol_points(path, "gubra")
