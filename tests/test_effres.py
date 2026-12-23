"""Effective lateral resolution map (rule qc_effres): effres_lib.py and effres_roi_tsv.py."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(
    0, str(Path(__file__).parents[1] / "spimquant" / "workflow" / "scripts")
)
import effres_lib as lib  # noqa: E402
from effres_roi_tsv import region_stats  # noqa: E402


def _blur(img, sigma):
    fy = np.fft.fftfreq(img.shape[-2])[:, None]
    fx = np.fft.fftfreq(img.shape[-1])[None, :]
    g = np.exp(-2 * (np.pi * sigma) ** 2 * (fy**2 + fx**2))
    return np.real(np.fft.ifft2(np.fft.fft2(img) * g)).astype(np.float32)


def _lines(shape, n, seed=0):
    """Random thin straight lines (vessel-like texture), the same in every plane."""
    rng = np.random.default_rng(seed)
    p, y, x = shape
    out = np.zeros(shape, np.float32)
    t = np.arange(-40, 40)
    for _ in range(n):
        y0, x0 = rng.integers(0, [y, x])
        a = rng.uniform(0, np.pi)
        yy = np.clip((y0 + t * np.sin(a)).astype(int), 0, y - 1)
        xx = np.clip((x0 + t * np.cos(a)).astype(int), 0, x - 1)
        out[:, yy, xx] = 1.0
    return out


def _reference_resolution(planes, pixel_um, k=4.0):
    """The definition written out with a full complex FFT (no shortcuts)."""
    planes = np.asarray(planes, np.float64)
    p, w, _ = planes.shape
    h = np.hanning(w)
    win = np.outer(h, h)
    fr = np.sqrt(np.fft.fftfreq(w)[:, None] ** 2 + np.fft.fftfreq(w)[None, :] ** 2)
    edges = np.linspace(0, 0.5, w // 2 + 1)
    ring = np.digitize(fr, edges) - 1
    centred = planes - planes.mean(axis=(1, 2), keepdims=True)
    spec = (np.abs(np.fft.fft2(centred * win)) ** 2).mean(0)
    psd = np.array([spec[ring == i].mean() for i in range(w // 2)])
    d = np.diff(planes, axis=-1).ravel()
    sigma = 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)
    above = np.flatnonzero(psd[1:] > k * sigma**2 * (win**2).sum()) + 1
    f = (edges[:-1] + edges[1:]) / 2
    fc = f[above.max()] if len(above) else f[1]
    return pixel_um / (2 * fc)


def test_rfft_rings_match_full_fft():
    rng = np.random.default_rng(1)
    planes = (
        200
        + 2000 * _blur(_lines((8, 128, 128), 40), 1.5)
        + rng.normal(0, 20, (8, 128, 128))
    ).astype(np.float32)
    spectra = lib.WindowSpectra(128)
    v = planes[:, None]  # (P, 1, W, W)
    res = spectra.resolution(v, 1.625, noise_planes=8)
    assert res[0] == pytest.approx(_reference_resolution(planes, 1.625), rel=1e-6)


def test_blur_and_noise_raise_the_resolution():
    rng = np.random.default_rng(2)
    shape = (8, 128, 1024)
    lines = _lines(shape, 1500)
    spectra = lib.WindowSpectra(128)
    xs = lib.window_starts(shape[2], 128, 64)

    def median_res(img):
        return float(np.median(spectra.resolution(spectra.windows(img, 0, xs), 1.625)))

    sharp = 200 + 2000 * _blur(lines, 1.0) + rng.normal(0, 20, shape)
    blurred = 200 + 2000 * _blur(lines, 4.0) + rng.normal(0, 20, shape)
    noisy = 200 + 2000 * _blur(lines, 1.0) + rng.normal(0, 400, shape)
    r_sharp, r_blur, r_noisy = (
        median_res(a.astype(np.float32)) for a in (sharp, blurred, noisy)
    )
    assert 1.6 <= r_sharp < 4.0
    assert r_blur > 2 * r_sharp
    assert r_noisy > r_sharp


def test_pure_noise_has_no_structure():
    rng = np.random.default_rng(3)
    planes = rng.normal(500, 20, (8, 128, 128)).astype(np.float32)
    spectra = lib.WindowSpectra(128)
    res = spectra.resolution(planes[:, None], 1.625)
    # at most a stray ring just above the threshold, nowhere near the pixel size
    assert res[0] > 20


def test_slab_planes_follow_chunks():
    p = {**lib.DEFAULTS, "slab_spacing_um": 140.0}
    slabs = lib.slab_planes(40, 300, 320, 32, 2.2, p)
    # one slab every 2 chunks of 32 planes (70.4 um each), starting on a chunk
    assert [int(s[0]) for s in slabs] == [32, 96, 160, 224, 288]
    assert all(len(s) == 8 and np.all(np.diff(s) == 4) for s in slabs)


def test_tissue_windows():
    mask = np.zeros((20, 30), bool)
    mask[5:8, 10:12] = True  # level-0 rows 40-63, columns 80-95 (factor 8)
    ys = lib.window_starts(160, 32, 16)
    xs = lib.window_starts(240, 32, 16)
    todo = lib.tissue_windows(mask, ys, xs, 32, (8.0, 8.0))
    expect = (
        (ys[:, None] < 64)
        & (ys[:, None] + 32 > 40)
        & (xs[None, :] < 96)
        & (xs[None, :] + 32 > 80)
    )
    np.testing.assert_array_equal(todo, expect)


def test_interpolation_is_constant_on_a_constant_field_and_masked():
    res = np.full((3, 4, 5), 3.0, np.float32)
    res[1, 2, 3] = np.nan  # a window outside tissue does not pull values to 0
    mask = np.ones((6, 8, 10), bool)
    mask[0] = False
    out = lib.interpolate_to_grid(
        res,
        zc=[10.0, 40.0, 70.0],
        yc=[10.0, 30.0, 50.0, 70.0],
        xc=[10.0, 30.0, 50.0, 70.0, 90.0],
        mask=mask,
        factors=(16.0, 10.0, 10.0),
    )
    assert np.all(out[0] == 0)
    np.testing.assert_allclose(out[1:], 3.0, rtol=1e-5)


def test_region_stats_ignore_voxels_without_value():
    labels = np.array([[1, 1, 1, 1], [2, 2, 0, 0]])
    values = np.array([[2.0, 4.0, 0.0, 6.0], [0.0, 0.0, 9.0, 9.0]], np.float32)
    stats = region_stats(values, labels, np.array([1, 2, 3]))
    assert stats[0, 0] == pytest.approx(4.0)  # median of 2, 4, 6
    assert stats[0, 3] == pytest.approx(0.75)  # 3 of the 4 voxels have a value
    assert np.isnan(stats[1, 0]) and stats[1, 3] == 0
    assert np.isnan(stats[2, 3])  # label absent from the image


def test_slice_figure(tmp_path):
    import nibabel as nib
    from qc_effres_slices import make_figure

    shape, aff = (30, 40, 20), np.diag([0.05, 0.05, 0.07, 1])
    x, y, z = np.meshgrid(*(np.linspace(-1, 1, n) for n in shape), indexing="ij")
    brain = x**2 + y**2 + z**2 < 0.8
    nib.save(
        nib.Nifti1Image(brain.astype(np.float32) * 500, aff), tmp_path / "bg.nii.gz"
    )
    nib.save(nib.Nifti1Image(brain.astype(np.uint8), aff), tmp_path / "mask.nii.gz")
    maps = []
    for stain in ("A", "B"):
        path = tmp_path / f"{stain}.nii.gz"
        nib.save(nib.Nifti1Image((brain * 4.0).astype(np.float32), aff), path)
        maps.append(path)
    out = tmp_path / "effresslices.png"
    make_figure(maps, ["A", "B"], tmp_path / "bg.nii.gz", tmp_path / "mask.nii.gz", out)
    assert out.stat().st_size > 10_000

    nib.save(
        nib.Nifti1Image(np.zeros((5, 5, 5), np.float32), aff), tmp_path / "bad.nii.gz"
    )
    with pytest.raises(ValueError):
        make_figure(
            [tmp_path / "bad.nii.gz"],
            ["A"],
            tmp_path / "bg.nii.gz",
            tmp_path / "mask.nii.gz",
            out,
        )
