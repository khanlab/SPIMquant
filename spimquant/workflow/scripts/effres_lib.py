"""Effective lateral resolution of a light-sheet image, measured locally on the image.

Definition (per window of W x W pixels, on P xy planes of the raw level-0 image):

    P(f)   power spectrum of the window (mean removed, Hann window), averaged over the
           planes and over rings of constant radial frequency |f|
    floor  = sigma^2 * sum(w^2), the expected power of white noise of s.d. sigma after
           windowing; sigma = 1.4826 * MAD(x-differences) / sqrt(2)
    fc     = highest ring (DC excluded) with P(f) > k * floor            [cycles/pixel]
    res    = pixel_um / (2 * fc)                                          [um]

k = 4 is an amplitude signal-to-noise ratio of 2. The measure combines blur and
signal-to-noise ratio on purpose, as both limit what a segmentation can resolve. It is
lateral only (xy); values are steps of 1/(2W) cycle/pixel; a window with no ring above
the threshold gets the first ring (res ~ W * pixel_um / 1.5, no structure above noise),
one with every ring above gets the Nyquist ring (res ~ pixel_um, a bound).

Windows overlap (one every `step` pixels), so the map's spatial precision is ~step
pixels whatever the grid it is written on: the Fourier transform carries no position
inside a window.

Pure numpy/scipy, so that the measure can be tested without the workflow.
"""

import numpy as np
from scipy import fft as sfft
from scipy.interpolate import RegularGridInterpolator

DEFAULTS = {
    "window": 128,  # window side, pixels of level 0
    "step": 64,  # window spacing, pixels (50 % overlap)
    "planes": 8,  # xy planes per slab, averaged in the spectrum
    "plane_step": 4,  # voxels between the planes of a slab
    "noise_planes": 2,  # planes used for the noise s.d.
    "threshold": 4.0,  # k, on power
    "slab_spacing_um": 140.0,  # distance between slabs in z (rounded to storage chunks)
    "strip_rows": 512,  # rows of level 0 read at once (bounds memory)
    "read_chunks": [32, 512, 2048],  # dask blocks (z, y, x) for reading .ims at level 0
}


def ring_matrix(w):
    """Matrix averaging a flattened real-FFT power spectrum (w x (w//2+1)) over rings.

    The real FFT holds half of the (Hermitian-symmetric) spectrum; columns 1..w/2-1
    stand for two frequencies each, so they count twice, which gives exactly the ring
    means of the full spectrum. Frequencies beyond Nyquist (the corners) are dropped.
    Returns (M, f_centres) with f_centres in cycles/pixel, (0, 0.5).
    """
    nbins = w // 2
    fy = np.fft.fftfreq(w)[:, None]
    fx = np.fft.rfftfreq(w)[None, :]
    fr = np.sqrt(fy**2 + fx**2)
    weight = np.full(fr.shape, 2.0)
    weight[:, 0] = 1.0
    if w % 2 == 0:
        weight[:, -1] = 1.0
    edges = np.linspace(0, 0.5, nbins + 1)
    k = (np.digitize(fr, edges) - 1).ravel()
    weight = weight.ravel()
    ok = (k >= 0) & (k < nbins)
    m = np.zeros((fr.size, nbins), np.float64)
    m[np.flatnonzero(ok), k[ok]] = weight[ok]
    m /= np.maximum(m.sum(0), 1)
    return m.astype(np.float32), (edges[:-1] + edges[1:]) / 2


def noise_sigma(planes):
    """Robust white-noise s.d. from x-neighbour differences, over the last two axes.

    planes: (..., P, W, W); returns sigma with the leading shape (...).
    """
    d = np.diff(np.asarray(planes, np.float32), axis=-1)
    d = d.reshape(*d.shape[:-3], -1)
    med = np.median(d, axis=-1, keepdims=True)
    return 1.4826 * np.median(np.abs(d - med), axis=-1) / np.sqrt(2)


def resolution_from_psd(psd, floor, f_centres, pixel_um, k):
    """res (um) from ring powers psd (..., nbins) and noise floors (...)."""
    above = psd[..., 1:] > k * np.maximum(floor, 1e-12)[..., None]
    n1 = above.shape[-1]
    last = np.where(above.any(-1), n1 - 1 - np.argmax(above[..., ::-1], axis=-1), 0)
    return (pixel_um / (2 * f_centres[1:][last])).astype(np.float32)


class WindowSpectra:
    """Precomputed window, ring matrix and noise-floor factor for one window size."""

    def __init__(self, w):
        self.w = w
        h = np.hanning(w)
        self.hann = np.outer(h, h).astype(np.float32)
        self.w2 = float((np.outer(h, h) ** 2).sum())
        self.rings, self.f = ring_matrix(w)

    def windows(self, strip, y0, xs):
        """(P, n, W, W) strided view of the windows starting at row y0, columns xs.

        xs must be evenly spaced (a step of the window grid); no copy is made."""
        p = strip.shape[0]
        s = strip.strides
        step = int(xs[1] - xs[0]) if len(xs) > 1 else 1
        base = strip[:, y0:, int(xs[0]) :]
        return np.lib.stride_tricks.as_strided(
            base,
            shape=(p, len(xs), self.w, self.w),
            strides=(s[0], s[2] * step, s[1], s[2]),
            writeable=False,
        )

    def ring_power(self, v):
        """Ring-averaged power (n, nbins) of windows v (P, n, W, W), averaged over P."""
        p, n = v.shape[:2]
        acc = np.zeros((n, self.rings.shape[1]), np.float64)
        for i in range(p):
            b = v[i] - v[i].mean(axis=(-1, -2), keepdims=True)
            spec = np.abs(sfft.rfft2(b * self.hann, axes=(-2, -1))) ** 2
            acc += spec.reshape(n, -1).astype(np.float32) @ self.rings
        return acc / p

    def resolution(self, v, pixel_um, k=4.0, noise_planes=2):
        """res (um, shape (n,)) of windows v (P, n, W, W)."""
        sigma = noise_sigma(np.moveaxis(v[:noise_planes], 1, 0))
        psd = self.ring_power(v)
        return resolution_from_psd(psd, sigma**2 * self.w2, self.f, pixel_um, k)


def window_starts(size, w, step):
    """Start pixels of the windows along an axis of `size` pixels."""
    return np.arange(0, size - w + 1, step) if size >= w else np.array([], int)


def slab_planes(z_lo, z_hi, n_z, chunk_z, dz_um, p):
    """Level-0 plane indices of each slab between planes z_lo and z_hi.

    Slabs start on storage chunks (a chunk is decompressed whole), one every
    round(slab_spacing_um / (chunk_z * dz_um)) chunks; each holds p["planes"] planes
    p["plane_step"] apart, cut at the end of the image.
    """
    every = max(1, int(round(p["slab_spacing_um"] / (chunk_z * dz_um))))
    starts = np.arange((z_lo // chunk_z) * chunk_z, min(z_hi, n_z), chunk_z)[::every]
    slabs = []
    for z0 in starts:
        planes = np.arange(z0, n_z, p["plane_step"])[: p["planes"]]
        if len(planes) >= 2:
            slabs.append(planes)
    return slabs


def tissue_windows(mask_plane, ys, xs, w, factor_yx):
    """(len(ys), len(xs)) bool: windows whose footprint overlaps the tissue.

    mask_plane is the tissue mask on the low-resolution grid; factor_yx the size of
    one of its pixels in level-0 pixels (y, x). Uses a summed-area table."""
    sat = np.pad(mask_plane.astype(np.int64).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    ny, nx = mask_plane.shape

    def span(starts, f, n):
        lo = np.clip(np.floor(starts / f).astype(int), 0, n)
        hi = np.clip(np.ceil((starts + w) / f).astype(int), 0, n)
        return lo, hi

    y0, y1 = span(ys, factor_yx[0], ny)
    x0, x1 = span(xs, factor_yx[1], nx)
    total = sat[y1][:, x1] - sat[y0][:, x1] - sat[y1][:, x0] + sat[y0][:, x0]
    return total > 0


def interpolate_to_grid(res, zc, yc, xc, mask, factors):
    """Window values onto the low-resolution grid of `mask` (z, y, x), in um.

    res: (n_slabs, ny, nx) window values (NaN where not computed), at level-0
    coordinates zc, yc, xc (window centres). Normalised trilinear interpolation of
    log(res): windows not computed do not pull the values towards 0. Voxels of the
    grid outside the mask, or too far from any window (interpolation weight < 0.25),
    are 0. Values beyond the first or last slab in z take the nearest slab.
    factors: size of one grid voxel in level-0 voxels (z, y, x).
    """
    out = np.zeros(mask.shape, np.float32)
    valid = np.isfinite(res)
    if not valid.any():
        return out
    logv = np.where(valid, np.log(np.where(valid, res, 1.0)), 0.0).astype(np.float32)
    wgt = valid.astype(np.float32)
    coords = [np.asarray(zc, float), np.asarray(yc, float), np.asarray(xc, float)]
    # a linear interpolator needs two points per axis: repeat a single one
    for ax in range(3):
        if len(coords[ax]) == 1:
            coords[ax] = np.array([coords[ax][0], coords[ax][0] + 1.0])
            logv = np.repeat(logv, 2, axis=ax)
            wgt = np.repeat(wgt, 2, axis=ax)
    fv = RegularGridInterpolator(coords, logv, bounds_error=False, fill_value=None)
    fw = RegularGridInterpolator(coords, wgt, bounds_error=False, fill_value=None)
    nz, ny, nx = mask.shape
    gz, gy, gx = ((np.arange(n) + 0.5) * f - 0.5 for n, f in zip((nz, ny, nx), factors))
    gy2, gx2 = np.meshgrid(gy, gx, indexing="ij")
    for k, z in enumerate(gz):
        if not mask[k].any():
            continue
        zz = np.clip(z, coords[0][0], coords[0][-1])
        pts = np.stack([np.full(gy2.size, zz), gy2.ravel(), gx2.ravel()], -1)
        num = fv(pts).reshape(gy2.shape)
        den = fw(pts).reshape(gy2.shape)
        vals = np.where(den > 0.25, np.exp(num / np.maximum(den, 1e-6)), 0.0)
        out[k] = np.where(mask[k], vals, 0.0)
    return out


def summary(values):
    """Median, 10th and 90th percentiles of the positive values (um), and how many."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v) & (v > 0)]
    if not v.size:
        return {"median_um": None, "p10_um": None, "p90_um": None, "n": 0}
    return {
        "median_um": float(np.median(v)),
        "p10_um": float(np.percentile(v, 10)),
        "p90_um": float(np.percentile(v, 90)),
        "n": int(v.size),
    }
