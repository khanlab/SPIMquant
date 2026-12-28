"""Correct the warps between two templates with landmarks placed on one of them.

``forward`` takes points of --template to the via template (the
from-<via>_to-<template> warp, on the --template grid) and ``inverse`` the other way
(from-<template>_to-<via>, on the via template's grid). Each landmark has a
position on --template (its protocol) and on the via template (placed by a rater):
the residual is the placed point minus the protocol point taken through forward.

A smooth displacement c is fitted to the residuals and added to forward:
F(x) = F0(x) + c(x). It is a sum of Wendland C2 functions centred on the
landmarks, which are exactly zero beyond ``radius``, so the warps do not change
further than that from every landmark. The inverse solves F0(y) + c(y) = p, i.e.
y = G0(p - c(y)) with the starting inverse G0, by fixed-point iteration, so it is
also unchanged where c is zero.

Points and displacements are RAS mm; warp files hold ITK (LPS) displacements.
"""

import json

import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage as ndi

LPS = np.array([-1.0, -1.0, 1.0])
RADII = (1.0, 1.5, 2.0, 3.0, 4.0, 6.0)  # mm
SMOOTHING = (0.003, 0.03, 0.1, 0.3)  # ridge, relative to a kernel peak of 1


class Field:
    """A displacement field on a voxel grid, applied to points (RAS mm)."""

    def __init__(self, disp, affine):
        self.disp = disp  # (x, y, z, 3), RAS mm
        self.affine = np.asarray(affine, float)
        self.inv = np.linalg.inv(self.affine)

    @classmethod
    def load(cls, path):
        img = nib.load(path)
        d = np.asarray(img.dataobj, np.float32)
        if d.ndim != 5 or d.shape[3:] != (1, 3):
            raise ValueError(f"{path}: not an ITK displacement field, shape {d.shape}")
        d = d[:, :, :, 0, :]
        d[..., :2] *= -1  # LPS -> RAS
        return cls(d, img.affine)

    def save(self, path):
        img = nib.Nifti1Image(
            (self.disp * LPS.astype(np.float32))[:, :, :, None, :], self.affine
        )
        img.header.set_intent("vector")
        img.header.set_sform(self.affine, 1)
        img.header.set_qform(self.affine, 1)
        img.header.set_xyzt_units("mm")
        nib.save(img, path)

    def at(self, pts):
        """Displacement at points (the edge value outside the grid)."""
        v = nib.affines.apply_affine(self.inv, pts).T
        return np.stack(
            [
                ndi.map_coordinates(self.disp[..., a], v, order=1, mode="nearest")
                for a in range(3)
            ],
            -1,
        )

    def __call__(self, pts):
        pts = np.atleast_2d(np.asarray(pts, float))
        return pts + self.at(pts)


# ---- landmarks -----------------------------------------------------------------------


def average_placements(tables):
    """One row per landmark from the placed clicks of one or more raters.

    Repeats of a rater are averaged first, then raters. ``spread_um`` is the mean
    distance of the placements from their average (NaN with one placement).
    """
    df = pd.concat(tables, ignore_index=True)
    xyz = ["x_mm", "y_mm", "z_mm"]
    rows = []
    for lm, g in df.groupby("landmark", sort=False):
        mean = g.groupby("rater")[xyz].mean().mean().to_numpy(float)
        d = 1000 * np.linalg.norm(g[xyz].to_numpy(float) - mean, axis=1)
        rows.append(
            dict(
                landmark=lm,
                n_placements=len(g),
                raters=",".join(sorted(g["rater"].astype(str).unique())),
                placed=mean,
                spread_um=d.mean() if len(g) > 1 else np.nan,
            )
        )
    return pd.DataFrame(rows).set_index("landmark")


# ---- fit -----------------------------------------------------------------------------


def wendland(r, radius):
    """Wendland C2 function: 1 at r = 0, zero from r = radius."""
    q = np.minimum(np.asarray(r, float) / radius, 1.0)
    return (1 - q) ** 4 * (4 * q + 1)


class Correction:
    """Smooth displacement through the residuals at the landmarks."""

    def __init__(self, centres, residuals, radius, smoothing):
        self.centres = np.asarray(centres, float)
        self.radius, self.smoothing = float(radius), float(smoothing)
        d = np.linalg.norm(self.centres[:, None] - self.centres[None], axis=-1)
        k = wendland(d, radius) + smoothing * np.eye(len(d))
        self.weights = np.linalg.solve(k, np.asarray(residuals, float))

    def __call__(self, pts, chunk=2_000_000):
        pts = np.atleast_2d(np.asarray(pts, float))
        out = np.zeros(pts.shape)
        for a in range(0, len(pts), chunk):
            p = pts[a : a + chunk]
            for c, w in zip(self.centres, self.weights):
                r = np.linalg.norm(p - c, axis=1)
                near = r < self.radius
                out[a : a + chunk][near] += wendland(r[near], self.radius)[:, None] * w
        return out


def leave_one_out(centres, residuals, radius, smoothing):
    """Error (um) at each landmark from a correction fitted to the others."""
    n = len(centres)
    out = np.empty(n)
    for i in range(n):
        keep = np.arange(n) != i
        c = Correction(centres[keep], residuals[keep], radius, smoothing)
        out[i] = 1000 * np.linalg.norm(residuals[i] - c(centres[i])[0])
    return out


def support(field, correction, stride=1):
    """Voxel indices of a field's grid that the correction can reach."""
    shape = field.disp.shape[:3]
    vox = np.sqrt((field.affine[:3, :3] ** 2).sum(0))
    near = np.zeros([len(range(0, n, stride)) for n in shape], bool)
    for c in correction.centres:
        v = nib.affines.apply_affine(field.inv, c)
        lo = np.maximum(np.floor((v - correction.radius / vox) / stride), 0).astype(int)
        hi = np.ceil((v + correction.radius / vox) / stride).astype(int) + 1
        near[tuple(slice(a, max(b, a)) for a, b in zip(lo, hi))] = True
    return np.argwhere(near) * stride


def min_jacobian(forward, correction, mask=None, stride=2):
    """Smallest Jacobian determinant of F0 + c where c is not zero (in the mask)."""
    idx = support(forward, correction, stride)
    if mask is not None:
        idx = idx[mask[tuple(idx.T)] > 0]
    if len(idx) == 0:
        return np.nan
    pts = nib.affines.apply_affine(forward.affine, idx)
    h = np.sqrt((forward.affine[:3, :3] ** 2).sum(0)).mean()
    cols = []
    for a in range(3):
        e = np.eye(3)[a] * h
        hi, lo = pts + e, pts - e
        cols.append(
            (forward(hi) + correction(hi) - forward(lo) - correction(lo)) / (2 * h)
        )
    return float(np.linalg.det(np.stack(cols, -1)).min())


def fit(forward, centres, placed, mask=None, radii=RADII, smoothing=SMOOTHING):
    """The most local correction that predicts left-out landmarks about as well as any.

    That is the smallest radius within one standard error of the lowest leave-one-out
    error, as landmarks in one part of the brain cannot show the harm a wide
    correction does elsewhere. Settings that fold the warp are passed over. Returns
    the correction with the table of the settings, in the order considered.
    """
    centres, placed = np.asarray(centres, float), np.asarray(placed, float)
    if len(centres) < 4:
        raise ValueError(
            f"{len(centres)} landmarks to fit; at least 4 are needed (more is better)"
        )
    residuals = placed - forward(centres)
    loo = {
        (r, s): leave_one_out(centres, residuals, r, s)
        for r in radii
        for s in smoothing
    }
    best = min(loo.values(), key=np.mean)
    limit = best.mean() + best.std(ddof=1) / np.sqrt(len(best))
    tried = pd.DataFrame(
        [dict(radius_mm=r, smoothing=s, loo_um=e.mean()) for (r, s), e in loo.items()]
    )
    # those within the limit from the smallest radius up, then the rest by error
    tried["rank"] = tried["radius_mm"].where(tried["loo_um"] <= limit, np.inf)
    tried = tried.sort_values(["rank", "loo_um"], ignore_index=True)
    tried = tried.drop(columns="rank")
    tried["min_jacobian"] = np.nan
    for i, t in tried.iterrows():
        c = Correction(centres, residuals, t["radius_mm"], t["smoothing"])
        j = min_jacobian(forward, c, mask)
        tried.loc[i, "min_jacobian"] = j
        if not j <= 0:
            return c, tried
    raise ValueError(
        "Every correction through these landmarks folds the warp. Check for swapped "
        "or misplaced landmarks (large residuals):\n" + tried.to_string(index=False)
    )


# ---- apply ---------------------------------------------------------------------------


def apply_forward(forward, correction, chunk=4_000_000):
    """F0 + c, on the grid of F0."""
    disp = forward.disp.copy()
    idx = support(forward, correction)
    for a in range(0, len(idx), chunk):
        i = idx[a : a + chunk]
        disp[tuple(i.T)] += correction(nib.affines.apply_affine(forward.affine, i))
    return Field(disp, forward.affine)


def apply_inverse(
    inverse, forward, correction, n_iter=50, tol_mm=1e-4, chunk=2_000_000
):
    """The inverse of F0 + c on the grid of the starting inverse G0.

    Returns the field and the largest last update (mm), which shows convergence.
    """
    disp = inverse.disp.copy()
    # voxels p whose solution can lie in the support of c: p = F(y), y near a centre
    placed = forward(correction.centres) + correction(correction.centres)
    reach = 1.5 * correction.radius + np.abs(correction.weights).max()
    zone = Correction.__new__(Correction)
    zone.centres, zone.radius = placed, reach
    idx = support(inverse, zone)
    last = 0.0
    for a in range(0, len(idx), chunk):
        i = idx[a : a + chunk]
        p = nib.affines.apply_affine(inverse.affine, i)
        y = inverse(p)
        c = correction(y)
        todo = np.flatnonzero(np.any(c != 0, axis=1))
        step = np.zeros(0)
        for k in range(n_iter):
            if len(todo) == 0:
                break
            new = inverse(p[todo] - correction(y[todo]))
            if k >= 10:  # damped, where the plain iteration oscillates
                new = 0.5 * (new + y[todo])
            step = np.linalg.norm(new - y[todo], axis=1)
            y[todo] = new
            todo = todo[step > tol_mm]
        if len(todo):
            last = max(last, float(step.max()))
        disp[tuple(i.T)] = y - p
    return Field(disp, inverse.affine), last


def round_trip_um(forward, inverse, pts):
    """Distance (um) of points taken through forward and back."""
    return 1000 * np.linalg.norm(inverse(forward(pts)) - pts, axis=1)


def load_protocol_points(path, template):
    """id -> (position in template mm, "fit" or "check") of a template protocol."""
    with open(path) as f:
        p = json.load(f)
    if p.get("space") != "template" or p.get("template", template) != template:
        raise ValueError(f"{path}: not a protocol of template {template}")
    pts = {}
    for lm in p["landmarks"]:
        pos = (np.array(lm["template_mm"], float), lm.get("use", "fit"))
        for i in [lm["id"], *lm.get("aliases", [])]:
            pts[i] = (lm["id"], *pos)
    return p, pts
