"""Manual landmarks: reading, coordinate frames, mapping and target registration error.

Inputs (a BIDS derivatives dataset, --landmarks_dir):
- placements: ``*_desc-<rater>_landmarks.tsv``, one row per click, positions as
  level-0 voxel indices of the raw image (x0, y0, z0; x the fastest array axis;
  integers are voxel centres), with a JSON sidecar naming the ``Protocol``;
- protocols: ``tpl-<template>/*_landmarks.json`` (space "template"), one entry per
  landmark with ``template_mm`` (RAS mm in the template's world frame) and a
  ``view`` (ortho, plane or oblique, vectors in template RAS).

Frames. Registration runs on the level-L image (--registration_level), whose NIfTI
affine A_L defines the subject world frame of the warps. A level-L voxel k covers
level-0 voxels [k f, (k + 1) f) (f per axis), so a level-0 index i maps to the
level-L index (i + 0.5) / f - 0.5 and to world A_L v.

Points move opposite to images: the from-subject_to-<template> warp (on the
template grid, resampling subject images into the template) takes template
points to the subject, and from-<template>_to-subject takes subject points to the
template. Warps are read and applied with zarrnii (ITK displacement fields).
"""

import json
import os
import re

import numpy as np
import pandas as pd

# ---- reading ---------------------------------------------------------------------------


def read_placements(path, raters=None):
    """Placed clicks of a landmarks TSV (one row per click), positions as floats."""
    df = pd.read_csv(path, sep="\t", dtype={"session": str, "rater": str})
    df = df[df["status"] == "placed"].copy()
    df = df.dropna(subset=["x0", "y0", "z0"])
    if raters:
        df = df[df["rater"].isin(raters)]
    for c in ("x0", "y0", "z0"):
        df[c] = df[c].astype(float)
    df["click"] = df["click"].fillna("point").replace("", "point")
    return df.reset_index(drop=True)


def read_sidecar(tsv_path):
    """JSON sidecar of a landmarks TSV ({} if there is none)."""
    js = re.sub(r"\.tsv$", ".json", str(tsv_path))
    if not os.path.exists(js):
        return {}
    with open(js) as f:
        return json.load(f)


def protocol_id(protocol_path):
    with open(protocol_path) as f:
        return json.load(f).get("protocol")


def find_protocol(landmarks_dir, template, protocol):
    """The template protocol ``protocol`` in tpl-<template>/ of the landmarks dataset."""
    folder = os.path.join(landmarks_dir, f"tpl-{template}")
    found = []
    if os.path.isdir(folder):
        for name in sorted(os.listdir(folder)):
            if name.endswith("_landmarks.json"):
                p = os.path.join(folder, name)
                if protocol is None or protocol_id(p) == protocol:
                    found.append(p)
    if not found:
        raise FileNotFoundError(
            f"No protocol {protocol!r} for template {template} in {folder} "
            f'(tpl-{template}/*_landmarks.json with "protocol": {protocol!r})'
        )
    if len(found) > 1:
        raise ValueError(f"Several protocol files {protocol!r} in {folder}: {found}")
    return found[0]


def load_protocol(path):
    """Landmark id -> entry of a template protocol (space "template")."""
    with open(path) as f:
        p = json.load(f)
    if p.get("space") != "template":
        raise ValueError(f"{path}: not a template protocol (space must be 'template')")
    return p, {l["id"]: l for l in p["landmarks"]}


# ---- frames -------------------------------------------------------------------------------


def level0_to_world(idx0, affine_l, factor):
    """Level-0 voxel indices (N, 3) -> world mm of the level-L image (affine A_L)."""
    idx0 = np.atleast_2d(np.asarray(idx0, float))
    v = (idx0 + 0.5) / np.asarray(factor, float) - 0.5
    return (np.asarray(affine_l) @ np.c_[v, np.ones(len(v))].T)[:3].T


def world_to_level0(world, affine_l, factor):
    world = np.atleast_2d(np.asarray(world, float))
    v = (np.linalg.inv(affine_l) @ np.c_[world, np.ones(len(world))].T)[:3].T
    return (v + 0.5) * np.asarray(factor, float) - 0.5


def level_factor(shape0, shape_l):
    """Downsampling factor per axis: the integer nearest the shape ratio."""
    return np.array([max(1, round(a / b)) for a, b in zip(shape0, shape_l)], float)


# ---- mapping --------------------------------------------------------------------------------


class Warp:
    """A composite warp (ITK displacement field NIfTI) applied to points with zarrnii."""

    def __init__(self, path):
        from zarrnii.transform import DisplacementTransform

        self.t = DisplacementTransform.from_nifti(path)
        inv = np.linalg.inv(np.asarray(self.t.disp_affine.matrix))
        self._inv = inv
        self._shape = np.array(self.t.disp_xyz.shape[:3])

    def __call__(self, pts):
        pts = np.atleast_2d(np.asarray(pts, float))
        return np.asarray(self.t.apply_transform(pts.T)).T

    def inside(self, pts):
        """True where a point is within the field's grid (zero displacement outside)."""
        pts = np.atleast_2d(np.asarray(pts, float))
        v = (self._inv @ np.c_[pts, np.ones(len(pts))].T)[:3].T
        return np.all((v >= -0.5) & (v <= self._shape - 0.5), axis=1)


# ---- scoring -----------------------------------------------------------------------------------

#: landmark kinds scored in this version; others are mapped and reported only
SCORED = ("point", "plane")


def landmark_kind(entry):
    """point (free 3D), plane (locked plane: scored in-plane), probe or barrel."""
    group = entry.get("group", "")
    if group == "probe":
        return "probe"
    if group == "barrel" or entry.get("view", {}).get("kind") == "oblique":
        return "barrel"
    if entry.get("view", {}).get("kind") == "plane" or "plane_normal_tpl" in entry:
        return "plane"
    return "point"


def plane_normal(entry):
    """Unit normal of a locked plane in template RAS."""
    n = entry.get("plane_normal_tpl") or entry.get("view", {}).get("normal")
    n = np.asarray(n, float)
    return n / np.linalg.norm(n)


def score(placements, protocol, sub2tpl, tpl2sub, subject_world):
    """TRE of every placed click.

    placements: DataFrame from read_placements; protocol: id -> entry;
    sub2tpl / tpl2sub: point maps (subject world -> template world and back);
    subject_world: level-0 index (N, 3) -> subject world mm.
    Returns one row per click with template- and subject-space errors in um.
    """
    rows = []
    p_sub = subject_world(placements[["x0", "y0", "z0"]].to_numpy())
    p_tpl_mapped = sub2tpl(p_sub)
    roundtrip = tpl2sub(p_tpl_mapped)
    for n, r in placements.reset_index(drop=True).iterrows():
        entry = protocol.get(r["landmark"])
        row = dict(
            landmark=r["landmark"],
            group=r.get("group", ""),
            click=r["click"],
            kind=landmark_kind(entry) if entry else "unknown",
            in_protocol=entry is not None,
            x0=r["x0"],
            y0=r["y0"],
            z0=r["z0"],
            sub_x_mm=p_sub[n, 0],
            sub_y_mm=p_sub[n, 1],
            sub_z_mm=p_sub[n, 2],
            mapped_tpl_x_mm=p_tpl_mapped[n, 0],
            mapped_tpl_y_mm=p_tpl_mapped[n, 1],
            mapped_tpl_z_mm=p_tpl_mapped[n, 2],
            inverse_residual_um=1000 * float(np.linalg.norm(roundtrip[n] - p_sub[n])),
        )
        if entry is not None and row["kind"] in SCORED and r["click"] == "point":
            t = np.asarray(entry["template_mm"], float)
            d_tpl = (p_tpl_mapped[n] - t) * 1000
            t_sub = tpl2sub(t[None])[0]
            d_sub = (p_sub[n] - t_sub) * 1000
            if row["kind"] == "plane":
                # a locked plane fixes the off-plane position, not the anatomy:
                # only the in-plane error counts (normal mapped to the subject by
                # the warp's local Jacobian, from a short step)
                nt = plane_normal(entry)
                row["off_plane_um"] = float(d_tpl @ nt)
                d_tpl = d_tpl - (d_tpl @ nt) * nt
                step = tpl2sub((t + 0.05 * nt)[None])[0] - t_sub
                ns = step / np.linalg.norm(step)
                d_sub = d_sub - (d_sub @ ns) * ns
            row.update(
                tpl_x_mm=t[0],
                tpl_y_mm=t[1],
                tpl_z_mm=t[2],
                tre_template_um=float(np.linalg.norm(d_tpl)),
                dR_um=d_tpl[0],
                dA_um=d_tpl[1],
                dS_um=d_tpl[2],
                tre_subject_um=float(np.linalg.norm(d_sub)),
                mapped_sub_x_mm=t_sub[0],
                mapped_sub_y_mm=t_sub[1],
                mapped_sub_z_mm=t_sub[2],
                scored=True,
            )
        else:
            row["scored"] = False
        rows.append(row)
    return pd.DataFrame(rows)


def summarize(tre):
    """n, median, IQR, 90th percentile and max of the scored TRE, per space."""
    s = tre[tre["scored"]]
    out = {"n_placed": int(len(tre)), "n_scored": int(len(s))}
    for space in ("template", "subject"):
        v = s[f"tre_{space}_um"].to_numpy(float) if len(s) else np.array([])
        if len(v):
            out[f"tre_{space}"] = dict(
                median=float(np.median(v)),
                q25=float(np.percentile(v, 25)),
                q75=float(np.percentile(v, 75)),
                q90=float(np.percentile(v, 90)),
                max=float(v.max()),
                mean=float(v.mean()),
            )
    if len(tre):
        out["inverse_residual_um_median"] = float(np.median(tre["inverse_residual_um"]))
    return out
