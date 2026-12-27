"""Segmentation QC report of one subject: masks and objects, every stain and method.

Writes a self-contained HTML page and a JSON of its metrics and size
histograms (for the group page, segqc_group.py). The page has, for each
segmented stain:

- metrics and object size distributions of every mask method x object method;
- an overview in subject space at the registration level (three planes):
  any channel, with the atlas outlines, the field fraction, the object
  density or the mean object volume, and the objects as markers where they
  are sparse enough to draw;
- crops at the segmentation level, at the largest objects, the densest
  places and random objects: a few slices of any channel (or their maximum
  projection), the outline of each mask and every object as a circle of its
  equivalent radius cut at that slice, so the objects can be checked against
  the image, and object methods against each other (what one method splits
  that another fuses).

Objects are read from the per-stain object tables (subject-space centroids
and volumes), so any object method can be shown; the label images of the
objects are not saved, so an object's shape is not shown, only its centre
and size.
"""

import html
import json
import os
import time

_T0 = time.time()


def _log(msg):
    print(f"[segqc {time.time() - _T0:7.1f}s] {msg}", flush=True)


import nibabel as nib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from matplotlib import colormaps
from PIL import Image

import groupqc_lib
from groupqc_lib import PLANES, display_window, gray_u8, outline_uri, to_view, uri
from segqc_lib import (
    MASK_METRICS,
    OBJECT_METRICS,
    UM_PER_MM,
    VOLUME_LOG10_EDGES,
    bin_objects,
    choose_crop_centres,
    crop_objects,
    equivalent_radius,
    object_metrics,
    spacing,
    to_index,
    value_histogram,
    volume_histogram,
)

ASSETS = os.path.dirname(os.path.abspath(groupqc_lib.__file__))
OBJ_COLORS = {"components": "#f5a524", "watershed": "#22d3ee", "daepeaks": "#f472b6"}
EXTRA_COLORS = ["#a3e635", "#fb7185", "#818cf8"]
MASK_COLORS = ["#4ade80", "#c084fc", "#60a5fa", "#facc15"]
# objects drawn on an overview slice, at most (a random subset beyond)
MAX_OVERVIEW_MARKERS = 2500
# columns of the object tables that are positions, not values to describe
POSITION_SUFFIXES = ("seed_x", "seed_y", "seed_z")


def _canonical(path):
    img = nib.as_closest_canonical(nib.load(path))
    data = np.asarray(img.dataobj, dtype=np.float32)
    while data.ndim > 3:
        data = data[..., 0]
    return data, img.affine


def _rgba_uri(rgba):
    return uri(Image.fromarray(rgba, "RGBA"), quality=82)


def _heat_uri(plane, scale, cmap, log=False):
    """Colour-mapped overlay, transparent where the value is 0 (or missing)."""
    valid = np.isfinite(plane) & (plane > 0)
    if log:
        lo, hi = scale
        scaled = np.zeros_like(plane)
        scaled[valid] = (np.log10(plane[valid]) - lo) / max(hi - lo, 1e-9)
    else:
        scaled = plane / max(scale, 1e-12)
    rgba = (colormaps[cmap](np.clip(scaled, 0, 1)) * 255).astype(np.uint8)
    rgba[..., 3] = np.where(valid, 235, 0)
    return _rgba_uri(rgba)


def _mask_outline_uri(mask, color, scale=2):
    mask = mask.astype(bool).repeat(scale, axis=0).repeat(scale, axis=1)
    edge = np.zeros(mask.shape, dtype=bool)
    edge[:-1, :] |= mask[:-1, :] != mask[1:, :]
    edge[:, :-1] |= mask[:, :-1] != mask[:, 1:]
    rgba = np.zeros(mask.shape + (4,), dtype=np.uint8)
    rgb = tuple(int(color[i : i + 2], 16) for i in (1, 3, 5))
    rgba[edge] = rgb + (255,)
    # a faint fill, so small masks show at a glance
    rgba[mask & ~edge] = rgb + (46,)
    return uri(Image.fromarray(rgba, "RGBA"), lossless=True)


def _labels(label_tsv):
    df = pd.read_csv(label_tsv, sep="\t")
    return dict(zip(df["index"].astype(int), df["name"].astype(str)))


def _region(dseg, dseg_affine, names, pos):
    idx = np.rint(to_index(dseg_affine, pos)[0]).astype(int)
    if np.any(idx < 0) or np.any(idx >= dseg.shape):
        return "outside the atlas"
    label = int(dseg[tuple(idx)])
    return names.get(label, "background" if label == 0 else f"label {label}")


def _method_columns(columns, obj):
    prefix = f"{obj}_"
    return [
        c for c in columns if c.startswith(prefix) and not c.endswith(POSITION_SUFFIXES)
    ]


def _read_table(path, obj):
    columns = pq.read_schema(path).names
    extras = _method_columns(columns, obj)
    seeds = [f"{obj}_{s}" for s in POSITION_SUFFIXES]
    seeds = seeds if all(s in columns for s in seeds) else []
    keep = ["pos_x", "pos_y", "pos_z", "nvoxels", "volume"] + extras + seeds
    df = pq.read_table(path, columns=[c for c in keep if c in columns]).to_pandas()
    df = df.dropna(subset=["pos_x", "pos_y", "pos_z"]).reset_index(drop=True)
    if "volume" not in df:
        raise ValueError(f"{path} has no volume column (object_table contract)")
    return df, extras, seeds


class Overview:
    """Slices of the subject-space images at the registration level (RAS)."""

    def __init__(self, channel_paths, dseg_path, n_slices):
        self.channels = {}
        first = None
        for name, path in channel_paths.items():
            data, affine = _canonical(path)
            if first is None:
                first, self.affine, self.shape = data, affine, data.shape
            elif data.shape != self.shape:
                raise ValueError(f"{path}: shape {data.shape}, expected {self.shape}")
            self.channels[name] = data
        dseg, dseg_affine = _canonical(dseg_path)
        if dseg.shape != self.shape:
            raise ValueError(f"{dseg_path}: shape {dseg.shape}, expected {self.shape}")
        self.dseg = dseg.astype(np.int32)
        self.tissue = self.dseg > 0
        self.voxel_mm3 = float(np.prod(spacing(self.affine)))
        self.tissue_mm3 = float(self.tissue.sum() * self.voxel_mm3)
        self.zooms = spacing(self.affine)
        self.planes = []
        for name, axis, direction in PLANES:
            other = tuple(i for i in range(3) if i != axis)
            present = np.flatnonzero(self.tissue.any(axis=other))
            if present.size == 0:
                present = np.arange(self.shape[axis])
            idx = (
                np.linspace(present[0], present[-1], n_slices + 2)[1:-1]
                .round()
                .astype(int)
            )
            w_ax, h_ax = other  # to_view: rows run along the second, columns the first
            self.planes.append(
                {
                    "name": name.capitalize(),
                    "axis": axis,
                    "indices": idx,
                    "size": [int(self.shape[w_ax]), int(self.shape[h_ax])],
                    "aspect": f"{self.shape[w_ax] * self.zooms[w_ax]:.4f} / "
                    f"{self.shape[h_ax] * self.zooms[h_ax]:.4f}",
                    "positions": [
                        f"{direction} {self.affine[axis, 3] + i * self.affine[axis, axis]:+.2f} mm"
                        for i in idx
                    ],
                }
            )

    def gray(self, name, quality):
        data = self.channels[name]
        window = display_window(data, self.tissue)
        return [
            [
                uri(gray_u8(to_view(data, p["axis"], i), window), quality=quality)
                for i in p["indices"]
            ]
            for p in self.planes
        ]

    def atlas(self):
        return [
            [outline_uri(to_view(self.dseg, p["axis"], i)) for i in p["indices"]]
            for p in self.planes
        ]

    def heat(self, volume, scale, cmap, log=False):
        return [
            [
                _heat_uri(to_view(volume, p["axis"], i), scale, cmap, log)
                for i in p["indices"]
            ]
            for p in self.planes
        ]

    def markers(self, pos, radius_mm, volume_um3, seed=0):
        """Objects within half a voxel of each slice, in view pixel coordinates."""
        idx = to_index(self.affine, pos)
        rng = np.random.default_rng(seed)
        out = []
        for p in self.planes:
            axis = p["axis"]
            w_ax, h_ax = (i for i in range(3) if i != axis)
            per_slice = []
            for i in p["indices"]:
                near = np.flatnonzero(np.abs(idx[:, axis] - i) <= 0.5)
                total = int(near.size)
                if near.size > MAX_OVERVIEW_MARKERS:
                    near = np.sort(
                        rng.choice(near, MAX_OVERVIEW_MARKERS, replace=False)
                    )
                # to_view: column = index along w_ax, row = flipped index along h_ax
                x = idx[near, w_ax] + 0.5
                y = self.shape[h_ax] - 0.5 - idx[near, h_ax]
                rx = radius_mm[near] / self.zooms[w_ax]
                ry = radius_mm[near] / self.zooms[h_ax]
                per_slice.append(
                    {
                        "total": total,
                        "xyrrv": np.round(
                            np.column_stack([x, y, rx, ry, volume_um3[near]]), 2
                        ).tolist(),
                    }
                )
            out.append(per_slice)
        return out


def sample_block(img_data, img_affine, ref_affine, zs, ys, xs):
    """Values of an image at the voxels (zs x ys x xs) of a reference grid.

    img_data: the image's (z, y, x) array (dask or numpy); the two grids must
    be axis-aligned with each other (no permutation). Nearest neighbour;
    voxels outside the image are 0.
    """
    m = np.linalg.inv(np.asarray(img_affine, dtype=np.float64)) @ np.asarray(
        ref_affine, dtype=np.float64
    )
    off = m[:3, :3] - np.diag(np.diag(m[:3, :3]))
    if np.abs(off).max() > 1e-6 * np.abs(np.diag(m[:3, :3])).max():
        raise ValueError("image and reference grids are not axis-aligned")
    shape = img_data.shape[-3:]
    idx, valid = [], []
    for axis, ref in enumerate((zs, ys, xs)):
        i = np.rint(m[axis, axis] * np.asarray(ref) + m[axis, 3]).astype(int)
        idx.append(i)
        valid.append((i >= 0) & (i < shape[axis]))
    out = np.zeros((len(zs), len(ys), len(xs)), dtype=np.float32)
    if not all(v.any() for v in valid):
        return out
    lo = [int(i[v].min()) for i, v in zip(idx, valid)]
    hi = [int(i[v].max()) + 1 for i, v in zip(idx, valid)]
    block = np.asarray(
        img_data[..., lo[0] : hi[0], lo[1] : hi[1], lo[2] : hi[2]], dtype=np.float32
    )
    while block.ndim > 3:
        block = block[0]
    sub = np.ix_(*[np.flatnonzero(v) for v in valid])
    local = np.ix_(*[i[v] - l for i, v, l in zip(idx, valid, lo)])
    out[sub] = block[local]
    return out


def _display_range(stack):
    values = stack[stack > 0]
    if values.size == 0:
        return 0.0, 1.0
    lo, hi = np.percentile(values, [1, 99.8])
    return float(lo), float(max(hi, lo + 1e-6))


def _gray_crop(plane, rng_, quality):
    lo, hi = rng_
    return uri(
        (np.clip((plane - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8),
        quality=quality,
    )


def build(
    out_html,
    out_json,
    label,
    stains,
    channel_niis,
    spim_path,
    dseg_nii,
    label_tsv,
    fieldfrac,
    masks,
    tables,
    seg_level,
    reg_level,
    zarrnii_kwargs=None,
    n_slices=7,
    n_crops=8,
    crop_size=256,
    crop_depth_um=20.0,
    crop_slices=5,
    quality=80,
    facts=None,
    seed=0,
):
    """Write the report.

    stains: [{"stain", "analyses": [{"desc", "objs": [obj, ...]}]}];
    channel_niis: {channel: registration-level NIfTI}; fieldfrac / masks:
    {(stain, desc): path}; tables: {(stain, desc, obj): path}.
    """
    from zarrnii import ZarrNii
    from zarrnii_compat import drop_singleton_time

    def load(path, **kwargs):
        """The (c, z, y, x) image, also if it is stored with a time axis."""
        return drop_singleton_time(ZarrNii.from_file(path, **kwargs))

    zarrnii_kwargs = zarrnii_kwargs or {}
    rng = np.random.default_rng(seed)
    overview = Overview(channel_niis, dseg_nii, n_slices)
    names = _labels(label_tsv)
    channels = list(channel_niis)

    data = {
        "label": label,
        "facts": facts or {},
        "channels": channels,
        "volumeEdges": VOLUME_LOG10_EDGES.tolist(),
        "objectMetrics": [list(m) for m in OBJECT_METRICS],
        "maskMetrics": [list(m) for m in MASK_METRICS],
        "overview": {
            "planes": [
                {k: p[k] for k in ("name", "size", "aspect", "positions")}
                for p in overview.planes
            ],
            "channels": {c: overview.gray(c, quality) for c in channels},
            "atlas": overview.atlas(),
            "overlays": {},
            "markers": {},
        },
        "stains": [],
    }
    summary = {"label": label, "analyses": []}

    # full-resolution images, opened lazily
    spim = {
        c: load(spim_path, level=seg_level, channel_labels=[c], **zarrnii_kwargs)
        for c in channels
    }
    seg_affine = np.asarray(spim[channels[0]].get_affine_matrix(), dtype=np.float64)
    seg_shape = spim[channels[0]].data.shape[1:]
    seg_sp = spacing(seg_affine)
    reg_img = {
        c: load(spim_path, level=reg_level, channel_labels=[c], **zarrnii_kwargs)
        for c in channels
    }
    reg_affine = np.asarray(reg_img[channels[0]].get_affine_matrix(), dtype=np.float64)

    for stain_plan in stains:
        stain = stain_plan["stain"]
        stain_entry = {"name": stain, "analyses": [], "crops": []}
        objects = {}  # (desc, obj) -> (df, extras, seeds, radius_mm)
        mask_imgs = {}
        for a_i, analysis in enumerate(stain_plan["analyses"]):
            desc = analysis["desc"]
            ff, _ = _canonical(fieldfrac[(stain, desc)])
            # mask volume from the field fraction (% of each voxel) everywhere
            mask_mm3 = float(np.nansum(ff) / 100.0 * overview.voxel_mm3)
            ff_pct = (
                mask_mm3 / overview.tissue_mm3 * 100 if overview.tissue_mm3 else 0.0
            )
            key_ff = f"ff:{stain}:{desc}"
            ff_scale = float(np.percentile(ff[overview.tissue], 99.5)) or 1.0
            data["overview"]["overlays"][key_ff] = {
                "label": "Field fraction",
                "legend": [0, ff_scale],
                "unit": "%",
                "cmap": "inferno",
                "slices": overview.heat(ff, ff_scale, "inferno"),
            }
            mask_imgs[desc] = load(masks[(stain, desc)], level=0)
            a_entry = {
                "desc": desc,
                "color": MASK_COLORS[a_i % len(MASK_COLORS)],
                "fieldfrac_pct": ff_pct,
                "objs": [],
            }
            for o_i, obj in enumerate(analysis["objs"]):
                _log(f"{stain} {desc} {obj}: reading objects")
                df, extras, seeds = _read_table(tables[(stain, desc, obj)], obj)
                _log(f"{len(df)} objects")
                pos = df[["pos_x", "pos_y", "pos_z"]].to_numpy()
                vol = df["volume"].to_numpy(dtype=np.float64)
                radius = equivalent_radius(vol)
                objects[(desc, obj)] = (df, extras, seeds, radius)
                metrics = object_metrics(
                    vol, df["nvoxels"].to_numpy(), overview.tissue_mm3, mask_mm3
                )
                key = f"{stain}:{desc}:{obj}"
                count, summed = bin_objects(pos, vol, overview.affine, overview.shape)
                density = count / overview.voxel_mm3
                dens_scale = (
                    float(np.percentile(density[count > 0], 99.5))
                    if (count > 0).any()
                    else 1.0
                )
                data["overview"]["overlays"][f"dens:{key}"] = {
                    "label": "Object density",
                    "legend": [0, dens_scale],
                    "unit": "/mm³",
                    "cmap": "viridis",
                    "slices": overview.heat(density, dens_scale, "viridis"),
                }
                mean_um3 = np.where(
                    count >= 3, summed / np.maximum(count, 1) * UM_PER_MM**3, 0
                )
                if (mean_um3 > 0).any():
                    lo, hi = np.percentile(np.log10(mean_um3[mean_um3 > 0]), [1, 99])
                    hi = max(hi, lo + 0.1)
                else:
                    lo, hi = 0.0, 1.0
                data["overview"]["overlays"][f"size:{key}"] = {
                    "label": "Mean object volume",
                    "legend": [10**lo, 10**hi],
                    "unit": "µm³",
                    "log": True,
                    "cmap": "plasma",
                    "slices": overview.heat(mean_um3, (lo, hi), "plasma", log=True),
                }
                data["overview"]["markers"][key] = overview.markers(
                    pos, radius, vol * UM_PER_MM**3, seed=seed
                )
                hist_extra = {}
                for col in extras:
                    h = value_histogram(df[col].to_numpy())
                    if h:
                        hist_extra[col[len(obj) + 1 :]] = h
                o_entry = {
                    "obj": obj,
                    "key": key,
                    "color": OBJ_COLORS.get(obj, EXTRA_COLORS[o_i % len(EXTRA_COLORS)]),
                    "metrics": metrics,
                    "volumeHist": volume_histogram(vol),
                    "extraHists": hist_extra,
                    "extras": [c[len(obj) + 1 :] for c in extras],
                    "hasSeeds": bool(seeds),
                }
                a_entry["objs"].append(o_entry)
                summary["analyses"].append(
                    {
                        "stain": stain,
                        "desc": desc,
                        "obj": obj,
                        "fieldfrac_pct": ff_pct,
                        "metrics": metrics,
                        "volumeHist": o_entry["volumeHist"],
                    }
                )
            if not analysis["objs"]:
                summary["analyses"].append(
                    {"stain": stain, "desc": desc, "obj": None, "fieldfrac_pct": ff_pct}
                )
            stain_entry["analyses"].append(a_entry)

        # crops: placed from the primary objects of the stain
        primary = next(iter(objects.values()), None)
        if primary is not None and n_crops > 0:
            df = primary[0]
            pos = df[["pos_x", "pos_y", "pos_z"]].to_numpy()
            half = crop_size // 2
            min_sep = float(crop_size * seg_sp.max())
            # in-plane axes are the last two index axes (rows, columns)
            step = max(
                1,
                int(
                    round(
                        crop_depth_um / UM_PER_MM / max(crop_slices - 1, 1) / seg_sp[0]
                    )
                ),
            )
            centres = choose_crop_centres(
                pos, df["volume"].to_numpy(), n_crops, min_sep, seed=seed
            )
            for c_i, (obj_i, reason) in enumerate(centres):
                _log(f"{stain} crop {c_i + 1}/{len(centres)} ({reason})")
                centre = np.rint(to_index(seg_affine, pos[obj_i])[0]).astype(int)
                zs = centre[0] + step * (np.arange(crop_slices) - crop_slices // 2)
                zs = np.clip(zs, 0, seg_shape[0] - 1)
                y0 = int(np.clip(centre[1] - half, 0, max(seg_shape[1] - crop_size, 0)))
                x0 = int(np.clip(centre[2] - half, 0, max(seg_shape[2] - crop_size, 0)))
                y1 = min(y0 + crop_size, seg_shape[1])
                x1 = min(x0 + crop_size, seg_shape[2])
                z_lo, z_hi = int(zs.min()), int(zs.max()) + 1
                crop = {
                    "reason": reason,
                    "region": _region(
                        overview.dseg, overview.affine, names, pos[obj_i : obj_i + 1]
                    ),
                    "pos": np.round(pos[obj_i], 3).tolist(),
                    "size": [x1 - x0, y1 - y0],
                    "px_um": [
                        float(seg_sp[2] * UM_PER_MM),
                        float(seg_sp[1] * UM_PER_MM),
                    ],
                    "dz_um": float(seg_sp[0] * UM_PER_MM),
                    "z": [int(z) for z in zs],
                    "channels": {},
                    "masks": {},
                    "objects": {},
                }
                ys, xs = np.arange(y0, y1), np.arange(x0, x1)
                for c in channels:
                    stack = np.asarray(
                        spim[c].data[0, z_lo:z_hi, y0:y1, x0:x1].compute(),
                        dtype=np.float32,
                    )
                    rng_ = _display_range(stack)
                    crop["channels"][c] = [
                        _gray_crop(stack[z - z_lo], rng_, quality) for z in zs
                    ] + [_gray_crop(stack.max(axis=0), rng_, quality)]
                for a_entry in stain_entry["analyses"]:
                    desc = a_entry["desc"]
                    mimg = mask_imgs[desc]
                    mstack = (
                        sample_block(
                            mimg.data,
                            mimg.get_affine_matrix(),
                            seg_affine,
                            np.arange(z_lo, z_hi),
                            ys,
                            xs,
                        )
                        > 0
                    )
                    crop["masks"][desc] = [
                        _mask_outline_uri(mstack[z - z_lo], a_entry["color"])
                        for z in zs
                    ] + [_mask_outline_uri(mstack.any(axis=0), a_entry["color"])]
                box_min = (z_lo, y0, x0)
                box_max = (z_hi, y1, x1)
                for (desc, obj), (odf, extras, seeds, radius) in objects.items():
                    opos = odf[["pos_x", "pos_y", "pos_z"]].to_numpy()
                    keep, idx = crop_objects(opos, radius, seg_affine, box_min, box_max)
                    rows = np.column_stack(
                        [
                            idx[:, 2] - x0 + 0.5,
                            idx[:, 1] - y0 + 0.5,
                            idx[:, 0],
                            radius[keep] * UM_PER_MM,
                            odf["volume"].to_numpy()[keep] * UM_PER_MM**3,
                            odf["nvoxels"].to_numpy()[keep],
                        ]
                        + [odf[c].to_numpy()[keep] for c in extras]
                    )
                    entry = {"rows": np.round(rows, 3).tolist()}
                    if seeds:
                        sidx = to_index(seg_affine, odf[seeds].to_numpy()[keep])
                        entry["seeds"] = np.round(
                            np.column_stack(
                                [
                                    sidx[:, 2] - x0 + 0.5,
                                    sidx[:, 1] - y0 + 0.5,
                                    sidx[:, 0],
                                ]
                            ),
                            2,
                        ).tolist()
                    crop["objects"][f"{stain}:{desc}:{obj}"] = entry
                # where the crop is: its slice at the registration level
                ridx = np.rint(to_index(reg_affine, pos[obj_i : obj_i + 1])[0]).astype(
                    int
                )
                reg = reg_img[stain if stain in reg_img else channels[0]]
                rz = int(np.clip(ridx[0], 0, reg.data.shape[1] - 1))
                rslice = np.asarray(reg.data[0, rz].compute(), dtype=np.float32)
                scale = spacing(seg_affine)[1:] / spacing(reg_affine)[1:]
                crop["locator"] = {
                    "uri": uri(
                        gray_u8(rslice, display_window(rslice, rslice > 0)),
                        quality=quality,
                    ),
                    "size": [int(rslice.shape[1]), int(rslice.shape[0])],
                    "box": [
                        float(x0 * scale[1]),
                        float(y0 * scale[0]),
                        float((x1 - x0) * scale[1]),
                        float((y1 - y0) * scale[0]),
                    ],
                }
                stain_entry["crops"].append(crop)
        data["stains"].append(stain_entry)

    with open(out_json, "w") as f:
        json.dump(summary, f)
    write_html(out_html, data)


def write_html(path, data):
    css = open(os.path.join(ASSETS, "groupqc_report.css")).read()
    css += open(os.path.join(ASSETS, "segqc_report.css")).read()
    js = open(os.path.join(ASSETS, "segqc_report.js")).read()
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    facts = "".join(
        f"<span>{html.escape(str(k))} <b>{html.escape(str(v))}</b></span>"
        for k, v in data["facts"].items()
    )
    title = html.escape(data["label"])
    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title} segmentation QC</title>
<style>{css}</style>
</head>
<body>
<header class="topbar"><div class="wrap">
<div class="brand"><p class="eyebrow">Segmentation QC</p><h1>{title}</h1></div>
<div class="seg" id="stains" role="group" aria-label="Stain"></div>
<div class="seg" id="analyses" role="group" aria-label="Mask method"></div>
</div>
<div class="wrap"><p class="facts">{facts}</p></div>
</header>
<main class="wrap" id="app"></main>
<div id="tip" class="tip" hidden></div>
<script type="application/json" id="segqc-data">{payload}</script>
<script>{js}</script>
</body>
</html>
"""
    with open(path, "w") as f:
        f.write(page)


if "snakemake" in globals():
    p = snakemake.params
    inp = snakemake.input
    pairs = [(a["stain"], a["desc"]) for a in p.analyses]
    triples = [(a["stain"], a["desc"], o) for a in p.analyses for o in a["objs"]]
    stains = []
    for a in p.analyses:
        entry = next((s for s in stains if s["stain"] == a["stain"]), None)
        if entry is None:
            entry = {"stain": a["stain"], "analyses": []}
            stains.append(entry)
        entry["analyses"].append({"desc": a["desc"], "objs": list(a["objs"])})
    build(
        snakemake.output.html,
        snakemake.output.json,
        label=p.label,
        stains=stains,
        channel_niis=dict(zip(p.channels, inp.channels)),
        spim_path=inp.spim,
        dseg_nii=inp.dseg,
        label_tsv=inp.label_tsv,
        fieldfrac=dict(zip(pairs, inp.fieldfrac)),
        masks=dict(zip(pairs, inp.masks)),
        tables=dict(zip(triples, inp.tables)),
        seg_level=p.seg_level,
        reg_level=p.reg_level,
        zarrnii_kwargs=p.zarrnii_kwargs,
        n_slices=p.n_slices,
        n_crops=p.n_crops,
        crop_size=p.crop_size,
        crop_depth_um=p.crop_depth_um,
        crop_slices=p.crop_slices,
        quality=p.quality,
        facts=p.facts,
    )
