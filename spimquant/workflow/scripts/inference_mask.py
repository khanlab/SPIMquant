"""Inference masks: where a stain's deep-learning models run (and its objects are kept).

    kept = brain mask (registration stain)
           AND (included regions grown by inference_region_margin_um, or the whole brain)
           AND NOT excluded regions (exact atlas boundary)

Set per stain with ``--inference_regions`` / ``--inference_exclude_regions``
(``STAIN=REGION[,REGION...]``, or a bare ``REGION[,...]`` for every stain not
named) and the per-stain defaults ``inference_default_exclude_regions``. It
applies to every model run through the tiled-inference engine (lantern,
vesselfm, acenuc, daepeaks); a stain with no regions keeps the plain brain mask.

Regions are given as ``[SEG:]NAME``: a name, abbreviation or label index of the
atlas segmentation ``SEG`` (default ``inference_regions_seg``), e.g.
``Isocortex``, ``mid:CA``, ``coarse:L_CB``, ``mid:37``.  Without a hemisphere
prefix a name means both hemispheres; ``L_`` / ``R_`` selects one.

The mask is written on the brain mask's grid (a low-res NIfTI), which is what
the tiled-inference engine samples to skip tiles and drop objects; the subject-
space atlases (at registration_level) are resampled onto it by their affines.

``coverage`` mode writes, for one atlas segmentation, the fraction of each
region inside the mask (the ``coverage`` column of that stain's region tables).

The functions above ``main`` import neither nibabel nor snakemake.
"""

import csv
import json

import numpy as np


def split_regions(wanted):
    """The requested regions as a flat list: every entry may itself be a
    comma-separated list ("Isocortex,mid:CA"); multi-word names stay whole."""
    out = []
    if wanted is None:
        return out
    for w in wanted if isinstance(wanted, (list, tuple)) else [wanted]:
        out += [part.strip() for part in str(w).split(",") if part.strip()]
    return out


def parse_region(spec, default_seg):
    """(seg, name) of one ``[SEG:]NAME`` entry."""
    seg, sep, name = str(spec).partition(":")
    if sep and seg.strip() and name.strip():
        return seg.strip(), name.strip()
    return default_seg, str(spec).strip()


def effective_regions(include, exclude, default_exclude):
    """(include, exclude) lists after the defaults and the ``none`` keyword.

    ``exclude`` None means the default exclusions (``default_exclude``), minus
    any of them that ``include`` names explicitly (asking for a region wins
    over a default exclusion; an exclusion given explicitly always wins).
    ``none`` (alone) clears either list.
    """
    inc = split_regions(include)
    if [s.lower() for s in inc] == ["none"]:
        inc = []
    if exclude is None:
        named = {s.lower() for s in inc}
        exc = [s for s in split_regions(default_exclude) if s.lower() not in named]
    else:
        exc = split_regions(exclude)
        if [s.lower() for s in exc] == ["none"]:
            exc = []
    return inc, exc


def parse_stain_regions(values):
    """({stain: [regions]}, [regions for every stain not named]) of the values
    of --inference_regions / --inference_exclude_regions (``STAIN=REGIONS`` or a
    bare ``REGIONS``; repeated stains add up)."""
    by_stain, bare = {}, []
    if values is None:
        return by_stain, bare
    for v in values if isinstance(values, (list, tuple)) else [values]:
        stain, sep, rest = str(v).partition("=")
        if sep:
            by_stain.setdefault(stain.strip(), []).extend(split_regions(rest))
        else:
            bare.extend(split_regions(v))
    return by_stain, bare


def _for_stain(by_stain, stain):
    """The entry of `stain` (exact name, else ignoring case), or None."""
    if stain in by_stain:
        return by_stain[stain]
    low = {k.lower(): v for k, v in by_stain.items()}
    return low.get(str(stain).lower())


def stain_regions(stain, include, exclude, default_exclude):
    """(include, exclude) for one stain, after its defaults and ``none``.

    `include` / `exclude` are the raw option values (see parse_stain_regions);
    `default_exclude` maps stains to their default exclusions.  A stain's own
    ``STAIN=`` entry wins over a bare one; with neither, exclusions are the
    stain's defaults (see effective_regions).
    """
    inc_by, inc_bare = parse_stain_regions(include)
    exc_by, exc_bare = parse_stain_regions(exclude)
    inc = _for_stain(inc_by, stain)
    if inc is None:
        inc = inc_bare
    exc = _for_stain(exc_by, stain)
    if exc is None:
        exc = exc_bare or None
    return effective_regions(inc, exc, _for_stain(default_exclude or {}, stain) or [])


def segs_needed(include, exclude, default_seg):
    """Atlas segmentations that the regions refer to, in order of first use."""
    out = []
    for spec in list(include) + list(exclude):
        seg, _ = parse_region(spec, default_seg)
        if seg not in out:
            out.append(seg)
    return out


def _bare(name):
    n = name.strip()
    for pre in ("L_", "R_", "Left ", "Right ", "left_", "right_"):
        if n.startswith(pre):
            n = n[len(pre) :]
            break
    return n.lower()


def read_labels(tsv_path):
    """{index: (name, abbreviation)} of a dseg .tsv (index, name[, abbreviation])."""
    with open(tsv_path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return {int(r["index"]): (r["name"], r.get("abbreviation") or "") for r in rows}


def resolve_names(by_index, names, seg="atlas"):
    """Label indices of `names` in one atlas (see the module docstring)."""
    labels, missing = set(), []
    for w in names:
        if w.lstrip("-").isdigit():
            if int(w) not in by_index:
                missing.append(w)
            labels.add(int(w))
            continue
        q = w.lower()
        if _bare(w) != q:  # hemisphere-specific: that hemisphere only
            hit = {
                i
                for i, (n, ab) in by_index.items()
                if q in (n.strip().lower(), ab.strip().lower())
            }
        else:  # every hemisphere
            hit = {
                i
                for i, (n, ab) in by_index.items()
                if q in (_bare(n), _bare(ab) if ab else None)
            }
        if not hit:
            missing.append(w)
        labels |= hit
    if missing:
        known = sorted(
            {_bare(n) for n, _ in by_index.values()}
            | {_bare(a) for _, a in by_index.values() if a}
        )
        raise ValueError(
            f"inference regions {missing} not found in the {seg} atlas; its names and "
            f"abbreviations include {known[:60]}"
        )
    return sorted(labels)


def resolve_regions(specs, default_seg, labels_by_seg):
    """{seg: [label indices]} for a list of ``[SEG:]NAME`` specs.

    `labels_by_seg` maps each segmentation to its {index: (name, abbreviation)}.
    """
    names = {}
    for spec in specs:
        seg, name = parse_region(spec, default_seg)
        if seg not in labels_by_seg:
            raise ValueError(
                f"inference region {spec!r}: atlas segmentation {seg!r} is not available "
                f"(have {sorted(labels_by_seg)})"
            )
        names.setdefault(seg, []).append(name)
    return {
        seg: resolve_names(labels_by_seg[seg], ns, seg) for seg, ns in names.items()
    }


def sample_labels(dseg_arr, dseg_affine, target_shape, target_affine):
    """Nearest-neighbour labels of an atlas on another grid, via the affines."""
    m = np.linalg.inv(dseg_affine) @ target_affine
    idx = np.indices(target_shape, dtype=np.float32).reshape(3, -1)
    src = m[:3, :3] @ idx + m[:3, 3:4]
    src = np.rint(src).astype(np.int64)
    ok = np.all((src >= 0) & (src < np.array(dseg_arr.shape)[:, None]), axis=0)
    out = np.zeros(idx.shape[1], dtype=dseg_arr.dtype)
    out[ok] = dseg_arr[src[0, ok], src[1, ok], src[2, ok]]
    return out.reshape(target_shape)


def grow(mask, margin_um, zooms_um):
    """`mask` dilated by `margin_um` (an ellipsoid on an anisotropic grid)."""
    from scipy import ndimage

    if margin_um <= 0 or not mask.any():
        return mask
    r = [int(np.ceil(margin_um / z)) for z in zooms_um]
    g = np.indices([2 * a + 1 for a in r]).astype(np.float32)
    ball = sum(((g[i] - r[i]) * zooms_um[i]) ** 2 for i in range(3)) <= margin_um**2
    return ndimage.binary_dilation(mask, structure=ball)


def build_mask(
    brain, zooms_um, include_by_seg, exclude_by_seg, atlas_on_grid, margin_um
):
    """The analysis mask (bool, the brain mask's grid).

    `atlas_on_grid(seg)` returns that segmentation's labels on the brain grid.
    """
    kept = np.asarray(brain, bool).copy()
    if include_by_seg:
        inc = np.zeros_like(kept)
        for seg, labels in include_by_seg.items():
            inc |= np.isin(atlas_on_grid(seg), labels)
        kept &= grow(inc, margin_um, zooms_um)
    for seg, labels in exclude_by_seg.items():
        kept &= ~np.isin(atlas_on_grid(seg), labels)
    return kept


def coverage_table(dseg_on_mask, mask, by_index):
    """Rows (index, name, coverage): fraction of each region inside the mask."""
    labels = dseg_on_mask.ravel()
    inside = np.asarray(mask, bool).ravel()
    n = int(max(by_index) if by_index else 0) + 1
    labels = np.where(labels < n, labels, 0).astype(np.int64)
    total = np.bincount(labels, minlength=n)
    kept = np.bincount(labels[inside], minlength=n)
    rows = []
    for i, (name, _) in sorted(by_index.items()):
        cov = float(kept[i] / total[i]) if total[i] else float("nan")
        rows.append((i, name, cov))
    return rows


# ----------------------------------------------------------------- workflow


def _zooms_um(img):
    return [1000.0 * float(z) for z in img.header.get_zooms()[:3]]


def main_mask():
    import nibabel as nib

    p = snakemake.params
    brain_img = nib.load(snakemake.input.brain)
    brain = np.asarray(brain_img.dataobj) > 0
    while brain.ndim > 3:
        brain = brain[..., 0]
    segs = list(p.segs)
    dsegs = dict(zip(segs, snakemake.input.dsegs))
    tsvs = dict(zip(segs, snakemake.input.tsvs))
    labels_by_seg = {s: read_labels(tsvs[s]) for s in segs}
    inc = resolve_regions(p.include, p.default_seg, labels_by_seg)
    exc = resolve_regions(p.exclude, p.default_seg, labels_by_seg)

    cache = {}

    def atlas_on_grid(seg):
        if seg not in cache:
            img = nib.load(dsegs[seg])
            arr = np.asarray(img.dataobj).astype(np.int64)
            while arr.ndim > 3:
                arr = arr[..., 0]
            cache[seg] = sample_labels(arr, img.affine, brain.shape, brain_img.affine)
        return cache[seg]

    zooms = _zooms_um(brain_img)
    kept = build_mask(brain, zooms, inc, exc, atlas_on_grid, float(p.margin_um))
    nib.Nifti1Image(
        kept.astype(np.uint8), brain_img.affine, brain_img.header
    ).to_filename(snakemake.output.mask)
    report = {
        "include": list(p.include),
        "exclude": list(p.exclude),
        "include_labels": {s: v for s, v in inc.items()},
        "exclude_labels": {s: v for s, v in exc.items()},
        "include_margin_um": float(p.margin_um),
        "brain_voxels": int(brain.sum()),
        "kept_voxels": int(kept.sum()),
        "kept_fraction_of_brain": float(kept.sum() / max(1, brain.sum())),
    }
    with open(snakemake.output.json, "w") as f:
        json.dump(report, f, indent=1)
    print(json.dumps(report), flush=True)


def main_coverage():
    import nibabel as nib

    mask_img = nib.load(snakemake.input.mask)
    mask = np.asarray(mask_img.dataobj) > 0
    dseg_img = nib.load(snakemake.input.dseg)
    dseg = np.asarray(dseg_img.dataobj).astype(np.int64)
    while dseg.ndim > 3:
        dseg = dseg[..., 0]
    # every atlas voxel, looked up in the (coarser) mask
    mask_on_dseg = (
        sample_labels(
            mask.astype(np.int64), mask_img.affine, dseg.shape, dseg_img.affine
        )
        > 0
    )
    rows = coverage_table(dseg, mask_on_dseg, read_labels(snakemake.input.label_tsv))
    # csv quotes names that hold the delimiter, as some atlas names do
    with open(snakemake.output.tsv, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["index", "name", "coverage"])
        for i, name, cov in rows:
            w.writerow([i, name, f"{cov:.4f}"])


if __name__ == "__main__":
    if getattr(snakemake.params, "mode", "mask") == "coverage":
        main_coverage()
    else:
        main_mask()
