"""Helpers for the segmentation QC reports (segqc_subject.py, segqc_group.py).

Free of Snakemake and zarrnii, so they can be unit tested.

Objects come from the per-stain object tables (object_table.py): centroids
``pos_x/y/z`` in subject physical space (mm) and ``volume`` (mm^3). Each
object is drawn as a sphere of the same volume (its equivalent radius), so on
a slice at distance dz from the centroid it is a circle of radius
sqrt(r^2 - dz^2), and it is not drawn where dz > r.
"""

import numpy as np

UM_PER_MM = 1000.0

# log10 of the object volume in um^3: shared bins, so the histograms of
# different subjects and methods can be drawn on one axis
VOLUME_LOG10_EDGES = np.round(np.arange(-1.0, 7.0001, 0.1), 3)

# key, label, unit, what a problem looks like, help
OBJECT_METRICS = [
    ("n_objects", "Objects", "", "both", "Number of objects in the table."),
    (
        "density_mm3",
        "Density",
        "/mm³",
        "both",
        "Objects per mm³ of tissue (the atlas labels in subject space).",
    ),
    (
        "volume_median_um3",
        "Median volume",
        "µm³",
        "both",
        "Median object volume.",
    ),
    (
        "volume_p95_um3",
        "Volume p95",
        "µm³",
        "high",
        "95th percentile of the object volume.",
    ),
    (
        "diameter_median_um",
        "Median diameter",
        "µm",
        "both",
        "Diameter of the sphere with the median object volume.",
    ),
    (
        "tiny_frac",
        "Tiny objects",
        "%",
        "high",
        "Objects of one or two voxels: high when the mask is noisy or objects "
        "are split into fragments.",
    ),
    (
        "top1_volume_share",
        "Volume in largest 1%",
        "%",
        "high",
        "Share of the total object volume in the largest 1% of objects: high "
        "when touching objects are fused into a few large ones.",
    ),
    (
        "object_to_mask",
        "Object / mask volume",
        "",
        "both",
        "Total object volume over the mask volume (from the field fraction): "
        "about 1 for components and watershed, lower when small objects are "
        "filtered out; daepeaks objects are not made from this mask.",
    ),
]
MASK_METRICS = [
    (
        "fieldfrac_pct",
        "Field fraction",
        "%",
        "both",
        "Mask volume over tissue volume.",
    ),
]


def equivalent_radius(volume):
    """Radius of the sphere of the given volume (same length unit, cubed)."""
    return np.cbrt(3.0 * np.asarray(volume, dtype=np.float64) / (4.0 * np.pi))


def spacing(affine):
    """Voxel size along each index axis of a voxel-to-physical affine."""
    return np.linalg.norm(np.asarray(affine)[:3, :3], axis=0)


def to_index(affine, pos):
    """Fractional voxel indices (n x 3) of physical positions (n x 3)."""
    pos = np.atleast_2d(np.asarray(pos, dtype=np.float64))
    inv = np.linalg.inv(np.asarray(affine, dtype=np.float64))
    return pos @ inv[:3, :3].T + inv[:3, 3]


def to_physical(affine, index):
    index = np.atleast_2d(np.asarray(index, dtype=np.float64))
    affine = np.asarray(affine, dtype=np.float64)
    return index @ affine[:3, :3].T + affine[:3, 3]


def choose_crop_centres(pos, volume, n_crops, min_sep, seed=0, n_largest=None):
    """Where to put the full-resolution crops of a stain.

    Returns a list of (index into pos, reason). Crops go at the largest
    objects (where fused objects show), in the densest places (cells of
    min_sep on a side with the most objects, where splitting and merging are
    hardest) and at random objects (what most objects look like), at least
    min_sep (mm) apart.
    """
    pos = np.asarray(pos, dtype=np.float64)
    volume = np.asarray(volume, dtype=np.float64)
    n = len(pos)
    if n == 0 or n_crops <= 0:
        return []
    rng = np.random.default_rng(seed)
    if n_largest is None:
        n_largest = max(1, n_crops // 4)
    n_dense = max(1, (n_crops - n_largest) // 2)
    chosen = []

    def far_enough(i):
        return all(np.abs(pos[i] - pos[j]).max() >= min_sep for j, _ in chosen)

    def take(candidates, reason, limit):
        added = 0
        for i in candidates:
            if added >= limit or len(chosen) >= n_crops:
                break
            if far_enough(i):
                chosen.append((int(i), reason))
                added += 1

    take(
        np.argsort(-volume, kind="stable")[: max(50, 20 * n_largest)],
        "largest",
        n_largest,
    )

    cells = np.floor((pos - pos.min(axis=0)) / max(min_sep, 1e-9)).astype(np.int64)
    _, cell_of, counts = np.unique(
        cells, axis=0, return_inverse=True, return_counts=True
    )
    cell_of = cell_of.ravel()
    dense_cells = np.argsort(-counts, kind="stable")[: max(50, 20 * n_dense)]
    dense = []
    for cell in dense_cells:
        members = np.flatnonzero(cell_of == cell)
        # the object nearest the middle of the cell's objects
        mid = pos[members].mean(axis=0)
        dense.append(members[np.argmin(((pos[members] - mid) ** 2).sum(axis=1))])
    take(dense, "dense", n_dense)

    take(rng.permutation(n)[: max(200, 50 * n_crops)], "random", n_crops)
    return chosen


def crop_objects(pos, radius, affine, box_min, box_max, extra=None):
    """Objects that reach into a crop, in the crop's voxel coordinates.

    pos: centroids (n x 3, mm); radius: equivalent radii (mm); affine: the
    crop's voxel-to-physical affine (index axes i, j, k); box_min/box_max:
    the crop's voxel bounds (i, j, k; max exclusive). Returns the indices of
    the objects and their (i, j, k) coordinates: an object is kept when its
    sphere reaches into the box.
    """
    idx = to_index(affine, pos)
    sp = spacing(affine)
    reach = np.asarray(radius)[:, None] / sp[None, :]
    lo = np.asarray(box_min, dtype=np.float64) - 0.5
    hi = np.asarray(box_max, dtype=np.float64) - 0.5
    keep = np.all((idx + reach >= lo) & (idx - reach <= hi), axis=1)
    return np.flatnonzero(keep), idx[keep]


def section_radius(radius, dz):
    """Radius of a sphere's cross-section at distance dz from its centre (0 if none)."""
    radius = np.asarray(radius, dtype=np.float64)
    dz = np.asarray(dz, dtype=np.float64)
    return np.sqrt(np.clip(radius**2 - dz**2, 0, None))


def volume_histogram(volume_mm3):
    """Counts of log10(volume in um^3) in VOLUME_LOG10_EDGES (clipped to the ends)."""
    v = np.asarray(volume_mm3, dtype=np.float64) * UM_PER_MM**3
    v = v[np.isfinite(v) & (v > 0)]
    logs = np.clip(np.log10(v), VOLUME_LOG10_EDGES[0], VOLUME_LOG10_EDGES[-1] - 1e-9)
    counts, _ = np.histogram(logs, bins=VOLUME_LOG10_EDGES)
    return counts.astype(int).tolist()


def value_histogram(values, bins=40):
    """Histogram of a method's own column, between its 0.5th and 99.5th percentiles."""
    values = np.asarray(values, dtype=np.float64)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return None
    lo, hi = np.percentile(values, [0.5, 99.5])
    if hi <= lo:
        hi = lo + 1.0
    counts, edges = np.histogram(np.clip(values, lo, hi), bins=bins, range=(lo, hi))
    return {"edges": edges.tolist(), "counts": counts.astype(int).tolist()}


def object_metrics(volume_mm3, nvoxels, tissue_mm3, mask_mm3):
    """The OBJECT_METRICS of one object table."""
    volume = np.asarray(volume_mm3, dtype=np.float64)
    nvoxels = np.asarray(nvoxels, dtype=np.float64)
    n = int(volume.size)
    out = {"n_objects": n}
    out["density_mm3"] = n / tissue_mm3 if tissue_mm3 else None
    if n == 0:
        out.update(
            volume_median_um3=None,
            volume_p95_um3=None,
            diameter_median_um=None,
            tiny_frac=None,
            top1_volume_share=None,
            object_to_mask=None,
        )
        return out
    um3 = volume * UM_PER_MM**3
    med = float(np.median(um3))
    out["volume_median_um3"] = med
    out["volume_p95_um3"] = float(np.percentile(um3, 95))
    out["diameter_median_um"] = float(2 * equivalent_radius(med))
    out["tiny_frac"] = float((nvoxels <= 2).mean() * 100)
    total = volume.sum()
    n_top = max(1, int(np.ceil(n * 0.01)))
    top = np.partition(volume, n - n_top)[n - n_top :].sum()
    out["top1_volume_share"] = float(top / total * 100) if total > 0 else None
    out["object_to_mask"] = float(total / mask_mm3) if mask_mm3 else None
    return out


def bin_objects(pos, volume, affine, shape):
    """Object count and summed volume per voxel of a grid (e.g. registration level)."""
    idx = np.rint(to_index(affine, pos)).astype(np.int64)
    inside = np.all((idx >= 0) & (idx < np.asarray(shape)), axis=1)
    flat = np.ravel_multi_index(idx[inside].T, shape)
    size = int(np.prod(shape))
    count = np.bincount(flat, minlength=size).reshape(shape)
    summed = np.bincount(
        flat, weights=np.asarray(volume, dtype=np.float64)[inside], minlength=size
    ).reshape(shape)
    return count, summed


def robust_z(values, min_relative_spread=0.01):
    """Robust z-scores (median and MAD) of values with None for missing."""
    arr = np.array([np.nan if v is None else v for v in values], dtype=np.float64)
    ok = np.isfinite(arr)
    out = [None] * len(arr)
    if ok.sum() < 3:
        return out
    med = np.median(arr[ok])
    mad = 1.4826 * np.median(np.abs(arr[ok] - med))
    spread = max(mad, abs(med) * min_relative_spread, 1e-12)
    for i in np.flatnonzero(ok):
        out[i] = float((arr[i] - med) / spread)
    return out
