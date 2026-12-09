"""Counts of points per voxel of a reference image.

Same result as zarrnii.density_from_points(points, ref, in_physical_space=True),
but computed with one np.bincount instead of dask.array.histogramdd. The dask
version makes a full float64 histogram of the reference grid for every 10,000
points (616 MB each for the 25 um ABAv3 template) and holds as many of them as
there are threads, so its memory grew with points x grid x threads and a few
million objects ran it out of memory. Here the peak is one int64 grid plus
about 60 bytes per point.
"""

import dask.array as da
import numpy as np
from zarrnii import ZarrNii


def counts_from_points(points, ref):
    """ZarrNii (c=1, float32) of the number of points (N x 3, physical x, y, z)
    in each voxel of the ZarrNii `ref`. Points outside the grid are dropped."""
    points = np.asarray(points, dtype=np.float64)
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError(f"points must have shape (N, 3), got {points.shape}")

    axes_order = ref.axes_order
    if axes_order not in ("ZYX", "XYZ"):
        raise ValueError(f"unsupported axes_order {axes_order}")
    shape_by_dim = dict(zip(ref.dims, ref.data.shape))
    shape = tuple(int(shape_by_dim[d.lower()]) for d in axes_order)

    # physical (x, y, z) -> voxel coordinates in axes_order
    vox = ref.get_affine_transform().invert().apply_transform(points.T)
    del points

    # bins are [i, i+1), the last one closed, as in np.histogramdd
    keep = np.ones(vox.shape[1], dtype=bool)
    idx = np.empty(vox.shape, dtype=np.int64)
    for d, n in enumerate(shape):
        v = vox[d]
        keep &= (v >= 0) & (v <= n)
        np.floor(v, out=v)
        np.clip(v, 0, n - 1, out=v)
        idx[d] = v
    del vox
    flat = np.ravel_multi_index(tuple(idx[:, keep]), shape)
    del idx, keep
    counts = np.bincount(flat, minlength=int(np.prod(shape)))
    counts = counts.astype(np.float32).reshape(shape)

    spacing = tuple(ref.scale.get(d.lower(), 1.0) for d in axes_order)
    origin = tuple(ref.translation.get(d.lower(), 0.0) for d in axes_order)
    return ZarrNii.from_darr(
        darr=da.from_array(counts[np.newaxis], chunks=-1),
        axes_order=axes_order,
        orientation=ref.xyz_orientation,
        spacing=spacing,
        origin=origin,
        name="density_map",
    )
