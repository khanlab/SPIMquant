"""Threshold the acenuc probability map into a 0/100 mask at the segmentation level.

The nuclei are counted by ``--object_method daepeaks`` (``daepeaks.py``) or from
this mask with the generic object methods; it also gives the mask-based outputs
(field fraction, QC overlays) as for every other seg method.  A voxel is foreground
where ACE's probability is at least ``threshold`` (0.5, ACE's own cut).

The probseg is on the acenuc models' grid; the mask is written at
``segmentation_level``.  A finer target replicates voxels (exact, as for
LANTERN); a coarser one takes the majority of each block of voxels.  The
factors come from the shape ratio per axis, so pyramids that downsample only
x and y are handled.  Values are 0/100, matching the other seg methods, so
that fieldfrac's mean pooling gives a percentage.
"""

import dask
import dask.array as da
import numpy as np
from dask.diagnostics import ProgressBar
from zarrnii import ZarrNii

from binarize_lantern_plaques import upsample_nearest
from zarrnii_compat import drop_singleton_time


def resample_mask(mask, target_shape):
    """`mask` (bool, c/z/y/x) on `target_shape`: replicate along finer axes,
    majority-pool along coarser ones, then trim/pad to the exact shape."""
    factors = []
    for have, want in zip(mask.shape, target_shape):
        factors.append(max(1, int(round(have / want))) if have > want else 1)
    out = mask
    if any(f > 1 for f in factors):
        trim = tuple(slice(0, (n // f) * f) for n, f in zip(out.shape, factors))
        out = da.coarsen(
            np.mean,
            out[trim].astype(np.float32),
            dict(enumerate(factors)),
            trim_excess=True,
        )
        out = out >= 0.5
    return upsample_nearest(out, target_shape)


def main():
    dask.config.set(scheduler="threads", num_workers=snakemake.threads)
    threshold = float(snakemake.params.threshold)

    probseg = ZarrNii.from_file(snakemake.input.probseg, level=0)
    ref = ZarrNii.from_file(
        snakemake.input.spim,
        level=int(snakemake.params.target_level),
        channel_labels=[snakemake.wildcards.stain],
        **snakemake.params.zarrnii_kwargs,
    )
    ref = drop_singleton_time(ref)

    prob = probseg.data
    while prob.ndim > 4 and prob.shape[0] == 1:  # (t, c, z, y, x) -> (c, z, y, x)
        prob = prob[0]
    if prob.ndim != 4:
        raise ValueError(f"expected a (c, z, y, x) probseg, got {probseg.data.shape}")

    # the probseg stores round(100 p) as uint8
    mask = prob[:1] >= np.rint(100.0 * threshold)
    print(
        f"p >= {threshold}: {tuple(prob.shape[1:])} -> {ref.data.shape}", flush=True
    )
    out = resample_mask(mask, ref.data.shape)

    znimg_mask = ref.copy()
    znimg_mask.data = (out * 100).astype(np.uint8)
    with ProgressBar():
        znimg_mask.to_ome_zarr(
            snakemake.output.mask,
            max_layer=5,
            match_scale_factors_from=snakemake.input.spim,
            **snakemake.config["zarrnii_out_kwargs"],
        )


if __name__ == "__main__":
    main()
