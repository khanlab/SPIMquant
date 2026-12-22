"""trailmap: axon probability with TRAILMAP's 3D U-Net.

``--seg_method <STAIN>=trailmap``.  TRAILMAP (Friedmann et al., PNAS 2020,
doi:10.1073/pnas.1918465117; github.com/albert597/TRAILMAP, MIT) segments
axons in cleared whole mouse brains.  Its axon network (the 2021 weights,
``models.trailmap``) runs here in PyTorch (``trailmap_arch.py``) through the
shared tiled-inference engine.  The output is the probability as uint8
(0-100); the mask is made from it by ``binarize_acenuc.py``.  Axons are not
countable objects, so the readout is the field fraction.

Inference contract (from TRAILMAP's inference/segment_brain.py and the paper):

- the grid: trained at 4.0625 x 4.0625 x 3 um with no resampling.
  The nearest grid is reached from the pyramid by integer block averaging
  (``acenuc.grid_plan``, within ``trailmap_voxel_tol`` per axis), e.g. 3.25 x
  3.25 x 2.75 um for 4x lightsheet data at a 2.75 um z step;
- raw uint16 intensities divided by 65535, no other normalisation.  The
  network has batch norm, not instance norm, so its output depends on the
  intensity gain (training used random scaling and offsets, which only
  partly removes that);
- 64^3 tiles at stride 36, of which only the central 36^3 is predicted: the
  adapter returns 0 in the 14-voxel margin and the engine's ``max`` merge
  fills it from the neighbouring tiles.  In dense or bright tissue the
  network can suppress a whole tile (the original Keras model does the same),
  which leaves 36-voxel square holes in the probability;
- float32 with PyTorch's default TF32 convolutions: within 0.004 of the
  original Keras model's probability (6e-5 with TF32 off, at 2.4 x the time),
  below the 0.01 step of the stored uint8;
- TRAILMAP pads the volume so that its faces are predicted too; the engine
  does not, so up to the outermost 14 voxels of the volume are 0.

The functions above ``main`` import neither zarrnii nor snakemake.
"""

import numpy as np
import torch

from tiled_inference import ModelAdapter
from trailmap_arch import MARGIN, load_trailmap

TILE = 64
STRIDE = TILE - 2 * MARGIN  # 36: the predicted centres tile the volume
INTENSITY_SCALE = 65535.0
#: the voxel size TRAILMAP was trained at, x y z in um (the paper's methods)
TRAINED_VOXEL_UM = (4.0625, 4.0625, 3.0)


def centre_only(pred, tile, margin=MARGIN):
    """(B, c, c, c) centre predictions -> (B, tile, tile, tile), 0 around."""
    out = pred.new_zeros((pred.shape[0],) + (tile,) * 3)
    inner = slice(margin, tile - margin)
    out[:, inner, inner, inner] = pred
    return out


def voxel_mismatch(voxel_zyx_um, trained_xyz_um=TRAINED_VOXEL_UM, tol=0.35):
    """A warning if the voxel size is more than `tol` off TRAILMAP's training
    data along any axis, else None."""
    trained = trained_xyz_um[::-1]
    off = max(abs(v - t) / t for v, t in zip(voxel_zyx_um, trained))
    if off > tol:
        return (
            f"trailmap: input voxels (z, y, x) {[round(v, 3) for v in voxel_zyx_um]} "
            f"um are {100 * off:.0f}% off the model's training data "
            f"({list(trained)} um); axons will not have the calibre it expects "
            "(set trailmap_voxel_um to match)"
        )
    return None


class Trailmap(ModelAdapter):
    """TRAILMAP's axon network as a tiled-inference adapter."""

    out_labels = ["trailmap"]
    tile_dtype = np.uint8  # round(100 p); merged with "max", no float buffers
    store_dtype = np.uint8

    def __init__(self, model_path):
        self.model_path = model_path

    def load(self, device):
        return load_trailmap(self.model_path, device)

    def predict_tiles(self, net, tiles):
        """(B, t, t, t) raw intensities -> (1, B, t, t, t) uint8 100 p, only
        the centre of each tile filled."""
        with torch.no_grad():
            p = net(tiles[:, None] / INTENSITY_SCALE)[:, 0].float().sigmoid()
        p = torch.round(p * 100.0).to(torch.uint8)
        return centre_only(p, tiles.shape[-1])[None]

    def finish_block(self, merged, vol, brain, inner):
        return np.where(np.asarray(brain)[None], merged, 0).astype(np.uint8), None

    def finalize(self, merged):
        return merged  # uint8, 100 p

    def describe(self):
        return f"trailmap: TRAILMAP axon U-Net {self.model_path}"


# ----------------------------------------------------------------- workflow


def main():
    from dask.diagnostics import ProgressBar
    from zarrnii import ZarrNii

    from acenuc import grid_plan
    from dask_setup import get_dask_client
    from tiled_inference import TilingConfig, run_inference
    from zarrnii_compat import axis_scale_um, with_channels

    params = snakemake.params
    n_gpus = int(params.n_gpus)
    if n_gpus > 0 and not torch.cuda.is_available():
        raise RuntimeError(
            "trailmap: no CUDA device visible in this job; refusing to run a whole "
            "brain on the CPU (see --gpu and gpu_seg_method_fallbacks)"
        )
    path = snakemake.input.spim
    kw = dict(channel_labels=[snakemake.wildcards.stain], **params.zarrnii_kwargs)
    start_level = int(params.start_level)
    target_zyx = [float(v) for v in params.voxel_um][::-1]  # config is x, y, z

    with get_dask_client("threads", snakemake.threads):
        scales = {}
        for lv in range(start_level, -1, -1):
            try:
                zn = ZarrNii.from_file(path, level=lv, **kw)
            except Exception as err:  # a level the pyramid does not have
                print(f"level {lv} not readable ({err}); skipped", flush=True)
                continue
            scales[lv] = [axis_scale_um(zn, d) for d in ("z", "y", "x")]
        level, factors = grid_plan(
            scales,
            target_zyx,
            start_level,
            tol=float(params.voxel_tol),
            name="trailmap",
        )
        znimg = ZarrNii.from_file(path, level=level, **kw)
        if any(f > 1 for f in factors):
            spatial = [d for d in ("z", "y", "x") if d in znimg.scale]
            znimg = znimg.downsample(factors=factors, spatial_dims=spatial)
        has_t = znimg.data.ndim == 5 and znimg.data.shape[0] == 1
        voxel = [axis_scale_um(znimg, d) for d in ("z", "y", "x")]
        print(
            f"trailmap grid: level {level} binned by (z, y, x) {factors} -> "
            f"{tuple(znimg.data.shape[-3:])}, voxel (z, y, x) "
            f"{[round(v, 3) for v in voxel]} um",
            flush=True,
        )
        warning = voxel_mismatch(voxel)
        if warning:
            print(f"WARNING: {warning}", flush=True)
        spec = dict(
            opener="open_zarrnii_downsampled",
            path=path,
            level=level,
            factors=factors,
            **kw,
        )
        config = TilingConfig(
            tile=TILE,
            stride=STRIDE,
            batch_size=int(params.batch_size),
            chunk=int(params.chunk),
            merge_mode="max",
            n_gpus=n_gpus,
        )
        adapter = Trailmap(snakemake.input.model)
        with run_inference(
            adapter,
            spec,
            config,
            mask_path=snakemake.input.mask,
            threads=int(params.blocks_in_flight),
            read_procs=params.read_procs,
            tmpdir=snakemake.resources.tmpdir,
        ) as prob:
            if tuple(prob.shape[-3:]) != tuple(znimg.data.shape[-3:]):
                raise ValueError(
                    f"probability grid {prob.shape[-3:]} differs from "
                    f"{znimg.data.shape[-3:]}"
                )
            out = with_channels(
                znimg, prob[np.newaxis] if has_t else prob, adapter.out_labels
            )
            with ProgressBar():
                out.to_ome_zarr(
                    snakemake.output.probseg,
                    max_layer=5,
                    **snakemake.config["zarrnii_out_kwargs"],
                )


if __name__ == "__main__":
    main()
