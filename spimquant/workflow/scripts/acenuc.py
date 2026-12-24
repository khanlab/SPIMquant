"""acenuc: nucleus probability with a stain-specific fine-tuned ACE ensemble.

``--seg_method <STAIN>=acenuc``.  ACE (Attarpour et al., Nature Methods 22,
600-611, 2025, doi:10.1038/s41592-024-02583-1; the UNet + UNETR ensemble
distributed with MIRACL),
fine-tuned per stain (``models.acenuc``), on the models' own grid
(``acenuc_voxel_um``), run through the shared tiled-inference engine.  The
output is ACE's foreground probability as uint8 (0-100); the mask
(p >= 0.5) is made from it by ``binarize_acenuc.py``, and the centre DAE
(``--object_method daepeaks``, ``daepeaks.py``) finds the nuclei in it.

Inference contract (from the training and validation runs):

- the grid: the coarsest pyramid level at or below ``acenuc_level`` that
  reaches ``acenuc_voxel_um`` by integer block averaging (``grid_plan``), e.g.
  Imaris level 0 binned 2 x 2 in x-y; the mean is cast back to the input
  dtype, as the training data were made;
- raw intensities (no bias-field correction), each 512^3 block scaled to
  [0, 1] by the 0.05 / 99.95 percentiles of its own core (``prepare_block``),
  not per tile;
- tensors in x, y, z order; UNet on 128^3 windows, UNETR on 96^3 windows
  inside each 128^3 tile, mean of the logits, softmax channel 1;
- tiles with no voxel of the analysis mask (brain, regions) are skipped, and
  the probability is set to 0 outside it;
- float32 with cuDNN TF32 on and matmul TF32 off (MIRACL's ACE container), set
  explicitly so that results stay comparable with the original ACE.

The functions above ``main`` import neither zarrnii nor snakemake.
"""

import numpy as np
import torch

from ace_arch import load_ace
from tiled_inference import ModelAdapter

ACE_ROI = {"unet": 128, "unetr": 96}
ACE_OVERLAP = {"single": 0.25, "ensemble": 0.0}
PCT_LO, PCT_HI = 0.05, 99.95
TILE = 128


def set_precision():
    """float32 as in MIRACL's ACE container: cuDNN TF32 on, matmul TF32 off."""
    torch.backends.cudnn.allow_tf32 = True
    torch.backends.cuda.matmul.allow_tf32 = False


# ----------------------------------------------------------------- normalisation


def pct_from_hist(hist, q):
    """The q-th percentile of the values counted in `hist` (bin = value): the
    smallest value whose cumulative count reaches q % of the total."""
    c = np.cumsum(hist)
    return int(np.searchsorted(c, q / 100.0 * c[-1]))


def block_range(core):
    """(lo, hi): the 0.05 / 99.95 percentiles of a block core's intensities.

    Integer-valued data in [0, 65535] use the exact histogram rule; anything
    else the equivalent inverted-CDF percentile.
    """
    v = np.asarray(core).ravel()
    if v.size == 0:
        return 0.0, 1.0
    vi = np.rint(v)
    if vi.min() >= 0 and vi.max() < 65536 and np.array_equal(vi, v):
        h = np.bincount(vi.astype(np.int64), minlength=65536)
        return float(pct_from_hist(h, PCT_LO)), float(pct_from_hist(h, PCT_HI))
    lo, hi = np.percentile(v, [PCT_LO, PCT_HI], method="inverted_cdf")
    return float(lo), float(hi)


def normalise_block(vol_zyx, lo, hi):
    """(v - lo) / (hi - lo), clipped to [0, 1], float32, same axis order."""
    x = np.asarray(vol_zyx, dtype=np.float32)
    return np.clip((x - lo) / max(hi - lo, 1e-8), 0, 1).astype(np.float32)


# ----------------------------------------------------------------- models


def load_ace_ensemble(unet_path, unetr_path, device):
    """[(name, model)] of the ACE ensemble, frozen, in eval mode, on `device`."""
    models = []
    for name, path in (("unet", unet_path), ("unetr", unetr_path)):
        if path:
            models.append((name, load_ace(name, str(path), device)))
    if not models:
        raise ValueError("no ACE weights given")
    return models


def ace_tiles(models, tiles_zyx):
    """ACE foreground probability of a batch of normalised tiles.

    `tiles_zyx` is (B, z, y, x) float32 in [0, 1] on the models' device;
    returns (B, z, y, x).  Each model sees x, y, z order; a model whose window
    is smaller than the tile (UNETR, 96^3) slides inside it.
    """
    from monai.inferers import sliding_window_inference

    overlap = ACE_OVERLAP["ensemble" if len(models) > 1 else "single"]
    x = tiles_zyx.permute(0, 3, 2, 1)[:, None]  # (B, 1, x, y, z)
    logits = []
    for name, model in models:
        roi = ACE_ROI[name]
        if all(s == roi for s in x.shape[2:]):
            logits.append(model(x))
        else:
            logits.append(
                sliding_window_inference(x, (roi,) * 3, x.shape[0], model, overlap)
            )
    p = torch.softmax(torch.stack(logits).mean(0), dim=1)[:, 1]  # (B, x, y, z)
    return p.permute(0, 3, 2, 1)


class AceNuc(ModelAdapter):
    """The fine-tuned ACE ensemble of one stain, as a tiled-inference adapter."""

    out_labels = ["acenuc"]
    tile_dtype = np.uint8  # round(100 p); merged with "max", no float buffers
    store_dtype = np.uint8

    def __init__(self, unet_path, unetr_path):
        self.unet_path = unet_path
        self.unetr_path = unetr_path

    def load(self, device):
        set_precision()
        return load_ace_ensemble(self.unet_path, self.unetr_path, device)

    def prepare_block(self, vol, inner):
        lo, hi = block_range(vol[inner])
        return normalise_block(vol, lo, hi)

    def predict_tiles(self, models, tiles):
        with torch.no_grad():
            p = ace_tiles(models, tiles)
        return torch.round(p * 100.0).to(torch.uint8)[None]

    def finish_block(self, merged, vol, brain, inner):
        return np.where(np.asarray(brain)[None], merged, 0).astype(np.uint8), None

    def finalize(self, merged):
        return merged  # uint8, 100 p

    def describe(self):
        return f"acenuc: ACE ensemble {self.unet_path}, {self.unetr_path}"


# ----------------------------------------------------------------- grid


def grid_plan(level_scales_zyx_um, target_zyx_um, start_level, tol=0.05, name="acenuc"):
    """(level, factors) that put the image on the models' grid.

    `level_scales_zyx_um` maps pyramid level -> voxel size (z, y, x) in um.
    From `start_level` down to 0, the first (i.e. coarsest, least to read)
    level whose voxel size reaches `target_zyx_um` by whole-number block
    averaging per axis, within `tol` per axis.  E.g. a pyramid that halves z
    as well as x and y per level (Imaris) reaches 1.95 x 1.95 x 2.75 um from
    level 0 (0.975 x 0.975 x 2.75) with factors (1, 2, 2), while one that
    halves only x and y has it at level 1 with factors (1, 1, 1).  `name` is
    the model's, for the error message.
    """
    for level in range(int(start_level), -1, -1):
        if level not in level_scales_zyx_um:
            continue
        scales = level_scales_zyx_um[level]
        factors = [max(1, int(round(t / s))) for s, t in zip(scales, target_zyx_um)]
        off = [abs(s * f - t) / t for s, f, t in zip(scales, factors, target_zyx_um)]
        if max(off) <= tol:
            return level, factors
    raise ValueError(
        f"no pyramid level at or finer than {start_level} reaches the {name} "
        f"model's grid (z, y, x) {list(target_zyx_um)} um by integer block "
        f"averaging; voxel sizes per level: "
        f"{ {k: [round(v, 3) for v in s] for k, s in level_scales_zyx_um.items()} }"
    )


READERS = {"zarrnii": "open_zarrnii_downsampled", "binned": "open_binned_array"}


# ----------------------------------------------------------------- workflow


def main():
    from dask.diagnostics import ProgressBar
    from zarrnii import ZarrNii

    from dask_setup import get_dask_client
    from tiled_inference import TilingConfig, run_inference
    from zarrnii_compat import axis_scale_um, with_channels

    params = snakemake.params
    n_gpus = int(params.n_gpus)
    if n_gpus > 0 and not torch.cuda.is_available():
        raise RuntimeError(
            "acenuc: no CUDA device visible in this job; refusing to run a whole "
            "brain on the CPU (see --gpu and gpu_seg_method_fallbacks)"
        )
    reader = str(params.reader)
    if reader not in READERS:
        raise ValueError(f"acenuc_reader {reader!r}: expected one of {sorted(READERS)}")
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
        level, factors = grid_plan(scales, target_zyx, start_level)
        znimg = ZarrNii.from_file(path, level=level, **kw)
        if any(f > 1 for f in factors):
            spatial = [d for d in ("z", "y", "x") if d in znimg.scale]
            znimg = znimg.downsample(factors=factors, spatial_dims=spatial)
        has_t = znimg.data.ndim == 5 and znimg.data.shape[0] == 1
        print(
            f"acenuc grid: level {level} binned by (z, y, x) {factors} -> "
            f"{tuple(znimg.data.shape[-3:])}, voxel (z, y, x) "
            f"{[round(axis_scale_um(znimg, d), 3) for d in ('z', 'y', 'x')]} um; "
            f"reader {reader}",
            flush=True,
        )
        spec = dict(
            opener=READERS[reader], path=path, level=level, factors=factors, **kw
        )
        config = TilingConfig(
            tile=TILE,
            stride=TILE,  # ACE's ensemble convention: no overlap
            batch_size=int(params.batch_size),
            chunk=int(params.block),
            merge_mode="max",
            n_gpus=n_gpus,
            halo_voxels=int(params.halo),
        )
        adapter = AceNuc(snakemake.input.ace_unet, snakemake.input.ace_unetr)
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
