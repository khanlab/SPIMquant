"""cellseg3d: nucleus probability with CellSeg3D's pretrained models.

``--seg_method <STAIN>=cellseg3d+<variant>``, variant ``segresnet``,
``swinunetr`` or ``wnet3d``.  CellSeg3D (Achard et al., eLife 2025,
doi:10.7554/eLife.99848; github.com/AdaptiveMotorControlLab/CellSeg3D, code
and weights MIT) trained them on mesoSPIM whole-brain data: SegResNet and
SwinUNETR (both MONAI's) on hand-labelled neurons, WNet3D self-supervised.
They run here through the shared tiled-inference engine.  The output is the
probability as uint8 (0-100); the mask (p >= 0.5) is made from it by
``binarize_acenuc.py``, and the generic object methods count the cells.

Inference contract, and where it differs from CellSeg3D's napari plugin
(code_models/worker_inference.py; the choices were made on NeuN and YoPro
crops of a 4x brain):

- input: each 64^3 tile clipped to its 1st-99th percentile (not rescaled),
  except WNet3D, which rescales the tile to [0, 100].  The clipped tile keeps
  its raw scale, so SegResNet found almost nothing where contrast is low (the
  blurred centre of the brain).  With ``local_contrast`` (config
  ``cellseg3d_local_contrast``, on for SegResNet) the block is first normalised
  to its local mean and sd, on one fixed scale;
- probability: the activation each model was trained with, a sigmoid
  (SegResNet, SwinUNETR; Dice losses with ``sigmoid=True``) or softmax
  channel 1 (WNet3D).  The plugin instead stretches every window's raw output
  to [0, 1] and thresholds that.  A window with no cells is then stretched
  too (99 % of an empty crop became foreground with SwinUNETR), and
  overlapping tiles are on different scales;
- tensors in x, y, z order, z last, as the training loader reoriented them;
- grid: ``cellseg3d_voxel_um``, 1.95 x 1.95 x 2.75 um, by integer block
  averaging of a pyramid level (``choose_grid``).  This is not the training
  voxel size (10.52 x 10.52 x 5 um, IDR idr0066): the labelled neurons were
  ~10 x 5 x 5 voxels, and nuclei are that size at ~2 um; at the training
  voxel size neighbouring nuclei cannot be told apart;
- windows of 64^3 at 25 % overlap, merged with gaussian weights;
- tiles with no voxel of the stain's inference mask are skipped, and the
  probability is 0 outside it.

The functions above ``main`` import neither zarrnii nor snakemake.
"""

import math

import numpy as np
import torch

from acenuc import grid_plan
from tiled_inference import ModelAdapter

#: the tile every model was trained on
TILE = 64

# Local contrast normalisation.  Statistics are computed on 4^3 block means and
# noise on 64^3 cells; blocks start on multiples of 64 and are read with a halo
# of 64, so neighbouring blocks compute the same values where they overlap.
LC_BIN = 4
LC_CELL = 64
#: where the gaussian is cut off, in sigmas
LC_TRUNCATE = 3.0
#: intensities the normalised image is put on (sharp 4x cortex, NeuN and YoPro)
LC_MEAN, LC_SD = 350.0, 100.0


# ----------------------------------------------------------------- networks


def _segresnet():
    from monai.networks.nets import SegResNetVAE

    return SegResNetVAE(input_image_size=(TILE,) * 3, out_channels=1, dropout_prob=0.3)


def _swinunetr():
    from monai.networks.nets import SwinUNETR

    return SwinUNETR(
        in_channels=1,
        out_channels=1,
        feature_size=48,
        drop_rate=0.5,
        attn_drop_rate=0.5,
        use_v2=True,
    )


def _wnet3d():
    from cellseg3d_arch import WNetEncoder

    return WNetEncoder(in_channels=1, out_channels=2)


NETWORKS = {"segresnet": _segresnet, "swinunetr": _swinunetr, "wnet3d": _wnet3d}


def build_network(variant):
    if variant not in NETWORKS:
        raise ValueError(
            f"cellseg3d variant {variant!r}: expected one of {sorted(NETWORKS)}"
        )
    return NETWORKS[variant]()


def load_cellseg3d(variant, path, device):
    """The network of `variant` with the weights at `path`, frozen, in eval mode.

    The published files are plain state dicts, so ``weights_only=True`` loads
    them without running pickled code.  WNet3D's holds the training-only
    decoder too, which is dropped; everything else must match exactly.
    """
    state = torch.load(str(path), map_location="cpu", weights_only=True)
    if variant == "wnet3d":
        state = {k: v for k, v in state.items() if not k.startswith("decoder.")}
    net = build_network(variant)
    net.load_state_dict(state, strict=True)
    for p in net.parameters():
        p.requires_grad_(False)
    return net.to(device).eval()


# ----------------------------------------------------------------- local contrast


def _pad_to(x, k):
    """(z, y, x) tensor, edge-padded at the end to multiples of k, as (1, 1, ...)."""
    pad = [p for n in reversed(x.shape) for p in (0, -n % k)]
    return torch.nn.functional.pad(x[None, None], pad, mode="replicate")


def _gaussian(x, sigmas):
    """Separable gaussian of a (1, 1, z, y, x) tensor, edges replicated."""
    for axis, sigma in enumerate(sigmas):
        r = max(1, int(LC_TRUNCATE * sigma + 0.5))
        k = torch.exp(-0.5 * (torch.arange(-r, r + 1, dtype=x.dtype) / sigma) ** 2)
        shape, pad = [1] * 5, [0] * 6
        shape[axis + 2] = -1
        pad[2 * (2 - axis)] = pad[2 * (2 - axis) + 1] = r
        x = torch.nn.functional.conv3d(
            torch.nn.functional.pad(x, pad, mode="replicate"),
            (k / k.sum()).view(shape),
        )
    return x


def _upsample(x, factor, shape):
    x = torch.nn.functional.interpolate(
        x, scale_factor=factor, mode="trilinear", align_corners=False
    )
    return x[0, 0][tuple(slice(0, n) for n in shape)]


def noise_cells(vol):
    """White-noise sd in each LC_CELL^3 cell of (z, y, x) `vol`.

    From second differences along x, which cancel slow structure; the median
    ignores the few that nuclei make large.
    """
    n = [-(-s // LC_CELL) for s in vol.shape]
    out = np.zeros(n, np.float32)
    for idx in np.ndindex(*n):
        # every other z and y is plenty for a median
        c = vol[tuple(slice(i * LC_CELL, (i + 1) * LC_CELL) for i in idx)][::2, ::2]
        if c.shape[2] >= 3:
            d = np.abs(c[..., 2:] - 2 * c[..., 1:-1] + c[..., :-2])
            out[idx] = 1.4826 * np.median(d) / math.sqrt(6)
        else:  # a sliver at the edge of the image: the cell before it
            out[idx] = out[idx[:2] + (max(idx[2] - 1, 0),)]
    return out


def local_contrast(vol, voxel_zyx_um, sigma_um):
    """(z, y, x) `vol` normalised to its local mean and sd.

    LC_MEAN + LC_SD (v - mean) / sqrt(var + noise^2), mean and var under a
    gaussian of `sigma_um`.  The noise term keeps air and structureless tissue
    from being stretched until their noise looks like nuclei.
    """
    x = torch.from_numpy(np.ascontiguousarray(vol, dtype=np.float32))
    offset = x.median()  # var from float32 squares: keep them small
    x = _pad_to(x - offset, LC_BIN)
    sigmas = [sigma_um / v / LC_BIN for v in voxel_zyx_um]
    pool = torch.nn.functional.avg_pool3d
    mean = _gaussian(pool(x, LC_BIN), sigmas)
    var = (_gaussian(pool(x * x, LC_BIN), sigmas) - mean**2).clamp_min_(0)
    x = x[0, 0][tuple(slice(0, n) for n in vol.shape)]
    x = x - _upsample(mean, LC_BIN, vol.shape)
    noise = torch.from_numpy(noise_cells(np.asarray(vol, np.float32)))[None, None]
    sd = _upsample(var, LC_BIN, vol.shape)
    sd = sd.add_(_upsample(noise**2, LC_CELL, vol.shape)).clamp_min_(1.0).sqrt_()
    return x.div_(sd).mul_(LC_SD).add_(LC_MEAN).numpy()


def local_contrast_halo(voxel_zyx_um, sigma_um, overlap):
    """Halo that gives every tile of a block's core its full neighbourhood,
    rounded up to whole noise cells."""
    reach = LC_TRUNCATE * sigma_um / min(voxel_zyx_um) + LC_BIN + overlap
    return LC_CELL * math.ceil(reach / LC_CELL)


# ----------------------------------------------------------------- tiles


def clip_quantiles(x, low=0.01, high=0.99):
    """Each tile of (B, ...) clipped to its own quantiles, not rescaled."""
    q = torch.quantile(x.flatten(1), torch.tensor([low, high], device=x.device), dim=1)
    shape = (-1,) + (1,) * (x.ndim - 1)
    return torch.minimum(torch.maximum(x, q[0].view(shape)), q[1].view(shape))


def rescale_0_100(x):
    """Each tile of (B, ...) min-max rescaled to [0, 100]; a flat tile to 0."""
    flat = x.flatten(1)
    lo, hi = flat.min(1).values, flat.max(1).values
    shape = (-1,) + (1,) * (x.ndim - 1)
    return (x - lo.view(shape)) / (hi - lo).clamp_min(1e-6).view(shape) * 100.0


def tile_probability(variant, net, tiles_zyx):
    """(B, z, y, x) raw intensities -> (B, z, y, x) probability."""
    x = tiles_zyx.permute(0, 3, 2, 1)[:, None]  # (B, 1, x, y, z)
    with torch.no_grad():
        if variant == "wnet3d":
            p = net(rescale_0_100(x)).float().softmax(1)[:, 1]
        else:
            out = net(clip_quantiles(x))
            if isinstance(out, (tuple, list)):  # SegResNetVAE: (output, VAE loss)
                out = out[0]
            p = out.float().sigmoid()[:, 0]
    return p.permute(0, 3, 2, 1)


class CellSeg3D(ModelAdapter):
    """One CellSeg3D model as a tiled-inference adapter."""

    # gaussian merge accumulates float32; the staged block is round(100 p)
    store_dtype = np.uint8

    def __init__(self, variant, model_path, voxel_zyx_um=None, contrast_um=None):
        """`contrast_um`: sigma of the local contrast normalisation (None: off),
        which needs the grid's `voxel_zyx_um`."""
        self.variant = variant
        self.model_path = model_path
        self.voxel_zyx_um = voxel_zyx_um
        self.contrast_um = contrast_um
        self.out_labels = [f"cellseg3d+{variant}"]

    def load(self, device):
        return load_cellseg3d(self.variant, self.model_path, device)

    def prepare_block(self, vol, inner):
        if self.contrast_um is None:
            return vol
        return local_contrast(vol, self.voxel_zyx_um, self.contrast_um)

    def predict_tiles(self, net, tiles):
        return tile_probability(self.variant, net, tiles)[None]

    def finish_block(self, merged, vol, brain, inner):
        p = np.where(np.asarray(brain)[None], merged, 0.0)
        return np.rint(np.clip(p, 0.0, 1.0) * 100.0).astype(np.uint8), None

    def finalize(self, merged):
        return merged  # uint8, 100 p

    def describe(self):
        contrast = f"{self.contrast_um:g} um" if self.contrast_um else "off"
        return f"cellseg3d: {self.variant} {self.model_path}, local contrast {contrast}"


# ----------------------------------------------------------------- grid


def choose_grid(level_scales_zyx_um, target_zyx_um, start_level):
    """(level, factors, warning) to run on.

    acenuc's ``grid_plan`` if integer block averaging reaches the target grid
    within its tolerance (warning None).  Otherwise the closest grid block
    averaging gives, by the worst axis, with a warning.  E.g. 1.625 x 1.625 x
    4 um data are read at level 0 as is.
    """
    try:
        return *grid_plan(level_scales_zyx_um, target_zyx_um, start_level), None
    except ValueError:
        pass
    best = None
    for level in sorted(level_scales_zyx_um, reverse=True):  # ties: the coarsest
        if level > start_level:
            continue
        scales = level_scales_zyx_um[level]
        factors = [max(1, int(round(t / s))) for s, t in zip(scales, target_zyx_um)]
        grid = [s * f for s, f in zip(scales, factors)]
        off = max(abs(math.log(g / t)) for g, t in zip(grid, target_zyx_um))
        if best is None or off < best[0] - 1e-9:
            best = (off, level, factors, grid)
    if best is None:
        raise ValueError(f"cellseg3d: no pyramid level at or finer than {start_level}")
    _, level, factors, grid = best
    return (
        level,
        factors,
        f"cellseg3d: the models' grid (z, y, x) {list(target_zyx_um)} um cannot be "
        f"reached by block averaging; using {[round(g, 3) for g in grid]} um (level "
        f"{level} binned by {factors}). Nuclei are not the size in voxels the "
        "method was checked at",
    )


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
            "cellseg3d: no CUDA device visible in this job; refusing to run a "
            "whole brain on the CPU (see --gpu and gpu_seg_method_fallbacks)"
        )
    path = snakemake.input.spim
    kw = dict(channel_labels=[snakemake.wildcards.stain], **params.zarrnii_kwargs)
    start_level = int(params.start_level)
    target_zyx = [float(v) for v in params.voxel_um][::-1]  # config is x, y, z

    torch.set_num_threads(max(1, int(snakemake.threads)))  # not the whole node's
    with get_dask_client("threads", snakemake.threads):
        scales = {}
        for lv in range(start_level, -1, -1):
            try:
                zn = ZarrNii.from_file(path, level=lv, **kw)
            except Exception as err:  # a level the pyramid does not have
                print(f"level {lv} not readable ({err}); skipped", flush=True)
                continue
            scales[lv] = [axis_scale_um(zn, d) for d in ("z", "y", "x")]
        level, factors, warning = choose_grid(scales, target_zyx, start_level)
        if warning:
            print(f"WARNING: {warning}", flush=True)
        znimg = ZarrNii.from_file(path, level=level, **kw)
        if any(f > 1 for f in factors):
            spatial = [d for d in ("z", "y", "x") if d in znimg.scale]
            znimg = znimg.downsample(factors=factors, spatial_dims=spatial)
        has_t = znimg.data.ndim == 5 and znimg.data.shape[0] == 1
        print(
            f"cellseg3d grid: level {level} binned by (z, y, x) {factors} -> "
            f"{tuple(znimg.data.shape[-3:])}, voxel (z, y, x) "
            f"{[round(axis_scale_um(znimg, d), 3) for d in ('z', 'y', 'x')]} um",
            flush=True,
        )
        spec = dict(
            opener="open_zarrnii_downsampled",
            path=path,
            level=level,
            factors=factors,
            **kw,
        )
        voxel_zyx = [axis_scale_um(znimg, d) for d in ("z", "y", "x")]
        contrast_um = float(params.contrast_um) if params.local_contrast else None
        halo = None
        if contrast_um:
            overlap = TILE - int(params.stride)
            halo = local_contrast_halo(voxel_zyx, contrast_um, overlap)
        config = TilingConfig(
            tile=TILE,
            stride=int(params.stride),
            batch_size=int(params.batch_size),
            chunk=int(params.chunk),
            merge_mode="gaussian",
            n_gpus=n_gpus,
            halo_voxels=halo,
        )
        adapter = CellSeg3D(
            snakemake.wildcards.variant, snakemake.input.model, voxel_zyx, contrast_um
        )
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
