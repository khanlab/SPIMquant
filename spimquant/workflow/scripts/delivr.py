"""delivr: c-Fos+ cell probability with the DELiVR model.

``--seg_method <STAIN>=delivr``.  DELiVR (Kaltenecker et al., Nature Methods
2024, doi:10.1038/s41592-024-02245-2; code and weights at
github.com/erturklab/delivr_cfos, MIT) is a 3D MONAI BasicUNet trained on
c-Fos immunolabelled, cleared whole mouse brains imaged at about
1.62 x 1.62 x 6 um.  It runs here through the shared tiled-inference engine on
a pyramid level as is (``delivr_level``, level 0 by default: 1.625 x 1.625 x
4 um for the 4x lightsheet data).  The output is the sigmoid probability as
uint8 (0-100); the mask (p >= 0.5, DELiVR's own cut) is made from it by
``binarize_acenuc.py``, and the generic object methods (``components``,
``watershed``) count the cells from that mask.

Inference contract (from delivr_cfos inference/inference.py):

- raw intensities: DELiVR feeds uint16 voxels straight in, with no scaling.
  Its network instance-normalises every layer, so its output does not depend
  on the intensity gain (checked: x0.5 / x2 give identical masks on Bussey
  c-Fos crops); nothing is done to them here either;
- BasicUNet(3D, 1 -> 1 channel, features (32, 32, 64, 128, 256, 32),
  dropout 0.1, mish), sigmoid of its single output channel;
- windows of 64 x 64 x 32 voxels at 50 % overlap, merged with gaussian
  weights.  The network is fully convolutional; here the windows are the
  engine's cubic tiles (``delivr_tile``, 64) at ``delivr_stride`` (32), merged
  the same way;
- voxels outside the tissue are 0 in DELiVR (its masking step); here tiles
  with no voxel of the stain's inference mask are skipped and the probability
  is set to 0 outside it.

The functions above ``main`` import neither zarrnii nor snakemake.
"""

import numpy as np
import torch

from tiled_inference import ModelAdapter

#: BasicUNet hyperparameters of the published checkpoint
DELIVR_NET = dict(
    spatial_dims=3,
    in_channels=1,
    out_channels=1,
    features=(32, 32, 64, 128, 256, 32),
    dropout=0.1,
    act="mish",
)
#: the voxel size DELiVR was trained at, x y z in um (its README)
TRAINED_VOXEL_UM = (1.62, 1.62, 6.0)


def build_delivr():
    from monai.networks.nets import BasicUNet

    return BasicUNet(**DELIVR_NET)


def delivr_state_dict(checkpoint):
    """The network's state dict from a DELiVR checkpoint.

    The published file is ``{"state_dict": ...}`` saved from a DataParallel
    wrapper, so every key starts with ``module.``; a bare state dict, with or
    without the prefix, is accepted too.
    """
    state = checkpoint.get("state_dict", checkpoint)
    return {k.removeprefix("module."): v for k, v in state.items()}


def load_delivr(path, device):
    """The DELiVR network from `path`, frozen, in eval mode, on `device`.

    Loaded with ``weights_only=True``: the checkpoint is a plain dict of
    tensors, so no pickled code is ever run.
    """
    ckpt = torch.load(str(path), map_location="cpu", weights_only=True)
    net = build_delivr()
    net.load_state_dict(delivr_state_dict(ckpt))
    for p in net.parameters():
        p.requires_grad_(False)
    return net.to(device).eval()


def voxel_mismatch(voxel_zyx_um, trained_xyz_um=TRAINED_VOXEL_UM, tol=0.25):
    """A warning if the in-plane voxel size is more than `tol` off DELiVR's
    training data (z is allowed to differ: the training data had 6 um planes
    and 4 um works as well on the 4x data), else None."""
    tz, ty, tx = trained_xyz_um[::-1]
    _, y, x = voxel_zyx_um
    off = max(abs(y - ty) / ty, abs(x - tx) / tx)
    if off > tol:
        return (
            f"delivr: input voxels (z, y, x) {[round(v, 3) for v in voxel_zyx_um]} "
            f"um are {100 * off:.0f}% off the model's training data in-plane "
            f"({tx} x {ty} um); cells will not have the size it expects "
            "(choose delivr_level to match)"
        )
    return None


class Delivr(ModelAdapter):
    """The DELiVR c-Fos network as a tiled-inference adapter."""

    out_labels = ["delivr"]
    # gaussian merge accumulates float32; the staged block is round(100 p)
    store_dtype = np.uint8

    def __init__(self, model_path):
        self.model_path = model_path

    def load(self, device):
        return load_delivr(self.model_path, device)

    def predict_tiles(self, net, tiles):
        """(B, t, t, t) raw intensities -> (1, B, t, t, t) probability."""
        with torch.no_grad():
            logits = net(tiles[:, None])  # (B, 1, t, t, t)
        return logits.float().sigmoid()[:, 0][None]

    def finish_block(self, merged, vol, brain, inner):
        p = np.where(np.asarray(brain)[None], merged, 0.0)
        return np.rint(np.clip(p, 0.0, 1.0) * 100.0).astype(np.uint8), None

    def finalize(self, merged):
        return merged  # uint8, 100 p

    def describe(self):
        return f"delivr: DELiVR BasicUNet {self.model_path}"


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
            "delivr: no CUDA device visible in this job; refusing to run a whole "
            "brain on the CPU (see --gpu and gpu_seg_method_fallbacks)"
        )
    path = snakemake.input.spim
    level = int(params.level)
    kw = dict(channel_labels=[snakemake.wildcards.stain], **params.zarrnii_kwargs)

    with get_dask_client("threads", snakemake.threads):
        znimg = ZarrNii.from_file(path, level=level, **kw)
        has_t = znimg.data.ndim == 5 and znimg.data.shape[0] == 1
        voxel = [axis_scale_um(znimg, d) for d in ("z", "y", "x")]
        print(
            f"delivr grid: level {level}, {tuple(znimg.data.shape[-3:])}, voxel "
            f"(z, y, x) {[round(v, 3) for v in voxel]} um",
            flush=True,
        )
        warning = voxel_mismatch(voxel)
        if warning:
            print(f"WARNING: {warning}", flush=True)
        spec = dict(opener="open_level_array", path=path, level=level, **kw)
        config = TilingConfig(
            tile=int(params.tile),
            stride=int(params.stride),
            batch_size=int(params.batch_size),
            chunk=int(params.chunk),
            merge_mode="gaussian",
            n_gpus=n_gpus,
        )
        adapter = Delivr(snakemake.input.model)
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
                    match_scale_factors_from=path,
                    **snakemake.config["zarrnii_out_kwargs"],
                )


if __name__ == "__main__":
    main()
