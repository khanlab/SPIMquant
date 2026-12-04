"""daepeaks: nuclei as the peaks of a centre DAE run on the acenuc probability.

``--object_method <STAIN>=daepeaks`` (with ``--seg_method <STAIN>=acenuc``).
A small centre-only network (MONAI UNet, trained on synthetic probability
maps; ``daepeaks_models``) turns ACE's probability map into a centre heatmap;
its local maxima are the nuclei, so touching nuclei are counted separately.
It reads the probability map that ``acenuc`` saved, so it can be re-run (new
model, new threshold) without re-running ACE.

Contract (from the training and validation runs):

- input: the acenuc probability (stored as round(100 p), read back as p) on
  the models' grid, which must match the checkpoint's ``voxel_um_xyz``;
- 96^3 tiles, overlap 0.5, Gaussian blending, sigmoid; tensors in x, y, z;
- peaks: local maxima within ``radius_um`` above ``thr`` (the checkpoint's
  ``readout`` unless overridden), a flat top counted once at its centre;
  only peaks in a block's core count, so every nucleus belongs to one block;
- nuclei outside the analysis mask (brain, regions) are dropped.

Output: one row per nucleus in the regionprops table (``pos_x/y/z`` in
physical coordinates, as compute_region_properties writes them), with
``heat`` (heatmap at the peak), ``p_ace`` (ACE probability there) and
``nvoxels`` (the size of the p > 0.5 component holding the peak divided by
the number of peaks in it; 0 outside p > 0.5; components are cut at the
block halo, so it is an estimate) on the models' grid, and ``volume``
(``nvoxels`` x that grid's voxel volume, mm^3), the size to compare with other
object methods.

The functions above ``main`` import neither zarrnii nor snakemake.
"""

import numpy as np
import torch
from scipy import ndimage

from tiled_inference import ModelAdapter

CENTRE_DAE_FORMAT = "spimquant-centre-dae-v1"
S6 = ndimage.generate_binary_structure(3, 1)


def set_precision():
    """float32 as for acenuc: cuDNN TF32 on, matmul TF32 off."""
    torch.backends.cudnn.allow_tf32 = True
    torch.backends.cuda.matmul.allow_tf32 = False


def load_centre_dae(path, device):
    """(network, meta) of an exported centre DAE (spim-adapt export_spimquant.py).

    The file holds plain types only, so it loads with ``weights_only=True``;
    the network is a current-MONAI UNet returning heatmap logits for
    (N, 1, x, y, z).
    """
    from monai.networks.nets import UNet

    ck = torch.load(str(path), map_location="cpu", weights_only=True)
    if ck.get("format") != CENTRE_DAE_FORMAT:
        raise ValueError(f"{path}: not a {CENTRE_DAE_FORMAT} checkpoint")
    net = UNet(
        spatial_dims=3,
        in_channels=1,
        out_channels=1,
        channels=tuple(ck["channels"]),
        strides=tuple(ck["strides"]),
        num_res_units=int(ck["num_res_units"]),
    )
    net.load_state_dict(ck["state_dict"], strict=True)
    net.eval()
    for prm in net.parameters():
        prm.requires_grad_(False)
    meta = {k: v for k, v in ck.items() if k != "state_dict"}
    return net.to(device), meta


def check_grid(vox_zyx_um, model_vox_xyz_um, tol=0.05):
    """Fail unless the image grid matches the model's within `tol` (relative)."""
    model_zyx = list(model_vox_xyz_um)[::-1]
    off = [abs(a - b) / b for a, b in zip(vox_zyx_um, model_zyx)]
    if max(off) > tol:
        raise ValueError(
            f"probability grid (z, y, x) {[round(v, 3) for v in vox_zyx_um]} um "
            f"does not match the centre DAE's {model_zyx} um (more than {tol:.0%} off)"
        )


def footprint(radius_um, vox):
    """Ball of `radius_um` on a voxel grid of size `vox` (same axis order)."""
    h = [max(1, int(np.ceil(radius_um / v))) for v in vox]
    g = np.indices([2 * a + 1 for a in h]).astype(np.float32)
    return sum(((g[i] - h[i]) * vox[i]) ** 2 for i in range(3)) <= radius_um**2


def peaks(heat, thr, radius_um, plateau, vox):
    """Local maxima within radius_um above thr (voxel coordinates, float, the
    heatmap's axis order, `vox` in the same order); a flat top counts once, at
    its centre."""
    fp = footprint(radius_um, vox)
    m = (heat == ndimage.maximum_filter(heat, footprint=fp)) & (heat > thr)
    if not plateau:
        return np.argwhere(m).astype(float)
    lab, n = ndimage.label(m, structure=np.ones((3, 3, 3), bool))
    if n == 0:
        return np.zeros((0, 3))
    return np.array(ndimage.center_of_mass(m, lab, range(1, n + 1))).reshape(-1, 3)


def per_cell_voxels(p_zyx, centres_zyx):
    """nvoxels per centre: its p > 0.5 component's size / centres in it."""
    if len(centres_zyx) == 0:
        return np.zeros(0)
    lab, n = ndimage.label(p_zyx > 0.5, structure=S6)
    vi = np.clip(np.rint(centres_zyx).astype(int), 0, np.array(lab.shape) - 1)
    ids = lab[tuple(vi.T)]
    if n == 0:
        return np.zeros(len(ids))
    size = np.bincount(lab.ravel(), minlength=n + 1).astype(np.float64)
    share = np.bincount(ids, minlength=n + 1).astype(np.float64)
    out = size[ids] / np.maximum(share[ids], 1)
    out[ids == 0] = 0.0
    return out


def block_peaks(heat_zyx, p_zyx, brain_zyx, inner, readout, vox_zyx):
    """Nuclei of one block: peaks of the heatmap in the block's core and inside
    the analysis mask, with heat, p_ace and nvoxels (block-local z, y, x)."""
    zyx = peaks(
        heat_zyx, readout["thr"], readout["radius_um"], readout["plateau"], vox_zyx
    )
    lo = np.array([s.start for s in inner]) - 0.5
    hi = np.array([s.stop for s in inner]) - 0.5
    if len(zyx):
        zyx = zyx[np.all((zyx >= lo) & (zyx < hi), axis=1)]
    vi = np.clip(np.rint(zyx).astype(int), 0, np.array(heat_zyx.shape) - 1)
    rec = {
        "zyx": zyx,
        "heat": heat_zyx[tuple(vi.T)].astype(np.float64),
        "p_ace": p_zyx[tuple(vi.T)].astype(np.float64),
        # shares of merged components counted over every core peak, before the
        # mask, as in the validated whole-cortex count
        "nvoxels": per_cell_voxels(p_zyx, zyx),
    }
    if len(zyx) and brain_zyx is not None:
        keep = np.asarray(brain_zyx, bool)[tuple(vi.T)]
        rec = {k: v[keep] for k, v in rec.items()}
    return rec


class DaePeaks(ModelAdapter):
    """The centre DAE as a tiled-inference adapter; peaks found per block."""

    out_labels = ["daeheat"]
    tile_dtype = np.float32
    store_dtype = np.uint8  # round(100 heat), staged only

    def __init__(self, path, readout, vox_zyx):
        self.path = path
        self.readout = dict(readout)
        self.vox_zyx = list(vox_zyx)

    def load(self, device):
        set_precision()
        net, _ = load_centre_dae(self.path, device)
        return net

    def predict_tiles(self, net, tiles):
        # tiles: (B, z, y, x) holding round(100 p)
        x = (tiles / 100.0).permute(0, 3, 2, 1)[:, None]  # (B, 1, x, y, z)
        with torch.no_grad():
            heat = torch.sigmoid(net(x).float())[:, 0]
        return heat.permute(0, 3, 2, 1)[None]  # (1, B, z, y, x)

    def finish_block(self, merged, vol, brain, inner):
        heat = np.asarray(merged[0], dtype=np.float32)
        p = np.asarray(vol, dtype=np.float32) / 100.0
        records = block_peaks(heat, p, brain, inner, self.readout, self.vox_zyx)
        return np.rint(np.clip(merged, 0, 1) * 100.0).astype(np.uint8), records

    def describe(self):
        return f"daepeaks: centre DAE {self.path}, readout {self.readout}"


# ----------------------------------------------------------------- workflow


def main():
    import threading

    import pyarrow as pa
    import pyarrow.parquet as pq
    from zarrnii import ZarrNii

    from dask_setup import get_dask_client
    from instances import to_physical
    from tiled_inference import TilingConfig, run_inference
    from zarrnii_compat import axis_scale_um

    params = snakemake.params
    n_gpus = int(params.n_gpus)
    if n_gpus > 0 and not torch.cuda.is_available():
        raise RuntimeError(
            "daepeaks: no CUDA device visible in this job; refusing to run a whole "
            "brain on the CPU (see --gpu and gpu_object_method_fallbacks)"
        )
    probseg = snakemake.input.probseg
    _, meta = load_centre_dae(snakemake.input.centre_dae, "cpu")
    readout = dict(meta["readout"])
    if params.threshold is not None:
        readout["thr"] = float(params.threshold)
    if params.radius_um is not None:
        readout["radius_um"] = float(params.radius_um)
    inf = meta.get("inference", {})

    with get_dask_client("threads", snakemake.threads):
        znimg = ZarrNii.from_file(probseg, level=0)
        vox_zyx = [axis_scale_um(znimg, d) for d in ("z", "y", "x")]
        check_grid(vox_zyx, meta["voxel_um_xyz"])
        affine = np.asarray(znimg.affine.matrix)
        window = int(inf.get("window", 96))
        overlap = float(inf.get("overlap", 0.5))
        config = TilingConfig.from_overlap(
            window,
            overlap,
            batch_size=int(params.batch_size),
            chunk=int(params.block),
            merge_mode=str(inf.get("mode", "gaussian")),
            n_gpus=n_gpus,
        )
        adapter = DaePeaks(snakemake.input.centre_dae, readout, vox_zyx)

        names = params.output_properties
        pos = names.get("centroid", "centroid")
        nvox = names.get("area", "area")
        # physical size, as the other object methods write it: nvoxels is
        # counted on the models' grid, not at segmentation_level
        voxel_volume_mm3 = float(np.prod(vox_zyx)) * 1e-9
        columns = [f"{pos}_x", f"{pos}_y", f"{pos}_z", nvox, "volume", "heat", "p_ace"]
        schema = pa.schema([pa.field(c, pa.float64()) for c in columns])
        lock = threading.Lock()
        n_cells = [0]
        writer = pq.ParquetWriter(snakemake.output.regionprops_parquet, schema)

        def on_records(item, rec):
            _, outer, _ = item
            start = np.array([s.start for s in outer], dtype=np.float64)
            xyz = (
                to_physical(rec["zyx"] + start, affine)
                if len(rec["zyx"])
                else np.zeros((0, 3))
            )
            table = pa.table(
                {
                    f"{pos}_x": xyz[:, 0],
                    f"{pos}_y": xyz[:, 1],
                    f"{pos}_z": xyz[:, 2],
                    nvox: rec["nvoxels"],
                    "volume": np.asarray(rec["nvoxels"], dtype=np.float64)
                    * voxel_volume_mm3,
                    "heat": rec["heat"],
                    "p_ace": rec["p_ace"],
                },
                schema=schema,
            )
            with lock:
                writer.write_table(table)
                n_cells[0] += len(xyz)

        spec = dict(path=probseg, level=0, target_scale=None)
        try:
            with run_inference(
                adapter,
                spec,
                config,
                mask_path=snakemake.input.mask,
                threads=int(params.blocks_in_flight),
                read_procs=params.read_procs,
                tmpdir=snakemake.resources.tmpdir,
                on_records=on_records,
            ):
                pass  # the nuclei went to the table block by block
        finally:
            writer.close()
        print(f"{n_cells[0]:,} nuclei (readout {readout})", flush=True)


if __name__ == "__main__":
    main()
