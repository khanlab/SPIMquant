"""acenuc (mask method), daepeaks (object method), the per-stain inference mask, and the
tiled-inference engine's block-level hooks they use.

Model tests use stand-in networks, so no weights are needed; they need torch
(and MONAI for the sliding window), the engine tests zarrnii.  Run with
`pixi run -e dev pytest`.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

torch = pytest.importorskip("torch")


def _find_repo_root(start: Path) -> Path:
    current = start.resolve()
    for candidate in [current, *current.parents]:
        if (candidate / "pyproject.toml").exists():
            return candidate
    raise RuntimeError("Could not locate repository root from test path")


SCRIPTS_DIR = _find_repo_root(Path(__file__).parent) / "spimquant/workflow/scripts"
VOX_ZYX = [2.75, 1.95, 1.95]


@pytest.fixture(scope="module")
def scripts():
    # Left on sys.path for the module: run_inference's spawned reader processes
    # import zarrnii_compat from it.
    sys.path.insert(0, str(SCRIPTS_DIR))
    import acenuc
    import daepeaks
    import inference_mask
    import seg_plan
    import tiled_inference

    yield dict(
        acenuc=acenuc,
        mask=inference_mask,
        dae=daepeaks,
        plan=seg_plan,
        ti=tiled_inference,
    )
    sys.path.remove(str(SCRIPTS_DIR))


# ----------------------------------------------------------------- acenuc


def test_block_range_is_the_histogram_percentile(scripts):
    a = scripts["acenuc"]
    v = np.arange(10000, dtype=np.uint16).reshape(10, 10, 100)
    lo, hi = a.block_range(v)
    assert (lo, hi) == (4.0, 9994.0)
    h = np.bincount(v.ravel())
    assert a.pct_from_hist(h, 50) == 4999


def test_normalise_block_clips_to_unit_range(scripts):
    out = scripts["acenuc"].normalise_block(np.array([0, 5, 10, 20.0]), 5, 15)
    np.testing.assert_allclose(out, [0, 0, 0.5, 1])
    assert out.dtype == np.float32


def test_grid_plan_bins_imaris_level0_and_keeps_an_xy_pyramid_level(scripts):
    gp = scripts["acenuc"].grid_plan
    target = [2.75, 1.95, 1.95]
    imaris = {0: [2.75, 0.975, 0.975], 1: [5.5, 1.95, 1.95]}
    assert gp(imaris, target, start_level=1) == (0, [1, 2, 2])
    assert gp({0: [2.75, 0.975, 0.975], 1: [2.75, 1.95, 1.95]}, target, 1) == (1, [1, 1, 1])
    with pytest.raises(ValueError, match="acenuc"):
        gp({0: [5.5, 3.9, 3.9]}, target, start_level=0)


class _Sign(torch.nn.Module):
    """Stand-in ACE network: logits (-k x, +k x), so p rises with the input."""

    def forward(self, x):
        return torch.cat([-4 * x, 4 * x], dim=1)


def test_ace_tiles_keeps_axis_order_and_slides_unetr(scripts):
    pytest.importorskip("monai")
    a = scripts["acenuc"]
    rng = np.random.default_rng(0)
    tiles = torch.from_numpy(rng.random((2, 128, 128, 128), dtype=np.float32))
    p = a.ace_tiles([("unet", _Sign()), ("unetr", _Sign())], tiles)
    assert p.shape == tiles.shape
    expected = torch.softmax(torch.stack([-4 * tiles, 4 * tiles]), 0)[1]
    torch.testing.assert_close(p, expected, atol=1e-5, rtol=1e-5)


def test_acenuc_adapter_normalises_per_block_and_zeroes_outside_mask(scripts):
    a = scripts["acenuc"]
    ad = a.AceNuc("u", "r")
    vol = np.zeros((8, 8, 8), np.float32)
    vol[2:6, 2:6, 2:6] = np.arange(64).reshape(4, 4, 4)
    inner = (slice(2, 6),) * 3
    x = ad.prepare_block(vol, inner)
    lo, hi = a.block_range(vol[inner])
    np.testing.assert_allclose(x, a.normalise_block(vol, lo, hi))
    merged = np.full((1, 8, 8, 8), 70, np.uint8)
    brain = np.zeros((8, 8, 8), bool)
    brain[:4] = True
    stored, rec = ad.finish_block(merged, x, brain, inner)
    assert rec is None and stored.dtype == np.uint8
    assert (stored[0, :4] == 70).all() and (stored[0, 4:] == 0).all()


# ----------------------------------------------------------------- daepeaks


def test_peaks_counts_a_flat_top_once_and_respects_the_radius(scripts):
    d = scripts["dae"]
    heat = np.zeros((9, 15, 15), np.float32)
    heat[4, 5, 5] = heat[4, 5, 6] = 0.9  # flat top: one peak
    heat[4, 5, 12] = 0.8  # 6 voxels away in x: a second peak
    heat[4, 12, 12] = 0.3  # below threshold
    pk = d.peaks(heat, 0.4, 3.0, True, VOX_ZYX)
    assert len(pk) == 2
    np.testing.assert_allclose(sorted(pk.tolist()), [[4, 5, 5.5], [4, 5, 12]])


def test_block_peaks_keeps_core_and_mask_only(scripts):
    d = scripts["dae"]
    heat = np.zeros((10, 10, 10), np.float32)
    p = np.zeros_like(heat)
    # two peaks 2 voxels (3.9 um) apart in one p > 0.5 object of 45 voxels, and
    # one peak in the halo
    for z, y, x in [(5, 4, 5), (5, 4, 7), (1, 8, 3)]:
        heat[z, y, x] = 0.9
    p[4:7, 3:6, 4:9] = 0.8
    p[0:3, 7:10, 2:5] = 0.8
    brain = np.ones(heat.shape, bool)
    brain[:, :, 7:] = False  # the second peak is outside the analysis mask
    inner = (slice(2, 8),) * 3
    ro = dict(thr=0.4, radius_um=3.0, plateau=True)
    rec = d.block_peaks(heat, p, brain, inner, ro, VOX_ZYX)
    np.testing.assert_allclose(rec["zyx"], [[5, 4, 5]])
    np.testing.assert_allclose(rec["p_ace"], [0.8], atol=1e-6)
    # the object is shared by both core peaks, before the mask drops one
    assert rec["nvoxels"][0] == pytest.approx(22.5)


class _Echo(torch.nn.Module):
    """Stand-in DAE: logit = input - 0.5, in x, y, z order."""

    def forward(self, x):
        return x - 0.5


def test_daepeaks_tiles_read_percent_and_keep_axis_order(scripts):
    d = scripts["dae"]
    ad = d.DaePeaks("x", dict(thr=0.4, radius_um=3.0, plateau=True), VOX_ZYX)
    rng = np.random.default_rng(1)
    tiles = torch.from_numpy((rng.random((2, 6, 7, 8)) * 100).astype(np.float32))
    out = ad.predict_tiles(_Echo(), tiles)
    assert out.shape == (1, 2, 6, 7, 8)
    torch.testing.assert_close(out[0], torch.sigmoid(tiles / 100.0 - 0.5))


# ----------------------------------------------------------------- analysis mask


ATLAS = {
    1: ("L_Isocortex", "L_Isocortex"),
    2: ("R_Isocortex", "R_Isocortex"),
    5: ("L_Hippocampal formation", "L_HPF"),
    23: ("L_Cerebellum", "L_CB"),
    24: ("R_Cerebellum", "R_CB"),
}
MID = {37: ("L_Ammon's horn", "L_CA"), 38: ("R_Ammon's horn", "R_CA"), 45: ("L_Retrohippocampal region", "L_RHP")}


def test_effective_regions_defaults_none_and_explicit_include(scripts):
    eff = scripts["mask"].effective_regions
    default = ["mid:CA", "coarse:CB"]
    assert eff(None, None, default) == ([], default)
    assert eff(["none"], ["none"], default) == ([], [])
    # naming a default-excluded region includes it; explicit exclusions still win
    assert eff(["coarse:CB,Isocortex"], None, default) == (["coarse:CB", "Isocortex"], ["mid:CA"])
    assert eff(["Isocortex"], ["L_Isocortex"], default) == (["Isocortex"], ["L_Isocortex"])
    assert scripts["mask"].segs_needed(["Isocortex"], ["mid:CA"], "coarse") == ["coarse", "mid"]


def test_parse_stain_regions_named_bare_and_commas(scripts):
    parse = scripts["mask"].parse_stain_regions
    assert parse(None) == ({}, [])
    by, bare = parse(["NeuN=Isocortex,mid:CA", "Olfactory areas", "NeuN=mid:DG"])
    assert by == {"NeuN": ["Isocortex", "mid:CA", "mid:DG"]}
    assert bare == ["Olfactory areas"]


def test_stain_regions_defaults_per_stain(scripts):
    sr = scripts["mask"].stain_regions
    defaults = {"NeuN": ["mid:CA", "coarse:CB"]}
    # no options: only NeuN has (its default) exclusions
    assert sr("NeuN", None, None, defaults) == ([], ["mid:CA", "coarse:CB"])
    assert sr("abeta", None, None, defaults) == ([], [])
    # an exclusion for another stain leaves NeuN's defaults; stain names ignore case
    assert sr("neun", None, ["abeta=coarse:CB"], defaults) == ([], ["mid:CA", "coarse:CB"])
    assert sr("abeta", None, ["abeta=coarse:CB"], defaults) == ([], ["coarse:CB"])
    # a bare exclusion applies to stains not named, replacing their defaults
    assert sr("NeuN", None, ["coarse:CB"], defaults) == ([], ["coarse:CB"])
    # STAIN=none clears; an include of a default-excluded region wins
    assert sr("NeuN", None, ["NeuN=none"], defaults) == ([], [])
    assert sr("NeuN", ["NeuN=Isocortex,mid:CA"], None, defaults) == (
        ["Isocortex", "mid:CA"],
        ["coarse:CB"],
    )
    # bare include for every stain not named; a stain's own entry wins
    assert sr("Iba1", ["Isocortex", "NeuN=mid:DG"], None, {})[0] == ["Isocortex"]
    assert sr("NeuN", ["Isocortex", "NeuN=mid:DG"], None, {})[0] == ["mid:DG"]


def test_resolve_regions_hemispheres_atlases_and_errors(scripts):
    m = scripts["mask"]
    by_seg = {"coarse": ATLAS, "mid": MID}
    assert m.resolve_regions(["CB", "mid:CA"], "coarse", by_seg) == {"coarse": [23, 24], "mid": [37, 38]}
    assert m.resolve_regions(["L_Cerebellum", "mid:37"], "coarse", by_seg) == {"coarse": [23], "mid": [37]}
    with pytest.raises(ValueError, match="not found in the mid atlas"):
        m.resolve_regions(["mid:Thalamus"], "coarse", by_seg)
    with pytest.raises(ValueError, match="not available"):
        m.resolve_regions(["fine:CA1"], "coarse", by_seg)


def test_build_mask_include_grows_exclude_is_exact(scripts):
    m = scripts["mask"]
    atlas = np.zeros((1, 1, 20), np.int64)
    atlas[0, 0, 5:10] = 1  # Isocortex
    atlas[0, 0, 10:15] = 23  # cerebellum
    brain = np.zeros_like(atlas, bool)
    brain[0, 0, 2:18] = True
    zooms = [100.0, 100.0, 100.0]
    kept = m.build_mask(brain, zooms, {"coarse": [1]}, {}, lambda s: atlas, 100.0)
    assert np.flatnonzero(kept[0, 0]).tolist() == list(range(4, 11))  # grown by one voxel
    kept = m.build_mask(brain, zooms, {"coarse": [1, 23]}, {"coarse": [23]}, lambda s: atlas, 100.0)
    # exclusion wins with no margin; the grown inclusion still reaches past it
    assert np.flatnonzero(kept[0, 0]).tolist() == list(range(4, 10)) + [15]
    kept = m.build_mask(brain, zooms, {}, {"coarse": [23]}, lambda s: atlas, 100.0)
    assert np.flatnonzero(kept[0, 0]).tolist() == list(range(2, 10)) + [15, 16, 17]


def test_sample_labels_and_coverage(scripts):
    m = scripts["mask"]
    atlas = np.zeros((2, 4, 4), np.int64)
    atlas[:, :, :2] = 1
    atlas[:, :, 2:] = 23
    # a grid twice as coarse in x: voxel i covers atlas voxels 2i, 2i+1
    aff_atlas = np.eye(4)
    aff_coarse = np.diag([1.0, 1.0, 2.0, 1.0])
    on_coarse = m.sample_labels(atlas, aff_atlas, (2, 4, 2), aff_coarse)
    assert (on_coarse[..., 0] == 1).all() and (on_coarse[..., 1] == 23).all()
    mask = np.zeros_like(atlas, bool)
    mask[:, :, :3] = True
    rows = m.coverage_table(atlas, mask, {1: ("Isocortex", ""), 23: ("Cerebellum", ""), 5: ("HPF", "")})
    cov = {i: c for i, _, c in rows}
    assert cov[1] == 1.0 and cov[23] == 0.5 and np.isnan(cov[5])


# ----------------------------------------------------------------- seg_plan


DEFAULTS = ({"default": "gmm+n3k1", "stains": {}}, {"default": "components", "stains": {}})


def test_acenuc_defaults_to_daepeaks_and_daepeaks_needs_acenuc(scripts):
    sp = scripts["plan"]
    plan, _ = sp.resolve_seg_plan(["NeuN", "YoPro"], ["NeuN", "YoPro"], ["NeuN=acenuc"], None, *DEFAULTS)
    assert plan["NeuN"].pairs() == [("acenuc", "daepeaks")]
    assert plan["YoPro"].pairs() == [("gmm+n3k1", "components")]
    plan, _ = sp.resolve_seg_plan(
        ["NeuN"], ["NeuN"], ["NeuN=acenuc,gmm+n3k1"], ["NeuN=daepeaks,components"], *DEFAULTS
    )
    assert plan["NeuN"].pairs() == [
        ("acenuc", "daepeaks"),
        ("acenuc", "components"),
        ("gmm+n3k1", "components"),
    ]
    with pytest.raises(sp.SegPlanError, match="primary --seg_method"):
        sp.resolve_seg_plan(["NeuN"], ["NeuN"], ["NeuN=gmm+n3k1"], ["NeuN=daepeaks"], *DEFAULTS)


def test_gpu_fallback_covers_object_methods(scripts):
    sp = scripts["plan"]
    seg_d = {"default": "gmm+n3k1", "stains": {"NeuN": "acenuc"}}
    plan, _ = sp.resolve_seg_plan(["NeuN"], ["NeuN"], None, None, seg_d, DEFAULTS[1])
    sp.apply_gpu_fallback(plan, False, {"acenuc": "gmm+n3k1"}, {"daepeaks": "components"})
    assert plan["NeuN"].pairs() == [("gmm+n3k1", "components")]
    plan, _ = sp.resolve_seg_plan(["NeuN"], ["NeuN"], None, ["NeuN=daepeaks"], seg_d, DEFAULTS[1])
    with pytest.raises(sp.SegPlanError, match="needs a GPU"):
        sp.apply_gpu_fallback(plan, False, {"acenuc": "gmm+n3k1"}, {"daepeaks": "components"})


# ----------------------------------------------------------------- engine hooks


def _make_block_adapter(ti):
    """Adapter that scales each block by its core maximum (prepare_block),
    passes tiles through, and reports each block's core sum (finish_block)."""

    class BlockScaled(ti.ModelAdapter):
        out_labels = ["x"]
        store_dtype = np.float32

        def load(self, device):
            return None

        def prepare_block(self, vol, inner):
            return vol / max(float(vol[inner].max()), 1e-8)

        def predict_tiles(self, model, tiles):
            return tiles[None]

        def finish_block(self, merged, vol, brain, inner):
            return merged, {"core_sum": float(merged[(0,) + inner].sum())}

        def finalize(self, merged):
            return merged

    return BlockScaled()


def test_run_inference_block_hooks_halo_and_opener(scripts, tmp_path):
    """prepare_block / finish_block / on_records / halo_voxels / opener, end to end."""
    import dask.array as da
    from zarrnii import ZarrNii

    ti = scripts["ti"]
    img = (np.random.default_rng(4).random((1, 12, 40, 36)) * 1000).astype(np.uint16)
    path = str(tmp_path / "in.ome.zarr")
    ZarrNii.from_darr(da.from_array(img), axes_order="ZYX").to_ome_zarr(path, max_layer=0)
    # the per-block zarrnii reader, binned (1, 2, 2) as the acenuc grid is reached
    spec = dict(opener="open_zarrnii_downsampled", path=path, level=0, factors=[1, 2, 2])
    binned = np.asarray(ti.open_spec(spec))
    assert binned.shape == (1, 12, 20, 18)

    config = ti.TilingConfig(tile=8, stride=8, batch_size=4, chunk=8, n_gpus=0, halo_voxels=2)
    assert config.halo == 2
    records = []
    with ti.run_inference(
        _make_block_adapter(ti),
        spec,
        config,
        threads=2,
        tmpdir=tmp_path,
        on_records=lambda item, rec: records.append((item[0], rec)),
    ) as out:
        result = np.asarray(out)
    # every block divided by its own core maximum
    chunks = ti.plan_chunks(binned.shape, 8, 2)
    plan = ti.block_plan(binned.shape[-3:], chunks[-3:], 2)
    expected = np.zeros(binned.shape, np.float32)
    for core, outer, inner in plan:
        expected[(0,) + core] = binned[(0,) + core] / binned[(0,) + core].max()
    np.testing.assert_allclose(result, expected, rtol=1e-5)
    assert len(records) == len(plan)
    for core, rec in records:
        np.testing.assert_allclose(rec["core_sum"], expected[(0,) + core].sum(), rtol=1e-4)


def test_zarrnii_reader_matches_binned_reader(scripts, tmp_path):
    """open_zarrnii_downsampled (per block crop) == open_binned_array == ZarrNii.downsample."""
    da = pytest.importorskip("dask.array")
    from zarrnii import ZarrNii

    import zarrnii_compat as zc

    rng = np.random.default_rng(3)
    level0 = rng.integers(0, 65535, size=(1, 12, 37, 29)).astype(np.uint16)
    path = str(tmp_path / "img.ome.zarr")
    ZarrNii.from_darr(da.from_array(level0, chunks=(1, 4, 8, 8))).to_ome_zarr(path, max_layer=0)
    binned = zc.open_binned_array(path, 0, [1, 2, 2])
    per_block = zc.open_zarrnii_downsampled(path, 0, [1, 2, 2])
    whole = ZarrNii.from_file(path, level=0).downsample(factors=[1, 2, 2], spatial_dims=["z", "y", "x"]).data
    assert tuple(per_block.shape) == tuple(binned.shape) == tuple(whole.shape) == (1, 12, 18, 14)
    for sl in [
        (slice(None),),
        (slice(None), slice(3, 9), slice(5, 17), slice(1, 14)),
        (slice(None), slice(0, 12), slice(15, 18), slice(13, 14)),
    ]:
        ref = np.asarray(binned[sl])
        np.testing.assert_array_equal(np.asarray(per_block[sl]), ref)
        np.testing.assert_array_equal(np.asarray(whole[sl]), ref)


def test_exported_centre_dae_loads_strictly(scripts):
    """The shipped NeuN centre DAE loads into this MONAI's UNet (Khan lab cluster only)."""
    path = Path(
        "/nfs/khan/trainees/msalma29/MIND/spim-adapt/resources/dae/centre_dae_c1b_wmse_spimquant.pt"
    )
    if not path.exists():
        pytest.skip("centre DAE checkpoint not available here")
    net, meta = scripts["dae"].load_centre_dae(path, "cpu")
    assert meta["voxel_um_xyz"] == pytest.approx([1.95, 1.95, 2.75])
    assert {"thr", "radius_um", "plateau"} <= set(meta["readout"])
