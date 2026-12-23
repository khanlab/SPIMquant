"""cellseg3d (mask method): CellSeg3D's networks as tiled-inference adapters.

Uses randomly initialised networks, so no weights are downloaded; needs torch
and MONAI.  Run with `pixi run -e dev pytest`.
"""

import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

torch = pytest.importorskip("torch")
pytest.importorskip("monai")


def _find_repo_root(start: Path) -> Path:
    current = start.resolve()
    for candidate in [current, *current.parents]:
        if (candidate / "pyproject.toml").exists():
            return candidate
    raise RuntimeError("Could not locate repository root from test path")


ROOT = _find_repo_root(Path(__file__).parent)
SCRIPTS_DIR = ROOT / "spimquant/workflow/scripts"
VARIANTS = ("segresnet", "swinunetr", "wnet3d")
CPU = torch.device("cpu")


@pytest.fixture(scope="module")
def mods():
    sys.path.insert(0, str(SCRIPTS_DIR))
    import cellseg3d
    import seg_plan

    yield dict(cs=cellseg3d, plan=seg_plan)
    sys.path.remove(str(SCRIPTS_DIR))


@pytest.fixture(scope="module")
def config():
    return yaml.safe_load((ROOT / "spimquant/config/snakebids.yml").read_text())


@pytest.fixture(scope="module", params=VARIANTS)
def checkpoint(request, tmp_path_factory, mods):
    """(variant, path, network): a plain state dict, as published; WNet3D's
    also has the decoder that inference does not use."""
    variant = request.param
    torch.manual_seed(0)
    net = mods["cs"].build_network(variant)
    state = dict(net.state_dict())
    if variant == "wnet3d":
        state["decoder.in_b.module.0.weight"] = torch.zeros(2)
    path = tmp_path_factory.mktemp(variant) / "weights.pth"
    torch.save(state, path)
    return variant, path, net


def test_load_is_strict(mods, checkpoint, tmp_path):
    variant, path, ref = checkpoint
    net = mods["cs"].load_cellseg3d(variant, path, CPU)
    assert not net.training
    assert all(not p.requires_grad for p in net.parameters())
    for k, v in ref.state_dict().items():
        assert torch.equal(net.state_dict()[k], v), k
    state = torch.load(path, weights_only=True)
    state["unexpected"] = torch.zeros(1)
    torch.save(state, tmp_path / "bad.pth")
    with pytest.raises(RuntimeError, match="unexpected"):
        mods["cs"].load_cellseg3d(variant, tmp_path / "bad.pth", CPU)


def test_predict_tiles_shape_and_range(mods, checkpoint):
    variant, path, _ = checkpoint
    adapter = mods["cs"].CellSeg3D(variant, path)
    net = adapter.load(CPU)
    out = adapter.predict_tiles(net, torch.rand(2, 64, 64, 64) * 1000)
    assert out.shape == (1, 2, 64, 64, 64)
    assert out.dtype == torch.float32
    assert 0.0 <= float(out.min()) and float(out.max()) <= 1.0
    assert adapter.out_labels == [f"cellseg3d+{variant}"]


def test_networks_see_z_last(mods):
    """The tile's z axis is the tensor's last, and the output is turned back."""
    seen = []

    def net(x):
        seen.append(x)
        return x

    tiles = torch.arange(4 * 5 * 6, dtype=torch.float32).reshape(1, 4, 5, 6)
    out = mods["cs"].tile_probability("segresnet", net, tiles)
    assert seen[0].shape == (1, 1, 6, 5, 4)
    assert torch.equal(out, mods["cs"].clip_quantiles(tiles).sigmoid())


def test_wnet_probability_is_softmax_channel_1(mods):
    def net(x):
        return torch.cat([torch.zeros_like(x), torch.full_like(x, 2.0)], 1)

    out = mods["cs"].tile_probability("wnet3d", net, torch.rand(1, 4, 4, 4))
    assert torch.allclose(out, torch.tensor(2.0).sigmoid())


def test_normalisation_is_per_tile(mods):
    x = torch.stack([torch.arange(1000.0), torch.arange(1000.0) * 5 + 7])
    x = x.reshape(2, 1, 10, 10, 10)
    r = mods["cs"].rescale_0_100(x)
    assert torch.allclose(r.flatten(1).min(1).values, torch.zeros(2))
    assert torch.allclose(r.flatten(1).max(1).values, torch.full((2,), 100.0))
    # clipped to the quantiles, not rescaled
    c = mods["cs"].clip_quantiles(x)
    assert torch.allclose(c[0].max(), torch.tensor(989.01))
    assert torch.equal(c[:, :, 5], x[:, :, 5])
    # a flat (empty) tile does not divide by zero
    assert torch.equal(
        mods["cs"].rescale_0_100(torch.full((1, 1, 4, 4, 4), 9.0)),
        torch.zeros(1, 1, 4, 4, 4),
    )


VOXEL = (2.75, 1.95, 1.95)


def _blobs(shape, seed=0, amplitude=40.0, background=300.0, noise=5.0):
    """Nuclei-like gaussian blobs on a background, with white noise."""
    from scipy import ndimage as ndi

    rng = np.random.default_rng(seed)
    v = np.zeros(shape, np.float32)
    v[tuple(rng.integers(0, n, np.prod(shape) // 4000) for n in shape)] = 1
    v = ndi.gaussian_filter(v, (1.2, 1.7, 1.7))
    v *= amplitude / v.max()
    return (background + v + rng.normal(0, noise, shape)).astype(np.float32)


def test_local_contrast_removes_scale_and_offset(mods):
    v = _blobs((64, 96, 96))
    a = mods["cs"].local_contrast(v, VOXEL, 25.0)
    b = mods["cs"].local_contrast(v * 3 + 1000, VOXEL, 25.0)
    assert a.dtype == np.float32 and a.shape == v.shape
    np.testing.assert_allclose(a, b, atol=0.5)
    assert abs(a.mean() - mods["cs"].LC_MEAN) < 5


def test_local_contrast_does_not_stretch_noise(mods):
    """Pure noise gets at most 1/sqrt(2) of the target sd; constant air stays flat."""
    noise = _blobs((64, 96, 96), amplitude=0.0)
    out = mods["cs"].local_contrast(noise, VOXEL, 25.0)
    assert out.std() < 0.75 * mods["cs"].LC_SD
    flat = mods["cs"].local_contrast(np.zeros((64, 70, 65), np.float32), VOXEL, 25.0)
    assert np.isfinite(flat).all()
    assert np.allclose(flat, mods["cs"].LC_MEAN)


def test_local_contrast_has_no_block_seams(mods):
    """A block with its halo gives the whole image's values on core + overlap."""
    cs, overlap = mods["cs"], 16
    halo = cs.local_contrast_halo(VOXEL, 25.0, overlap)
    assert halo == 64
    v = _blobs((70, 80, 384))
    v += np.linspace(0, 200, v.shape[2], dtype=np.float32)  # uneven background
    v[..., 200:] *= 1.5
    whole = cs.local_contrast(v, VOXEL, 25.0)
    block = cs.local_contrast(v[..., 192 - halo :], VOXEL, 25.0)
    np.testing.assert_allclose(
        block[..., halo - overlap :], whole[..., 192 - overlap :], atol=0.5
    )


def test_prepare_block_only_with_local_contrast(mods):
    v = _blobs((16, 32, 32))
    assert mods["cs"].CellSeg3D("wnet3d", "unused").prepare_block(v, None) is v
    on = mods["cs"].CellSeg3D("segresnet", "unused", VOXEL, 25.0)
    assert not np.allclose(on.prepare_block(v, None), v)


def test_finish_block_zeroes_outside_brain_as_uint8(mods):
    adapter = mods["cs"].CellSeg3D("segresnet", "unused")
    merged = np.full((1, 4, 4, 4), 0.734, np.float32)
    brain = np.zeros((4, 4, 4), bool)
    brain[:2] = True
    stored, records = adapter.finish_block(merged, None, brain, None)
    assert records is None
    assert stored.dtype == np.uint8 and stored.shape == merged.shape
    assert (stored[0, :2] == 73).all() and (stored[0, 2:] == 0).all()


@pytest.mark.parametrize(
    "scales, level, factors, warns",
    [
        # Imaris pyramid (z halved too): level 0 binned 2 x 2 in x-y
        ({0: (2.75, 0.975, 0.975), 1: (5.5, 1.95, 1.95)}, 0, [1, 2, 2], False),
        # x-y-only pyramid: level 1 as is
        ({0: (2.75, 0.975, 0.975), 1: (2.75, 1.95, 1.95)}, 1, [1, 1, 1], False),
        # cannot be reached: the closest, with a warning
        ({0: (4.0, 1.625, 1.625), 1: (8.0, 3.25, 3.25)}, 0, [1, 1, 1], True),
    ],
)
def test_choose_grid(mods, scales, level, factors, warns):
    got = mods["cs"].choose_grid(scales, (2.75, 1.95, 1.95), 1)
    assert got[:2] == (level, factors)
    assert (got[2] is not None) == warns


def test_seg_plan_and_config_know_every_variant(mods, config):
    p = mods["plan"]
    names = [f"cellseg3d+{v}" for v in VARIANTS]
    plan, _ = p.resolve_seg_plan(
        ["NeuN"],
        ["NeuN"],
        ["NeuN=" + ",".join(names)],
        None,
        {"default": "gmm+n3k1", "stains": {}},
        {"default": "components", "stains": {}},
    )
    assert plan["NeuN"].seg_methods == names
    assert plan["NeuN"].object_methods == ["components"]
    assert p.object_applies(names[0], "watershed")
    assert not p.object_applies(names[0], "daepeaks")
    for bad in ("cellseg3d", "cellseg3d+", "cellseg3d+unet", "cellseg3d+segresnet2"):
        assert not p.is_seg_method(bad)
    models = config["models"]["cellseg3d"]
    assert set(models["variants"]) == set(VARIANTS)
    assert set(config["cellseg3d_mask_threshold"]) == set(VARIANTS)
    assert set(config["cellseg3d_local_contrast"]) == set(VARIANTS)
    assert set(names) <= set(config["gpu_seg_method_fallbacks"])
    p.check_model_roles(config["models"])
