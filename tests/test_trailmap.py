"""trailmap (mask method): TRAILMAP's 3D U-Net, the conversion of its Keras
weights, and its centre-only output in the tiled-inference engine.

Uses a small synthetic Keras file with random weights, so nothing is
downloaded; needs torch and h5py.  Run with `pixi run -e dev pytest`.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

torch = pytest.importorskip("torch")
h5py = pytest.importorskip("h5py")


def _find_repo_root(start: Path) -> Path:
    current = start.resolve()
    for candidate in [current, *current.parents]:
        if (candidate / "pyproject.toml").exists():
            return candidate
    raise RuntimeError("Could not locate repository root from test path")


SCRIPTS_DIR = _find_repo_root(Path(__file__).parent) / "spimquant/workflow/scripts"


@pytest.fixture(scope="module")
def mods():
    sys.path.insert(0, str(SCRIPTS_DIR))
    import import_trailmap_model
    import seg_plan
    import tiled_inference
    import trailmap
    import trailmap_arch

    yield dict(
        arch=trailmap_arch,
        imp=import_trailmap_model,
        plan=seg_plan,
        engine=tiled_inference,
        trailmap=trailmap,
    )
    sys.path.remove(str(SCRIPTS_DIR))


# ----------------------------------------------------------------- Keras file


def keras_layers(arch, first=0):
    """model_config layers of TRAILMAP's network, as Keras 2.2.4 writes them.
    `first` offsets the numbers in the names, as in a session with other models."""
    layers = []

    def add(cls, base, n, inputs, **config):
        n += first
        name = base if n == 0 else f"{base}_{n}"
        layers.append(
            dict(
                class_name=cls,
                name=name,
                config=config,
                inbound_nodes=[[[i, 0, 0, {}] for i in inputs]] if inputs else [],
            )
        )
        return name

    def double_conv(x, n, padding):
        for i in (n, n + 1):
            x = add("Conv3D", "conv3d", i, [x], activation="relu", padding=padding)
            x = add("BatchNormalization", "batch_normalization", i, [x], epsilon=1e-3)
        return x

    x = add("InputLayer", "input", 1, [])
    skips = []
    for level in range(3):
        x = double_conv(x, 2 * level, "same")
        skips.append(x)
        x = add("MaxPooling3D", "max_pooling3d", level, [x])
    x = double_conv(x, 6, "same")
    for level, crop in enumerate(arch.SKIP_CROPS):
        x = add("Conv3DTranspose", "conv3d_transpose", level, [x], activation="relu")
        skip = skips.pop()
        if crop:
            skip = add(
                "Cropping3D", "cropping3d", level - 1, [skip], cropping=[[crop] * 2] * 3
            )
        x = add("Concatenate", "concatenate", level, [x, skip])
        x = double_conv(x, 8 + 2 * level, "valid")
    add("Conv3D", "conv3d", 14, [x], activation="sigmoid", padding="valid")
    return layers


def write_keras(path, arch, layers, seed=0):
    """A Keras .hdf5 of `layers` with random weights; returns {layer: weights}."""
    rng = np.random.default_rng(seed)
    out = [o for _, o in arch.CONVS]
    shapes = {
        "Conv3D": [dict(kernel=(3, 3, 3, i, o), bias=(o,)) for i, o in arch.CONVS]
        + [dict(kernel=(1, 1, 1, 64, 1), bias=(1,))],
        "Conv3DTranspose": [dict(kernel=(2, 2, 2, c, c), bias=(c,)) for c in arch.UPS],
        "BatchNormalization": [
            {k: (o,) for k in ("gamma", "beta", "moving_mean", "moving_variance")}
            for o in out
        ],
    }
    written = {}
    with h5py.File(path, "w") as f:
        f.attrs["model_config"] = json.dumps(
            {"class_name": "Model", "config": {"layers": layers}}
        )
        root = f.create_group("model_weights")
        for layer in layers:
            group = root.create_group(layer["name"])
            names = []
            spec = shapes.get(layer["class_name"])
            if spec:
                w = {
                    k: rng.random(s, dtype=np.float32) * 0.1
                    for k, s in spec.pop(0).items()
                }
                written[layer["name"]] = w
                for k, v in w.items():
                    names.append(f"{layer['name']}/{k}:0")
                    group[names[-1]] = v
            group.attrs["weight_names"] = [n.encode() for n in names]
    return written


@pytest.fixture(scope="module")
def keras_file(mods, tmp_path_factory):
    path = tmp_path_factory.mktemp("trailmap") / "model.hdf5"
    # numbered from 5: the conversion must go by order, not by name
    layers = keras_layers(mods["arch"], first=5)
    return path, write_keras(path, mods["arch"], layers)


@pytest.fixture(scope="module")
def checkpoint(mods, keras_file, tmp_path_factory):
    path = tmp_path_factory.mktemp("trailmap_pt") / "trailmap.pt"
    torch.save(mods["arch"].convert_keras(keras_file[0]), path)
    return path


def test_conversion_places_and_transposes_every_weight(mods, keras_file):
    path, written = keras_file
    state = mods["arch"].convert_keras(path)
    # Conv3D: Keras (z, y, x, in, out) -> torch (out, in, z, y, x)
    k = written["conv3d_6"]["kernel"]  # the second conv, 32 -> 64
    got = state["convs.1.weight"].numpy()
    assert got.shape == (64, 32, 3, 3, 3)
    assert got[40, 7, 0, 1, 2] == k[0, 1, 2, 7, 40]
    # Conv3DTranspose: Keras (z, y, x, out, in) -> torch (in, out, z, y, x)
    k = written["conv3d_transpose_7"]["kernel"]
    assert state["ups.2.weight"].numpy()[90, 3, 0, 1, 0] == k[0, 1, 0, 3, 90]
    bn = written["batch_normalization_18"]
    for ours, theirs in [
        ("weight", "gamma"),
        ("bias", "beta"),
        ("running_mean", "moving_mean"),
        ("running_var", "moving_variance"),
    ]:
        assert np.array_equal(state[f"norms.13.{ours}"].numpy(), bn[theirs])
    assert np.array_equal(state["head.bias"].numpy(), written["conv3d_19"]["bias"])


def _swap_concat(layers):
    next(la for la in layers if la["class_name"] == "Concatenate")["inbound_nodes"][
        0
    ].reverse()


def _change_padding(layers):
    [la for la in layers if la["class_name"] == "Conv3D"][9]["config"][
        "padding"
    ] = "same"


@pytest.mark.parametrize("change", [_swap_concat, _change_padding])
def test_conversion_rejects_another_architecture(mods, tmp_path, change):
    """Both leave every weight shape as it was, so only the config shows them."""
    layers = keras_layers(mods["arch"])
    change(layers)
    write_keras(tmp_path / "m.hdf5", mods["arch"], layers)
    with pytest.raises(ValueError, match="architecture"):
        mods["arch"].convert_keras(tmp_path / "m.hdf5")


def test_sha256_check(mods, tmp_path):
    f = tmp_path / "f"
    f.write_bytes(b"abc")
    good = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    mods["imp"].check_sha256(f, good)
    mods["imp"].check_sha256(f, None)
    with pytest.raises(ValueError, match="sha256"):
        mods["imp"].check_sha256(f, "0" * 64)


# ----------------------------------------------------------------- network


def test_network_predicts_the_central_36(mods, checkpoint):
    net = mods["arch"].load_trailmap(checkpoint, torch.device("cpu"))
    assert not net.training
    assert all(not p.requires_grad for p in net.parameters())
    with torch.no_grad():
        assert net(torch.rand(1, 1, 64, 64, 64)).shape == (1, 1, 36, 36, 36)


def test_concatenation_order_is_upsampled_then_skip(mods, checkpoint):
    """The first decoder conv sees 512 upsampled channels, then the 256 of the
    skip (the last encoder level's norm, uncropped)."""
    net = mods["arch"].load_trailmap(checkpoint, torch.device("cpu"))
    seen = {}
    net.convs[8].register_forward_pre_hook(lambda m, a: seen.update(joined=a[0]))
    net.norms[5].register_forward_hook(lambda m, a, out: seen.update(skip=out))
    with torch.no_grad():
        net(torch.rand(1, 1, 64, 64, 64))
    assert seen["joined"].shape[1] == 768
    assert torch.equal(seen["joined"][:, 512:], seen["skip"])


def test_predict_tiles_scales_and_fills_only_the_centre(mods):
    t = mods["trailmap"]
    seen = {}

    def net(x):
        seen["x"] = x
        return torch.zeros(x.shape[0], 1, 36, 36, 36)  # logit 0: p = 0.5

    tiles = torch.full((2, 64, 64, 64), 65535.0)
    out = t.Trailmap("unused").predict_tiles(net, tiles)
    assert seen["x"].shape == (2, 1, 64, 64, 64) and (seen["x"] == 1).all()
    assert out.shape == (1, 2, 64, 64, 64) and out.dtype == torch.uint8
    c = slice(14, 50)
    assert (out[0, :, c, c, c] == 50).all()
    assert int((out > 0).sum()) == 2 * 36**3


def test_finish_block_zeroes_outside_brain(mods):
    merged = np.full((1, 4, 4, 4), 73, np.uint8)
    brain = np.zeros((4, 4, 4), bool)
    brain[:2] = True
    stored, records = (
        mods["trailmap"].Trailmap("x").finish_block(merged, None, brain, None)
    )
    assert records is None and stored.dtype == np.uint8
    assert (stored[0, :2] == 73).all() and (stored[0, 2:] == 0).all()


# ----------------------------------------------------------------- engine


@pytest.mark.parametrize("shape", [(200, 150, 128), (90, 260, 131), (64, 129, 300)])
def test_centres_cover_every_voxel_across_blocks(mods, shape):
    """Every voxel at least 14 from the volume's faces gets its own centre
    prediction. The rim stays 0, except at the far end of an axis whose last
    block is thinner than a tile: the engine edge-pads that one, so part of its
    rim is predicted too."""
    t, e = mods["trailmap"], mods["engine"]
    chunk = 100
    vol = np.random.default_rng(0).integers(1, 200, shape).astype(np.float32)
    halo = t.TILE - t.STRIDE
    chunks = e.plan_chunks((1,) + shape, chunk, halo)

    def identity_centre(tiles):  # each tile predicts its own centre's values
        c = slice(t.MARGIN, t.TILE - t.MARGIN)
        return t.centre_only(tiles[:, c, c, c].to(torch.uint8), t.TILE)[None]

    result = np.zeros(shape, np.uint8)
    written = np.zeros(shape, int)
    for core, outer, inner in e.block_plan(shape, chunks[1:], halo):
        out = e.predict_block(
            vol[outer],
            identity_centre,
            n_out=1,
            device=torch.device("cpu"),
            tile=t.TILE,
            stride=t.STRIDE,
            batch_size=8,
            merge_mode="max",
            tile_dtype=np.uint8,
        )
        result[core] = out[0][inner]
        written[core] += 1
    assert (written == 1).all()
    rim = tuple(slice(t.MARGIN, n - t.MARGIN) for n in shape)
    assert np.array_equal(result[rim], vol[rim].astype(np.uint8))
    assert ((result == vol) | (result == 0)).all()
    for axis in range(3):
        assert (np.moveaxis(result, axis, 0)[: t.MARGIN] == 0).all()


def test_default_block_is_covered_exactly_once(mods):
    """A 512^3 block with its halo is a whole number of strides: every voxel of
    its core comes from the centre of exactly one tile."""
    t, e = mods["trailmap"], mods["engine"]
    halo = t.TILE - t.STRIDE
    count = np.zeros(512 + 2 * halo, int)
    for o in e.tile_origins(len(count), t.TILE, t.STRIDE):
        count[o + t.MARGIN : o + t.TILE - t.MARGIN] += 1
    assert (count[halo:-halo] == 1).all()


# ----------------------------------------------------------------- grid, plan


@pytest.mark.parametrize(
    "voxel_zyx, warns",
    [
        ([3.0, 4.0625, 4.0625], False),  # TRAILMAP's training data
        ([4.0, 3.25, 3.25], False),  # 4x lightsheet, x-y binned 2 x 2
        ([4.0, 1.625, 1.625], True),  # 4x lightsheet, level 0
        ([8.0, 3.25, 3.25], True),  # its Imaris level 1
    ],
)
def test_voxel_mismatch(mods, voxel_zyx, warns):
    assert (mods["trailmap"].voxel_mismatch(voxel_zyx) is not None) == warns


def test_default_grid_is_reached_from_4x_pyramids(mods):
    import yaml

    from acenuc import grid_plan

    with open(SCRIPTS_DIR.parents[1] / "config/snakebids.yml") as f:
        cfg = yaml.safe_load(f)
    target, start = cfg["trailmap_voxel_um"][::-1], cfg["trailmap_level"]
    kw = dict(tol=cfg["trailmap_voxel_tol"], name="trailmap")
    # Imaris pyramids halve z too, so level 1 is too coarse in z
    for z, fz in [(4.0, 1), (2.75, 1), (2.0, 2)]:
        imaris = {0: [z, 1.625, 1.625], 1: [2 * z, 3.25, 3.25]}
        if z == 2.0:  # except here: level 1 is already 4 x 3.25 x 3.25
            assert grid_plan(imaris, target, start, **kw) == (1, [1, 1, 1])
            imaris.pop(1)
        assert grid_plan(imaris, target, start, **kw) == (0, [fz, 2, 2])
    xy_only = {0: [4.0, 1.625, 1.625], 1: [4.0, 3.25, 3.25]}
    assert grid_plan(xy_only, target, start, **kw) == (1, [1, 1, 1])
    with pytest.raises(ValueError, match="trailmap"):
        grid_plan({0: [10.0, 10.0, 10.0]}, target, start, **kw)


def test_seg_plan_trailmap_has_no_objects_unless_asked(mods):
    p = mods["plan"]
    defaults = (
        {"default": "gmm+n3k1", "stains": {}},
        {"default": "components", "stains": {}},
    )
    stains = ["TH", "YoPro"]
    plan, _ = p.resolve_seg_plan(stains, stains, ["TH=trailmap"], None, *defaults)
    assert plan["TH"].seg_methods == ["trailmap"]
    assert plan["TH"].object_methods == ["none"] and not plan["TH"].has_objects
    assert plan["YoPro"].object_methods == ["components"]
    plan, _ = p.resolve_seg_plan(
        stains, stains, ["TH=trailmap"], ["TH=components"], *defaults
    )
    assert plan["TH"].object_methods == ["components"]
    assert not p.object_applies("trailmap", "daepeaks")
