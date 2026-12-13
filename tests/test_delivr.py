"""delivr (mask method): the DELiVR c-Fos network as a tiled-inference adapter.

Uses a randomly initialised network of the published architecture, so no
weights are downloaded; needs torch and MONAI.  Run with
`pixi run -e dev pytest`.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("monai")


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
    import delivr
    import seg_plan

    yield dict(delivr=delivr, plan=seg_plan)
    sys.path.remove(str(SCRIPTS_DIR))


@pytest.fixture(scope="module")
def checkpoint(tmp_path_factory, mods):
    """A checkpoint laid out like the published one: {"state_dict": ...} with
    DataParallel's ``module.`` prefix on every key."""
    torch.manual_seed(0)
    net = mods["delivr"].build_delivr()
    path = tmp_path_factory.mktemp("delivr") / "inference_weights.tar"
    torch.save(
        {"state_dict": {f"module.{k}": v for k, v in net.state_dict().items()}}, path
    )
    return path, net


def test_state_dict_strips_dataparallel_prefix(mods):
    d = mods["delivr"]
    w = torch.zeros(1)
    assert d.delivr_state_dict({"state_dict": {"module.a.b": w}}) == {"a.b": w}
    assert d.delivr_state_dict({"a.b": w}) == {"a.b": w}


def test_load_matches_saved_network(mods, checkpoint):
    path, ref = checkpoint
    net = mods["delivr"].load_delivr(path, torch.device("cpu"))
    assert not net.training
    assert all(not p.requires_grad for p in net.parameters())
    for k, v in ref.state_dict().items():
        assert torch.equal(net.state_dict()[k], v), k


def test_predict_tiles_shape_and_range(mods, checkpoint):
    d = mods["delivr"]
    path, _ = checkpoint
    adapter = d.Delivr(path)
    net = adapter.load(torch.device("cpu"))
    tiles = torch.rand(2, 32, 32, 32) * 1000
    out = adapter.predict_tiles(net, tiles)
    assert out.shape == (1, 2, 32, 32, 32)
    assert out.dtype == torch.float32
    assert 0.0 <= float(out.min()) and float(out.max()) <= 1.0


def test_finish_block_zeroes_outside_brain_as_uint8(mods):
    adapter = mods["delivr"].Delivr("unused")
    merged = np.full((1, 4, 4, 4), 0.734, np.float32)
    brain = np.zeros((4, 4, 4), bool)
    brain[:2] = True
    stored, records = adapter.finish_block(merged, None, brain, None)
    assert records is None
    assert stored.dtype == np.uint8 and stored.shape == merged.shape
    assert (stored[0, :2] == 73).all() and (stored[0, 2:] == 0).all()


@pytest.mark.parametrize(
    "voxel_zyx, warns",
    [
        ([4.0, 1.625, 1.625], False),  # 4x lightsheet, level 0
        ([6.0, 1.62, 1.62], False),  # DELiVR's training data
        ([8.0, 3.25, 3.25], True),  # level 1
    ],
)
def test_voxel_mismatch(mods, voxel_zyx, warns):
    assert (mods["delivr"].voxel_mismatch(voxel_zyx) is not None) == warns


def test_seg_plan_accepts_delivr_with_generic_objects(mods):
    p = mods["plan"]
    assert p.is_seg_method("delivr")
    plan, _ = p.resolve_seg_plan(
        ["cFos", "YoPro"],
        ["cFos"],
        ["cFos=delivr"],
        None,
        {"default": "gmm+n3k1", "stains": {}},
        {"default": "components", "stains": {}},
    )
    assert plan["cFos"].seg_methods == ["delivr"]
    assert plan["cFos"].object_methods == ["components"]
    assert p.object_applies("delivr", "watershed")
    assert not p.object_applies("delivr", "daepeaks")
