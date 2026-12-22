"""The per-stain object table every object method writes (object_table.py)."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest
import yaml


def _find_repo_root(start: Path) -> Path:
    current = start.resolve()
    for candidate in [current, *current.parents]:
        if (candidate / "pyproject.toml").exists():
            return candidate
    raise RuntimeError("Could not locate repository root from test path")


ROOT = _find_repo_root(Path(__file__).parent)
sys.path.insert(0, str(ROOT / "spimquant/workflow/scripts"))

from object_table import (  # noqa: E402
    LABEL_COLUMNS,
    METHOD_COLUMNS,
    ObjectTableError,
    ObjectTableWriter,
    check_table,
    method_column,
    min_voxels,
    schema,
    standardize,
    write_sidecar,
)
from seg_plan import OBJECT_METHODS  # noqa: E402

PROPS = {"centroid": "pos", "area": "nvoxels"}
CORE = ["pos_x", "pos_y", "pos_z", "nvoxels", "volume", *LABEL_COLUMNS]


@pytest.fixture(scope="module")
def config():
    with open(ROOT / "spimquant/config/snakebids.yml") as f:
        return yaml.safe_load(f)


def test_every_object_method_declares_its_columns():
    assert set(OBJECT_METHODS) - {"none"} == set(METHOD_COLUMNS)


def test_every_method_column_is_described(config):
    descriptions = config["column_descriptions"]
    for col in CORE:
        assert col in descriptions, col
    for method, cols in METHOD_COLUMNS.items():
        for c in cols or ():
            assert method_column(method, c) in descriptions, (method, c)


def test_config_names_match_core():
    assert schema("components", PROPS).names == CORE


@pytest.mark.parametrize("method", ["watershed", "daepeaks"])
def test_schema_core_then_prefixed(method):
    names = schema(method, PROPS).names
    assert names[: len(CORE)] == CORE
    assert names[len(CORE) :] == [f"{method}_{c}" for c in METHOD_COLUMNS[method]]
    check_table(names, method, PROPS)


def test_undeclared_column_rejected():
    with pytest.raises(ObjectTableError):
        schema("daepeaks", PROPS, ["elongation"])
    with pytest.raises(ObjectTableError):
        schema("nosuchmethod", PROPS)


def test_writer_round_trip(tmp_path):
    path = tmp_path / "t.parquet"
    with ObjectTableWriter(
        path,
        stain="NeuN",
        seg_method="acenuc",
        object_method="daepeaks",
        output_properties=PROPS,
        voxel_volume_mm3=2e-9,
    ) as w:
        w.write(np.ones((2, 3)), [10, 20], heat=[0.5, 0.6], p_ace=[0.9, 0.8])
        w.write(np.zeros((0, 3)), [], heat=[], p_ace=[])
        assert w.n_objects == 2
    df = pq.read_table(path).to_pandas()
    assert list(df.columns) == CORE + ["daepeaks_heat", "daepeaks_p_ace"]
    np.testing.assert_allclose(df["volume"], [2e-8, 4e-8])
    assert set(df["stain"]) == {"NeuN"}
    assert set(df["object_method"]) == {"daepeaks"}
    assert pq.ParquetFile(path).metadata.row_group(0).column(0).compression == "ZSTD"


def test_writer_buffers_blocks_into_row_groups(tmp_path):
    """Many small blocks make a few large row groups, not one per block."""
    path = tmp_path / "t.parquet"
    with ObjectTableWriter(
        path,
        stain="NeuN",
        seg_method="acenuc",
        object_method="daepeaks",
        output_properties=PROPS,
        voxel_volume_mm3=1.0,
        row_group_rows=100,
    ) as w:
        for i in range(250):
            w.write(np.full((1, 3), i), [i], heat=[0.0], p_ace=[0.0])
    meta = pq.ParquetFile(path).metadata
    assert meta.num_rows == 250
    assert meta.num_row_groups == 3
    df = pq.read_table(path).to_pandas()
    np.testing.assert_array_equal(df["pos_x"], np.arange(250))


def test_writer_requires_declared_columns(tmp_path):
    with ObjectTableWriter(
        tmp_path / "t.parquet",
        stain="Iba1",
        seg_method="gmm+n3k1",
        object_method="daepeaks",
        output_properties=PROPS,
        voxel_volume_mm3=1.0,
    ) as w:
        with pytest.raises(ObjectTableError):
            w.write(np.ones((1, 3)), [1], heat=[0.5])
        with pytest.raises(ObjectTableError):
            w.write(np.ones((1, 3)), [1], heat=[0.5], p_ace=[0.5], extra=[1])


def test_standardize_components_passes_extra_props():
    df = pd.DataFrame(
        {
            "pos_x": [1.0],
            "pos_y": [2.0],
            "pos_z": [3.0],
            "nvoxels": [8],
            "equivalent_diameter": [2.0],
        }
    )
    out = standardize(df, "Abeta", "lantern", "components", PROPS, 1e-9)
    assert list(out.columns) == CORE + ["components_equivalent_diameter"]
    assert out["volume"].iloc[0] == pytest.approx(8e-9)
    check_table(list(out.columns), "components", PROPS)


def test_check_table_rejects_unprefixed():
    with pytest.raises(ObjectTableError):
        check_table(CORE + ["elongation"], "watershed", PROPS)


def test_sidecar(tmp_path, config):
    names = schema("watershed", PROPS).names
    path = tmp_path / "t.json"
    write_sidecar(
        path,
        names,
        config["column_descriptions"],
        stain="Iba1",
        seg_method="gmm+n3k1",
        object_method="watershed",
        voxel_size_um=[2.0, 2.0, 4.0],
        n_objects=5,
        parameters={"h": np.float64(1.5), "noise_sd": float("nan")},
    )
    side = json.loads(path.read_text())
    assert side["ObjectMethod"] == "watershed"
    assert side["ObjectCount"] == 5
    assert side["Parameters"] == {"h": 1.5, "noise_sd": None}
    assert side["MethodColumns"] == names[len(CORE) :]
    assert side["volume"]["Units"] == "mm^3"
    assert side["watershed_elongation"]["Units"] == "ratio"


@pytest.mark.parametrize(
    "voxel, n",
    [
        ((0.975, 0.975, 2.75), 20),  # 2.61 um^3
        ((1.625, 1.625, 4.0), 5),  # 10.6 um^3
        ((5.0, 5.0, 2.0), 1),  # exactly the minimum
        ((10.0, 10.0, 10.0), 1),  # one voxel is already larger
    ],
)
def test_min_voxels_is_the_same_volume_on_every_grid(voxel, n):
    assert min_voxels(50, voxel) == n


def test_one_object_size_filter_for_every_stain(config):
    assert config["object_min_volume_um3"] == 50
    for old in ("regionprop_filters", "stain_defaults", "instance_min_volume_um3"):
        assert old not in config
