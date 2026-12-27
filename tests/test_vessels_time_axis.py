"""The vessel scripts on a mask with a time axis (t, c, z, y, x), as SPIMprep
writes its images, give what they give without it."""

import runpy
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import zarr
from zarrnii import ZarrNii

SCRIPTS = Path(__file__).parents[1] / "spimquant" / "workflow" / "scripts"
SCALE = [0.005, 0.004, 0.003]  # z, y, x in mm


def _write_mask(path, mask, n_time):
    """An OME-Zarr of *mask* (z, y, x), without a time axis if n_time is 0."""
    lead = (n_time, 1) if n_time else (1,)
    group = zarr.open_group(str(path), mode="w", zarr_format=3)
    data = np.broadcast_to(mask, lead + mask.shape)
    group.create_array("0", data=data.copy(), chunks=(1,) * len(lead) + (24, 24, 24))
    axes = [{"name": "t", "type": "time"}] if n_time else []
    axes += [{"name": "c", "type": "channel"}]
    axes += [{"name": a, "type": "space", "unit": "millimeter"} for a in "zyx"]
    scale = [{"type": "scale", "scale": [1.0] * len(lead) + SCALE}]
    datasets = [{"path": "0", "coordinateTransformations": scale}]
    group.attrs["ome"] = {
        "version": "0.5",
        "multiscales": [{"name": "mask", "axes": axes, "datasets": datasets}],
        "omero": {"channels": [{"label": "CD31", "color": "FFFFFF"}]},
    }


def _run(script, inputs, outputs):
    smk = SimpleNamespace(
        input=SimpleNamespace(**{k: str(v) for k, v in inputs.items()}),
        output=SimpleNamespace(**{k: str(v) for k, v in outputs.items()}),
        params=SimpleNamespace(overlap_depth=8),
        config={"dask_scheduler": "threads", "zarrnii_out_kwargs": {}},
        resources=SimpleNamespace(mem_mb=2000),
        threads=2,
    )
    runpy.run_path(str(SCRIPTS / script), {"snakemake": smk}, "__main__")


def _run_all(folder, mask, n_time):
    folder.mkdir()
    files = {n: folder / f"{n}.ome.zarr" for n in ("mask", "dist", "skeleton")}
    graph = folder / "graph.parquet"
    _write_mask(files["mask"], mask, n_time)
    mask_in = {"mask": files["mask"]}
    _run("signed_distance_transform.py", mask_in, {"dist": files["dist"]})
    _run("skeletonize_vessels_mask.py", mask_in, {"mask": files["skeleton"]})
    _run(
        "skeleton_graph_from_sdt.py",
        {"skeleton": files["skeleton"], "sdt": files["dist"]},
        {"graph_parquet": graph},
    )
    return (
        ZarrNii.from_file(str(files["dist"])),
        ZarrNii.from_file(str(files["skeleton"])),
        pd.read_parquet(graph),
    )


@pytest.fixture
def mask(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    mask = np.zeros((48, 50, 52), np.uint8)
    mask[34:39, 5:45, 34:39] = 100  # crosses a chunk border
    mask[35:38, 34:37, 8:46] = 100
    return mask


def test_time_axis_gives_the_same_result(tmp_path, mask):
    dist, skeleton, graph = _run_all(tmp_path / "czyx", mask, 0)
    dist_t, skeleton_t, graph_t = _run_all(tmp_path / "tczyx", mask, 1)

    d = np.asarray(dist.data)
    assert d[0][mask > 0].max() < 0 < d[0][mask == 0].min()
    assert np.asarray(skeleton.data).any()
    assert len(graph) > 0

    for a, b in ((dist, dist_t), (skeleton, skeleton_t)):
        np.testing.assert_array_equal(np.asarray(a.data), np.asarray(b.data))
        assert [b.scale[x] for x in "zyx"] == pytest.approx(SCALE)
    pd.testing.assert_frame_equal(graph, graph_t)


def test_more_than_one_time_point_is_refused(tmp_path, mask):
    _write_mask(tmp_path / "mask.ome.zarr", mask, 2)
    with pytest.raises(ValueError, match="time axis"):
        _run(
            "signed_distance_transform.py",
            {"mask": tmp_path / "mask.ome.zarr"},
            {"dist": tmp_path / "dist.ome.zarr"},
        )
