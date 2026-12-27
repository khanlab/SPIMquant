from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import dask.array as da
import numpy as np
import pandas as pd
import pytest
from scipy.ndimage import distance_transform_edt


def _find_repo_root(start: Path) -> Path:
    """Find repository root by locating pyproject.toml."""
    current = start.resolve()
    for candidate in [current, *current.parents]:
        if (candidate / "pyproject.toml").exists():
            return candidate
    raise RuntimeError("Could not locate repository root from test path")


REPO_ROOT = _find_repo_root(Path(__file__).parent)
SCRIPT_PATH = REPO_ROOT / "spimquant/workflow/scripts/skeleton_graph_from_sdt.py"


# This script is executed by Snakemake as a standalone file, not as an importable
# package module; we use importlib to unit-test helper functions directly.
spec = spec_from_file_location("skeleton_graph_from_sdt", SCRIPT_PATH)
skeleton_graph_mod = module_from_spec(spec)
spec.loader.exec_module(skeleton_graph_mod)


def _load_example_or_synthetic():
    """Load provided example masks when present; otherwise create synthetic masks."""
    vessels_nii = REPO_ROOT / "tests/example_vessels_mask.nii.gz"
    skeleton_nii = REPO_ROOT / "tests/example_skeleton.nii.gz"

    if vessels_nii.exists() and skeleton_nii.exists():
        nib = pytest.importorskip("nibabel")
        vessels = nib.load(vessels_nii).get_fdata().astype(np.uint8)
        skeleton = nib.load(skeleton_nii).get_fdata().astype(np.uint8)
        return vessels, skeleton

    shape = (64, 64, 64)
    vessels = np.zeros(shape, dtype=np.uint8)
    skeleton = np.zeros(shape, dtype=np.uint8)

    # Simple centerline-like structure and a slightly thicker vessel mask.
    skeleton[30:34, 20:44, 32] = 100
    skeleton[32, 32, 18:46] = 100

    vessels[29:35, 19:45, 31:34] = 100
    vessels[31:34, 31:34, 17:47] = 100

    return vessels, skeleton


def _signed_distance_from_mask(mask):
    binary = mask > 0
    inside = distance_transform_edt(binary)
    outside = distance_transform_edt(~binary)
    return (outside - inside).astype(np.float32)


def _run_chunked_extraction(skeleton_zyx, sdt_zyx, overlap_depth=4, spatial_chunk=24):
    skel_4d = skeleton_zyx[np.newaxis, ...]
    sdt_4d = sdt_zyx[np.newaxis, ...]

    skel_da = da.from_array(
        skel_4d,
        chunks=(1, spatial_chunk, spatial_chunk, spatial_chunk),
    )
    sdt_da = da.from_array(
        sdt_4d,
        chunks=(1, spatial_chunk, spatial_chunk, spatial_chunk),
    )

    return _run_chunked_extraction_from_darr(
        skel_da, sdt_da, overlap_depth=overlap_depth
    )


def _run_chunked_extraction_from_darr(skel_da, sdt_da, overlap_depth=4):
    return skeleton_graph_mod._extract_graph(
        skel_da, sdt_da, overlap_depth, None, np.ones(3), np.zeros(3)
    )


@pytest.mark.parametrize("spatial_chunk", [16, 48])
def test_first_chunk_keeps_the_start_of_a_straight_vessel(spatial_chunk):
    skeleton = np.zeros((48, 48, 48), dtype=np.uint8)
    skeleton[24, 24, 3:45] = 1
    sdt = np.ones_like(skeleton, dtype=np.float32)

    out = _run_chunked_extraction(
        skeleton, sdt, overlap_depth=8, spatial_chunk=spatial_chunk
    )

    # All 41 links at the original coordinates, whether split or in one block.
    np.testing.assert_array_equal(out["src_vox_x"], np.arange(3, 44))
    np.testing.assert_array_equal(out["dst_vox_x"], np.arange(4, 45))
    assert (out[["src_vox_y", "src_vox_z", "dst_vox_y", "dst_vox_z"]] == 24).all().all()


def test_branch_and_short_last_chunk_match_an_unpadded_volume():
    skeleton = np.zeros((48, 48, 52), dtype=np.uint8)
    # Just below the first z boundary. The last four x voxels form a
    # chunk smaller than the overlap, so Dask moves the last boundary.
    skeleton[21, 30, 4:51] = 1
    skeleton[21, 12:42, 30] = 1
    sdt = -np.arange(skeleton.size, dtype=np.float32).reshape(skeleton.shape)

    whole = _run_chunked_extraction(skeleton, sdt, overlap_depth=0, spatial_chunk=52)
    assert not whole.empty
    split = _run_chunked_extraction_from_darr(
        da.from_array(skeleton[None], chunks=(1, 24, 24, 24)),
        da.from_array(sdt[None], chunks=(1, 24, 24, 26)),
        overlap_depth=8,
    )
    pd.testing.assert_frame_equal(split, whole, check_exact=True)


def test_aggregate_block_tables_handles_empty_entries():
    out = skeleton_graph_mod._aggregate_block_tables([None, "not-a-df", pd.DataFrame()])
    assert isinstance(out, pd.DataFrame)
    assert list(out.columns) == skeleton_graph_mod.EDGE_COLUMNS
    assert out.empty


# ~2000 blocks of the 300^3 example volume, computed one by one: ~5 minutes
@pytest.mark.slow
def test_process_chunk_and_chunked_aggregation_generate_graph_without_duplicates():
    vessels, skeleton = _load_example_or_synthetic()
    sdt = _signed_distance_from_mask(vessels)

    out = _run_chunked_extraction(skeleton, sdt, overlap_depth=4, spatial_chunk=24)

    assert isinstance(out, pd.DataFrame)
    assert list(out.columns) == skeleton_graph_mod.EDGE_COLUMNS
    assert len(out) > 0

    dedup_cols = [
        "channel",
        "src_vox_x",
        "src_vox_y",
        "src_vox_z",
        "dst_vox_x",
        "dst_vox_y",
        "dst_vox_z",
    ]
    assert not out.duplicated(subset=dedup_cols).any()
    assert (out["src_radius"] >= 0).all()
    assert (out["dst_radius"] >= 0).all()
    assert (out["edge_length"] > 0).all()


def test_affine_coordinate_conversion_is_applied():
    skeleton = np.zeros((20, 20, 20), dtype=np.uint8)
    skeleton[10, 5:9, 10] = 100
    sdt = np.ones_like(skeleton, dtype=np.float32)

    skel_block = skeleton[np.newaxis, ...]
    sdt_block = sdt[np.newaxis, ...]

    affine = np.array(
        [
            [2.0, 0.0, 0.0, 10.0],
            [0.0, 3.0, 0.0, 20.0],
            [0.0, 0.0, 4.0, 30.0],
            [0.0, 0.0, 0.0, 1.0],
        ],
        dtype=np.float64,
    )

    out = skeleton_graph_mod._process_chunk(
        skel_block,
        sdt_block,
        (0, 0, 0, 0),
        ((1,), (20,), (20,), (20,)),
        0,
        affine,
        np.array([1.0, 1.0, 1.0]),
        np.array([0.0, 0.0, 0.0]),
    )

    assert len(out) > 0
    # Physical coords should include affine translation and scaling (not voxel coords).
    assert (out["src_x"] >= 10.0).all()
    assert (out["src_y"] >= 20.0).all()
    assert (out["src_z"] >= 30.0).all()


def test_as_czyx_darr_accepts_and_transposes_cxyz():
    zarrnii = pytest.importorskip("zarrnii")
    vessels_nii = REPO_ROOT / "tests/example_vessels_mask.nii.gz"
    skeleton_nii = REPO_ROOT / "tests/example_skeleton.nii.gz"
    if not (vessels_nii.exists() and skeleton_nii.exists()):
        pytest.skip("example NIfTI masks are not available")

    zn_skel = zarrnii.ZarrNii.from_file(str(skeleton_nii))
    skel_czyx = skeleton_graph_mod._as_czyx_darr(zn_skel, "test skeleton")

    assert tuple(skel_czyx.shape) == (1, 300, 300, 300)
    assert len(skel_czyx.chunks) == 4


def test_chunked_graph_extraction_with_zarrnii_loaded_examples(tmp_path):
    zarrnii = pytest.importorskip("zarrnii")
    vessels_nii = REPO_ROOT / "tests/example_vessels_mask.nii.gz"
    skeleton_nii = REPO_ROOT / "tests/example_skeleton.nii.gz"
    if not (vessels_nii.exists() and skeleton_nii.exists()):
        pytest.skip("example NIfTI masks are not available")

    zn_skel = zarrnii.ZarrNii.from_file(str(skeleton_nii))
    zn_vessels = zarrnii.ZarrNii.from_file(str(vessels_nii))
    skel_da = skeleton_graph_mod._as_czyx_darr(zn_skel, "test skeleton")
    vessels_da = skeleton_graph_mod._as_czyx_darr(zn_vessels, "test vessels")

    sdt_da = da.where(vessels_da > 0, 1.0, 0.0).astype(np.float32)
    out = _run_chunked_extraction_from_darr(skel_da, sdt_da, overlap_depth=8)

    assert len(out) > 0
    parquet_path = tmp_path / "example_graph.parquet"
    out.to_parquet(parquet_path, index=False)
    assert parquet_path.exists()


def test_process_chunk_skips_isolated_voxel_components():
    skeleton = np.zeros((20, 20, 20), dtype=np.uint8)
    # Place voxels far apart so none are 26-connected neighbors.
    # Any non-zero value denotes foreground for this degenerate-isolation case.
    skeleton[2, 2, 2] = 1
    skeleton[8, 8, 8] = 1
    skeleton[14, 14, 14] = 1
    sdt = np.ones_like(skeleton, dtype=np.float32)

    out = skeleton_graph_mod._process_chunk(
        skeleton[np.newaxis, ...],
        sdt[np.newaxis, ...],
        (0, 0, 0, 0),
        ((1,), (20,), (20,), (20,)),
        0,
        None,
        np.array([1.0, 1.0, 1.0]),
        np.array([0.0, 0.0, 0.0]),
    )

    assert isinstance(out, pd.DataFrame)
    assert out.empty
