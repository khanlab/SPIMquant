"""Tests for the segmentation QC helpers (segqc_lib, segqc_subject, segqc_group)."""

import json
import os
import sys

import numpy as np
import pytest

sys.path.insert(
    0, os.path.join(os.path.dirname(__file__), "..", "spimquant", "workflow", "scripts")
)

import segqc_group  # noqa: E402
import segqc_lib  # noqa: E402
from segqc_subject import sample_block  # noqa: E402

# a ZYX-indexed grid like zarrnii's: index (z, y, x) -> physical (x, y, z), mm
ZYX = np.array(
    [
        [0.0, 0.0, 0.002, 1.0],
        [0.0, 0.002, 0.0, 2.0],
        [0.004, 0.0, 0.0, 3.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
)


def test_equivalent_radius_and_section():
    r = segqc_lib.equivalent_radius(4 / 3 * np.pi * 8.0)
    assert r == pytest.approx(2.0)
    np.testing.assert_allclose(
        segqc_lib.section_radius(2.0, [0.0, 1.2, 2.0, 3.0]), [2.0, 1.6, 0.0, 0.0]
    )


def test_index_round_trip_and_spacing():
    idx = np.array([[10.0, 20.0, 30.0], [0.0, 0.0, 0.0]])
    pos = segqc_lib.to_physical(ZYX, idx)
    np.testing.assert_allclose(pos[0], [1.06, 2.04, 3.04])
    np.testing.assert_allclose(segqc_lib.to_index(ZYX, pos), idx)
    np.testing.assert_allclose(segqc_lib.spacing(ZYX), [0.004, 0.002, 0.002])


def test_crop_objects_keeps_spheres_reaching_into_the_box():
    # centres in index space; the box is z 10-14, y and x 0-49
    idx = np.array(
        [
            [12, 25, 25],  # inside
            [20, 25, 25],  # 6 slices (24 um) above the box: too far for r=10 um
            [16, 25, 25],  # 2 slices (8 um) above: reaches in with r=10 um
            [12, 60, 25],  # 10.5 px (21 um) beyond the y edge
        ],
        dtype=float,
    )
    pos = segqc_lib.to_physical(ZYX, idx)
    radius = np.full(4, 0.010)
    keep, local = segqc_lib.crop_objects(pos, radius, ZYX, (10, 0, 0), (15, 50, 50))
    assert keep.tolist() == [0, 2]
    np.testing.assert_allclose(local, idx[[0, 2]])


def test_choose_crop_centres_reasons_spacing_and_count():
    rng = np.random.default_rng(1)
    pos = rng.uniform(0, 10, size=(2000, 3))
    # a dense cluster, and one huge object far from it
    pos[:300] = rng.normal([2, 2, 2], 0.05, size=(300, 3))
    volume = rng.uniform(1e-6, 2e-6, size=2000)
    pos[1999] = [9, 9, 9]
    volume[1999] = 1.0
    centres = segqc_lib.choose_crop_centres(pos, volume, 6, min_sep=1.0, seed=0)
    assert len(centres) == 6
    reasons = [r for _, r in centres]
    assert reasons[0] == "largest" and centres[0][0] == 1999
    assert "dense" in reasons and "random" in reasons
    dense = [i for i, r in centres if r == "dense"][0]
    assert np.abs(pos[dense] - [2, 2, 2]).max() < 0.5
    chosen = pos[[i for i, _ in centres]]
    for a in range(6):
        for b in range(a + 1, 6):
            assert np.abs(chosen[a] - chosen[b]).max() >= 1.0
    assert segqc_lib.choose_crop_centres(pos[:0], volume[:0], 6, 1.0) == []


def test_volume_histogram_bins_and_clips():
    # 1 um^3, 1000 um^3, and one beyond the last edge
    counts = segqc_lib.volume_histogram(np.array([1e-9, 1e-6, 1e3]))
    edges = segqc_lib.VOLUME_LOG10_EDGES
    assert len(counts) == len(edges) - 1 and sum(counts) == 3
    assert counts[int(np.searchsorted(edges, 0.0, side="right")) - 1] == 1
    assert counts[int(np.searchsorted(edges, 3.0, side="right")) - 1] == 1
    assert counts[-1] == 1


def test_object_metrics():
    volume = np.array([1.0, 1.0, 1.0, 97.0]) * 1e-9  # mm^3 (um^3 x 1e-9)
    nvoxels = np.array([1, 2, 3, 97])
    m = segqc_lib.object_metrics(volume, nvoxels, tissue_mm3=2.0, mask_mm3=2e-7)
    assert m["n_objects"] == 4
    assert m["density_mm3"] == 2.0
    assert m["volume_median_um3"] == pytest.approx(1.0)
    assert m["tiny_frac"] == pytest.approx(50.0)
    assert m["top1_volume_share"] == pytest.approx(97.0)
    assert m["object_to_mask"] == pytest.approx(0.5)
    empty = segqc_lib.object_metrics([], [], 2.0, 0.0)
    assert empty["n_objects"] == 0 and empty["volume_median_um3"] is None


def test_bin_objects():
    affine = np.diag([0.1, 0.1, 0.1, 1.0])
    pos = np.array([[0.0, 0.0, 0.0], [0.01, 0.0, 0.0], [0.2, 0.1, 0.0], [5, 5, 5]])
    count, summed = segqc_lib.bin_objects(pos, [1.0, 2.0, 3.0, 4.0], affine, (3, 3, 3))
    assert count[0, 0, 0] == 2 and summed[0, 0, 0] == 3.0
    assert count[2, 1, 0] == 1 and count.sum() == 3


def test_robust_z():
    z = segqc_lib.robust_z([1.0, 1.1, 0.9, 1.0, None, 10.0])
    assert z[4] is None
    assert z[5] > 10 and abs(z[0]) < 1
    assert segqc_lib.robust_z([1.0, None]) == [None, None]


def test_sample_block_on_a_coarser_grid():
    # the image has half the z resolution of the reference grid
    ref = np.diag([1.0, 1.0, 1.0, 1.0])
    img_affine = np.diag([2.0, 1.0, 1.0, 1.0])
    img = np.arange(5 * 4 * 4, dtype=np.float32).reshape(1, 5, 4, 4)
    out = sample_block(img, img_affine, ref, np.arange(0, 6), np.arange(1, 3), [3, 9])
    assert out.shape == (6, 2, 2)
    # ref z 0, 1 -> image z 0, 0 (rint(0.5) = 0); ref z 2 -> image z 1
    np.testing.assert_array_equal(out[0, :, 0], img[0, 0, 1:3, 3])
    np.testing.assert_array_equal(out[2, :, 0], img[0, 1, 1:3, 3])
    assert (out[:, :, 1] == 0).all()  # x = 9 is outside the image


def _subject_json(tmp_path, label, n_objects, median):
    path = tmp_path / f"{label}_segqc.json"
    page = tmp_path / label / "qc" / f"{label}_segqc.html"
    page.parent.mkdir(parents=True)
    page.write_text("<html></html>")
    metrics = {k: 1.0 for k, *_ in segqc_lib.OBJECT_METRICS}
    metrics.update(n_objects=n_objects, volume_median_um3=median)
    path.write_text(
        json.dumps(
            {
                "label": label,
                "analyses": [
                    {
                        "stain": "Abeta",
                        "desc": "otsu+k3i2",
                        "obj": "components",
                        "fieldfrac_pct": 2.0,
                        "metrics": metrics,
                        "volumeHist": [1] * (len(segqc_lib.VOLUME_LOG10_EDGES) - 1),
                    }
                ],
            }
        )
    )
    return str(path), str(page)


def test_group_page(tmp_path):
    subjects = [
        _subject_json(tmp_path, f"sub-{i:02d}", 1000 + i, 50.0 + i) for i in range(5)
    ]
    subjects.append(_subject_json(tmp_path, "sub-99", 1000, 5000.0))
    participants = tmp_path / "participants.tsv"
    participants.write_text(
        "participant_id\tgroup\n"
        + "".join(f"sub-{i:02d}\t{'a' if i % 2 else 'b'}\n" for i in range(5))
    )
    out_dir = tmp_path / "group" / "qc"
    out_dir.mkdir(parents=True)
    data = segqc_group.build_data(
        [s[0] for s in subjects],
        [s[1] for s in subjects],
        str(out_dir),
        participants=str(participants),
        group_by=["group"],
    )
    a = data["analyses"][0]
    labels = [s["label"] for s in data["subjects"]]
    assert labels[-1] == "sub-99"
    assert a["flags"]["volume_median_um3"][-1] is True
    assert not any(a["flags"]["volume_median_um3"][:-1])
    assert data["subjects"][0]["page"] == "../../sub-00/qc/sub-00_segqc.html"
    assert data["subjects"][1]["covariates"] == {"group": "a"}
    assert data["subjects"][-1]["covariates"] == {}
    segqc_group.render(data, str(out_dir / "segqc.html"), "test")
    assert "segqc-group-data" in (out_dir / "segqc.html").read_text()
    segqc_group.metrics_tsv(data, str(out_dir / "segqc.tsv"))
    tsv = (out_dir / "segqc.tsv").read_text().splitlines()
    assert len(tsv) == 7 and "volume_median_um3_flag" in tsv[0]
