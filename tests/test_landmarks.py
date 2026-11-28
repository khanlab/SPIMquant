"""Tests for the landmark TRE library (workflow/scripts/landmark_lib.py)."""

import json
import os
import sys

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

sys.path.insert(
    0, os.path.join(os.path.dirname(__file__), "..", "spimquant", "workflow", "scripts")
)
import landmark_lib as L  # noqa: E402

FIXTURE = os.path.join(os.path.dirname(__file__), "landmarks_ds")


def itk_warp(path, shift_ras_mm, affine=None, shape=(20, 20, 20)):
    """A constant ITK (LPS) displacement field that moves points by shift (RAS mm)."""
    affine = np.diag([0.5, 0.5, 0.5, 1.0]) if affine is None else affine
    affine = affine.copy()
    affine[:3, 3] = -5
    d = np.zeros(shape + (1, 3), np.float32)
    d[..., 0, :] = np.array(shift_ras_mm) * np.array([-1, -1, 1])  # RAS -> LPS
    img = nib.Nifti1Image(d, affine)
    img.header.set_intent("vector")
    nib.save(img, path)
    return path


def test_level0_world_round_trip():
    aff = np.diag([0.052, -0.052, -0.0704, 1.0])
    f = np.array([32, 32, 32])
    idx = np.array([[0, 0, 0], [15.5, 15.5, 15.5], [100.3, 50.2, 20.1]])
    w = L.level0_to_world(idx, aff, f)
    # level-L voxel 0 covers level-0 voxels 0..31: its centre is level-0 15.5
    assert np.allclose(w[1], [0, 0, 0])
    assert np.allclose(L.world_to_level0(w, aff, f), idx)


def test_level_factor_rounds_drifting_ratios():
    # Imaris floor-halving: level 5 of 6906 x 9948 x 3163 is 215 x 310 x 98
    assert L.level_factor((6906, 9948, 3163), (215, 310, 98)).tolist() == [32, 32, 32]
    # z not downsampled (MIND OME-Zarr)
    assert L.level_factor((4096, 4096, 1500), (128, 128, 1500)).tolist() == [32, 32, 1]


def test_warp_moves_points_and_flags_outside(tmp_path):
    pytest.importorskip("zarrnii")
    w = L.Warp(itk_warp(str(tmp_path / "w.nii.gz"), [0.1, -0.2, 0.3]))
    p = np.array([[0.0, 0.0, 0.0], [50.0, 0, 0]])
    out = w(p)
    assert np.allclose(out[0], [0.1, -0.2, 0.3], atol=1e-6)  # ITK LPS handled
    assert np.allclose(out[1], p[1])  # outside the field: no displacement
    assert w.inside(p).tolist() == [True, False]


def test_score_point_and_plane(tmp_path):
    pytest.importorskip("zarrnii")
    # template -> subject: +0.1 mm in R; subject -> template: -0.1 mm in R (consistent)
    tpl2sub = L.Warp(itk_warp(str(tmp_path / "f.nii.gz"), [0.1, 0, 0]))
    sub2tpl = L.Warp(itk_warp(str(tmp_path / "i.nii.gz"), [-0.1, 0, 0]))
    protocol = {
        "a": {
            "id": "a",
            "group": "point3d",
            "template_mm": [0, 0, 0],
            "view": {"kind": "ortho"},
        },
        # locked coronal plane (normal along A): an error along A is not scored
        "b": {
            "id": "b",
            "group": "hippo",
            "template_mm": [0, 0, 0],
            "plane_normal_tpl": [0, 1, 0],
            "view": {
                "kind": "plane",
                "normal": [0, 1, 0],
                "u": [1, 0, 0],
                "v": [0, 0, 1],
            },
        },
    }
    # subject world = level-0 index * 0.01 mm (identity frame, factor 1)
    aff = np.diag([0.01, 0.01, 0.01, 1.0])
    placements = pd.DataFrame(
        [  # a: placed 30 um off along R from where the template point maps
            dict(landmark="a", group="point3d", click="point", x0=13.0, y0=0.0, z0=0.0),
            # b: 50 um along A (off-plane) and 40 um along S (in-plane)
            dict(landmark="b", group="hippo", click="point", x0=10.0, y0=5.0, z0=4.0),
            dict(landmark="zz", group="point3d", click="point", x0=0.0, y0=0.0, z0=0.0),
        ]
    )
    tre = L.score(
        placements,
        protocol,
        sub2tpl,
        tpl2sub,
        lambda i: L.level0_to_world(i, aff, [1, 1, 1]),
    )
    a, b, zz = tre.iloc[0], tre.iloc[1], tre.iloc[2]
    assert a.kind == "point" and a.tre_template_um == pytest.approx(30, abs=1e-3)
    assert a.tre_subject_um == pytest.approx(30, abs=1e-3)
    assert a.dR_um == pytest.approx(30, abs=1e-3)
    assert b.kind == "plane" and b.tre_template_um == pytest.approx(40, abs=1e-3)
    assert b.off_plane_um == pytest.approx(50, abs=1e-3)
    assert not zz.in_protocol and not zz.scored
    assert tre.inverse_residual_um.max() < 1e-6
    summ = L.summarize(tre)
    assert summ["n_scored"] == 2 and summ["tre_template"]["median"] == pytest.approx(
        35, abs=1e-3
    )


def test_fixture_reading():
    tsv = os.path.join(
        FIXTURE,
        "sub-AS36F2",
        "micr",
        "sub-AS36F2_sample-brain_acq-downsampled_desc-tester_landmarks.tsv",
    )
    pl = L.read_placements(tsv)
    assert len(pl) == 5 and pl.click.eq("point").all()
    side = L.read_sidecar(tsv)
    path = L.find_protocol(FIXTURE, "ABAv3", side["Protocol"])
    proto, entries = L.load_protocol(path)
    assert proto["space"] == "template" and set(pl.landmark) <= set(entries)
    assert L.landmark_kind(entries["Hcrest-L"]) == "plane"
    assert L.landmark_kind(entries["3V_dorsal_center"]) == "point"
    with pytest.raises(FileNotFoundError):
        L.find_protocol(FIXTURE, "ABAv3", "no-such-protocol")
