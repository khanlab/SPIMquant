"""create_imaris_crops.py and create_patches.py skip a region without voxels, but
fail if a crop or a patch can't be written."""

import logging
import runpy
from pathlib import Path
from types import SimpleNamespace

import dask.array as da
import numpy as np
import pandas as pd
import pytest
from zarrnii import ZarrNii

SCRIPTS = Path(__file__).parents[1] / "spimquant" / "workflow" / "scripts"
SPACING = (0.005, 0.004, 0.003)  # z, y, x in mm


@pytest.fixture
def run(tmp_path, monkeypatch):
    """Run a script on a small image, and return the names of the files it wrote."""
    monkeypatch.syspath_prepend(str(SCRIPTS))
    pytest.importorskip("h5py")

    dseg = np.zeros((1, 8, 8, 5010), np.uint8)
    dseg[0, 1:4, 1:5, 10:20] = 1
    dseg[0, 5, 5, :] = 3  # longer than the 5000 voxels allowed for a crop
    dseg[0, 4:7, 2:6, 40:50] = 4
    image = np.random.default_rng(0).integers(1, 1000, dseg.shape, np.uint16)

    spim, atlas, tsv = (
        str(tmp_path / n) for n in ("spim.ome.zarr", "dseg.nii.gz", "dseg.tsv")
    )
    ZarrNii.from_darr(da.from_array(image), spacing=SPACING).to_ome_zarr(
        spim, max_layer=1
    )
    ZarrNii.from_darr(da.from_array(dseg), spacing=SPACING).to_nifti(atlas)
    names = ["First", "Empty", "Long", "Last"]
    pd.DataFrame({"index": [1, 2, 3, 4], "name": names, "abbreviation": names}).to_csv(
        tsv, sep="\t", index=False
    )

    def _run(script):
        out = tmp_path / script
        # As a mask, the image needs no channel labels
        image_input = "spim" if script == "create_imaris_crops.py" else "mask"
        params = dict(
            crop_labels=None,
            patch_labels=None,
            patch_size=(4, 4, 4),
            n_patches=2,
            seed=42,
            hires_level=0,
            zarrnii_kwargs={},
            patch_uint8=False,
        )
        smk = SimpleNamespace(
            input=SimpleNamespace(**{image_input: spim}, dseg=atlas, label_tsv=tsv),
            output=SimpleNamespace(crops_dir=str(out), patches_dir=str(out)),
            params=type("Params", (dict,), params)(params),
            wildcards=SimpleNamespace(seg="all", level="0", subject="01"),
            threads=2,
        )
        runpy.run_path(str(SCRIPTS / script), {"snakemake": smk}, "__main__")
        return sorted(f.name for f in out.iterdir())

    return _run


def _warning_for(caplog, label):
    (message,) = (
        r.getMessage()
        for r in caplog.records
        if r.levelno == logging.WARNING and f"label {label} " in r.getMessage()
    )
    return message


def test_crops_skip_empty_and_too_large_regions(run, caplog):
    assert run("create_imaris_crops.py") == [
        "sub-01_seg-all_label-First_SPIM.ims",
        "sub-01_seg-all_label-Last_SPIM.ims",
    ]
    assert "no voxels in region" in _warning_for(caplog, "Empty")
    assert "too large" in _warning_for(caplog, "Long")
    assert "no voxels" not in _warning_for(caplog, "Long")


def test_patches_skip_empty_regions(run, caplog):
    assert run("create_patches.py") == [
        f"seg-all_label-{label}_patch-{i:04d}.nii"
        for label in ("First", "Last", "Long")
        for i in range(2)
    ]
    assert "no voxels in region" in _warning_for(caplog, "Empty")


@pytest.mark.parametrize("error", [ValueError("bad values"), OSError("disk full")])
@pytest.mark.parametrize(
    "script, writer",
    [("create_imaris_crops.py", "to_imaris"), ("create_patches.py", "to_nifti")],
)
def test_write_error_fails_and_names_the_label(
    run, monkeypatch, caplog, script, writer, error
):
    def fail(*args, **kwargs):
        raise error

    monkeypatch.setattr(ZarrNii, writer, fail)
    with pytest.raises(RuntimeError, match=f"label First .*{error}") as excinfo:
        run(script)
    assert excinfo.value.__cause__ is error
    assert "no voxels" not in caplog.text
