"""Whole participant level on a real, small brain (doi.org/10.5281/zenodo.25588129).

Too heavy for the CI runners (32 cores and a GPU: ~25 min, ~20 GB of memory), so
it is skipped unless SPIMQUANT_TESTDATA is the folder with
spim-brain-26um_bids.zip. See "Test on real data" in docs/contributing.md.

    SPIMQUANT_TESTDATA       folder with the downloaded file
    SPIMQUANT_TESTDATA_CMD   how to start SPIMquant, if not with this Python,
                             e.g. "pixi run -e gpu spimquant"
    SPIMQUANT_TESTDATA_ARGS  more options, e.g. "--gpu yes --configfile local.yml"
    SPIMQUANT_TESTDATA_OUT   keep the output here (a second run continues it)

There is no ground truth for the segmentation. The limits are wide, around the
results of a run that was checked by eye: they catch a wrong orientation, unit or
scale and a failed registration or segmentation, not small changes.
"""

import hashlib
import os
import shlex
import subprocess
import sys
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

pytestmark = pytest.mark.testdata

NAME = "spim-brain-26um_bids"
SHA256 = "4abd26450a8875f4fa00b7eebf6af1882057017346c8183cc8d05e73f5ccbaca"
RUN = Path(__file__).parents[1] / "spimquant" / "run.py"


@pytest.fixture(scope="module")
def sub(tmp_path_factory):
    """Output folder of the subject."""
    data = os.environ.get("SPIMQUANT_TESTDATA")
    if not data:
        pytest.skip("SPIMQUANT_TESTDATA not set")
    file = Path(data) / f"{NAME}.zip"
    with open(file, "rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == SHA256, file
    tmp = tmp_path_factory.mktemp("testdata")
    with zipfile.ZipFile(file) as z:
        z.extractall(tmp)
    out = Path(os.environ.get("SPIMQUANT_TESTDATA_OUT") or tmp / "out").resolve()
    cmd = shlex.split(os.environ.get("SPIMQUANT_TESTDATA_CMD", ""))
    cmd = cmd or [sys.executable, str(RUN)]
    cmd += [str(tmp / NAME), str(out), "participant"]
    cmd += ["--registration-level", "0", "--atlas-segs", "roi198"]
    # local contrast: at 26 um, global thresholds select background
    cmd += ["--seg_method", "Abeta=dog+s30r3k20"]
    cmd += ["--cores", str(len(os.sched_getaffinity(0)))]
    cmd += shlex.split(os.environ.get("SPIMQUANT_TESTDATA_ARGS", ""))
    subprocess.run(cmd, check=True)
    return out / "sub-01"


def _one(sub, pattern):
    found = sorted(sub.glob(pattern))
    assert len(found) == 1, (pattern, found)
    return found[0]


def _img(sub, pattern):
    return np.asanyarray(nib.load(_one(sub, pattern)).dataobj)


@pytest.fixture(scope="module")
def regions(sub):
    return pd.read_csv(_one(sub, "tabular/*_mergedsegstats.tsv"), sep="\t")


def test_registration(sub):
    """The atlas, brought to the subject, covers the brain mask."""
    brain = _img(sub, "micr/*stain-YoPro_level-0_desc-brain_mask.nii.gz") > 0
    atlas = _img(sub, "parc/*seg-coarse_from-ABAv3_level-0_dseg.nii.gz") > 0
    dice = 2 * (brain & atlas).sum() / (brain.sum() + atlas.sum())
    assert dice > 0.85, dice  # 0.89


def test_region_volumes(regions):
    """All regions are there, with volumes in mm^3."""
    assert len(regions) == 198
    volume = regions["Abeta+volume"].sum()
    assert 100 < volume < 145, volume  # 122


def test_plaque_load(regions):
    """Plaques in the cortex and hippocampus, and hardly any in the thalamus."""

    def load(name):
        r = regions[regions["name"].str.contains(name)]
        assert len(r) > 0, name
        return np.average(r["Abeta+fieldfrac"], weights=r["Abeta+volume"])

    loads = {n: load(n) for n in ("Cortex", "Cornu Ammonis", "Thalam")}
    assert 0.4 < loads["Cortex"] < 6, loads
    assert 0.4 < loads["Cornu Ammonis"] < 6, loads
    assert loads["Thalam"] < 0.1 * loads["Cortex"], loads


def test_objects(sub):
    table = _one(sub, "tabular/*stain-Abeta_obj-components_*_regionprops.parquet")
    n = len(pd.read_parquet(table))
    assert 2700 < n < 4600, n  # 3644


def test_vessels(sub):
    percent = _img(
        sub, "vessels/*stain-CD31_level-0_desc-vesselfm_fieldfrac.nii.gz"
    ).mean()
    assert 0.3 < percent < 1.3, percent  # 0.67


def test_reports(sub):
    for pattern in ("qc/*_segqc.html", "qc/*_regqc.html"):
        found = list(sub.glob(pattern)) or list(sub.rglob(pattern.split("/")[1]))
        assert found and found[0].stat().st_size > 100_000, pattern
