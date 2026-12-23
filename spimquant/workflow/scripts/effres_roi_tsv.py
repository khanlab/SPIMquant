"""Effective lateral resolution per atlas region, for every stain (rule qc_effres_roi_tsv).

For each region of the atlas (in subject space, on the grid of the maps): the median,
10th and 90th percentiles of the effective resolution (um) over the region's voxels
that have a value, and the fraction of the region's voxels that have one. The median
rather than the mean: values are bounded below by the pixel size and have a long tail
towards blurred or empty windows (up to ~70 um), which would pull a mean up.
"""

import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage


def region_stats(values, labels, ids):
    """Per label in ids: (median, p10, p90, coverage) of values > 0."""
    valid = values > 0
    order = np.argsort(labels[valid], kind="stable")
    lab_sorted = labels[valid][order]
    val_sorted = values[valid][order]
    n_all = ndimage.sum_labels(np.ones_like(labels, np.int64), labels, ids)
    rows = []
    for i, lid in enumerate(ids):
        lo, hi = np.searchsorted(lab_sorted, [lid, lid + 1])
        v = val_sorted[lo:hi]
        cov = len(v) / n_all[i] if n_all[i] else np.nan
        if len(v):
            q = np.percentile(v, [50, 10, 90])
            rows.append((q[0], q[1], q[2], cov))
        else:
            rows.append((np.nan, np.nan, np.nan, cov))
    return np.array(rows, float).reshape(len(ids), 4)


def main(smk):
    dseg = nib.load(smk.input.dseg)
    labels = np.asarray(dseg.dataobj).astype(np.int64)
    label_df = pd.read_csv(smk.input.label_tsv, sep="\t")
    keep = [c for c in ("index", "name", "abbreviation") if c in label_df.columns]
    out = label_df[keep].copy()
    ids = out["index"].astype(np.int64).to_numpy()
    for stain, path in zip(smk.params.stains, smk.input.maps):
        img = nib.load(path)
        if img.shape[:3] != labels.shape or not np.allclose(
            img.affine, dseg.affine, atol=1e-4
        ):
            raise ValueError(
                f"{path} is not on the grid of {smk.input.dseg} "
                f"({img.shape} vs {labels.shape})"
            )
        stats = region_stats(np.asarray(img.dataobj, np.float32), labels, ids)
        for j, metric in enumerate(("effres", "effresp10", "effresp90", "effrescov")):
            out[f"{stain}+{metric}"] = stats[:, j]
    out.to_csv(smk.output.tsv, sep="\t", index=False, float_format="%.4g")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
