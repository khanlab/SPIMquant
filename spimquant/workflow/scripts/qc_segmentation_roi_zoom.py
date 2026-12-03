"""ROI-cropped segmentation montage QC.

For each brain region in the atlas parcellation (resampled to subject space),
crops the SPIM image and the segmentation mask to a fixed 2D bounding box
at the region centroid.   This provides a detail-level view of segmentation
quality within individual brain regions, complementing the whole-brain
overview in ``qc_segmentation_overview``.


This is a Snakemake script that expects the ``snakemake`` object to be
available, which is automatically provided when executed as part of a
Snakemake workflow.
"""

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from zarrnii import ZarrNii, ZarrNiiAtlas
import nibabel as nib
import numpy as np
import pandas as pd
from scipy.ndimage import zoom
from dask_setup import get_dask_client


# A panel is drawn a few hundred pixels wide, so a crop of thousands of voxels
# is shrunk several-fold on screen; objects of a few voxels (nucleus cores,
# puncta) then vanish in matplotlib's resampling. The mask is max-pooled to
# about the panel's resolution first, so every object keeps at least one
# visible pixel, and drawn in one bright colour (the top of "Reds" is a dark
# red that barely shows on the image).
OVERLAY_MAX_PX = 400
OVERLAY_CMAP = ListedColormap(["red"])


def pool_mask_for_display(mask_sl, max_px=OVERLAY_MAX_PX):
    """Max-pool a 2D mask so its longest side is at most about `max_px` pixels."""
    mask_sl = np.asarray(mask_sl)
    f = int(np.ceil(max(mask_sl.shape) / max_px))
    if f <= 1:
        return mask_sl
    h, w = mask_sl.shape
    pad = ((0, (-h) % f), (0, (-w) % f))
    m = np.pad(mask_sl, pad)
    return m.reshape(m.shape[0] // f, f, m.shape[1] // f, f).max(axis=(1, 3))


def draw_mask_overlay(ax, mask_sl, aspect):
    """Mask voxels at 100 in red over the image, on the mask's own pixel extent."""
    h, w = np.asarray(mask_sl).shape
    pooled = pool_mask_for_display(mask_sl)
    ax.imshow(
        np.ma.masked_where(pooled < 100, pooled),
        cmap=OVERLAY_CMAP,
        alpha=0.6,
        vmin=0,
        vmax=100,
        interpolation="nearest",
        extent=(-0.5, w - 0.5, h - 0.5, -0.5),
        aspect=aspect,
    )


def _estimate_global_percentiles(
    arr,
    pct_low=1,
    pct_high=99,
):
    """
    Estimate percentile normalization bounds from an image
    """
    lo = np.percentile(arr, pct_low)
    hi = np.percentile(arr, pct_high)
    return float(lo), float(hi)


def _apply_fixed_percentile_norm(arr, lo, hi):
    if hi > lo:
        return np.clip((arr.astype(np.float32) - lo) / (hi - lo), 0.0, 1.0)
    return np.zeros_like(arr, dtype=np.float32)


def main():
    stain = snakemake.wildcards.stain
    desc = snakemake.wildcards.desc
    subject = snakemake.wildcards.subject
    max_rois = snakemake.params.max_rois
    n_cols = snakemake.params.n_cols
    use_n4_bg = snakemake.params.get("use_n4_bg", False)

    spim_bg_path = snakemake.input.spim_n4 if use_n4_bg else snakemake.input.spim
    spim_img = ZarrNii.from_file(
        spim_bg_path,
        level=snakemake.params.level,
        downsample_near_isotropic=True,
        channel_labels=[snakemake.wildcards.stain],
        **snakemake.params.zarrnii_kwargs,
    )
    mask_img = ZarrNii.from_file(snakemake.input.mask, level=0)

    atlas = ZarrNiiAtlas.from_files(snakemake.input.dseg_nii, snakemake.input.label_tsv)

    dseg_data = atlas.dseg.data.compute()

    # Voxel dimensions (mm) for physical aspect-ratio correction - not implemented yet
    # but should be easy with ZarrNii image .scale
    aspect_axial = 1

    spim_img_ds = ZarrNii.from_file(
        spim_bg_path,
        level=(int(snakemake.params.level) + 5),
        downsample_near_isotropic=True,
        channel_labels=[snakemake.wildcards.stain],
        **snakemake.params.zarrnii_kwargs,
    )

    # estimate once globally, from a coarse version of the full image
    glob_lo, glob_hi = _estimate_global_percentiles(
        spim_img_ds.data.compute(), pct_low=1, pct_high=99
    )

    # Load atlas label table
    label_df = atlas.labels_df

    # Keep non-background labels that are present in this subject's dseg
    present_ids = set(np.unique(dseg_data)) - {0}
    roi_rows = [
        row
        for _, row in label_df[label_df["index"] > 0].iterrows()
        if int(row["index"]) in present_ids
    ][:max_rois]

    n_rois = len(roi_rows)

    if n_rois == 0:
        fig, ax = plt.subplots(figsize=(18, 12))
        ax.text(
            0.5,
            0.5,
            "No atlas ROIs found in subject",
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=12,
            color="gray",
        )
        ax.axis("off")
        plt.savefig(snakemake.output.png, dpi=150, bbox_inches="tight")
        plt.close()
        # Also save the no-mask version (same empty figure)
        fig, ax = plt.subplots(figsize=(18, 12))
        ax.text(
            0.5,
            0.5,
            "No atlas ROIs found in subject",
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=12,
            color="gray",
        )
        ax.axis("off")
        plt.savefig(snakemake.output.png_nomask, dpi=150, bbox_inches="tight")
        plt.close()
        return

    n_rows = int(np.ceil(n_rois / n_cols))
    fig, axes = plt.subplots(
        n_rows, n_cols, figsize=(n_cols * 3, n_rows * 3), constrained_layout=True
    )
    fig.suptitle(
        f"ROI Zoom Montage QC\n"
        f"Subject: {subject}  |  Stain: {stain}  |  Method: {desc}",
        fontsize=11,
        fontweight="bold",
    )

    # Normalise axes array to always be 2-D
    if n_rows == 1 and n_cols == 1:
        axes = np.array([[axes]])
    elif n_rows == 1:
        axes = axes[np.newaxis, :]
    elif n_cols == 1:
        axes = axes[:, np.newaxis]

    # Cache crops for both masked and no-mask figures
    cached_slices = []
    for i, row in enumerate(roi_rows):
        ax_row = i // n_cols
        ax_col = i % n_cols
        ax = axes[ax_row, ax_col]

        label_id = int(row["index"])
        label_name = str(row.get("name", label_id))

        # get cropped images for this label
        bbox_min, bbox_max = atlas.get_region_bounding_box(region_ids=label_id)
        center_coord = tuple((x + y) / 2 for x, y in zip(bbox_min, bbox_max))

        spim_crop = spim_img.crop_centered(
            center_coord,
            patch_size=(snakemake.params.patch_size, snakemake.params.patch_size, 1),
        )
        mask_crop = mask_img.crop_centered(
            center_coord,
            patch_size=(snakemake.params.patch_size, snakemake.params.patch_size, 1),
        )

        spim_sl = spim_crop.data[0, :, :].squeeze().compute()
        spim_sl = _apply_fixed_percentile_norm(spim_sl, glob_lo, glob_hi)

        mask_sl = mask_crop.data[0, :, :].squeeze().compute()
        cached_slices.append((label_name, spim_sl, mask_sl))

        ax.imshow(spim_sl, cmap="gray")
        draw_mask_overlay(ax, mask_sl, aspect_axial)
        ax.set_title(label_name, fontsize=7, pad=2)
        ax.set_xticks([])
        ax.set_yticks([])

    # Hide unused axes
    for i in range(n_rois, n_rows * n_cols):
        axes[i // n_cols, i % n_cols].axis("off")

    plt.savefig(snakemake.output.png, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved ROI zoom montage to {snakemake.output.png}")

    # --- No-mask version (reuses cached slices) ---
    n_rows_nm = int(np.ceil(n_rois / n_cols))
    fig_nm, axes_nm = plt.subplots(
        n_rows_nm,
        n_cols,
        figsize=(n_cols * 3, n_rows_nm * 3),
        constrained_layout=True,
    )
    fig_nm.suptitle(
        f"ROI Zoom Montage QC (no mask overlay)\n"
        f"Subject: {subject}  |  Stain: {stain}  |  Method: {desc}",
        fontsize=11,
        fontweight="bold",
    )
    if n_rows_nm == 1 and n_cols == 1:
        axes_nm = np.array([[axes_nm]])
    elif n_rows_nm == 1:
        axes_nm = axes_nm[np.newaxis, :]
    elif n_cols == 1:
        axes_nm = axes_nm[:, np.newaxis]

    for i, (label_name, spim_sl, _) in enumerate(cached_slices):
        ax_nm = axes_nm[i // n_cols, i % n_cols]
        ax_nm.imshow(spim_sl, cmap="gray")
        ax_nm.set_title(label_name, fontsize=7, pad=2)
        ax_nm.set_xticks([])
        ax_nm.set_yticks([])

    for i in range(n_rois, n_rows_nm * n_cols):
        axes_nm[i // n_cols, i % n_cols].axis("off")

    plt.savefig(snakemake.output.png_nomask, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved no-mask ROI zoom montage to {snakemake.output.png_nomask}")


if __name__ == "__main__":
    main()
