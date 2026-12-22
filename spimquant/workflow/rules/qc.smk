"""Visual QC outputs for SPIMquant, generated at subject/channel level.

This module produces PNG quality-control figures covering:

1. Raw intensity / histogram plots
   - Per-channel linear and log-scale intensity histograms
   - Cumulative distribution and saturation/clip fraction

2. Segmentation overview figures
   - Slice montages (axial, coronal, sagittal) with field-fraction overlay,
     aspect ratio corrected from NIfTI voxel dimensions
   - Max-intensity projection (MIP) with overlay
   - Zoomed ROI montage: per-atlas-region crops with overlay detail

3. Spatial QC / coverage
   - Z-profile of mean signal intensity and segmented field fraction

4. Object-level summaries
   - Volume distribution, log-volume distribution, equivalent-radius
     distribution and summary statistics for detected objects

5. Per-ROI summaries (subject level)
   - Top-regions bar plots for field fraction, count, and density

6. Instance-centred animated GIFs
   - Per-stain: two GIFs (random order + sorted by radius) showing SPIM crops
     centred on each detected instance with all channels side-by-side, a
     hollow circle marker for the equivalent diameter, and atlas ROI annotation
   - Per-colocalization: same but centred on the midpoint of each colocalized
     object pair

Rules 2 and the ROI zoom are also generated for vessel segmentations.

All outputs are written to the ``qc`` datatype directory for each subject.
"""

# Whether to use the n4-corrected OME-Zarr as the background in zoom montage QC.
# Enabled via the --qc_roi_zoom_bg_n4 CLI option (only meaningful when
# correction_method=="n4").
_use_n4_bg = config.get("qc_roi_zoom_bg_n4", False) and (
    config.get("correction_method") == "n4"
)


rule qc_intensity_histogram:
    """Per-channel intensity histogram QC.

    Reads the raw OME-Zarr at the registration downsampling level and
    generates a four-panel figure: linear histogram, log-scale histogram,
    cumulative distribution, and a summary-statistics panel including the
    saturation/clip fraction (percentage of voxels at the maximum bin).
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
    output:
        png=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            suffix="histogram.png",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        mem_mb=2000,
        runtime=30,
    params:
        level=config["registration_level"],
        hist_bins=500,
        hist_range=[0, 65535],
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_intensity_histogram.py"


rule qc_segmentation_overview:
    """Segmentation overview slice montage QC.

    Loads SPIM data via ZarrNii (``downsample_near_isotropic=True``) and the
    raw binary segmentation mask at the corresponding pyramid level.  Displays
    sample slices in axial, coronal, and sagittal orientations with the mask
    overlay, and a max-intensity projection column for each orientation.
    Aspect ratio is corrected using voxel spacings from ``ZarrNii.get_zooms()``.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        mask=bids_oz_in(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="{desc}",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            desc="{desc}",
            suffix="segslices.png",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        mem_mb=32000,
        runtime=30,
    params:
        level=config["registration_level"],
        mask_level=config["registration_level"] - config["segmentation_level"],
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_segmentation_overview.py"


rule qc_vessels_overview:
    """Vessel segmentation overview slice montage QC.

    Identical visualisation to ``qc_segmentation_overview`` but applied to the
    vessel binary mask, with the overlay scaled to this brain's vessel
    coverage (75th to 99.5th percentile), so that the larger vessels show.  Loads data via ZarrNii with ``downsample_near_isotropic``
    for isotropic display and physically correct aspect ratio.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        mask=bids_oz_in(
            root=root,
            datatype="vessels",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="{desc}",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            desc="{desc}",
            suffix="vesselslices.png",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        mem_mb=32000,
        runtime=30,
    params:
        level=config["registration_level"],
        mask_level=config["registration_level"] - config["segmentation_level"],
        # vessels cover part of almost every voxel: scale to this brain
        overlay_scale="relative",
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_segmentation_overview.py"


rule qc_segmentation_roi_zoom:
    """Zoomed ROI montage QC for segmentation.

    Crops the SPIM image and segmentation field-fraction mask to each atlas
    region's bounding box (in subject space) and displays the best axial slice
    with the field-fraction overlay.  Aspect ratio is corrected from NIfTI
    voxel dimensions.  Provides detail-level visualisation of segmentation
    quality within individual brain regions.

    Two PNGs are produced: one with the mask overlay (``roimontage.png``) and
    one without (``desc-{desc}nomask_roimontage.png``).
    """
    input:
        **(
            {
                "spim_n4": bids_oz_in(
                    root=work,
                    datatype="seg",
                    stain="{stain}",
                    level=str(config["segmentation_level"]),
                    desc="correctedn4",
                    suffix="SPIM.{ext}",
                    **inputs["spim"].wildcards,
                )
            }
            if _use_n4_bg
            else {}
        ),
        spim=spim_input,
        spim_json=spim_json_input,
        mask=bids_oz_in(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="{desc}",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
        dseg_nii=bids(
            root=root,
            datatype="parc",
            seg="{seg}",
            level=config["registration_level"],
            from_="{template}",
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(
            root=root,
            template="{template}",
            seg="{seg}",
            suffix="dseg.tsv",
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            stain="{stain}",
            desc="{desc}",
            suffix="roimontage.png",
            **inputs["spim"].wildcards,
        ),
        png_nomask=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            stain="{stain}",
            desc="{desc}nomask",
            suffix="roimontage.png",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        # peaks: 3.4 GB for 183 GB of SPIM, 7.25 GB for 936 GB (~2.5 GB + 5 MB/GB)
        mem_mb=scaled_mem_mb(4000, 6, config["segmentation_level"]),
        runtime=scaled_runtime(15, 0.05, config["segmentation_level"]),
    params:
        max_rois=lambda wildcards: 25 if wildcards.seg == "coarse" else 100,
        n_cols=lambda wildcards: 5 if wildcards.seg == "coarse" else 10,
        patch_size=lambda wildcards: 2000 if wildcards.seg == "coarse" else 500,
        level=config["segmentation_level"],
        use_n4_bg=_use_n4_bg,
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_segmentation_roi_zoom.py"


rule qc_vessels_roi_zoom:
    """Zoomed ROI montage QC for vessel segmentation.

    Identical to ``qc_segmentation_roi_zoom`` but applied to the vessel
    binary mask.  Uses ZarrNii to load full-resolution data and
    ZarrNiiAtlas for atlas-based ROI cropping.

    Two PNGs are produced: one with the mask overlay (``vesselroimontage.png``)
    and one without (``desc-{desc}nomask_vesselroimontage.png``).
    """
    input:
        **(
            {
                "spim_n4": bids_oz_in(
                    root=work,
                    datatype="seg",
                    stain="{stain}",
                    level=str(config["segmentation_level"]),
                    desc="correctedn4",
                    suffix="SPIM.{ext}",
                    **inputs["spim"].wildcards,
                )
            }
            if _use_n4_bg
            else {}
        ),
        spim=spim_input,
        spim_json=spim_json_input,
        mask=bids_oz_in(
            root=root,
            datatype="vessels",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="{desc}",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
        dseg_nii=bids(
            root=root,
            datatype="parc",
            seg="{seg}",
            level=config["registration_level"],
            from_="{template}",
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(
            root=root,
            template="{template}",
            seg="{seg}",
            suffix="dseg.tsv",
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            stain="{stain}",
            desc="{desc}",
            suffix="vesselroimontage.png",
            **inputs["spim"].wildcards,
        ),
        png_nomask=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            stain="{stain}",
            desc="{desc}nomask",
            suffix="vesselroimontage.png",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        mem_mb=scaled_mem_mb(4000, 4, config["segmentation_level"]),
        runtime=scaled_runtime(15, 0.05, config["segmentation_level"]),
    params:
        max_rois=lambda wildcards: 25 if wildcards.seg == "coarse" else 100,
        n_cols=lambda wildcards: 5 if wildcards.seg == "coarse" else 10,
        patch_size=lambda wildcards: 2000 if wildcards.seg == "coarse" else 500,
        level=config["segmentation_level"],
        use_n4_bg=_use_n4_bg,
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_segmentation_roi_zoom.py"


rule qc_zprofile:
    """Z-profile QC: per-slice signal intensity and segmented fraction.

    Plots the mean signal intensity (with ±1 SD band) and mean field fraction
    across Z-slices.  Reveals depth-dependent artefacts such as striping,
    illumination fall-off, or uneven staining.
    """
    input:
        spim=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=config["registration_level"],
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        fieldfrac=bids(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=config["registration_level"],
            desc="{desc}",
            suffix="fieldfrac.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            desc="{desc}",
            suffix="zprofile.png",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_quant"
    threads: 1
    resources:
        mem_mb=scaled_mem_mb(1500, 16000, config["registration_level"]),
        runtime=10,
    script:
        "../scripts/qc_zprofile.py"


rule qc_objectstats:
    """Object-level statistics QC.

    Loads the stain's objects (template-space region-properties parquet) and
    plots volume distribution, log-volume distribution, equivalent spherical
    radius distribution, and a summary-statistics panel for the stain
    specified by the ``{stain}`` wildcard.
    """
    input:
        regionprops=bids(
            root=root,
            datatype="tabular",
            stain="{stain}",
            desc="{desc}",
            obj="{obj}",
            space=config["template"],
            suffix="regionprops.parquet",
            **inputs["spim"].wildcards,
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            desc="{desc}",
            obj="{obj}",
            suffix="objectstats.png",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_quant"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=10,
    script:
        "../scripts/qc_objectstats.py"


rule qc_otsu_threshold_sweep:
    """Threshold sweep QC HTML report for multiotsu segmentation.

    Sweeps over a range of threshold values (spanning the configurable
    percentile range of the bias-field corrected image) and generates 2D
    crops at evenly-spaced positions in the image, one figure per threshold
    value.  The otsu histogram PNG produced by the ``multiotsu`` rule is
    embedded at the top of the report.  The resulting HTML report can be
    visually assessed to select the optimal threshold before running the full
    segmentation pipeline.

    Only applicable when ``seg_method`` uses the ``otsu+k{}i{}`` pattern.
    """
    input:
        corrected=bids_oz_in(
            root=work,
            datatype="seg",
            stain="{stain}",
            level=str(config["segmentation_level"]),
            desc="corrected{method}".format(method=config["correction_method"]),
            suffix="SPIM.{ext}",
            **inputs["spim"].wildcards,
        ),
        thresholds_png=bids(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=str(config["segmentation_level"]),
            desc="{desc}",
            suffix="thresholds.png",
            **inputs["spim"].wildcards,
        ),
    output:
        html=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            desc="{desc}",
            suffix="otsuthreshqc.html",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        mem_mb=32000,
        runtime=30,
    params:
        n_thresholds=10,
        n_crops=5,
        patch_size=300,
        level=config["segmentation_level"],
        hist_percentile_range=[float(x) for x in config["seg_hist_percentile_range"]],
    script:
        "../scripts/qc_otsu_threshold_sweep.py"


rule qc_n4_tune_png:
    """Per-combination N4 tuning QC figure.

    Generates a multi-panel PNG for a single (spline_spacing, iters) parameter
    combination showing:
      - Middle axial, coronal, and sagittal slices for the uncorrected image,
        the estimated bias field, and the corrected image (side by side).
      - Intensity histograms for all three images with median and 99th-percentile
        markers.
      - Summary statistics table (min, max, mean, percentiles) for each image.

    One PNG is produced per subject / stain / parameter combination and written
    to the ``qc`` datatype directory.
    """
    input:
        nii=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=str(config["correction_level"]),
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        corrected=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=str(config["correction_level"]),
            desc="n4tuneSpline{n4_spline}Iters{n4_iters}",
            suffix="corrected.nii.gz",
            **inputs["spim"].wildcards,
        ),
        biasfield=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=str(config["correction_level"]),
            desc="n4tuneSpline{n4_spline}Iters{n4_iters}",
            suffix="biasfield.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            desc="n4tuneSpline{n4_spline}Iters{n4_iters}",
            suffix="n4tune.png",
            **inputs["spim"].wildcards,
        ),
    threads: 1
    resources:
        mem_mb=8000,
        runtime=10,
    params:
        n4_spline="{n4_spline}",
        n4_iters="{n4_iters}",
    script:
        "../scripts/qc_n4_tune_png.py"


rule qc_n4_tune_report:
    """HTML report aggregating N4 parameter tuning QC figures.

    Collects the per-combination PNG figures produced by ``qc_n4_tune_png`` and
    assembles them into a self-contained scrollable HTML report.  The report
    contains:
      - A header summary table comparing key statistics (min, max, p50, p99,
        bias field coefficient of variation) for every (spline_spacing, iters)
        combination in the grid.
      - One detailed row per combination with the embedded PNG and a per-image
        statistics sub-table.

    Written to the ``qc`` datatype directory for each subject / stain.
    """
    input:
        nii=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=str(config["correction_level"]),
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        pngs=expand(
            bids(
                root=root,
                datatype="qc",
                stain="{stain}",
                desc="n4tuneSpline{n4_spline}Iters{n4_iters}",
                suffix="n4tune.png",
                **inputs["spim"].wildcards,
            ),
            n4_spline=_tune_n4_spline_spacings,
            n4_iters=_tune_n4_iters_list,
            allow_missing=True,
        ),
        corrected=expand(
            bids(
                root=root,
                datatype="micr",
                stain="{stain}",
                level=str(config["correction_level"]),
                desc="n4tuneSpline{n4_spline}Iters{n4_iters}",
                suffix="corrected.nii.gz",
                **inputs["spim"].wildcards,
            ),
            n4_spline=_tune_n4_spline_spacings,
            n4_iters=_tune_n4_iters_list,
            allow_missing=True,
        ),
        biasfield=expand(
            bids(
                root=root,
                datatype="micr",
                stain="{stain}",
                level=str(config["correction_level"]),
                desc="n4tuneSpline{n4_spline}Iters{n4_iters}",
                suffix="biasfield.nii.gz",
                **inputs["spim"].wildcards,
            ),
            n4_spline=_tune_n4_spline_spacings,
            n4_iters=_tune_n4_iters_list,
            allow_missing=True,
        ),
    output:
        html=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            suffix="n4tunereport.html",
            **inputs["spim"].wildcards,
        ),
    threads: 1
    resources:
        mem_mb=8000,
        runtime=15,
    params:
        spline_spacings=_tune_n4_spline_spacings,
        iters_list=_tune_n4_iters_list,
    script:
        "../scripts/qc_n4_tune_report.py"


rule qc_roi_summary:
    """Per-ROI summary QC: top-region bar plots for a single subject.

    Reads the merged segmentation-statistics TSV (all stains) and the atlas
    label table, then produces horizontal bar charts of the top brain regions
    ranked by field fraction, object count, and density for every stain.
    """
    input:
        segstats=bids(
            root=root,
            datatype="tabular",
            seg="{seg}",
            from_="{template}",
            suffix="mergedsegstats.tsv",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(
            root=root,
            template="{template}",
            seg="{seg}",
            suffix="dseg.tsv",
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            suffix="roisummary.png",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_quant"
    threads: 1
    resources:
        mem_mb=1000,
        runtime=10,
    script:
        "../scripts/qc_roi_summary.py"


rule qc_stain_instance_gif:
    """Instance-centred animated GIF QC for a single stain.

    For every detected instance of the given stain, crops the raw SPIM data
    (all channels side-by-side) centred on the instance position, overlays a
    hollow circle whose diameter represents the equivalent spherical diameter,
    and annotates with position, atlas ROI, and radius.  Two GIFs are produced:
    one with a randomised frame order and one sorted by ascending equivalent
    radius.

    Inputs are the stain's regionprops parquet in template space
    (which retains subject-space ``pos_x/y/z`` columns) together with the atlas
    parcellation for atlas-label lookup.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        instance_parquet=bids(
            root=root,
            datatype="tabular",
            stain="{stain}",
            desc="{desc}",
            obj="{obj}",
            space="{template}",
            suffix="regionprops.parquet",
            **inputs["spim"].wildcards,
        ),
        dseg_nii=bids(
            root=root,
            datatype="parc",
            seg="{seg}",
            level=config["registration_level"],
            from_="{template}",
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(
            root=root,
            template="{template}",
            seg="{seg}",
            suffix="dseg.tsv",
        ),
    output:
        gif_random=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            stain="{stain}",
            desc="{desc}",
            obj="{obj}",
            suffix="instancerandom.gif",
            **inputs["spim"].wildcards,
        ),
        gif_sorted=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            stain="{stain}",
            desc="{desc}",
            obj="{obj}",
            suffix="instancesorted.gif",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        mem_mb=16000,
        runtime=60,
    params:
        instance_type="stain",
        channels=stains,
        level=config["segmentation_level"],
        patch_size=config.get("instance_gif_patch_size", 100),
        max_instances=config.get("instance_gif_max_instances", 200),
        seed=42,
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_instance_gif.py"


rule qc_coloc_instance_gif:
    """Instance-centred animated GIF QC for colocalized object pairs.

    Identical to ``qc_stain_instance_gif`` but operates on the colocalization
    parquet: each frame shows the SPIM crop centred on the midpoint between the
    two colocalized objects (subject-space ``pos_coloc_x/y/z``), with a circle
    marker drawn at the average radius of the pair.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        instance_parquet=rules.colocalize_regionprops.output.coloc_parquet,
        dseg_nii=bids(
            root=root,
            datatype="parc",
            seg="{seg}",
            level=config["registration_level"],
            from_="{template}",
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(
            root=root,
            template="{template}",
            seg="{seg}",
            suffix="dseg.tsv",
        ),
    output:
        gif_random=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            suffix="colocinstancerandom.gif",
            **inputs["spim"].wildcards,
        ),
        gif_sorted=bids(
            root=root,
            datatype="qc",
            seg="{seg}",
            from_="{template}",
            suffix="colocinstancesorted.gif",
            **inputs["spim"].wildcards,
        ),
    threads: 4
    resources:
        mem_mb=16000,
        runtime=60,
    params:
        instance_type="coloc",
        channels=stains,
        level=config["segmentation_level"],
        patch_size=config.get("instance_gif_patch_size", 100),
        max_instances=config.get("instance_gif_max_instances", 200),
        seed=42,
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_instance_gif.py"


rule qc_effres:
    """Map of the effective lateral resolution of one stain, in um.

    The finest in-plane half-period whose power stands out of the white noise
    (4 x the noise floor), measured on the raw level-0 image in overlapping
    windows (128 px, one every 64 px) on axial slabs (8 planes, one slab every
    ~140 um), and interpolated onto the grid of the brain mask at
    registration_level. It combines blur and signal-to-noise ratio, as both
    limit what a segmentation can resolve; 0 outside the brain mask. The JSON
    sidecar holds the parameters and summary statistics; the window values are
    kept in qc/ to recompute the map with another threshold.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        mask=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["registration_level"],
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        nii=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=config["registration_level"],
            desc="effres",
            suffix="map.nii.gz",
            **inputs["spim"].wildcards,
        ),
        json=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=config["registration_level"],
            desc="effres",
            suffix="map.json",
            **inputs["spim"].wildcards,
        ),
        windows=bids(
            root=root,
            datatype="qc",
            stain="{stain}",
            desc="effres",
            suffix="windows.npz",
            **inputs["spim"].wildcards,
        ),
    threads: 8
    resources:
        # one process per thread, each holding a strip of `strip_rows` rows of
        # level 0 and its blocks (~0.7 GB at 512 rows and 12k columns), plus
        # the main process
        mem_mb=lambda wildcards, threads, attempt: (4000 + 1500 * threads) * attempt,
        # reads one storage chunk in z out of two, at level 0
        runtime=lambda wildcards, attempt: int(
            (30 + 0.25 * spim_size_gb(wildcards, 0)) * attempt
        ),
    params:
        effres=config["effres"],
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/qc_effres.py"


rule qc_effres_roi_tsv:
    """Effective lateral resolution per atlas region, for every stain.

    Median, 10th and 90th percentiles (um) over the region's voxels with a
    value, and the fraction of the region's voxels that have one, as
    {stain}+effres, +effresp10, +effresp90 and +effrescov.
    """
    input:
        maps=[
            bids(
                root=root,
                datatype="micr",
                stain=stain,
                level=config["registration_level"],
                desc="effres",
                suffix="map.nii.gz",
                **inputs["spim"].wildcards,
            )
            for stain in stains
        ],
        dseg=bids(
            root=root,
            datatype="parc",
            seg="{seg}",
            level=config["registration_level"],
            from_="{template}",
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(root=root, template="{template}", seg="{seg}", suffix="dseg.tsv"),
    output:
        tsv=bids(
            root=root,
            datatype="tabular",
            seg="{seg}",
            from_="{template}",
            level=config["registration_level"],
            suffix="effresstats.tsv",
            **inputs["spim"].wildcards,
        ),
    threads: 1
    resources:
        mem_mb=4000,
        runtime=10,
    params:
        stains=stains,
    script:
        "../scripts/effres_roi_tsv.py"


rule qc_effres_slices:
    """Axial, coronal and sagittal slices of the effective resolution maps.

    One row per stain, through the centre of the brain mask, over the
    registration stain at registration_level, on a log colour scale shared by
    all subjects (effres.display_range_um). Linked in the group QC report.
    """
    input:
        maps=[
            bids(
                root=root,
                datatype="micr",
                stain=stain,
                level=config["registration_level"],
                desc="effres",
                suffix="map.nii.gz",
                **inputs["spim"].wildcards,
            )
            for stain in stains
        ],
        background=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["registration_level"],
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        mask=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["registration_level"],
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        png=bids(
            root=root,
            datatype="qc",
            suffix="effresslices.png",
            **inputs["spim"].wildcards,
        ),
    threads: 1
    resources:
        mem_mb=4000,
        runtime=10,
    params:
        stains=stains,
        vmin=config["effres"]["display_range_um"][0],
        vmax=config["effres"]["display_range_um"][1],
        title=lambda wildcards: "_".join(f"{k}-{v}" for k, v in wildcards.items()),
    script:
        "../scripts/qc_effres_slices.py"
