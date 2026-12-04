"""acenuc (mask method) and daepeaks (object method): nuclei with deep learning.

--seg_method STAIN=acenuc: fine-tuned ACE probability (saved) -> p >= 0.5 mask.
--object_method STAIN=daepeaks: centre DAE on that probability -> one row per
nucleus. Both run only inside the analysis mask (brain, --acenuc_regions,
--acenuc_exclude_regions). See scripts/acenuc.py, daepeaks.py, acenuc_mask.py.
"""

from acenuc_mask import effective_regions, segs_needed

acenuc_stains = seg_plan.stains_using("acenuc")
daepeaks_stains = [
    s for s in seg_plan.stains if "daepeaks" in seg_plan[s].object_methods
]


def resolve_stain_models(stains, models_key, default_key, spec):
    """{stain: entry of models_key it uses}: its own, else the default_key one."""
    models = config.get(models_key) or {}
    default = config.get(default_key)
    if str(default).lower() in ("none", "null", ""):  # also from --config KEY=null
        default = None
    if default is not None and default not in models:
        raise ValueError(
            f"{default_key}: {default!r} is not in {models_key} ({sorted(models)})"
        )
    chosen = {}
    for stain in stains:
        if stain in models:
            chosen[stain] = stain
        elif default is not None:
            chosen[stain] = default
            print(
                f"{spec.format(stain=stain)}: no {models_key} entry for {stain}, "
                f"using the {default} model ({default_key})"
            )
        else:
            raise ValueError(
                f"{spec.format(stain=stain)}: no {models_key} entry for stain "
                f"{stain} ({models_key} has {sorted(models)}, {default_key} is null)"
            )
    return chosen


# The acenuc_models / daepeaks_models entry each stain uses (outputs keep the
# stain's own name).
acenuc_model_of = resolve_stain_models(
    acenuc_stains,
    "acenuc_models",
    "acenuc_default_model",
    "--seg_method {stain}=acenuc",
)
daepeaks_model_of = resolve_stain_models(
    daepeaks_stains,
    "daepeaks_models",
    "daepeaks_default_model",
    "--object_method {stain}=daepeaks",
)

# Outputs on the models' grid are named for it (an Imaris pyramid has no such
# level): level-1p95x1p95x2p75um.
acenuc_level_label = (
    "x".join(f"{float(v):g}".replace(".", "p") for v in config["acenuc_voxel_um"])
    + "um"
)

# The analysis mask's regions, after the defaults and the "none" keyword.
acenuc_include, acenuc_exclude = effective_regions(
    config.get("acenuc_regions"),
    config.get("acenuc_exclude_regions"),
    config.get("acenuc_default_exclude_regions") or [],
)
acenuc_region_segs = segs_needed(
    acenuc_include, acenuc_exclude, config["acenuc_regions_seg"]
)
if acenuc_stains:
    print(
        f"acenuc analysis mask: brain"
        + (f" AND {acenuc_include}" if acenuc_include else "")
        + (f" AND NOT {acenuc_exclude}" if acenuc_exclude else "")
    )

acenuc_stain_regex = "|".join(acenuc_stains) or "^$"
daepeaks_stain_regex = "|".join(daepeaks_stains) or "^$"


def acenuc_model_input(key):
    """One ACE weight file of the stain (storage() for a URL, a path as is)."""

    def _input(wildcards):
        model = acenuc_model_of[wildcards.stain]
        path = str(config["acenuc_models"][model][key])
        return storage(path) if "://" in path else path

    return _input


def daepeaks_model_input(wildcards):
    path = str(config["daepeaks_models"][daepeaks_model_of[wildcards.stain]])
    return storage(path) if "://" in path else path


acenuc_mask_path = bids(
    root=root,
    datatype="micr",
    level=config["correction_level"],
    desc="acenucroi",
    suffix="mask.nii.gz",
    **inputs["spim"].wildcards,
)

acenuc_probseg_kwargs = dict(
    root=root,
    datatype="seg",
    stain="{stain}",
    level=acenuc_level_label,
    desc="acenuc",
    suffix="probseg.{ext}",
    **inputs["spim"].wildcards,
)

acenuc_coverage_path = bids(
    root=root,
    datatype="tabular",
    seg="{seg}",
    from_="{template}",
    desc="acenucroi",
    suffix="coverage.tsv",
    **inputs["spim"].wildcards,
)


def _parc_dseg(seg):
    return bids(
        root=root,
        datatype="parc",
        seg=seg,
        level=config["registration_level"],
        from_=config["template"],
        suffix="dseg.nii.gz",
        **inputs["spim"].wildcards,
    )


rule make_acenuc_mask:
    """The acenuc analysis mask: brain AND included regions (grown by
    acenuc_region_margin_um) AND NOT excluded regions, on the brain mask's grid.

    The regions come from the registered atlas segmentations they name
    ([SEG:]NAME); with no regions it is the brain mask, and the GPU steps do
    not wait for registration.
    """
    input:
        brain=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["correction_level"],
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
        dsegs=[_parc_dseg(s) for s in acenuc_region_segs],
        tsvs=[
            bids(root=root, template=config["template"], seg=s, suffix="dseg.tsv")
            for s in acenuc_region_segs
        ],
    output:
        mask=acenuc_mask_path,
        json=bids(
            root=root,
            datatype="micr",
            level=config["correction_level"],
            desc="acenucroi",
            suffix="mask.json",
            **inputs["spim"].wildcards,
        ),
    threads: 1
    resources:
        mem_mb=16000,
        runtime=15,
    params:
        segs=acenuc_region_segs,
        default_seg=config["acenuc_regions_seg"],
        include=acenuc_include,
        exclude=acenuc_exclude,
        margin_um=config["acenuc_region_margin_um"],
        mode="mask",
    script:
        "../scripts/acenuc_mask.py"


rule acenuc_region_coverage:
    """Fraction of each region of one atlas inside the acenuc analysis mask, so
    that regions not analysed are NA (not 0) in the acenuc per-region tables."""
    input:
        mask=acenuc_mask_path,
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
        tsv=acenuc_coverage_path,
    threads: 1
    resources:
        mem_mb=16000,
        runtime=15,
    params:
        mode="coverage",
    script:
        "../scripts/acenuc_mask.py"


rule run_acenuc:
    """Nucleus probability with the stain's fine-tuned ACE ensemble.

    On the models' grid (acenuc_voxel_um, reached by integer block averaging of
    a pyramid level), on RAW intensities: the models were trained on data that
    was not bias-field corrected, each 512^3 block scaled by its own core's
    0.05 / 99.95 percentiles. Runs through the shared tiled-inference engine:
    blocks and tiles with no voxel of the analysis mask are skipped, and the
    probability is 0 outside it. Writes round(100 p) as uint8.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        ace_unet=acenuc_model_input("unet"),
        ace_unetr=acenuc_model_input("unetr"),
        mask=acenuc_mask_path,
    output:
        probseg=bids_oz_out(**acenuc_probseg_kwargs),
    wildcard_constraints:
        stain=acenuc_stain_regex,
    threads: 8 * config["acenuc_n_gpus"]
    resources:
        gpu=config["acenuc_n_gpus"],
        # one task that sees all GPUs (see run_lantern_plaques)
        tasks_per_gpu=0,
        nodes=1,
        cpus_per_gpu=8,
        # blocks in flight (512^3 + halo) and the reader processes, sized by
        # the input at level 0 (the models' grid is 1/4 of it for 4x data)
        mem_mb=scaled_mem_mb(64000, 25, 0),
        # staging store of the uint8 probability, read back for the pyramid
        disk_mb=262144,
        # Measured: ~28 s per 512^3 block on an L40S (whole M11 brain, 685
        # blocks, 5.4 h); requested ~0.5 min per GB of the input at level 0,
        # doubled on retry.
        runtime=lambda wildcards, attempt: int(
            (30 + 0.5 * spim_size_gb(wildcards, 0) / config["acenuc_n_gpus"]) * attempt
        ),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        start_level=config["acenuc_level"],
        voxel_um=config["acenuc_voxel_um"],
        reader=config["acenuc_reader"],
        block=config["acenuc_block"],
        halo=config["acenuc_halo"],
        batch_size=config["acenuc_batch_size"],
        n_gpus=config["acenuc_n_gpus"],
        blocks_in_flight=config["acenuc_blocks_in_flight"],
        read_procs=config["inference_read_procs"],
    script:
        "../scripts/acenuc.py"


rule binarize_acenuc:
    """acenuc probability >= acenuc_mask_threshold as a 0/100 mask at
    segmentation_level, for field fraction, QC and the generic object methods."""
    input:
        probseg=bids_oz_in(**acenuc_probseg_kwargs),
        spim=spim_input,
        spim_json=spim_json_input,
    output:
        mask=bids_oz_out(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="acenuc",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        stain=acenuc_stain_regex,
    threads: 32
    resources:
        mem_mb=scaled_mem_mb(32000, 25, config["segmentation_level"]),
        disk_mb=2097152,
        runtime=scaled_runtime(30, 0.1, config["segmentation_level"]),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        target_level=config["segmentation_level"],
        threshold=config["acenuc_mask_threshold"],
    script:
        "../scripts/binarize_acenuc.py"


rule run_daepeaks:
    """Nuclei as the peaks of the stain's centre DAE run on the acenuc probability
    (--object_method daepeaks): one row per nucleus, only inside the analysis
    mask. Re-runs without re-running ACE when the DAE or its readout changes."""
    input:
        probseg=bids_oz_in(**acenuc_probseg_kwargs),
        centre_dae=daepeaks_model_input,
        mask=acenuc_mask_path,
    output:
        # kept (unlike the generic object tables): one row per nucleus in
        # subject space is this method's main product
        regionprops_parquet=bids(
            root=root,
            datatype="tabular",
            stain="{stain}",
            desc="acenuc",
            obj="daepeaks",
            suffix="regionprops.parquet",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        stain=daepeaks_stain_regex,
    threads: 8 * config["daepeaks_n_gpus"]
    resources:
        gpu=config["daepeaks_n_gpus"],
        tasks_per_gpu=0,
        nodes=1,
        cpus_per_gpu=8,
        mem_mb=scaled_mem_mb(48000, 10, 0),
        disk_mb=262144,
        runtime=lambda wildcards, attempt: int(
            (30 + 0.2 * spim_size_gb(wildcards, 0) / config["daepeaks_n_gpus"])
            * attempt
        ),
    params:
        threshold=config["daepeaks_threshold"],
        radius_um=config["daepeaks_radius_um"],
        block=config["acenuc_block"],
        batch_size=config["daepeaks_batch_size"],
        n_gpus=config["daepeaks_n_gpus"],
        blocks_in_flight=config["daepeaks_blocks_in_flight"],
        read_procs=config["inference_read_procs"],
        output_properties=config["regionprop_outputs"],
    script:
        "../scripts/daepeaks.py"
