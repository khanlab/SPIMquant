"""acenuc (mask method) and daepeaks (object method): nuclei with deep learning.

--seg_method STAIN=acenuc: fine-tuned ACE probability (saved) -> p >= 0.5 mask.
--object_method STAIN=daepeaks: centre DAE on that probability -> one row per
nucleus. Both run only inside the stain's inference mask (the brain mask, or
the regions of --inference_regions / --inference_exclude_regions; see
inference_mask.smk). See scripts/acenuc.py, daepeaks.py.
"""

from seg_plan import SegPlanError, resolve_stain_models

acenuc_stains = seg_plan.stains_using("acenuc")
daepeaks_stains = [
    s for s in seg_plan.stains if "daepeaks" in seg_plan[s].object_methods
]


def _stain_models(name, stains, spec):
    """{stain: models.<name>.stains key it uses} (its own, else the default)."""
    try:
        chosen, notes = resolve_stain_models(
            name, config["models"].get(name), stains, spec
        )
    except SegPlanError as e:
        raise ValueError(str(e)) from None
    for note in notes:
        print(f"Note: {note}")
    return chosen


acenuc_model_of = _stain_models("acenuc", acenuc_stains, "--seg_method {stain}=acenuc")
daepeaks_model_of = _stain_models(
    "daepeaks", daepeaks_stains, "--object_method {stain}=daepeaks"
)

# Outputs on the models' grid are named for it (an Imaris pyramid has no such
# level): level-1p95x1p95x2p75um.
acenuc_level_label = (
    "x".join(f"{float(v):g}".replace(".", "p") for v in config["acenuc_voxel_um"])
    + "um"
)

acenuc_stain_regex = "|".join(acenuc_stains) or "^$"
daepeaks_stain_regex = "|".join(daepeaks_stains) or "^$"


def acenuc_model_input(key):
    """One ACE weight file of the stain (storage() for a URL, a path as is)."""

    def _input(wildcards):
        model = acenuc_model_of[wildcards.stain]
        path = str(config["models"]["acenuc"]["stains"][model][key])
        return storage(path) if "://" in path else path

    return _input


def daepeaks_model_input(wildcards):
    model = daepeaks_model_of[wildcards.stain]
    path = str(config["models"]["daepeaks"]["stains"][model])
    return storage(path) if "://" in path else path


acenuc_probseg_kwargs = dict(
    root=root,
    datatype="seg",
    stain="{stain}",
    level=acenuc_level_label,
    desc="acenuc",
    suffix="probseg.{ext}",
    **inputs["spim"].wildcards,
)


rule run_acenuc:
    """Nucleus probability with the stain's fine-tuned ACE ensemble.

    On the models' grid (acenuc_voxel_um, reached by integer block averaging of
    a pyramid level), on RAW intensities: the models were trained on data that
    was not bias-field corrected, each 512^3 block scaled by its own core's
    0.05 / 99.95 percentiles. Runs through the shared tiled-inference engine:
    blocks and tiles with no voxel of the stain's inference mask are skipped,
    and the probability is 0 outside it. Writes round(100 p) as uint8.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        ace_unet=acenuc_model_input("unet"),
        ace_unetr=acenuc_model_input("unetr"),
        mask=inference_mask_input,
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


ruleorder: run_daepeaks > create_tabular_json_sidecar_from_parquet


rule run_daepeaks:
    """Nuclei as the peaks of the stain's centre DAE run on the acenuc
    probability (--object_method daepeaks): one row per nucleus, only inside the
    stain's inference mask. Re-runs without re-running ACE when the DAE or its
    readout changes."""
    input:
        probseg=bids_oz_in(**acenuc_probseg_kwargs),
        centre_dae=daepeaks_model_input,
        mask=inference_mask_input,
    output:
        regionprops_parquet=bids(
            root=root,
            datatype="tabular",
            stain="{stain}",
            desc="acenuc",
            obj="daepeaks",
            suffix="regionprops.parquet",
            **inputs["spim"].wildcards,
        ),
        sidecar_json=bids(
            root=root,
            datatype="tabular",
            stain="{stain}",
            desc="acenuc",
            obj="daepeaks",
            suffix="regionprops.json",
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
        seg_method="acenuc",
        threshold=config["daepeaks_threshold"],
        radius_um=config["daepeaks_radius_um"],
        block=config["acenuc_block"],
        batch_size=config["daepeaks_batch_size"],
        n_gpus=config["daepeaks_n_gpus"],
        blocks_in_flight=config["daepeaks_blocks_in_flight"],
        read_procs=config["inference_read_procs"],
        output_properties=config["regionprop_outputs"],
        column_descriptions=config["column_descriptions"],
    script:
        "../scripts/daepeaks.py"
