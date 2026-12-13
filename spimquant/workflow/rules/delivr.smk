"""delivr (mask method): c-Fos+ cells with the DELiVR network.

--seg_method STAIN=delivr: DELiVR probability (saved) -> p >= 0.5 mask, counted
by the generic object methods (components by default). Runs only inside the
stain's inference mask (see inference_mask.smk). See scripts/delivr.py.
"""

delivr_stains = seg_plan.stains_using("delivr")
delivr_stain_regex = "|".join(delivr_stains) or "^$"

delivr_probseg_kwargs = dict(
    root=root,
    datatype="seg",
    stain="{stain}",
    level=str(config["delivr_level"]),
    desc="delivr",
    suffix="probseg.{ext}",
    **inputs["spim"].wildcards,
)


def delivr_model_input(wildcards):
    """The weights: storage() for a URL, a local path as is."""
    path = str(config["models"]["delivr"]["url"])
    return storage(path) if "://" in path else path


rule import_delivr_model:
    input:
        model=delivr_model_input,
    output:
        "resources/models/delivr_cfos.pt",
    localrule: True
    shell:
        "cp {input} {output}"


rule run_delivr:
    """c-Fos+ cell probability with DELiVR, via the shared tiled-inference engine.

    On pyramid level delivr_level as is (level 0 of the 4x data is close to
    the 1.62 x 1.62 x 6 um the model was trained at) and raw intensities.
    Overlapping tiles are merged with gaussian weights; blocks and tiles with
    no voxel of the stain's inference mask are skipped, and the probability
    is 0 outside it. Writes round(100 p) as uint8.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        model="resources/models/delivr_cfos.pt",
        mask=inference_mask_input,
    output:
        probseg=bids_oz_out(**delivr_probseg_kwargs),
    wildcard_constraints:
        stain=delivr_stain_regex,
    threads: 8 * config["delivr_n_gpus"]
    resources:
        gpu=config["delivr_n_gpus"],
        # one task that sees all GPUs (see run_lantern_plaques)
        tasks_per_gpu=0,
        nodes=1,
        cpus_per_gpu=8,
        # blocks in flight (512^3 + halo, float32 input and merge buffers)
        # plus the reader processes (~1.6 GB each for level-0 Imaris)
        mem_mb=scaled_mem_mb(
            32000 + 1700 * config["inference_read_procs"], 20, config["delivr_level"]
        ),
        # staging store of the uint8 probability, read back for the pyramid
        disk_mb=262144,
        # Measured: ~10.5 s per 512^3 block on an L40S (64^3 tiles, stride
        # 32); a whole 4x brain at level 0 (one c-Fos brain, 784 of 1120 blocks
        # touch the brain) is ~140 min of inference. Requested ~1 min per GB
        # of the input at the level (inference plus the pyramid write),
        # doubled on retry.
        runtime=lambda wildcards, attempt: int(
            (
                30
                + 1.0
                * spim_size_gb(wildcards, config["delivr_level"])
                / config["delivr_n_gpus"]
            )
            * attempt
        ),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        level=config["delivr_level"],
        tile=config["delivr_tile"],
        stride=config["delivr_stride"],
        batch_size=config["delivr_batch_size"],
        chunk=config["delivr_chunk"],
        n_gpus=config["delivr_n_gpus"],
        blocks_in_flight=config["delivr_blocks_in_flight"],
        read_procs=config["inference_read_procs"],
    script:
        "../scripts/delivr.py"


rule binarize_delivr:
    """delivr probability >= delivr_mask_threshold as a 0/100 mask at
    segmentation_level, for the object methods, field fraction and QC."""
    input:
        probseg=bids_oz_in(**delivr_probseg_kwargs),
        spim=spim_input,
        spim_json=spim_json_input,
    output:
        mask=bids_oz_out(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="delivr",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        stain=delivr_stain_regex,
    threads: 32
    resources:
        mem_mb=scaled_mem_mb(32000, 25, config["segmentation_level"]),
        disk_mb=2097152,
        runtime=scaled_runtime(30, 0.1, config["segmentation_level"]),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        target_level=config["segmentation_level"],
        threshold=config["delivr_mask_threshold"],
    script:
        # the same thresholding as acenuc's uint8 probability
        "../scripts/binarize_acenuc.py"
