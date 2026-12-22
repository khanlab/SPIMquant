"""trailmap (mask method): axons with TRAILMAP's 3D U-Net.

--seg_method STAIN=trailmap: TRAILMAP probability (saved) -> mask at
trailmap_mask_threshold, for field fraction (axon density per region) and QC;
no objects by default. Runs only inside the stain's inference mask (see
inference_mask.smk). See scripts/trailmap.py.
"""

trailmap_stains = seg_plan.stains_using("trailmap")
trailmap_stain_regex = "|".join(trailmap_stains) or "^$"

trailmap_probseg_kwargs = dict(
    root=root,
    datatype="seg",
    stain="{stain}",
    # the grid nearest to this voxel size, not a pyramid level
    level="near"
    + "x".join(f"{float(v):g}".replace(".", "p") for v in config["trailmap_voxel_um"])
    + "um",
    desc="trailmap",
    suffix="probseg.{ext}",
    **inputs["spim"].wildcards,
)


def trailmap_model_input(wildcards):
    """The Keras weights: storage() for a URL, a local path as is."""
    path = str(config["models"]["trailmap"]["url"])
    return storage(path) if "://" in path else path


rule import_trailmap_model:
    """TRAILMAP's Keras .hdf5 as a torch state dict (read with h5py, no
    TensorFlow), after checking its sha256 and stored architecture."""
    input:
        model=trailmap_model_input,
    output:
        model="resources/models/trailmap_axon.pt",
    localrule: True
    params:
        sha256=config["models"]["trailmap"].get("sha256"),
    script:
        "../scripts/import_trailmap_model.py"


rule run_trailmap:
    """Axon probability with TRAILMAP, via the shared tiled-inference engine.

    On the grid nearest to trailmap_voxel_um (the 4.06 x 4.06 x 3 um the model
    was trained at) by integer block averaging of a pyramid level, and raw intensities / 65535. Each 64^3 tile gives its central 36^3; blocks
    and tiles with no voxel of the stain's inference mask are skipped, and the
    probability is 0 outside it. Writes round(100 p) as uint8.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        model="resources/models/trailmap_axon.pt",
        mask=inference_mask_input,
    output:
        probseg=bids_oz_out(**trailmap_probseg_kwargs),
    wildcard_constraints:
        stain=trailmap_stain_regex,
    threads: 8 * config["trailmap_n_gpus"]
    resources:
        gpu=config["trailmap_n_gpus"],
        # one task that sees all GPUs (see run_lantern_plaques)
        tasks_per_gpu=0,
        nodes=1,
        cpus_per_gpu=8,
        # level-0 reads, as run_acenuc; measured 71 GiB on a whole 4x brain
        # (1.625 x 1.625 x 2.75 um), where this requests 87 GiB
        mem_mb=scaled_mem_mb(80000, 25, 0),
        # staging store of the uint8 probability, read back for the pyramid
        disk_mb=262144,
        # Measured on the same brain, L40S: 91 min in all (280 of 350 blocks
        # touch the brain). This requests about twice that (178 min), as reads
        # slow down on a busy file server; doubled on retry.
        runtime=lambda wildcards, attempt: int(
            (30 + 0.4 * spim_size_gb(wildcards, 0) / config["trailmap_n_gpus"])
            * attempt
        ),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        start_level=config["trailmap_level"],
        voxel_um=config["trailmap_voxel_um"],
        voxel_tol=config["trailmap_voxel_tol"],
        batch_size=config["trailmap_batch_size"],
        chunk=config["trailmap_chunk"],
        n_gpus=config["trailmap_n_gpus"],
        blocks_in_flight=config["trailmap_blocks_in_flight"],
        read_procs=config["inference_read_procs"],
    script:
        "../scripts/trailmap.py"


rule binarize_trailmap:
    """trailmap probability >= trailmap_mask_threshold as a 0/100 mask at
    segmentation_level, for field fraction, QC and the object methods."""
    input:
        probseg=bids_oz_in(**trailmap_probseg_kwargs),
        spim=spim_input,
        spim_json=spim_json_input,
    output:
        mask=bids_oz_out(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="trailmap",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        stain=trailmap_stain_regex,
    threads: 32
    resources:
        mem_mb=scaled_mem_mb(32000, 25, config["segmentation_level"]),
        disk_mb=2097152,
        runtime=scaled_runtime(30, 0.1, config["segmentation_level"]),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        target_level=config["segmentation_level"],
        threshold=config["trailmap_mask_threshold"],
    script:
        # the same thresholding as acenuc's uint8 probability
        "../scripts/binarize_acenuc.py"
