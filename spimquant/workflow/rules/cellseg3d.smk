"""cellseg3d (mask method): nuclei with CellSeg3D's pretrained models.

--seg_method STAIN=cellseg3d+<variant> (segresnet, swinunetr, wnet3d): the
model's probability (saved) -> p >= threshold mask, counted by the generic
object methods. Runs only inside the stain's inference mask (see
inference_mask.smk). See scripts/cellseg3d.py.
"""

cellseg3d_stains = [
    p.stain for p in seg_plan if any(m.startswith("cellseg3d+") for m in p.seg_methods)
]
cellseg3d_stain_regex = "|".join(cellseg3d_stains) or "^$"
cellseg3d_variant_regex = "|".join(config["models"]["cellseg3d"]["variants"])

# No level entity: the grid is the closest to cellseg3d_voxel_um that the
# image's pyramid allows, which is only known when it is read.
cellseg3d_probseg_kwargs = dict(
    root=root,
    datatype="seg",
    stain="{stain}",
    desc="cellseg3d+{variant}",
    suffix="probseg.{ext}",
    **inputs["spim"].wildcards,
)


def cellseg3d_model_input(wildcards):
    """A variant's archive: storage() for a URL, a local path as is."""
    path = str(config["models"]["cellseg3d"]["variants"][wildcards.variant]["url"])
    return storage(path) if "://" in path else path


rule import_cellseg3d_model:
    """The one named member of a variant's .tar.gz (a plain state dict), written
    to our own path; fails if the archive has no such member."""
    input:
        archive=cellseg3d_model_input,
    output:
        "resources/models/cellseg3d_{variant}.pth",
    wildcard_constraints:
        variant=cellseg3d_variant_regex,
    localrule: True
    params:
        member=lambda wildcards: config["models"]["cellseg3d"]["variants"][
            wildcards.variant
        ]["member"],
    shell:
        "tar -xzOf {input.archive} {params.member} > {output}"


rule run_cellseg3d:
    """Nucleus probability with one CellSeg3D model, via the shared
    tiled-inference engine.

    On the grid closest to cellseg3d_voxel_um that integer block averaging of a
    pyramid level gives, each tile normalised as CellSeg3D does, after local
    contrast normalisation for the variants in cellseg3d_local_contrast. Blocks and tiles with no voxel of the stain's inference mask are
    skipped, and the probability is 0 outside it. Writes round(100 p) as uint8.
    """
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        model="resources/models/cellseg3d_{variant}.pth",
        mask=inference_mask_input,
    output:
        probseg=bids_oz_out(**cellseg3d_probseg_kwargs),
    wildcard_constraints:
        stain=cellseg3d_stain_regex,
        variant=cellseg3d_variant_regex,
    threads: 8 * config["cellseg3d_n_gpus"]
    resources:
        gpu=config["cellseg3d_n_gpus"],
        # one task that sees all GPUs (see run_lantern_plaques)
        tasks_per_gpu=0,
        nodes=1,
        cpus_per_gpu=8,
        # run_acenuc's grid and block size, but with local contrast a wider halo
        # (1.6x the voxels per block)
        mem_mb=scaled_mem_mb(110000, 25, 0),
        # staging store of the uint8 probability, read back for the pyramid
        disk_mb=262144,
        runtime=lambda wildcards, attempt: int(
            (
                30
                + config["models"]["cellseg3d"]["variants"][wildcards.variant][
                    "min_per_gb"
                ]
                * spim_size_gb(wildcards, 0)
                / config["cellseg3d_n_gpus"]
            )
            * attempt
        ),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        start_level=config["cellseg3d_level"],
        voxel_um=config["cellseg3d_voxel_um"],
        stride=config["cellseg3d_stride"],
        chunk=config["cellseg3d_chunk"],
        batch_size=config["cellseg3d_batch_size"],
        n_gpus=config["cellseg3d_n_gpus"],
        blocks_in_flight=config["cellseg3d_blocks_in_flight"],
        local_contrast=lambda wildcards: config["cellseg3d_local_contrast"][
            wildcards.variant
        ],
        contrast_um=config["cellseg3d_local_contrast_um"],
        read_procs=config["inference_read_procs"],
    script:
        "../scripts/cellseg3d.py"


rule binarize_cellseg3d:
    """cellseg3d probability >= the variant's threshold as a 0/100 mask at
    segmentation_level, for the object methods, field fraction and QC."""
    input:
        probseg=bids_oz_in(**cellseg3d_probseg_kwargs),
        spim=spim_input,
        spim_json=spim_json_input,
    output:
        mask=bids_oz_out(
            root=root,
            datatype="seg",
            stain="{stain}",
            level=config["segmentation_level"],
            desc="cellseg3d+{variant}",
            suffix="mask.{ext}",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        stain=cellseg3d_stain_regex,
        variant=cellseg3d_variant_regex,
    threads: 32
    resources:
        mem_mb=scaled_mem_mb(32000, 25, config["segmentation_level"]),
        disk_mb=2097152,
        runtime=scaled_runtime(30, 0.1, config["segmentation_level"]),
    params:
        zarrnii_kwargs=zarrnii_in_kwargs,
        target_level=config["segmentation_level"],
        threshold=lambda wildcards: config["cellseg3d_mask_threshold"][
            wildcards.variant
        ],
    script:
        # the same thresholding as acenuc's uint8 probability
        "../scripts/binarize_acenuc.py"
