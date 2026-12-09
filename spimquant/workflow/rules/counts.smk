rule counts_per_voxel:
    """Calculate counts per voxel based on points"""
    input:
        ref_spim=spim_input,
        spim_json=spim_json_input,
        regionprops_parquet=bids(
            root=root,
            datatype="tabular",
            stain="{stain}",
            desc="{desc}",
            obj="{obj}",
            suffix="regionprops.parquet",
            **inputs["spim"].wildcards,
        ),
    output:
        counts_nii=bids(
            root=root,
            datatype="seg",
            level="{level}",
            stain="{stain}",
            desc="{desc}",
            obj="{obj}",
            suffix="counts.nii.gz",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_quant"
    threads: 1
    resources:
        mem_mb=point_counts_mem_mb(
            lambda wildcards, input: input.regionprops_parquet, spim_voxels
        ),
        runtime=10,
    params:
        coord_column_names=config["coord_column_names"],
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/counts_per_voxel.py"


rule counts_per_voxel_template:
    """Calculate counts per voxel based on points
    in template space"""
    input:
        template=bids(root=root, template="{template}", suffix="anat.nii.gz"),
        regionprops_parquet=bids(
            root=root,
            datatype="tabular",
            stain="{stain}",
            space="{template}",
            desc="{desc}",
            obj="{obj}",
            suffix="regionprops.parquet",
            **inputs["spim"].wildcards,
        ),
    output:
        counts_nii=bids(
            root=root,
            datatype="seg",
            stain="{stain}",
            space="{template}",
            desc="{desc}",
            obj="{obj}",
            suffix="counts.nii.gz",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_quant"
    threads: 1
    resources:
        # the template-space table is made in the same group job, so count the
        # subject-space one it is made from
        mem_mb=point_counts_mem_mb(
            lambda wildcards, input: str(input.regionprops_parquet).replace(
                f"_space-{wildcards.template}", ""
            ),
            template_voxels,
            grid_loaded=True,
        ),
        runtime=10,
    params:
        coord_column_names=config["template_coord_column_names"],
    script:
        "../scripts/counts_per_voxel_template.py"


rule coloc_per_voxel_template:
    """Calculate coloc counts per voxel based on points
    in template space"""
    input:
        template=bids(root=root, template="{template}", suffix="anat.nii.gz"),
        coloc_parquet=bids(
            root=root,
            datatype="tabular",
            space="{template}",
            suffix="coloc.parquet",
            **inputs["spim"].wildcards,
        ),
    output:
        counts_nii=bids(
            root=root,
            datatype="seg",
            space="{template}",
            suffix="coloccounts.nii.gz",
            **inputs["spim"].wildcards,
        ),
    threads: 1
    resources:
        mem_mb=point_counts_mem_mb(
            lambda wildcards, input: input.coloc_parquet,
            template_voxels,
            grid_loaded=True,
        ),
        runtime=30,
    params:
        coord_column_names=config["template_coloc_coord_column_names"],
    script:
        "../scripts/coloc_per_voxel_template.py"
