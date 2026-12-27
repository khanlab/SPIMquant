"""
Brain masking workflow for SPIMquant.

This module creates brain tissue masks using Gaussian mixture modeling (Atropos)
combined with template-derived priors. The masks separate brain tissue from
background and are used in subsequent intensity correction and registration steps.

Key workflow stages:
1. Downsampling and preprocessing for GMM segmentation
2. Atropos tissue classification (k-class GMM with MRF smoothing)
3. Initial affine registration to template
4. Transform template brain mask to subject space as prior
5. Combine GMM classes with template prior to create final brain mask

The workflow uses iterative registration to align a template-based prior with
tissue classification results, improving mask quality especially at brain boundaries.
"""


rule pre_atropos:
    """Prepare image for Atropos segmentation.

    Downsamples and preprocesses the SPIM image for efficient tissue classification.
    Applies log transformation and intensity normalization to improve GMM convergence.
    Also creates a mask of non-zero voxels, so that zero padding (e.g. from partial
    acquisitions) is excluded -- otherwise it forms a zero-variance class that
    makes Atropos fail with a singular covariance. Intensities are not clipped
    after stretching, for the same reason.
    """
    input:
        nii=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        downsampled=temp(
            bids(
                root=root,
                datatype="micr",
                stain="{stain}",
                level="{level}",
                desc="preAtropos",
                suffix="SPIM.nii.gz",
                **inputs["spim"].wildcards,
            ),
        ),
        mask=temp(
            bids(
                root=root,
                datatype="micr",
                stain="{stain}",
                level="{level}",
                desc="preAtropos",
                suffix="mask.nii",
                **inputs["spim"].wildcards,
            ),
        ),
    group:
        "subj_mask"
    conda:
        "../envs/c3d.yaml"
    threads: 1
    resources:
        mem_mb=scaled_mem_mb(1500, 6000),
        runtime=10,
    params:
        downsampling=(
            "10%"
            if config["sloppy"]
            else config["masking"]["pre_atropos_downsampling"]
        ),
    shell:
        "c3d {input.nii} -resample {params.downsampling} -as RESAMPLED "
        " -shift 1 -log -stretch 2% 98% 0 100 -o {output.downsampled} "
        " -push RESAMPLED -thresh 0 0 0 1 -o {output.mask}"


rule atropos_seg:
    """Perform tissue classification using Atropos (k-class GMM).

    Uses ANTs Atropos to classify tissue into k intensity classes via Gaussian
    mixture modeling with Markov random field (MRF) spatial smoothing. Outputs
    a discrete segmentation and posterior probability maps for each class.

    Automatically decrements k from init_k down to min_k if Atropos fails,
    handling cases where the image lacks enough distinct intensity classes.
    """
    input:
        downsampled=rules.pre_atropos.output.downsampled,
        mask=rules.pre_atropos.output.mask,
    output:
        dseg=temp(
            bids(
                root=root,
                datatype="micr",
                stain="{stain}",
                level="{level}",
                desc="dsAtropos",
                suffix="dseg.nii",
                **inputs["spim"].wildcards,
            ),
        ),
        posteriors_dir=temp(
            directory(
                bids(
                    root=root,
                    datatype="micr",
                    stain="{stain}",
                    level="{level}",
                    desc="Atropos",
                    suffix="posteriors",
                    **inputs["spim"].wildcards,
                )
            ),
        ),
    group:
        "subj_mask"
    conda:
        "../envs/ants.yaml"
    threads: 16
    resources:
        mem_mb=scaled_mem_mb(2000, 12000),
        runtime=scaled_runtime(10, 180),
    params:
        mrf_smoothing=0.3,
        mrf_radius="2x2x2",
        init_k=config["masking"]["gmm_init_k"],
        min_k=config["masking"]["gmm_min_k"],
    script:
        "../scripts/atropos_seg.py"


rule post_atropos:
    input:
        ref=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        dseg=rules.atropos_seg.output.dseg,
    output:
        dseg=temp(
            bids(
                root=root,
                datatype="micr",
                stain="{stain}",
                level="{level}",
                desc="Atropos",
                suffix="dseg.nii",
                **inputs["spim"].wildcards,
            ),
        ),
    group:
        "subj_mask"
    conda:
        "../envs/c3d.yaml"
    threads: 1
    resources:
        mem_mb=scaled_mem_mb(1500, 7500),
        runtime=10,
    shell:
        "c3d -interpolation NearestNeighbor {input.ref} {input.dseg} -reslice-identity -o {output.dseg}"


rule init_affine_reg:
    """Perform initial affine registration for obtaining mask priors.

    Registers subject SPIM to template using 12-DOF affine transformation.
    This initial alignment enables template brain masks to be warped to subject
    space as priors for brain masking, even before final registration.
    """
    input:
        template=get_template_for_reg,
        subject=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["registration_level"],
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        xfm_ras=temp(
            bids(
                root=root,
                datatype="xfm",
                from_="subject",
                to="{template}",
                type_="ras",
                desc="initaffine",
                suffix="xfm.txt",
                **inputs["spim"].wildcards,
            ),
        ),
        warped=temp(
            bids(
                root=root,
                datatype="xfm",
                space="{template}",
                desc="initaffinewarped",
                suffix="SPIM.nii.gz",
                **inputs["spim"].wildcards,
            ),
        ),
    log:
        bids(
            root="logs",
            datatype="init_affine_reg",
            space="{template}",
            suffix="log.txt",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_mask"
    threads: 32
    resources:
        mem_mb=8000,
        runtime=15,
    params:
        iters=reg_iters(config["masking"], "init_affine_iters"),
        jitter=config["masking"]["init_affine_jitter"],
    shell:
        "greedy -threads {threads} -d 3 -i {input.template} {input.subject} "
        " -a -dof 12 -ia-image-centers -m NMI -o {output.xfm_ras} "
        " -n {params.iters} -jitter {params.jitter} && "
        " greedy -threads {threads} -d 3 -rf {input.template} "
        "  -rm {input.subject} {output.warped} "
        "  -r {output.xfm_ras}"


rule affine_transform_template_mask_to_subject:
    input:
        ref=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["registration_level"],
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        dseg=rules.import_mask.output.mask,
        xfm_ras=rules.init_affine_reg.output.xfm_ras,
    output:
        dseg=temp(
            bids(
                root=root,
                datatype="micr",
                desc="initaffine",
                from_="{template}",
                suffix="mask.nii.gz",
                **inputs["spim"].wildcards,
            ),
        ),
    group:
        "subj_mask"
    threads: 8
    resources:
        mem_mb=scaled_mem_mb(2000, 26000, config["registration_level"]),
        runtime=10,
    shell:
        " greedy -threads {threads} -d 3 -rf {input.ref} "
        " -ri NN"
        "  -rm {input.dseg} {output.dseg} "
        "  -r {input.xfm_ras},-1 "


rule create_mask_from_gmm_and_prior:
    """Create final brain mask by combining GMM classes with template prior.

    Combines tissue classification results from Atropos with the template-derived
    brain mask voxel-wise: the blurred template mask gives prior odds of brain,
    and each GMM class contributes a likelihood ratio estimated from how often it
    occurs in the confident brain core vs confident background. This does not
    assume the background is the darkest class (e.g. agar-embedded samples).
    """
    input:
        tissue_dseg=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="Atropos",
            suffix="dseg.nii",
            **inputs["spim"].wildcards,
        ),
        template_mask=lambda wildcards: (
            rules.warp_ref_mask_to_aux.output.mask
            if is_aux_scan(wildcards)
            else bids(
                root=root,
                datatype="micr",
                desc="initaffine",
                from_=config["template"],
                suffix="mask.nii.gz",
                **inputs["spim"].wildcards,
            )
        ).format(**wildcards),
    output:
        mask=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        level=config["registration_level"],
    group:
        "subj_mask"
    threads: 1
    resources:
        mem_mb=scaled_mem_mb(2000, 9000),
        runtime=scaled_runtime(10, 80),
    params:
        prior_sigma_mm=config["masking"]["prior_sigma_mm"],
        margin_mm=config["masking"]["prior_margin_mm"],
        grow_mm=config["masking"]["grow_mm"],
        grow_min_lr=config["masking"]["grow_min_lr"],
    script:
        "../scripts/create_mask_from_gmm_and_prior.py"


rule create_mask_from_gmm:
    input:
        dseg=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="Atropos",
            suffix="dseg.nii",
            **inputs["spim"].wildcards,
        ),
    output:
        mask=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="brain1class",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    conda:
        "../envs/c3d.yaml"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=15,
    params:
        bg_label=config["masking"]["gmm_bg_class"],
    shell:
        "c3d {input} -threshold {params.bg_label} {params.bg_label} 0 1 -o {output}"


ruleorder: create_mask_from_gmm_and_prior > reslice_mask_to_level


rule reslice_mask_to_level:
    input:
        ref=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        mask=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=config["registration_level"],
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        mask=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        level=config["correction_level"],
    group:
        "subj_mask"
    conda:
        "../envs/c3d.yaml"
    threads: 1
    resources:
        mem_mb=3000,
        runtime=10,
    shell:
        "c3d -interpolation NearestNeighbor {input.ref} {input.mask} -reslice-identity -o {output.mask}"
