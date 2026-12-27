"""
Template registration workflow for SPIMquant.

This module handles the complete registration pipeline from subject SPIM data to template space.
It includes intensity correction, affine and deformable registration, transformation of labels,
and quality control reporting.

Key workflow stages:
1. Intensity correction (N4 bias field correction)
2. Brain masking and cropping
3. Affine registration to template
4. Deformable registration refinement
5. Forward/inverse transformations
6. Label resampling and warping
7. Quality control report generation

The workflow supports multiple templates (ABAv3, MBMv3, turone, DSURQE, MouseIn and the lightsheet cohort templates) and handles
both NIfTI and OME-Zarr formats for different resolution levels.
"""


rule n4:
    """Apply N4 bias field correction to SPIM images.

    Uses ANTs N4BiasFieldCorrection to correct intensity inhomogeneities within
    the brain mask. Outputs both the corrected image and the estimated bias field.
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
        mask=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level="{level}",
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        corrected=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="N4",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        biasfield=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="N4",
            suffix="biasfield.nii.gz",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_reg"
    conda:
        "../envs/ants.yaml"
    threads: 1
    resources:
        mem_mb=scaled_mem_mb(2000, 22000),
        runtime=scaled_runtime(10, 30),
    shell:
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "N4BiasFieldCorrection -i {input.nii}"
        " -o [{output.corrected},{output.biasfield}]"
        " -x {input.mask} "
        " -d 3 -v "


rule apply_mask_to_corrected:
    """Apply brain mask to N4-corrected image.

    Multiplies the N4-corrected image with the brain mask to extract brain tissue,
    removing background and non-brain regions.
    """
    input:
        corrected=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="N4",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        mask=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level="{level}",
            desc="brain",
            suffix="mask.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        masked=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            desc="N4brain",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_reg"
    conda:
        "../envs/c3d.yaml"
    threads: 1
    resources:
        mem_mb=scaled_mem_mb(2000, 14000),
        runtime=10,
    shell:
        "c3d {input.corrected} {input.mask} -multiply -o {output.masked}"


rule crop_template:
    """Crop template to hemisphere for registration.

    Allows registration to left or right hemisphere only by cropping the template
    to the specified hemisphere region.
    """
    input:
        template=bids(root=root, template="{template}", suffix="{suffix}.nii.gz"),
    output:
        cropped=bids(
            root=root,
            template="{template}",
            desc="{hemisphere}crop",
            suffix="{suffix}.nii.gz",
        ),
    threads: 1
    resources:
        mem_mb=1500,
        runtime=15,
    params:
        hemisphere="{hemisphere}",
    script:
        "../scripts/crop_template.py"


def _reg_moving_stain(stain):
    return bids(
        root=root,
        datatype="micr",
        stain=stain,
        level=config["registration_level"],
        desc=config["templatereg"]["desc"],
        suffix="SPIM.nii.gz",
        **inputs["spim"].wildcards,
    )


_reg_moving = _reg_moving_stain(stain_for_reg)


def _reg_other_stains(wildcards):
    """Stains registered as well as stain_for_reg, for multichannel methods."""
    if not reg_presets[wildcards.reg].get("multichannel"):
        return []
    return template_reg_stains(wildcards.template)[1:]


def _reg_extra_fixed(wildcards):
    return [
        get_template_path(root, wildcards.template, config.get("template_crop"), stain)
        for stain in _reg_other_stains(wildcards)
    ]


def _reg_extra_moving(wildcards):
    return [
        _reg_moving_stain(stain).format(**wildcards)
        for stain in _reg_other_stains(wildcards)
    ]


def _reg_extra_pairs(wildcards):
    """greedy image pairs for the other stains, template and subject."""
    return " ".join(
        f"-i {fixed} {moving}"
        for fixed, moving in zip(
            _reg_extra_fixed(wildcards), _reg_extra_moving(wildcards)
        )
    )


def _reg_xfm(suffix, from_="subject", to="{template}", desc="{reg}", **kwargs):
    return bids(
        root=root,
        datatype="xfm",
        from_=from_,
        to=to,
        desc=desc,
        suffix=suffix,
        **kwargs,
        **inputs["spim"].wildcards,
    )


def _reg_warped(desc):
    return bids(
        root=root,
        datatype="xfm",
        space="{template}",
        stain=stain_for_reg,
        desc=desc,
        suffix="SPIM.nii.gz",
        **inputs["spim"].wildcards,
    )


rule affine_reg:
    """Affine registration with greedy, for methods with backend: greedy.

    Writes the transformation and the warped image for QC. Methods with
    affine: false use the identity instead. The same rule, with other paths,
    registers the original template to a cohort template (cohort_template.smk).
    """
    input:
        fixed=get_template_for_reg,
        moving=_reg_moving,
        extra_fixed=_reg_extra_fixed,
        extra_moving=_reg_extra_moving,
    output:
        xfm_ras=temp(_reg_xfm("xfm.txt", desc="{reg}affine", type_="ras")),
        warped=temp(_reg_warped("{reg}affinewarped")),
    log:
        bids(
            root="logs",
            datatype="affine_reg",
            space="{template}",
            desc="{reg}",
            suffix="log.txt",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        reg=reg_constraint("greedy"),
    group:
        "subj_reg"
    threads: 32
    resources:
        mem_mb=reg_mem_mb(16000),
        runtime=45,
    params:
        affine=lambda wildcards: reg_presets[wildcards.reg]["affine"],
        init="-ia-image-centers",
        metric=lambda wildcards: reg_presets[wildcards.reg]["metric"],
        iters=lambda wildcards: reg_iters(reg_presets[wildcards.reg], "affine_iters"),
        jitter=lambda wildcards: reg_presets[wildcards.reg].get("affine_jitter", 0),
        identity=reg_identity_ras,
        extra_pairs=_reg_extra_pairs,
    shell:
        "(if [ '{params.affine}' = 'True' ]; then "
        " greedy -threads {threads} -d 3 -i {input.fixed} {input.moving} {params.extra_pairs} "
        "  -a -dof 12 {params.init} -m {params.metric} -o {output.xfm_ras} "
        "  -n {params.iters} -jitter {params.jitter}; "
        "else {params.identity} > {output.xfm_ras}; fi && "
        " greedy -threads {threads} -d 3 -rf {input.fixed} "
        "  -rm {input.moving} {output.warped} "
        "  -r {output.xfm_ras}) &> {log}"


rule convert_ras_to_itk:
    """Convert greedy's RAS affine to ITK format, for applying with ANTs tools."""
    input:
        xfm_ras=rules.affine_reg.output.xfm_ras,
    output:
        xfm_itk=temp(_reg_xfm("xfm.txt", desc="{reg}affine", type_="itk")),
    wildcard_constraints:
        reg=reg_constraint("greedy"),
    group:
        "subj_reg"
    conda:
        "../envs/c3d.yaml"
    threads: 1
    resources:
        mem_mb=1500,
        runtime=10,
    shell:
        "c3d_affine_tool {input.xfm_ras} -oitk {output.xfm_itk}"


rule deform_reg:
    """Deformable registration with greedy, starting from affine_reg.

    Writes the forward and inverse warps, and the warped image for QC.
    """
    input:
        fixed=get_template_for_reg,
        moving=_reg_moving,
        extra_fixed=_reg_extra_fixed,
        extra_moving=_reg_extra_moving,
        xfm_ras=rules.affine_reg.output.xfm_ras,
    output:
        warp=temp(_reg_xfm("warp.nii.gz")),
        invwarp=temp(_reg_xfm("warp.nii.gz", from_="{template}", to="subject")),
        warped=temp(_reg_warped("{reg}deformwarped")),
    log:
        bids(
            root="logs",
            datatype="deform_reg",
            space="{template}",
            desc="{reg}",
            suffix="log.txt",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        reg=reg_constraint("greedy"),
    group:
        "subj_reg"
    threads: 32
    resources:
        mem_mb=reg_mem_mb(20000),
        runtime=5 if config["sloppy"] else 30,
    params:
        iters=lambda wildcards: reg_iters(reg_presets[wildcards.reg], "deform_iters"),
        metric=lambda wildcards: reg_presets[wildcards.reg]["metric"],
        sigma1=lambda wildcards: reg_presets[wildcards.reg]["sigma1"],
        sigma2=lambda wildcards: reg_presets[wildcards.reg]["sigma2"],
        extra_pairs=_reg_extra_pairs,
    shell:
        "(greedy -threads {threads} -d 3 -i {input.fixed} {input.moving} {params.extra_pairs} "
        " -it {input.xfm_ras} -m {params.metric} "
        " -oinv {output.invwarp} "
        " -o {output.warp} -n {params.iters} -s {params.sigma1} {params.sigma2} && "
        " greedy -threads {threads} -d 3 -rf {input.fixed} "
        "  -rm {input.moving} {output.warped} "
        "  -r {output.warp} {input.xfm_ras}) &> {log}"


rule reg_ants:
    """Affine and deformable registration with antsRegistration (backend: ants)."""
    input:
        fixed=get_template_for_reg,
        moving=_reg_moving,
        extra_fixed=_reg_extra_fixed,
        extra_moving=_reg_extra_moving,
    output:
        xfm_itk=temp(_reg_xfm("xfm.txt", desc="{reg}affine", type_="itk")),
        warp=temp(_reg_xfm("warp.nii.gz")),
        invwarp=temp(_reg_xfm("warp.nii.gz", from_="{template}", to="subject")),
        warped_affine=temp(_reg_warped("{reg}affinewarped")),
        warped=temp(_reg_warped("{reg}deformwarped")),
    log:
        bids(
            root="logs",
            datatype="reg_ants",
            space="{template}",
            desc="{reg}",
            suffix="log.txt",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        reg=reg_constraint("ants"),
    conda:
        "../envs/ants.yaml"
    threads: 32
    resources:
        mem_mb=reg_mem_mb(32000),
        runtime=per_attempt(5 if config["sloppy"] else 240),
    params:
        args=lambda wildcards, input: ants_reg_args(
            reg_presets[wildcards.reg],
            input.fixed,
            input.moving,
            center_init=True,
            extra_fixed=_reg_extra_fixed(wildcards),
            extra_moving=_reg_extra_moving(wildcards),
        ),
        identity=reg_identity_itk,
    shell:
        "(export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads}; "
        "tmp=$(mktemp -d) && "
        "antsRegistration {params.args} -o $tmp/reg_ && "
        "if [ -f $tmp/reg_0GenericAffine.mat ]; then "
        " ConvertTransformFile 3 $tmp/reg_0GenericAffine.mat {output.xfm_itk}; "
        "else {params.identity} > {output.xfm_itk}; fi && "
        "mv $tmp/reg_*[0-9]Warp.nii.gz {output.warp} && "
        "mv $tmp/reg_*InverseWarp.nii.gz {output.invwarp} && "
        "antsApplyTransforms -d 3 -u float -i {input.moving} -r {input.fixed} "
        " -o {output.warped_affine} -t {output.xfm_itk} && "
        "antsApplyTransforms -d 3 -u float -i {input.moving} -r {input.fixed} "
        " -o {output.warped} -t {output.warp} {output.xfm_itk} && "
        "rm -r $tmp) &> {log}"


rule reg_fireants:
    """Affine and deformable registration with FireANTs (backend: fireants, GPU)."""
    input:
        fixed=get_template_for_reg,
        moving=_reg_moving,
        extra_fixed=_reg_extra_fixed,
        extra_moving=_reg_extra_moving,
    output:
        xfm_itk=temp(_reg_xfm("xfm.txt", desc="{reg}affine", type_="itk")),
        warp=temp(_reg_xfm("warp.nii.gz")),
        invwarp=temp(_reg_xfm("warp.nii.gz", from_="{template}", to="subject")),
        warped_affine=temp(_reg_warped("{reg}affinewarped")),
        warped=temp(_reg_warped("{reg}deformwarped")),
    wildcard_constraints:
        reg=reg_constraint("fireants"),
    threads: 8
    resources:
        gpu=1,
        tasks_per_gpu=0,
        cpus_per_gpu=8,
        mem_mb=reg_mem_mb(32000),
        runtime=30,
    params:
        preset=lambda wildcards: {
            **reg_presets[wildcards.reg],
            "affine_iters": reg_iters(reg_presets[wildcards.reg], "affine_iters"),
            "deform_iters": reg_iters(reg_presets[wildcards.reg], "deform_iters"),
        },
        init_centers=lambda wildcards: reg_presets[wildcards.reg]["affine"],
        extra_fixed=_reg_extra_fixed,
        extra_moving=_reg_extra_moving,
    script:
        "../scripts/reg_fireants.py"


rule compose_subject_to_template_warp:
    """Compose a method's affine and warp into a composite warp field per direction.

    from-subject_to-{template} resamples subject images into template space,
    and from-{template}_to-subject is its inverse.
    """
    input:
        ref=rules.import_template_anat.output.anat,
        subject=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["registration_level"],
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        xfm_itk=_reg_xfm("xfm.txt", desc="{reg}affine", type_="itk"),
        warp=_reg_xfm("warp.nii.gz"),
        invwarp=_reg_xfm("warp.nii.gz", from_="{template}", to="subject"),
    output:
        xfm_composite=_reg_xfm("xfm.nii.gz"),
        xfm_composite_inv=_reg_xfm("xfm.nii.gz", from_="{template}", to="subject"),
    wildcard_constraints:
        reg=reg_constraint(),
    group:
        "subj_reg"
    conda:
        "../envs/ants.yaml"
    threads: 4
    resources:
        mem_mb=20000,
        runtime=15,
    shell:
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "antsApplyTransforms -d 3 -o [{output.xfm_composite},1] "
        " -r {input.ref} -t {input.warp} {input.xfm_itk} && "
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "antsApplyTransforms -d 3 -o [{output.xfm_composite_inv},1] "
        " -r {input.subject} -t [{input.xfm_itk},1] {input.invwarp}"


rule compose_subject_warp_from_cohort_build:
    """Subject<->cohort template warps from the warps saved by the cohort build.

    Chains the subject's affine to the original template with its warp to the
    cohort template, instead of registering the subject again. Used when
    --template is a cohort template built from this subject. A point in the output
    space goes through the first transform listed after -t first.
    """
    input:
        ref=rules.import_template_anat.output.anat,
        subject=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level=config["registration_level"],
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        warp=lambda wildcards: _cohort_warp_paths(wildcards)["warp"],
        invwarp=lambda wildcards: _cohort_warp_paths(wildcards)["invwarp"],
        to_orig=lambda wildcards: _cohort_warp_paths(wildcards)["to_orig"],
        from_orig=lambda wildcards: _cohort_warp_paths(wildcards)["from_orig"],
    output:
        xfm_composite=_reg_xfm("xfm.nii.gz", desc="cohort"),
        xfm_composite_inv=_reg_xfm(
            "xfm.nii.gz", from_="{template}", to="subject", desc="cohort"
        ),
    group:
        "subj_reg"
    conda:
        "../envs/ants.yaml"
    threads: 4
    resources:
        mem_mb=20000,
        runtime=15,
    shell:
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "antsApplyTransforms -d 3 -o [{output.xfm_composite},1] "
        " -r {input.ref} -t {input.warp} {input.to_orig} && "
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "antsApplyTransforms -d 3 -o [{output.xfm_composite_inv},1] "
        " -r {input.subject} -t {input.from_orig} {input.invwarp}"


if via_template:

    def _via_template_xfm(from_, to):
        return bids(
            root=root, template=via_template, from_=from_, to=to, suffix="xfm.nii.gz"
        )

    rule import_via_template_xfm:
        """Import the --via-template's warps to and from --template."""
        input:
            xfm=lambda wildcards: storage(
                ancient(
                    resources_path(
                        config["templates"][via_template]["xfms"][config["template"]][
                            "from" if wildcards.xfmto == via_template else "to"
                        ]
                    )
                )
            ),
        output:
            xfm=_via_template_xfm("{xfmfrom}", "{xfmto}"),
        wildcard_constraints:
            xfmfrom=f"{via_template}|{config['template']}",
            xfmto=f"{via_template}|{config['template']}",
        localrule: True
        script:
            "../scripts/copy_nii.py"

    rule warp_via_template_spim_to_template:
        """The --via-template's image of a stain, resampled into --template.

        The reference that subjects warped to --template are compared with in
        the group QC report: it has their contrast, unlike --template's own
        image.
        """
        input:
            spim=bids(root=root, template=via_template, suffix="{stain}.nii.gz"),
            ref=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
            # from-{via}_to-{template} resamples via template images into --template
            xfm=_via_template_xfm(via_template, config["template"]),
        output:
            spim=bids(
                root=root,
                template=config["template"],
                desc=f"via{via_template}",
                suffix="{stain}.nii.gz",
            ),
        conda:
            "../envs/ants.yaml"
        threads: 4
        resources:
            mem_mb=8000,
            runtime=10,
        shell:
            "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
            "antsApplyTransforms -d 3 -i {input.spim} -r {input.ref} "
            "-t {input.xfm} -o {output.spim}"

    rule compose_subject_warp_via_template:
        """Subject<->--template warps via the --via-template.

        Chains the subject's warps to the via template with the via template's
        warps to --template. A point in the output space goes through the first
        transform listed after -t first.
        """
        input:
            ref=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
            subject=rules.compose_subject_to_template_warp.input.subject,
            to_via=lambda wildcards: _reg_xfm("xfm.nii.gz", to=via_template).format(
                reg=subject_direct_method(wildcards), **wildcards
            ),
            from_via=lambda wildcards: _reg_xfm(
                "xfm.nii.gz", from_=via_template, to="subject"
            ).format(reg=subject_direct_method(wildcards), **wildcards),
            # from-{via}_to-{template} resamples via template images into --template
            via_to_template=_via_template_xfm(via_template, config["template"]),
            template_to_via=_via_template_xfm(config["template"], via_template),
        output:
            xfm_composite=_reg_xfm("xfm.nii.gz", to=config["template"], desc=via_desc),
            xfm_composite_inv=_reg_xfm(
                "xfm.nii.gz", from_=config["template"], to="subject", desc=via_desc
            ),
        group:
            "subj_reg"
        conda:
            "../envs/ants.yaml"
        threads: 4
        resources:
            mem_mb=20000,
            runtime=15,
        shell:
            "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
            "antsApplyTransforms -d 3 -o [{output.xfm_composite},1] -r {input.ref} "
            " -t {input.via_to_template} {input.to_via} && "
            "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
            "antsApplyTransforms -d 3 -o [{output.xfm_composite_inv},1] "
            " -r {input.subject} -t {input.from_via} {input.template_to_via}"


rule select_subject_to_template_warp:
    """Link the warps every downstream rule uses to the subject's selected method."""
    input:
        xfm_composite=lambda wildcards: _reg_xfm("xfm.nii.gz").format(
            reg=subject_reg_method(wildcards), **wildcards
        ),
        xfm_composite_inv=lambda wildcards: _reg_xfm(
            "xfm.nii.gz", from_="{template}", to="subject"
        ).format(reg=subject_reg_method(wildcards), **wildcards),
    output:
        xfm_composite=bids(
            root=root,
            datatype="xfm",
            from_="subject",
            to="{template}",
            suffix="xfm.nii.gz",
            **inputs["spim"].wildcards,
        ),
        xfm_composite_inv=bids(
            root=root,
            datatype="xfm",
            from_="{template}",
            to="subject",
            suffix="xfm.nii.gz",
            **inputs["spim"].wildcards,
        ),
    localrule: True
    shell:
        "ln -srf {input.xfm_composite} {output.xfm_composite} && "
        "ln -srf {input.xfm_composite_inv} {output.xfm_composite_inv}"


def _template_zarr_input(wildcards):
    """SPIM input for deform_spim_to_template_zarr: raw or intensity corrected."""
    if wildcards.desc == "raw":
        return spim_input(wildcards)
    return bids_oz_in(
        root=work,
        datatype="seg",
        stain="{stain}",
        level="{level}",
        desc="{desc}",
        suffix="SPIM.{ext}",
        **inputs["spim"].wildcards,
    ).format(**wildcards)


rule deform_spim_to_template_zarr:
    """Resample SPIM data into template space at {res} um (OME-Zarr).

    The output has isotropic {res} um voxels ({res} uses p for a decimal point,
    e.g. 2p5) and covers the registration template's field of view (extended
    by under a voxel where needed), sampled from
    the SPIM image at pyramid {level} through the subject-to-template composite
    warp with zarrnii's block-wise resampler, and is written with pyramid
    levels down to ~128 voxels, as Imaris does.
    desc-raw uses the raw channel; desc-corrected<method> uses the intensity
    corrected image at the same level (--template_spim_corrected).
    """
    input:
        spim=_template_zarr_input,
        spim_json=lambda wildcards: (
            spim_json_input(wildcards) if wildcards.desc == "raw" else []
        ),
        xfm_composite=bids(
            root=root,
            datatype="xfm",
            from_="subject",
            to="{template}",
            suffix="xfm.nii.gz",
            **inputs["spim"].wildcards,
        ),
        ref=get_template_for_reg,
    output:
        spim=bids_oz_out(
            root=root,
            datatype="micr",
            stain="{stain}",
            space="{template}",
            res="{res}um",
            desc="{desc}",
            level="{level}",
            suffix="SPIM.{ext}",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        res="[0-9]+(p[0-9]+)?",
        desc="raw|corrected[a-z0-9]+",
    threads: 32
    resources:
        # dask splits this between workers of 2 threads, and a 256^3 output
        # block peaks at ~1.1 GB
        mem_mb=scaled_mem_mb(128000, 0),
        runtime=scaled_runtime(30, 1),
    params:
        corrected=lambda wildcards: wildcards.desc != "raw",
        zarrnii_kwargs=lambda wildcards, input: (
            zarrnii_in_kwargs(wildcards, input) if wildcards.desc == "raw" else {}
        ),
        chunks=config["template_spim_chunks"],
        io=config["template_spim_io"],
    script:
        "../scripts/deform_spim_to_template_zarr.py"


rule deform_spim_nii_to_template_nii:
    input:
        spim=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        ref=rules.import_template_anat.output.anat,
        xfm_composite=bids(
            root=root,
            datatype="xfm",
            from_="subject",
            to="{template}",
            suffix="xfm.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        spim=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level="{level}",
            space="{template}",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_reg"
    conda:
        "../envs/ants.yaml"
    threads: 8
    resources:
        mem_mb=scaled_mem_mb(8000, 32000),
        runtime=10,
    shell:
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "antsApplyTransforms -d 3 -v -n Linear "
        " -i {input.spim} -o {output.spim} "
        " -r {input.ref} -t {input.xfm_composite}"


rule deform_template_dseg_to_subject_nii:
    """Transform template atlas labels to subject space.

    Applies composite inverse warp to bring template segmentation labels into
    subject space. Uses nearest-neighbor interpolation to preserve discrete label
    values. This enables atlas-based analysis in native subject space.
    """
    input:
        ref=bids(
            root=root,
            datatype="micr",
            stain=stain_for_reg,
            level="{level}",
            suffix="SPIM.nii.gz",
            **inputs["spim"].wildcards,
        ),
        dseg=bids(root=root, template="{template}", seg="{seg}", suffix="dseg.nii.gz"),
        xfm_composite_inv=bids(
            root=root,
            datatype="xfm",
            from_="{template}",
            to="subject",
            suffix="xfm.nii.gz",
            **inputs["spim"].wildcards,
        ),
    output:
        dseg=bids(
            root=root,
            datatype="parc",
            seg="{seg}",
            level="{level}",
            from_="{template}",
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_reg"
    conda:
        "../envs/ants.yaml"
    threads: 8
    resources:
        mem_mb=scaled_mem_mb(2500, 16000),
        runtime=10,
    shell:
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "antsApplyTransforms -d 3 -v -n NearestNeighbor "
        " -i {input.dseg} -o {output.dseg} "
        " -r {input.ref} -t {input.xfm_composite_inv}"


_qc_warped = bids(
    root=root,
    datatype="xfm",
    space="{template}",
    stain="{stain}",
    desc="{reg}qcwarped",
    suffix="SPIM.nii.gz",
    **inputs["spim"].wildcards,
)
# the template stains in the reports, or else the one compared to the template's anat
_report_stains = reg_stains or [stain_for_reg]


def _template_report_stains(wildcards):
    return template_reg_stains(wildcards.template) or [stain_for_reg]


def _report_fixed(wildcards, stain):
    suffix = stain if template_reg_stains(wildcards.template) else None
    return get_template_path(
        root, wildcards.template, config.get("template_crop"), suffix
    )


rule warp_stain_for_report:
    """Resample a stain with a method's composite warp, for the reports."""
    input:
        moving=lambda wildcards: _reg_moving_stain(wildcards.stain).format(**wildcards),
        ref=lambda wildcards: _report_fixed(wildcards, wildcards.stain),
        xfm=_reg_xfm("xfm.nii.gz"),
    output:
        temp(_qc_warped),
    wildcard_constraints:
        reg=qc_reg_constraint(),
        stain="|".join(_report_stains),
    conda:
        "../envs/ants.yaml"
    threads: 8
    resources:
        mem_mb=per_attempt(16000),
        runtime=per_attempt(15),
    shell:
        "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
        "antsApplyTransforms -d 3 -v -n Linear "
        " -i {input.moving} -o {output} -r {input.ref} -t {input.xfm}"


rule registration_qc_report:
    """Report on the affine and deformable stages of one registration method."""
    input:
        template=get_template_for_reg,
        warped_affine=_reg_warped("{reg}affinewarped"),
        warped_deform=_reg_warped("{reg}deformwarped"),
        warp=_reg_xfm("xfm.nii.gz"),
        extra_fixed=lambda wildcards: [
            _report_fixed(wildcards, stain)
            for stain in _template_report_stains(wildcards)[1:]
        ],
        extra_warped=lambda wildcards: [
            _qc_warped.format(stain=stain, **wildcards)
            for stain in _template_report_stains(wildcards)[1:]
        ],
        dseg=lambda wildcards: bids(
            root=root,
            template=wildcards.template,
            seg=list(atlas_segs)[0],
            suffix="dseg.nii.gz",
        ),
    output:
        report_html=_reg_xfm("regqc.html", from_="SPIM", stain=stain_for_reg),
    wildcard_constraints:
        reg=qc_reg_constraint(),
    threads: 1
    resources:
        mem_mb=16000,
        runtime=30,
    params:
        subject=lambda wildcards: f"sub-{wildcards.subject}",
        template=lambda wildcards: f"tpl-{wildcards.template}",
        stains=_template_report_stains,
        method=lambda wildcards: wildcards.reg,
        parameters=lambda wildcards: reg_method_note(wildcards.reg),
    script:
        "../scripts/reg_qc_report.py"


rule reg_tune_report:
    """Compare registration methods for one subject, using the same report as QC."""
    input:
        fixed=get_template_for_reg,
        extra_fixed=lambda wildcards: [
            _report_fixed(wildcards, stain)
            for stain in _template_report_stains(wildcards)[1:]
        ],
        # from the composite warps, which are kept, so that the report can be
        # written again without repeating the registrations
        warped=lambda wildcards: [
            _qc_warped.format(reg=reg, stain=stain, **wildcards)
            for stain in _template_report_stains(wildcards)
            for reg in config["registration_tune_methods"]
        ],
        warps=lambda wildcards: [
            _reg_xfm("xfm.nii.gz").format(reg=reg, **wildcards)
            for reg in config["registration_tune_methods"]
        ],
        labels=lambda wildcards: [
            bids(
                root=root,
                template=wildcards.template,
                seg=list(atlas_segs)[0],
                suffix="dseg.nii.gz",
            )
        ]
        * len(config["registration_tune_methods"]),
    output:
        report_html=_reg_xfm(
            "regqc.html", from_="SPIM", stain=stain_for_reg, desc="tune"
        ),
    threads: 1
    resources:
        mem_mb=32000,
        runtime=60,
    params:
        subject=lambda wildcards: f"sub-{wildcards.subject}",
        template=lambda wildcards: f"tpl-{wildcards.template}",
        stains=_template_report_stains,
        methods=config["registration_tune_methods"],
        selected=config["registration_method"],
        notes={m: reg_note(reg_presets[m]) for m in reg_presets},
    script:
        "../scripts/reg_tune_report.py"


rule all_reg_tune:
    """Compare registration methods per subject (--registration_tune_methods).

    Invoke with: ``spimquant <bids_dir> <out_dir> tune_reg``
    """
    input:
        ref_spim.expand(
            rules.reg_tune_report.output.report_html,
            template=reg_template,
        ),
        # defined in landmarks.smk (included later), so looked up when evaluated
        lambda wildcards: landmark_tune_targets(),
