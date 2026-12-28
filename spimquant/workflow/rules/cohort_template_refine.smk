"""
Correct a cohort template's warps to --template with landmarks placed on it.

``spimquant <bids_dir> <out_dir> cohort_template_refine --template-landmarks ...``

The template is the one built by the cohort_template level in the same output
folder (--cohort-template-name) or, with --via-template, a pre-built one such as
vachtchatyopro. --template-landmarks-protocol gives the landmarks' positions on
--template and --template-landmarks where raters placed them on the cohort
template, both as saved by mind-spim-qc.

A smooth displacement fitted to the landmarks is added to the starting warps
(scripts/template_refine_lib.py); there is no intensity-based refinement, which
can undo it. The atlases, mask and anat are then warped from --template again, as
those of the starting template have its error. The stain templates do not change,
so subjects' registrations to the template stay valid.

Outputs are in cohort_template_refine/, a complete copy of the template under its
original file names, so that it can replace it or become a new version of its
Zenodo record.

This file is included instead of cohort_template.smk, so that a template built
earlier is read as it is, and never rebuilt.
"""

import glob as _glob

refine_name = via_template or config["cohort_template_name"]
refine_orig = config["template"]
refine_root = os.path.join(root, "cohort_template_refine")
refine_dir = os.path.join(refine_root, f"tpl-{refine_name}")
refine_zenodo = config["cohort_template_zenodo_deposition"]


def _built_template():
    """What a templates: entry holds, for the template built in this output folder."""
    built = os.path.join(root, "cohort_template")

    def path(**kwargs):
        return bids(root=built, template=refine_name, **kwargs)

    # warps of --cohort-template-reg-method, or of the one method there is
    prefix = f"tpl-{refine_name}_from-{refine_orig}_to-{refine_name}_desc-"
    methods = [
        os.path.basename(p)[len(prefix) : -len("_xfm.nii.gz")]
        for p in sorted(
            _glob.glob(
                path(from_=refine_orig, to=refine_name, desc="*", suffix="xfm.nii.gz")
            )
        )
    ]
    if not methods:
        raise ValueError(
            f"cohort_template_refine: no template tpl-{refine_name} with warps to "
            f"{refine_orig} in {os.path.abspath(built)}. Run the cohort_template level "
            "first, with the same --cohort-template-name, or give a pre-built template "
            "with --via-template"
        )
    method = config["cohort_template_reg_method"]
    if method not in methods:
        if len(methods) > 1:
            raise ValueError(
                f"cohort_template_refine: tpl-{refine_name} has warps to {refine_orig} "
                f"from several methods ({methods}); choose one with "
                "--cohort-template-reg-method"
            )
        method = methods[0]
    warps = {
        "from": path(
            from_=refine_orig, to=refine_name, desc=method, suffix="xfm.nii.gz"
        ),
        "to": path(from_=refine_name, to=refine_orig, desc=method, suffix="xfm.nii.gz"),
    }
    stains = {}
    prefix = f"tpl-{refine_name}_stain-"
    for p in sorted(_glob.glob(path(stain="*", suffix="SPIM.nii.gz"))):
        stains[os.path.basename(p)[len(prefix) : -len("_SPIM.nii.gz")]] = p
    # the stain that was registered to --template first, as in the export
    stains = dict(sorted(stains.items(), key=lambda kv: kv[0] != stain_for_reg))
    entry = {"spim_templates": stains, "xfms": {refine_orig: warps}}
    entry["atlases"] = {
        s: {}
        for s in template.get("atlases", {})
        if os.path.exists(path(seg=s, suffix="dseg.nii.gz"))
    }
    if "default_segs" in template:
        entry["default_segs"] = list(template["default_segs"])
    warps_dir = os.path.join(
        work,
        "cohort_template",
        f"work-{refine_name}",
        "fireants",
        "buildtemplate",
        "warps",
    )
    if os.path.isdir(warps_dir):
        # lets the cohort's own subjects reuse their warps from the build
        entry["cohort_warps"] = {
            "warps_dir": os.path.abspath(warps_dir),
            "orig_template": refine_orig,
            "orig_root": os.path.abspath(root),
            "reg_stain": next(iter(stains)),
        }
    return entry


refine_entry = (
    dict(config["templates"][via_template]) if via_template else _built_template()
)


def _refine_source(ref):
    """An input file of the starting template: local, or downloaded once."""
    return storage(ancient(resources_path(ref))) if via_template else ref


for _opt in ("template_landmarks", "template_landmarks_protocol"):
    if not config.get(_opt):
        raise ValueError(
            f"cohort_template_refine needs --{_opt.replace('_', '-')} (see the "
            "landmark section of the cohort template guide)"
        )
refine_placements = [
    os.path.abspath(os.path.expandvars(p)) for p in config["template_landmarks"]
]
refine_protocol = os.path.abspath(
    os.path.expandvars(config["template_landmarks_protocol"])
)
for _p in [*refine_placements, refine_protocol]:
    if not os.path.exists(_p):
        raise ValueError(f"cohort_template_refine: {_p} does not exist")

# the atlases of the starting template that --template can be warped again for
refine_segs = [
    s for s in refine_entry.get("atlases", {}) if s in template.get("atlases", {})
]
_other_segs = sorted(set(refine_entry.get("atlases", {})) - set(refine_segs))
if _other_segs:
    print(
        f"Warning: atlases {_other_segs} of tpl-{refine_name} are not in "
        f"tpl-{refine_orig}, so they cannot be made again and are left out"
    )
refine_stains = list(refine_entry["spim_templates"])
_refine_xfms = refine_entry["xfms"][refine_orig]


def bids_refine(**kwargs):
    return bids(root=refine_root, template=refine_name, **kwargs)


# original file names, so that the files replace those of the starting template
refine_warp = {
    k: os.path.join(refine_dir, os.path.basename(_refine_xfms[k]))
    for k in ("from", "to")
}
refine_landmarks_tsv = bids_refine(desc="refine", suffix="landmarks.tsv")
refine_fit_json = bids_refine(desc="refine", suffix="fit.json")
refine_report = bids_refine(desc="refine", suffix="report.html")
refine_snippet = os.path.join(refine_root, f"tpl-{refine_name}_spimquant.yml")

refine_files = (
    list(refine_warp.values())
    + [bids_refine(suffix="anat.nii.gz")]
    + ([bids_refine(desc="brain", suffix="mask.nii.gz")] if "mask" in template else [])
    + [bids_refine(stain=s, suffix="SPIM.nii.gz") for s in refine_stains]
    + [
        bids_refine(seg=s, suffix=f"dseg.{ext}")
        for s in refine_segs
        for ext in ("nii.gz", "tsv")
    ]
)
refine_upload_files = refine_files + [
    refine_landmarks_tsv,
    refine_fit_json,
    refine_report,
]


rule all_cohort_template_refine:
    input:
        refine_upload_files,
        refine_snippet,
        (
            [
                os.path.join(refine_root, "zenodo", f"{os.path.basename(f)}.uploaded")
                for f in refine_upload_files
            ]
            if refine_zenodo is not None
            else []
        ),


rule cohort_template_refine_warps:
    """Add the correction fitted to the landmarks to both warps."""
    input:
        # from-{name}_to-{template}: on the --template grid, takes its points to {name}
        forward=_refine_source(_refine_xfms["to"]),
        inverse=_refine_source(_refine_xfms["from"]),
        mask=(
            bids(root=root, template=refine_orig, desc="brain", suffix="mask.nii.gz")
            if "mask" in template
            else []
        ),
        protocol=refine_protocol,
        placements=refine_placements,
    output:
        forward=refine_warp["to"],
        inverse=refine_warp["from"],
        landmarks=refine_landmarks_tsv,
        fit=refine_fit_json,
    threads: 4
    resources:
        mem_mb=32000,
        runtime=60,
    params:
        name=refine_name,
        template=refine_orig,
        source={k: str(v) for k, v in _refine_xfms.items()},
        radius=config["template_landmarks_radius"],
    script:
        "../scripts/cohort_template_refine.py"


rule cohort_template_refine_stain:
    input:
        lambda wildcards: _refine_source(
            refine_entry["spim_templates"][wildcards.stain]
        ),
    output:
        bids_refine(stain="{stain}", suffix="SPIM.nii.gz"),
    localrule: True
    script:
        "../scripts/copy_nii.py"


_refine_warp_shell = (
    "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS={threads} "
    "antsApplyTransforms -d 3 -v -n {params.interp} "
    " -i {input.img} -o {output} -r {input.ref} -t {input.xfm}"
)


rule cohort_template_refine_anat:
    input:
        img=bids(root=root, template=refine_orig, suffix="anat.nii.gz"),
        ref=bids_refine(stain=refine_stains[0], suffix="SPIM.nii.gz"),
        xfm=refine_warp["from"],
    output:
        bids_refine(suffix="anat.nii.gz"),
    conda:
        "../envs/ants.yaml"
    threads: 8
    resources:
        mem_mb=16000,
        runtime=15,
    params:
        interp="Linear",
    shell:
        _refine_warp_shell


rule cohort_template_refine_mask:
    input:
        img=bids(root=root, template=refine_orig, desc="brain", suffix="mask.nii.gz"),
        ref=bids_refine(stain=refine_stains[0], suffix="SPIM.nii.gz"),
        xfm=refine_warp["from"],
    output:
        bids_refine(desc="brain", suffix="mask.nii.gz"),
    conda:
        "../envs/ants.yaml"
    threads: 8
    resources:
        mem_mb=16000,
        runtime=15,
    params:
        interp="NearestNeighbor",
    shell:
        _refine_warp_shell


rule cohort_template_refine_dseg:
    input:
        img=bids(root=root, template=refine_orig, seg="{seg}", suffix="dseg.nii.gz"),
        ref=bids_refine(stain=refine_stains[0], suffix="SPIM.nii.gz"),
        xfm=refine_warp["from"],
    output:
        bids_refine(seg="{seg}", suffix="dseg.nii.gz"),
    conda:
        "../envs/ants.yaml"
    threads: 8
    resources:
        mem_mb=16000,
        runtime=15,
    params:
        interp="NearestNeighbor",
    shell:
        _refine_warp_shell


rule cohort_template_refine_dseg_tsv:
    input:
        bids(root=root, template=refine_orig, seg="{seg}", suffix="dseg.tsv"),
    output:
        bids_refine(seg="{seg}", suffix="dseg.tsv"),
    localrule: True
    shell:
        "cp {input} {output}"


rule cohort_template_refine_report:
    """Landmark errors and overlays before and after the correction."""
    input:
        before=_refine_source(_refine_xfms["to"]),
        after=refine_warp["to"],
        spim=bids_refine(stain=refine_stains[0], suffix="SPIM.nii.gz"),
        anat=bids(root=root, template=refine_orig, suffix="anat.nii.gz"),
        dseg=(
            bids(
                root=root,
                template=refine_orig,
                seg="all" if "all" in refine_segs else refine_segs[0],
                suffix="dseg.nii.gz",
            )
            if refine_segs
            else []
        ),
        landmarks=refine_landmarks_tsv,
        fit=refine_fit_json,
        css=os.path.join(workflow.basedir, "scripts", "groupqc_report.css"),
    output:
        html=refine_report,
    threads: 2
    resources:
        mem_mb=16000,
        runtime=20,
    params:
        name=refine_name,
        template=refine_orig,
        stain=refine_stains[0],
    script:
        "../scripts/cohort_template_refine_report.py"


rule cohort_template_refine_config:
    """Config file with the templates: entry of the corrected template."""
    input:
        files=refine_files,
    output:
        config_snippet=refine_snippet,
    localrule: True
    params:
        name=refine_name,
        orig_template=refine_orig,
        entry=refine_entry,
        zenodo_deposition=refine_zenodo,
    script:
        "../scripts/cohort_template_refine_config.py"


def _refine_upload_file(wildcards):
    return next(
        f for f in refine_upload_files if os.path.basename(f) == wildcards.fname
    )


if refine_zenodo is not None:

    rule upload_cohort_template_refine_zenodo:
        """Upload one file to the (draft) Zenodo deposition."""
        input:
            _refine_upload_file,
        output:
            uploaded=touch(os.path.join(refine_root, "zenodo", "{fname}.uploaded")),
            zenodo=storage(f"zenodo://deposition/{refine_zenodo}/{{fname}}"),
        wildcard_constraints:
            fname="[^/]+",
        localrule: True
        shell:
            "cp {input} {output.zenodo}"
