"""
Segmentation QC report: masks and objects of each subject, and a group page.

segqc_subject writes one self-contained page per subject
(qc/..._segqc.html) for every segmented stain, mask method and object
method: metrics and object size distributions, an overview of the subject at
the registration level (any channel, atlas outlines, field fraction, object
density, mean object volume, object markers), and crops at the segmentation
level where each object of each object method is drawn as a circle of its
equivalent radius on the image and the mask outlines, so splitting and fusing
can be seen. It also writes the metrics and size histograms as JSON
(qc/..._segqc.json), which segqc_group gathers into group/qc/segqc.html: the
metrics of every subject with outlier flags, their size distributions on one
axis, and each subject's page, picked from a list.

--no_segqc turns both off.
"""

# per stain: its mask methods, each with the object methods made from it
segqc_analyses = [
    {
        "stain": p.stain,
        "desc": seg_method,
        "objs": [o for m, o in p.pairs(objects=True) if m == seg_method],
    }
    for p in seg_plan
    for seg_method, _ in p.pairs(objects=False)
]

segqc_atlas_seg = groupqc_outline_seg


def _segqc_subject_path(suffix):
    return bids(root=root, datatype="qc", suffix=suffix, **inputs["spim"].wildcards)


rule segqc_subject:
    """Segmentation QC page of one subject, and its metrics for the group page."""
    input:
        spim=spim_input,
        spim_json=spim_json_input,
        channels=[
            bids(
                root=root,
                datatype="micr",
                stain=stain,
                level=config["registration_level"],
                suffix="SPIM.nii.gz",
                **inputs["spim"].wildcards,
            )
            for stain in stains
        ],
        dseg=bids(
            root=root,
            datatype="parc",
            seg=segqc_atlas_seg,
            level=config["registration_level"],
            from_=config["template"],
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(
            root=root,
            template=config["template"],
            seg=segqc_atlas_seg,
            suffix="dseg.tsv",
        ),
        fieldfrac=[
            bids(
                root=root,
                datatype="seg",
                stain=a["stain"],
                level=config["registration_level"],
                desc=a["desc"],
                suffix="fieldfrac.nii.gz",
                **inputs["spim"].wildcards,
            )
            for a in segqc_analyses
        ],
        masks=[
            bids_oz_in(
                root=root,
                datatype="seg",
                stain=a["stain"],
                level=config["segmentation_level"],
                desc=a["desc"],
                suffix="mask.{ext}",
                **inputs["spim"].wildcards,
            )
            for a in segqc_analyses
        ],
        tables=[
            bids(
                root=root,
                datatype="tabular",
                stain=a["stain"],
                desc=a["desc"],
                obj=obj,
                suffix="regionprops.parquet",
                **inputs["spim"].wildcards,
            )
            for a in segqc_analyses
            for obj in a["objs"]
        ],
    output:
        html=_segqc_subject_path("segqc.html"),
        json=_segqc_subject_path("segqc.json"),
    threads: 4
    resources:
        # the object tables are read whole: ~60 bytes per object
        mem_mb=24000,
        runtime=30,
    params:
        label=lambda wildcards: "_".join(
            f"{k}-{v}" if k != "subject" else f"sub-{v}"
            for k, v in wildcards.items()
            if k == "subject" or len({str(x) for x in inputs["spim"].zip_lists[k]}) > 1
        ),
        analyses=segqc_analyses,
        channels=stains,
        seg_level=config["segmentation_level"],
        reg_level=config["registration_level"],
        n_slices=config["segqc"]["slices"],
        n_crops=config["segqc"]["crops"],
        crop_size=config["segqc"]["crop_size"],
        crop_depth_um=config["segqc"]["crop_depth_um"],
        crop_slices=config["segqc"]["crop_slices"],
        quality=config["segqc"]["image_quality"],
        facts={
            "Segmentation level": config["segmentation_level"],
            "Registration level": config["registration_level"],
            "Atlas": f"{config['template']} {segqc_atlas_seg}",
        },
        zarrnii_kwargs=zarrnii_in_kwargs,
    script:
        "../scripts/segqc_subject.py"


rule segqc_group:
    """One page with the segmentation QC of every subject (group/qc/segqc.html)."""
    input:
        jsons=ref_spim.expand(rules.segqc_subject.output.json),
        pages=ref_spim.expand(rules.segqc_subject.output.html),
        participants=_groupqc_participants(),
    output:
        html=os.path.join(groupqc_root, "segqc.html"),
        tsv=os.path.join(groupqc_root, "segqc.tsv"),
    threads: 1
    resources:
        mem_mb=2000,
        runtime=10,
    params:
        title=os.path.basename(os.path.normpath(str(config["bids_dir"]))),
        group_by=config.get("groupqc_group_by")
        or config.get("group_stats_pairwise")
        or [],
        outlier_z=config["groupqc"]["outlier_z"],
    script:
        "../scripts/segqc_group.py"
