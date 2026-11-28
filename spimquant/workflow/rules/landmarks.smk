"""
Registration accuracy from manual landmarks (--landmarks_dir).

The landmarks come from a BIDS derivatives dataset, parsed with the inputs (the
`landmarks` component): one *_desc-<rater>_landmarks.tsv per scan and rater,
whose JSON sidecar names the template protocol (tpl-<template>/*_landmarks.json
in the same dataset) the landmarks were placed from. Positions are level-0
voxel indices of the raw image, so they do not depend on the orientation or on
any registration.

For each scan with landmarks, landmark_tre maps the placements to the template
with the scan's own composite warps (the selected registration method), and the
template points to the scan, and computes the target registration error (TRE) in
both spaces; landmark_report_subject writes a page for the scan. At the group
level, landmark_report_group gathers every scan and rater into one table and
report (group/landmarks/).
"""

import json as _json
import sys

sys.path.insert(0, os.path.join(workflow.basedir, "scripts"))
import landmark_lib

landmarks_dir = (
    os.path.abspath(os.path.expandvars(config["landmarks_dir"]))
    if config.get("landmarks_dir")
    else None
)


def _plan_landmark_sets():
    """Pair each landmarks file with its scan and resolve its protocol.

    Returns a dict: (scan entities..., rater) -> {wildcards, tsv, protocol}.
    """
    if "landmarks" not in inputs:
        return {}
    comp = inputs["landmarks"]
    keys = list(comp.zip_lists)
    paths = comp.expand()
    spim_wcs = _spim_key_wildcards
    scans = _scan_keys(inputs["spim"], spim_wcs)
    raters = config.get("landmarks_raters")
    sets = {}
    for i, tsv in enumerate(paths):
        ents = {k: comp.zip_lists[k][i] for k in keys}
        rater = ents.get("desc", "")
        if raters and rater not in raters:
            continue
        # a scan matches when every entity the landmarks file names agrees
        match = [
            s
            for s in scans
            if all(
                ents.get(w) in (None, "", v)
                for w, v in zip(spim_wcs, s)
                if w in ents
            )
        ]
        if len(match) != 1:
            print(
                f"Warning: landmarks {tsv} match {len(match)} scans "
                f"({'none' if not match else match}); skipped. Name the scan's "
                "entities (ses-, sample-, acq-) in the landmarks file."
            )
            continue
        side = landmark_lib.read_sidecar(tsv)
        proto = side.get("Protocol")
        try:
            proto_path = landmark_lib.find_protocol(
                landmarks_dir, config["template"], proto
            )
        except (FileNotFoundError, ValueError) as e:
            raise ValueError(f"Landmarks {tsv}: {e}") from None
        wc = dict(zip(spim_wcs, match[0]))
        sets[(*match[0], rater)] = dict(
            wildcards={**wc, "rater": rater}, tsv=tsv, protocol=proto_path
        )
    if sets:
        n_scans = len({k[:-1] for k in sets})
        print(
            f"Landmarks: {len(sets)} set(s) on {n_scans} scan(s), raters "
            f"{sorted({k[-1] for k in sets})}"
        )
    return sets


landmark_sets = _plan_landmark_sets()


def _landmark_set(wildcards):
    key = (*(getattr(wildcards, w) for w in _spim_key_wildcards), wildcards.rater)
    return landmark_sets[key]


def _landmark_path(suffix, root_=None):
    return bids(
        root=root_ or root,
        datatype="landmarks",
        desc="{rater}",
        suffix=suffix,
        **inputs["spim"].wildcards,
    )


def _subject_xfm(from_, to):
    return bids(
        root=root,
        datatype="xfm",
        from_=from_,
        to=to,
        suffix="xfm.nii.gz",
        **inputs["spim"].wildcards,
    )


def landmark_participant_targets():
    out = []
    for s in landmark_sets.values():
        # tre.json: the column sidecar of tre.tsv (create_tabular_json_sidecar_from_tsv)
        for suffix in ("tre.tsv", "tre.json", "tresummary.json", "landmarks.html"):
            out.append(_landmark_path(suffix).format(**s["wildcards"]))
    return out


landmark_group_root = os.path.join(root, "group", "landmarks")


def landmark_group_targets():
    if not landmark_sets:
        return []
    return [
        os.path.join(landmark_group_root, "landmarks.html"),
        os.path.join(landmark_group_root, "landmarks_tre.tsv"),
        os.path.join(landmark_group_root, "landmarks_tre.json"),
    ]


rule landmark_tre:
    """TRE of one rater's landmarks on one scan, in template and subject space.

    Placements (level-0 voxel indices) are put in the subject world frame of the
    registration image (level --registration_level, its NIfTI affine), mapped
    to the template with from-<template>_to-subject, and compared with the
    protocol's template positions; the template positions are mapped to the
    scan with from-subject_to-<template> and compared with the placements.
    Locked-plane landmarks are scored in-plane. Writes one row per click and a
    JSON summary.
    """
    input:
        tsv=lambda wildcards: _landmark_set(wildcards)["tsv"],
        protocol=lambda wildcards: _landmark_set(wildcards)["protocol"],
        ref=lambda wildcards: _reg_moving.format(**wildcards),
        xfm_tpl2sub=_subject_xfm("subject", config["template"]),
        xfm_sub2tpl=_subject_xfm(config["template"], "subject"),
    output:
        tre=_landmark_path("tre.tsv"),
        summary=_landmark_path("tresummary.json"),
    params:
        shape0=lambda wildcards: [
            get_spim_info(spim_input(wildcards), 0)["shape"][d] for d in "xyz"
        ],
        template=config["template"],
    group:
        "subj_landmarks"
    threads: 1
    resources:
        mem_mb=8000,
        runtime=10,
    log:
        bids(
            root="logs",
            datatype="landmark_tre",
            desc="{rater}",
            suffix="log.txt",
            **inputs["spim"].wildcards,
        ),
    script:
        "../scripts/landmark_tre.py"


rule landmark_report_subject:
    """Page of one rater's landmarks on one scan: TRE per landmark, crops of the
    registration image with the placed point and the mapped template point, and
    the same on the template."""
    input:
        tre=_landmark_path("tre.tsv"),
        summary=_landmark_path("tresummary.json"),
        ref=lambda wildcards: _reg_moving.format(**wildcards),
        template=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
        css=os.path.join(workflow.basedir, "scripts", "groupqc_report.css"),
    output:
        html=_landmark_path("landmarks.html"),
    group:
        "subj_landmarks"
    threads: 1
    resources:
        mem_mb=8000,
        runtime=10,
    script:
        "../scripts/landmark_report_subject.py"


rule landmark_report_group:
    """All scans and raters: one table of every click and a group report (TRE by
    landmark, subject and rater, a map of median TRE per landmark, placement
    differences between raters or sessions)."""
    input:
        tre=lambda wildcards: [
            _landmark_path("tre.tsv").format(**s["wildcards"])
            for s in landmark_sets.values()
        ],
        summary=lambda wildcards: [
            _landmark_path("tresummary.json").format(**s["wildcards"])
            for s in landmark_sets.values()
        ],
        html=lambda wildcards: [
            _landmark_path("landmarks.html").format(**s["wildcards"])
            for s in landmark_sets.values()
        ],
        template=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
        css=os.path.join(workflow.basedir, "scripts", "groupqc_report.css"),
    output:
        tsv=os.path.join(landmark_group_root, "landmarks_tre.tsv"),
        html=os.path.join(landmark_group_root, "landmarks.html"),
    params:
        sets=lambda wildcards: [
            {**s["wildcards"], "protocol": s["protocol"]} for s in landmark_sets.values()
        ],
    threads: 1
    resources:
        mem_mb=8000,
        runtime=15,
    script:
        "../scripts/landmark_report_group.py"
