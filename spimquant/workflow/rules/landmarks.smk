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

With --register_to_mri, landmarks placed on the MRI (the `landmarks_mri`
component, micr -> anat) are scored too: through the MRI-SPIM and SPIM-template
warps against the template points, and against the same landmarks placed on the
SPIM scan (mritre.tsv).

Comparing registrations: the tune_reg level scores every method of
--registration_tune_methods (reg-<method> in the file names) and compares them;
--landmarks_compare (group level) compares this run with other SPIMquant outputs,
e.g. through another template, a cohort template or other parameters.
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
    comp_subjects = set(inputs["spim"].zip_lists["subject"])
    raters = config.get("landmarks_raters")
    sets = {}
    for i, tsv in enumerate(paths):
        ents = {k: comp.zip_lists[k][i] for k in keys}
        rater = ents.get("desc", "")
        if raters and rater not in raters:
            continue
        if ents["subject"] not in comp_subjects:
            continue  # not a subject of this run
        # a scan matches when every entity the landmarks file names agrees
        match = [
            s
            for s in scans
            if all(
                ents.get(w) in (None, "", v) for w, v in zip(spim_wcs, s) if w in ents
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


# --- MRI landmarks ---


def _key_entity(key, entity):
    return key[_spim_key_wildcards.index(entity)]


def _mri_key(path):
    return os.path.basename(str(path))


def _plan_mri_landmark_sets():
    """As _plan_landmark_sets, for landmarks placed on the subject's MRI.

    They are scored on every reference SPIM scan of the subject. The image they
    were placed on gives the world frame; it must be of the session registered
    (another session is another head position).
    """
    if "landmarks_mri" not in inputs or "mri" not in inputs:
        return {}
    comp = inputs["landmarks_mri"]
    mri = inputs["mri"]
    mri_paths = {_mri_key(p): p for p in mri.expand()}
    raters = config.get("landmarks_raters")
    sets = {}
    for i, tsv in enumerate(comp.expand()):
        ents = {k: v[i] for k, v in comp.zip_lists.items()}
        rater = ents.get("desc", "")
        if raters and rater not in raters:
            continue
        scans = [
            k
            for k in sorted(ref_spim_keys)
            if _key_entity(k, "subject") == ents["subject"]
        ]
        mine = [
            {k: v[n] for k, v in mri.zip_lists.items()}
            for n, sub in enumerate(mri.zip_lists["subject"])
            if sub == ents["subject"]
        ]
        if not scans:
            continue  # not a subject of this run
        if not mine:
            print(
                f"Warning: MRI landmarks {tsv}: no MRI of "
                f"sub-{ents['subject']} in this run; skipped."
            )
            continue
        sessions = {m.get("session") for m in mine}
        if "session" in ents and sessions != {ents["session"]}:
            print(
                f"Warning: MRI landmarks {tsv} are of ses-{ents['session']}, but the "
                f"MRI of sub-{ents['subject']} in this run is of session(s) "
                f"{sorted(map(str, sessions))}; skipped (use --filter-mri session=...)."
            )
            continue
        side = landmark_lib.read_sidecar(tsv)
        # the image the voxel indices refer to
        sources = [_mri_key(x) for x in side.get("Sources") or []]
        image = next((mri_paths[x] for x in sources if x in mri_paths), None)
        image = image or side.get("SourceImagePath")
        if not image or not os.path.exists(image):
            print(
                f"Warning: MRI landmarks {tsv}: the image they were placed on "
                f"({sources or 'not named in the sidecar'}) was not found; skipped."
            )
            continue
        proto_path = landmark_lib.find_protocol(
            landmarks_dir, config["template"], side.get("Protocol")
        )
        for key in scans:
            if (*key, rater) in sets:
                raise ValueError(
                    f"Several MRI landmarks files of sub-{ents['subject']} and rater "
                    f"{rater}: {sets[(*key, rater)]['tsv']} and {tsv}. Use "
                    "--filter-landmarks_mri to choose."
                )
            spim = landmark_sets.get((*key, rater))
            sets[(*key, rater)] = dict(
                wildcards={**dict(zip(_spim_key_wildcards, key)), "rater": rater},
                tsv=tsv,
                protocol=proto_path,
                image=image,
                spim_tsv=spim["tsv"] if spim else None,
            )
    if sets:
        print(f"MRI landmarks: {len(sets)} set(s)")
    return sets


mri_landmark_sets = _plan_mri_landmark_sets()


def _mri_landmark_set(wildcards):
    key = (*(getattr(wildcards, w) for w in _spim_key_wildcards), wildcards.rater)
    return mri_landmark_sets[key]


# --- paths and warps ---


def _landmark_path(suffix, root_=None, **kwargs):
    return bids(
        root=root_ or root,
        datatype="landmarks",
        **kwargs,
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


# the warps points go through, in order. A warp moves points the opposite way to
# images: from-<template>_to-subject takes subject points to the template.
_sub2tpl = [_subject_xfm(config["template"], "subject")]
_tpl2sub = [_subject_xfm("subject", config["template"])]
_mri2spim = _subject_xfm("SPIM", mri_suffix)
_spim2mri = _subject_xfm(mri_suffix, "SPIM")


def _method_warps(wildcards, direction):
    """Warps of one method (regmethod), which tune_reg keeps uncomposed."""
    reg = wildcards.regmethod
    tpl = config["template"]
    paths = {"template": reg_template, "reg": reg, **dict(wildcards.items())}

    def sub(from_, to):
        return _reg_xfm("xfm.nii.gz", from_=from_, to=to).format(**paths)

    if via_template and reg != via_desc:
        # the methods register to the via template; its own warps go on to --template
        if direction == "sub2tpl":
            return [sub(via_template, "subject"), _via_template_xfm(tpl, via_template)]
        return [_via_template_xfm(via_template, tpl), sub("subject", via_template)]
    return [sub(tpl, "subject") if direction == "sub2tpl" else sub("subject", tpl)]


def _scan_method(wildcards):
    """Registration method of a scan's warps to --template in this run."""
    from types import SimpleNamespace

    ents = {w: getattr(wildcards, w) for w in _spim_key_wildcards}
    return subject_reg_method(SimpleNamespace(**ents, template=config["template"]))


def _registration_note(method):
    """What a method is, for the summaries and the comparison reports."""
    if method == "viaref":
        note = "through its reference scan (--aux_spim)"
    elif method == "cohort":
        note = "warps of the cohort template build"
    else:
        note = reg_method_note(method)
    out = {
        "method": method,
        "parameters": note,
        "template": config["template"],
        "registration_level": config["registration_level"],
        "stains": reg_stains or [stain_for_reg],
    }
    if via_template:
        out["via_template"] = via_template
    if reuse_root and "transforms" in reuse_outputs:
        out["transforms_reused_from"] = reuse_root
    return out


def _set_targets(sets, suffixes, **kwargs):
    return [
        _landmark_path(suffix, **kwargs).format(**s["wildcards"])
        for s in sets.values()
        for suffix in suffixes
    ]


# *tre.json: the column sidecar of *tre.tsv (create_tabular_json_sidecar_from_tsv)
_spim_suffixes = ("tre.tsv", "tre.json", "tresummary.json", "landmarks.html")
_mri_suffixes = (
    "mritre.tsv",
    "mritre.json",
    "mritresummary.json",
    "mrilandmarks.html",
)


def landmark_participant_targets():
    return _set_targets(landmark_sets, _spim_suffixes) + _set_targets(
        mri_landmark_sets, _mri_suffixes
    )


def _run_tables(suffix):
    """This run's `suffix` files, SPIM scans first (tre.tsv -> mritre.tsv for MRI)."""
    return _set_targets(landmark_sets, [suffix]) + _set_targets(
        mri_landmark_sets, [f"mri{suffix}"]
    )


landmark_group_root = os.path.join(root, "group", "landmarks")


def _group_file(name):
    return os.path.join(landmark_group_root, name)


# --- methods compared within a run (tune_reg) ---
def _tune_methods():
    methods = list(config["registration_tune_methods"])
    if reg_via_cohort:
        methods.append("viacohort")
    return methods


def _tune_sets(sets):
    # additional scans (--aux_spim) are registered to their reference scan, not here
    return {k: s for k, s in sets.items() if k[:-1] in ref_spim_keys}


def _tune_tables():
    """[(table, method)] of every method, scan and rater."""
    return [
        (p, m)
        for m in _tune_methods()
        for p in _set_targets(_tune_sets(landmark_sets), ["tre.tsv"], reg=m)
        + _set_targets(_tune_sets(mri_landmark_sets), ["mritre.tsv"], reg=m)
    ]


def landmark_tune_targets():
    if not _tune_tables():
        return []
    return [_group_file(f"landmarks_methods.{e}") for e in ("html", "tsv", "json")]


# --- runs compared (--landmarks_compare) ---
def _compare_runs():
    runs = {}
    for item in config.get("landmarks_compare") or []:
        name, sep, path = item.partition("=")
        path = os.path.abspath(os.path.expandvars(os.path.expanduser(path)))
        if not (name and sep):
            raise ValueError(f"--landmarks_compare: expected NAME=PATH, got {item!r}")
        if name in runs:
            raise ValueError(f"--landmarks_compare: {name} is given twice")
        if os.path.realpath(path) == os.path.realpath(root):
            raise ValueError(f"--landmarks_compare {name}: {path} is this run's output")
        tables = landmark_lib.find_tables(path)
        if not tables:
            raise ValueError(
                f"--landmarks_compare {name}: no landmark tables in {path} "
                "(sub-*/**/landmarks/*_tre.tsv); run its participant level with "
                "--landmarks_dir first"
            )
        # tables of the tune_reg level are of several methods
        runs[name] = [(p, f"{name}:{m}" if m else name) for p, m in tables]
    return runs


landmark_compare_runs = _compare_runs()
_this_run = "this run"
if _this_run in landmark_compare_runs:
    raise ValueError(f"--landmarks_compare: the name '{_this_run}' is taken")


def landmark_group_targets():
    if not (landmark_sets or mri_landmark_sets):
        return []
    out = [_group_file(f"landmarks{e}") for e in (".html", "_tre.tsv", "_tre.json")]
    if landmark_compare_runs:
        out += [_group_file(f"landmarks_compare.{e}") for e in ("html", "tsv", "json")]
    return out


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
        sub2tpl=_sub2tpl,
        tpl2sub=_tpl2sub,
    output:
        tre=_landmark_path("tre.tsv"),
        summary=_landmark_path("tresummary.json"),
    log:
        bids(
            root="logs",
            datatype="landmark_tre",
            desc="{rater}",
            suffix="log.txt",
            **inputs["spim"].wildcards,
        ),
    group:
        "subj_landmarks"
    threads: 1
    resources:
        mem_mb=8000,
        runtime=10,
    params:
        shape0=lambda wildcards: [
            get_spim_info(spim_input(wildcards), 0)["shape"][d] for d in "xyz"
        ],
        template=config["template"],
        modality="SPIM",
        method=lambda wildcards: _scan_method(wildcards),
        registration=lambda wildcards: _registration_note(_scan_method(wildcards)),
    script:
        "../scripts/landmark_tre.py"


use rule landmark_tre as landmark_tre_method with:
    input:
        tsv=lambda wildcards: _landmark_set(wildcards)["tsv"],
        protocol=lambda wildcards: _landmark_set(wildcards)["protocol"],
        ref=lambda wildcards: _reg_moving.format(**wildcards),
        sub2tpl=lambda wildcards: _method_warps(wildcards, "sub2tpl"),
        tpl2sub=lambda wildcards: _method_warps(wildcards, "tpl2sub"),
    output:
        tre=_landmark_path("tre.tsv", reg="{regmethod}"),
        summary=_landmark_path("tresummary.json", reg="{regmethod}"),
    log:
        bids(
            root="logs",
            datatype="landmark_tre",
            reg="{regmethod}",
            desc="{rater}",
            suffix="log.txt",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        regmethod="[a-zA-Z0-9]+",
    params:
        shape0=lambda wildcards: [
            get_spim_info(spim_input(wildcards), 0)["shape"][d] for d in "xyz"
        ],
        template=config["template"],
        modality="SPIM",
        method=lambda wildcards: wildcards.regmethod,
        registration=lambda wildcards: _registration_note(wildcards.regmethod),


def _mri_spim_inputs(wildcards):
    """Extra inputs of the direct MRI-SPIM comparison, if the rater placed both."""
    tsv = _mri_landmark_set(wildcards)["spim_tsv"]
    return [tsv] if tsv else []


if config["register_to_mri"]:

    use rule landmark_tre as landmark_tre_mri with:
        input:
            tsv=lambda wildcards: _mri_landmark_set(wildcards)["tsv"],
            protocol=lambda wildcards: _mri_landmark_set(wildcards)["protocol"],
            ref=lambda wildcards: _mri_landmark_set(wildcards)["image"],
            sub2tpl=[_mri2spim] + _sub2tpl,
            tpl2sub=_tpl2sub + [_spim2mri],
            spim_tsv=_mri_spim_inputs,
            spim_ref=lambda wildcards: _reg_moving.format(**wildcards),
            mri2spim=_mri2spim,
            spim2mri=_spim2mri,
        output:
            tre=_landmark_path("mritre.tsv"),
            summary=_landmark_path("mritresummary.json"),
        log:
            bids(
                root="logs",
                datatype="landmark_tre",
                desc="{rater}",
                suffix="mrilog.txt",
                **inputs["spim"].wildcards,
            ),
        params:
            shape0=lambda wildcards: [
                get_spim_info(spim_input(wildcards), 0)["shape"][d] for d in "xyz"
            ],
            template=config["template"],
            modality="MRI",
            method=lambda wildcards: _scan_method(wildcards),
            registration=lambda wildcards: {
                **_registration_note(_scan_method(wildcards)),
                "mri_to_spim": config["reg_mri"]["greedy"],
            },

    use rule landmark_tre_mri as landmark_tre_mri_method with:
        input:
            tsv=lambda wildcards: _mri_landmark_set(wildcards)["tsv"],
            protocol=lambda wildcards: _mri_landmark_set(wildcards)["protocol"],
            ref=lambda wildcards: _mri_landmark_set(wildcards)["image"],
            sub2tpl=lambda wildcards: [_mri2spim.format(**wildcards)]
            + _method_warps(wildcards, "sub2tpl"),
            tpl2sub=lambda wildcards: _method_warps(wildcards, "tpl2sub")
            + [_spim2mri.format(**wildcards)],
            spim_tsv=_mri_spim_inputs,
            spim_ref=lambda wildcards: _reg_moving.format(**wildcards),
            mri2spim=_mri2spim,
            spim2mri=_spim2mri,
        output:
            tre=_landmark_path("mritre.tsv", reg="{regmethod}"),
            summary=_landmark_path("mritresummary.json", reg="{regmethod}"),
        log:
            bids(
                root="logs",
                datatype="landmark_tre",
                reg="{regmethod}",
                desc="{rater}",
                suffix="mrilog.txt",
                **inputs["spim"].wildcards,
            ),
        wildcard_constraints:
            regmethod="[a-zA-Z0-9]+",
        params:
            shape0=lambda wildcards: [
                get_spim_info(spim_input(wildcards), 0)["shape"][d] for d in "xyz"
            ],
            template=config["template"],
            modality="MRI",
            method=lambda wildcards: wildcards.regmethod,
            registration=lambda wildcards: {
                **_registration_note(wildcards.regmethod),
                "mri_to_spim": config["reg_mri"]["greedy"],
            },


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


if config["register_to_mri"]:

    use rule landmark_report_subject as landmark_report_subject_mri with:
        input:
            tre=_landmark_path("mritre.tsv"),
            summary=_landmark_path("mritresummary.json"),
            # the image the landmarks were placed on
            ref=lambda wildcards: _mri_landmark_set(wildcards)["image"],
            template=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
            css=os.path.join(workflow.basedir, "scripts", "groupqc_report.css"),
        output:
            html=_landmark_path("mrilandmarks.html"),


rule landmark_report_group:
    """All scans and raters: one table of every click and a group report (TRE by
    landmark, subject and rater, a map of median TRE per landmark, placement
    differences between raters or sessions), with a part each for the landmarks
    placed on the SPIM scans and on the MRI."""
    input:
        tre=_run_tables("tre.tsv"),
        summary=_run_tables("tresummary.json"),
        html=_run_tables("landmarks.html"),
        template=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
        css=os.path.join(workflow.basedir, "scripts", "groupqc_report.css"),
    output:
        tsv=_group_file("landmarks_tre.tsv"),
        html=_group_file("landmarks.html"),
    threads: 1
    resources:
        mem_mb=8000,
        runtime=15,
    script:
        "../scripts/landmark_report_group.py"


rule landmark_report_methods:
    """Registration methods compared on the same landmarks (tune_reg level): the
    errors of each, paired differences to --registration_method, and the errors by
    scan and landmark."""
    input:
        tre=[p for p, _ in _tune_tables()],
        summary=[landmark_lib.summary_path(p) for p, _ in _tune_tables()],
        template=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
        css=os.path.join(workflow.basedir, "scripts", "groupqc_report.css"),
    output:
        tsv=_group_file("landmarks_methods.tsv"),
        html=_group_file("landmarks_methods.html"),
    threads: 1
    resources:
        mem_mb=8000,
        runtime=15,
    params:
        labels=[m for _, m in _tune_tables()],
        reference=config["registration_method"],
        title="Landmarks: registration methods",
    script:
        "../scripts/landmark_report_methods.py"


use rule landmark_report_methods as landmark_report_compare with:
    input:
        tre=_run_tables("tre.tsv")
        + [p for run in landmark_compare_runs.values() for p, _ in run],
        summary=_run_tables("tresummary.json")
        + [
            landmark_lib.summary_path(p)
            for run in landmark_compare_runs.values()
            for p, _ in run
        ],
        template=bids(root=root, template=config["template"], suffix="anat.nii.gz"),
        css=os.path.join(workflow.basedir, "scripts", "groupqc_report.css"),
    output:
        tsv=_group_file("landmarks_compare.tsv"),
        html=_group_file("landmarks_compare.html"),
    params:
        labels=[_this_run] * len(_run_tables("tre.tsv"))
        + [m for run in landmark_compare_runs.values() for _, m in run],
        reference=_this_run,
        title="Landmarks: runs compared",
