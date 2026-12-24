"""Inference masks: the brain mask, optionally restricted to atlas regions per stain.

Every model run through the tiled-inference engine (lantern, vesselfm, acenuc,
delivr, cellseg3d, trailmap, daepeaks) takes its stain's mask from inference_mask_input(): the brain mask,
or for a stain with regions (--inference_regions, --inference_exclude_regions,
inference_default_exclude_regions) the brain mask AND those regions, made by
make_inference_mask. The engine skips blocks and tiles outside it and the
models write 0 there. See scripts/inference_mask.py.
"""

from inference_mask import segs_needed, stain_regions

# Stains whose segmentation runs a tiled-inference model, and the stains any
# regions were given for.
_TILED_SEG_METHODS = ("lantern", "acenuc", "delivr", "cellseg3d", "trailmap")
inference_stains = [
    s
    for s in seg_plan.stains
    # a method name may carry a variant (cellseg3d+segresnet)
    if any(m.split("+")[0] in _TILED_SEG_METHODS for m in seg_plan[s].seg_methods)
]
if (
    do_vessels
    and config.get("vessel_seg_method", "vesselfm") == "vesselfm"
    and stain_for_vessels not in inference_stains
):
    inference_stains.append(stain_for_vessels)

# {stain: (include, exclude)} for stains with any region, after the defaults
inference_regions = {}
for _s in dict.fromkeys(list(seg_plan.stains) + inference_stains):
    _inc, _exc = stain_regions(
        _s,
        config.get("inference_regions"),
        config.get("inference_exclude_regions"),
        config.get("inference_default_exclude_regions"),
    )
    if not (_inc or _exc):
        continue
    if _s not in inference_stains:
        print(
            f"Note: inference regions for {_s} are ignored: its segmentation "
            f"({', '.join(seg_plan[_s].seg_methods)}) does not run a deep-learning model"
        )
        continue
    inference_regions[_s] = (_inc, _exc)
    print(
        f"Inference mask for {_s}: brain"
        + (f" AND {_inc}" if _inc else "")
        + (f" AND NOT {_exc}" if _exc else "")
    )

inference_region_stain_regex = "|".join(inference_regions) or "^$"

brain_mask_path = bids(
    root=root,
    datatype="micr",
    stain=stain_for_reg,
    level=config["correction_level"],
    desc="brain",
    suffix="mask.nii.gz",
    **inputs["spim"].wildcards,
)

inference_mask_path = bids(
    root=root,
    datatype="micr",
    stain="{stain}",
    level=config["correction_level"],
    desc="inferenceroi",
    suffix="mask.nii.gz",
    **inputs["spim"].wildcards,
)

inference_coverage_path = bids(
    root=root,
    datatype="tabular",
    seg="{seg}",
    from_="{template}",
    stain="{stain}",
    desc="inferenceroi",
    suffix="coverage.tsv",
    **inputs["spim"].wildcards,
)


def inference_mask_input(wildcards):
    """The mask a stain's tiled-inference models run in: its inference mask if
    it has regions, else the brain mask (no registration needed)."""
    if wildcards.stain in inference_regions:
        return inference_mask_path.format(**wildcards)
    return brain_mask_path.format(**wildcards)


def _region_segs(stain):
    inc, exc = inference_regions[stain]
    return segs_needed(inc, exc, config["inference_regions_seg"])


def _parc_dseg(seg):
    return bids(
        root=root,
        datatype="parc",
        seg=seg,
        level=config["registration_level"],
        from_=config["template"],
        suffix="dseg.nii.gz",
        **inputs["spim"].wildcards,
    )


rule make_inference_mask:
    """A stain's inference mask: brain AND included regions (grown by
    inference_region_margin_um) AND NOT excluded regions, on the brain mask's
    grid, from the registered atlas segmentations the regions name ([SEG:]NAME).
    Only made for stains with regions; the others use the brain mask."""
    input:
        brain=brain_mask_path,
        dsegs=lambda wildcards: [_parc_dseg(s) for s in _region_segs(wildcards.stain)],
        tsvs=lambda wildcards: [
            bids(root=root, template=config["template"], seg=s, suffix="dseg.tsv")
            for s in _region_segs(wildcards.stain)
        ],
    output:
        mask=inference_mask_path,
        json=bids(
            root=root,
            datatype="micr",
            stain="{stain}",
            level=config["correction_level"],
            desc="inferenceroi",
            suffix="mask.json",
            **inputs["spim"].wildcards,
        ),
    wildcard_constraints:
        stain=inference_region_stain_regex,
    threads: 1
    resources:
        mem_mb=16000,
        runtime=15,
    params:
        segs=lambda wildcards: _region_segs(wildcards.stain),
        default_seg=config["inference_regions_seg"],
        include=lambda wildcards: inference_regions[wildcards.stain][0],
        exclude=lambda wildcards: inference_regions[wildcards.stain][1],
        margin_um=config["inference_region_margin_um"],
        mode="mask",
    script:
        "../scripts/inference_mask.py"


rule inference_region_coverage:
    """Fraction of each region of one atlas inside a stain's inference mask: the
    coverage column of that stain's region tables (see --aux_min_coverage)."""
    input:
        mask=inference_mask_path,
        dseg=bids(
            root=root,
            datatype="parc",
            seg="{seg}",
            level=config["registration_level"],
            from_="{template}",
            suffix="dseg.nii.gz",
            **inputs["spim"].wildcards,
        ),
        label_tsv=bids(root=root, template="{template}", seg="{seg}", suffix="dseg.tsv"),
    output:
        tsv=inference_coverage_path,
    wildcard_constraints:
        stain=inference_region_stain_regex,
    threads: 1
    resources:
        mem_mb=16000,
        runtime=15,
    params:
        mode="coverage",
    script:
        "../scripts/inference_mask.py"
