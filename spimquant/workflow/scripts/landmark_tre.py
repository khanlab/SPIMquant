"""TRE of one rater's landmarks on one scan (rule landmark_tre).

See landmark_lib for the conventions. Writes one row per click (tre.tsv) and a
JSON summary (tre.json) with the medians, the frames used and any landmarks not
in the protocol or outside the warps' fields.
"""

import json
import sys

import nibabel as nib
import numpy as np

import landmark_lib as L

sys.stderr = open(snakemake.log[0], "w")

ref = nib.load(snakemake.input.ref)
affine_l = ref.affine
factor = L.level_factor(snakemake.params.shape0, ref.shape[:3])
print(f"registration image {ref.shape[:3]}, level factor {factor}", file=sys.stderr)

proto, entries = L.load_protocol(snakemake.input.protocol)
side = L.read_sidecar(snakemake.input.tsv)
placements = L.read_placements(snakemake.input.tsv)

tpl2sub = L.Warp(snakemake.input.xfm_tpl2sub)  # from-subject_to-<template>
sub2tpl = L.Warp(snakemake.input.xfm_sub2tpl)  # from-<template>_to-subject


def subject_world(idx0):
    return L.level0_to_world(idx0, affine_l, factor)


tre = L.score(placements, entries, sub2tpl, tpl2sub, subject_world)
# points outside a warp's field get no displacement: flag them
if len(tre):
    tre["inside_sub2tpl"] = sub2tpl.inside(
        tre[["sub_x_mm", "sub_y_mm", "sub_z_mm"]].to_numpy()
    )
    s = tre["scored"]
    inside = np.ones(len(tre), bool)
    if s.any():
        inside[s.to_numpy()] = tpl2sub.inside(
            tre.loc[s, ["tpl_x_mm", "tpl_y_mm", "tpl_z_mm"]].to_numpy()
        )
    tre["inside_tpl2sub"] = inside
for i, (w, v) in enumerate(snakemake.wildcards.items()):
    tre.insert(i, w, v)
tre.to_csv(snakemake.output.tre, sep="\t", index=False, float_format="%.4f")

summary = L.summarize(tre)
summary.update(
    protocol=proto.get("protocol"),
    template=snakemake.params.template,
    rater=snakemake.wildcards.rater,
    sidecar=side,
    level_factor=factor.tolist(),
    registration_image=str(snakemake.input.ref),
    not_in_protocol=(
        sorted(set(tre.loc[~tre["in_protocol"], "landmark"])) if len(tre) else []
    ),
    outside_field=(
        sorted(
            set(tre.loc[~(tre["inside_sub2tpl"] & tre["inside_tpl2sub"]), "landmark"])
        )
        if len(tre)
        else []
    ),
)
with open(snakemake.output.summary, "w") as f:
    json.dump(summary, f, indent=1)
print(json.dumps(summary, indent=1), file=sys.stderr)
