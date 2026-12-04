"""TRE of one rater's landmarks on one scan (rules landmark_tre*).

See landmark_lib for the conventions. Writes one row per click (tre.tsv) and a
JSON summary with the medians, the registration scored, the frames used and any
landmarks not in the protocol or outside the warps' fields.

SPIM landmarks are scored in the world frame of the registration image. MRI
landmarks (params.modality "MRI") are voxel indices of the MRI they were placed
on; they go to the template through the MRI-SPIM and SPIM-template warps, and, if
the same rater placed the landmark on the SPIM scan too, are compared with it.
"""

import hashlib
import json
import sys

import nibabel as nib
import numpy as np

import landmark_lib as L

sys.stderr = open(snakemake.log[0], "w")

mri = snakemake.params.modality == "MRI"
ref = nib.load(snakemake.input.ref)
factor = np.ones(3)
if not mri:
    factor = L.level_factor(snakemake.params.shape0, ref.shape[:3])
print(f"image {ref.shape[:3]}, level factor {factor}", file=sys.stderr)

proto, entries = L.load_protocol(snakemake.input.protocol)
side = L.read_sidecar(snakemake.input.tsv)
placements = L.read_placements(snakemake.input.tsv)

# in the order points go through them
sub2tpl = L.load_chain(list(snakemake.input.sub2tpl))
tpl2sub = L.load_chain(list(snakemake.input.tpl2sub))


def subject_world(idx0):
    return L.level0_to_world(idx0, ref.affine, factor)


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

pairs = None
if mri and snakemake.input.get("spim_tsv"):
    spim_ref = nib.load(snakemake.input.spim_ref)
    spim_factor = L.level_factor(snakemake.params.shape0, spim_ref.shape[:3])
    pairs = L.score_pairs(
        placements,
        L.read_placements(list(snakemake.input.spim_tsv)[0]),
        subject_world,
        lambda i: L.level0_to_world(i, spim_ref.affine, spim_factor),
        L.load_chain(snakemake.input.mri2spim),
        L.load_chain(snakemake.input.spim2mri),
    )
    tre = tre.merge(pairs, on=["landmark", "click"], how="left")

tre.insert(0, "method", snakemake.params.method)
tre.insert(0, "modality", snakemake.params.modality)
n = 0
for w, v in snakemake.wildcards.items():
    if w != "regmethod":
        tre.insert(n, w, v)
        n += 1
tre.to_csv(snakemake.output.tre, sep="\t", index=False, float_format="%.4f")

summary = L.summarize(tre)
if pairs is not None and len(pairs):
    summary["mri_spim"] = dict(
        n=len(pairs),
        median=float(pairs.mri_spim_um.median()),
        q90=float(np.percentile(pairs.mri_spim_um, 90)),
    )
with open(snakemake.input.protocol, "rb") as f:
    protocol_sha = hashlib.sha256(f.read()).hexdigest()
summary.update(
    modality=snakemake.params.modality,
    method=snakemake.params.method,
    registration=snakemake.params.registration,
    protocol=proto.get("protocol"),
    protocol_sha256=protocol_sha,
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
