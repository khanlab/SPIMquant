"""Correct the warps between --template and a cohort template with landmarks."""

import json
import os
from datetime import date

import nibabel as nib
import numpy as np
import pandas as pd

import landmark_lib
import template_refine_lib as R

p = snakemake.params
forward = R.Field.load(snakemake.input.forward)
inverse = R.Field.load(snakemake.input.inverse)

protocol, points = R.load_protocol_points(snakemake.input.protocol, p.template)
# positions are voxel indices of the template image, whose grid the inverse warp has
shape = np.array(inverse.disp.shape[:3])
tables = []
for tsv in snakemake.input.placements:
    side = landmark_lib.read_sidecar(tsv)
    if side.get("Protocol") not in (None, protocol.get("protocol")):
        raise ValueError(
            f"{tsv} was placed with protocol {side['Protocol']!r}, not "
            f"{protocol.get('protocol')!r}"
        )
    df = landmark_lib.read_placements(tsv)
    images = {str(i) for i in df.get("image", pd.Series(dtype=str)).dropna()}
    other = [i for i in images if not os.path.basename(i).startswith(f"tpl-{p.name}_")]
    if other:
        raise ValueError(
            f"{tsv} was placed on {other}, not on an image of tpl-{p.name}"
        )
    vox = df[["x0", "y0", "z0"]].to_numpy(float)
    if np.any(vox < -0.5) or np.any(vox > shape - 0.5):
        raise ValueError(
            f"{tsv}: positions outside the {tuple(shape)} grid of tpl-{p.name}"
        )
    df[["x_mm", "y_mm", "z_mm"]] = nib.affines.apply_affine(inverse.affine, vox)
    unknown = sorted(set(df["landmark"]) - set(points))
    if unknown:
        raise ValueError(f"{tsv}: landmarks {unknown} are not in the protocol")
    df["landmark"] = [points[i][0] for i in df["landmark"]]  # renamed landmarks
    df["rater"] = df["rater"].fillna(os.path.basename(tsv))
    tables.append(df)

lm = R.average_placements(tables)
lm["target"] = [points[i][1] for i in lm.index]
lm["use"] = [points[i][2] for i in lm.index]
unplaced = sorted({v[0] for v in points.values()} - set(lm.index))
target = np.stack(lm["target"].to_list())
placed = np.stack(lm["placed"].to_list())
is_fit = (lm["use"] != "check").to_numpy()

mask = None
if snakemake.input.mask:
    mask = np.asarray(nib.load(snakemake.input.mask).dataobj)
    if mask.shape != forward.disp.shape[:3]:
        print("The mask is not on the grid of the warp: folding is checked everywhere")
        mask = None

radii = R.RADII if p.radius is None else (float(p.radius),)
correction, tried = R.fit(forward, target[is_fit], placed[is_fit], mask, radii=radii)
residuals = placed - forward(target)
new = R.apply_forward(forward, correction)
new_inv, unconverged = R.apply_inverse(inverse, forward, correction)


def um(d):
    return 1000 * np.linalg.norm(d, axis=1)


lm["before_um"] = um(residuals)
lm["after_um"] = um(placed - new(target))
lm["left_out_um"] = np.nan
lm.loc[is_fit, "left_out_um"] = R.leave_one_out(
    target[is_fit], residuals[is_fit], correction.radius, correction.smoothing
)

# round trip, over the brain, where the correction acts and in the starting warps
idx = R.support(forward, correction, stride=6)
if mask is not None:
    idx = idx[mask[tuple(idx.T)] > 0]
pts = nib.affines.apply_affine(forward.affine, idx)
trip = {
    name: {
        "median": float(np.median(t)),
        "p99": float(np.percentile(t, 99)),
    }
    for name, t in (
        ("before", R.round_trip_um(forward, inverse, pts)),
        ("after", R.round_trip_um(new, new_inv, pts)),
    )
}
moved = um(correction(pts))
# the fit says little about places far from the landmarks: how far do they move?
away = np.min([np.linalg.norm(pts - c, axis=1) for c in correction.centres], axis=0)
shift = []
for near, far in ((0, 1), (1, 2), (2, 3), (3, 4), (4, np.inf)):
    m = moved[(away >= near) & (away < far)]
    if len(m):
        shift.append(
            {
                "from_mm": near,
                "to_mm": far if np.isfinite(far) else None,
                "mean_um": float(m.mean()),
                "p95_um": float(np.percentile(m, 95)),
            }
        )

new.save(snakemake.output.forward)
new_inv.save(snakemake.output.inverse)

for c, k in (("target", "template"), ("placed", "placed")):
    for a, ax in enumerate("xyz"):
        lm[f"{k}_{ax}_mm"] = [round(float(v[a]), 4) for v in lm[c]]
out = lm.drop(columns=["target", "placed"]).reset_index()
out.to_csv(snakemake.output.landmarks, sep="\t", index=False, float_format="%.4g")

fit = {
    "Description": (
        f"Correction of the warps between tpl-{p.template} and tpl-{p.name} from "
        "landmarks (SPIMquant cohort_template_refine)"
    ),
    "Date": date.today().isoformat(),
    "Template": p.name,
    "OriginalTemplate": p.template,
    "StartingWarps": dict(p.source),
    "Protocol": protocol.get("protocol"),
    "ProtocolRevision": protocol.get("revision"),
    "Raters": sorted({r for v in lm["raters"] for r in v.split(",")}),
    "LandmarksFitted": int(is_fit.sum()),
    "LandmarksChecked": int((~is_fit).sum()),
    "LandmarksNotPlaced": unplaced,
    "RadiusMM": correction.radius,
    "Smoothing": correction.smoothing,
    "MinJacobian": float(tried["min_jacobian"].dropna().iloc[-1]),
    "LargestShiftUM": float(moved.max()) if len(moved) else 0.0,
    "ShiftByDistance": shift,
    "RoundTripUM": trip,
    "InverseLastUpdateUM": 1000 * unconverged,
    "MeanErrorUM": {
        use: {
            "before": float(g["before_um"].mean()),
            "after": float(g["after_um"].mean()),
        }
        for use, g in lm.groupby("use")
    },
    "MeanLeftOutErrorUM": float(lm["left_out_um"].mean()),
    "SettingsTried": json.loads(tried.to_json(orient="records")),
}
with open(snakemake.output.fit, "w") as f:
    json.dump(fit, f, indent=2)
print(json.dumps({k: v for k, v in fit.items() if k != "SettingsTried"}, indent=2))
