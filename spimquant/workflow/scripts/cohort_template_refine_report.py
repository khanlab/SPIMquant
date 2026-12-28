"""Report of a landmark correction of a cohort template's warps."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage as ndi

import landmark_html as H
import template_refine_lib as R

p = snakemake.params
lm = pd.read_csv(snakemake.input.landmarks, sep="\t")
with open(snakemake.input.fit) as f:
    fit = json.load(f)
target = lm[[f"template_{a}_mm" for a in "xyz"]].to_numpy(float)
placed = lm[[f"placed_{a}_mm" for a in "xyz"]].to_numpy(float)


def planes(x, gap=1.0, most=4):
    """Sagittal planes through the landmarks: the median of each group in x."""
    x = np.sort(x)
    groups = np.split(x, np.flatnonzero(np.diff(x) > gap) + 1)
    groups = sorted(groups, key=len, reverse=True)[:most]
    return sorted(float(np.median(g)) for g in groups)


xs = planes(target[:, 0])
half = 0.6
lo, hi = target[:, 1:].min(0) - half, target[:, 1:].max(0) + half
U, V = np.meshgrid(np.arange(lo[0], hi[0], 0.02), np.arange(lo[1], hi[1], 0.02))
ext = [lo[0], hi[0], lo[1], hi[1]]
pts = {x: np.c_[np.full(U.size, x), U.ravel(), V.ravel()] for x in xs}


def sample(path, points, order=1):
    img = nib.load(path)
    data = np.asarray(img.dataobj).squeeze()
    if order:
        data = data.astype(np.float32)
    inv = np.linalg.inv(img.affine)
    return {
        x: ndi.map_coordinates(
            data, nib.affines.apply_affine(inv, q).T, order=order
        ).reshape(U.shape)
        for x, q in points.items()
    }


def outlines(ax, seg):
    if seg is not None:
        lab = np.unique(seg, return_inverse=True)[1].reshape(seg.shape)
        if lab.max() > 0:
            levels = np.arange(0.5, lab.max() + 1)
            ax.contour(U, V, lab, levels=levels, colors="orangered", linewidths=0.4)


segs = sample(snakemake.input.dseg, pts, 0) if snakemake.input.dseg else {}
rows = [(f"tpl-{p.template}", sample(snakemake.input.anat, pts), None)]
for name, path in (
    ("before", snakemake.input.before),
    ("after", snakemake.input.after),
):
    warp = R.Field.load(path)
    images = sample(snakemake.input.spim, {x: warp(q) for x, q in pts.items()})
    # where each placed point is drawn: its error, carried back to --template
    rows.append((f"{p.stain}, {name}", images, target + placed - warp(target)))
    del warp

w = 4.2
fig, axes = plt.subplots(
    len(rows),
    len(xs),
    figsize=(w * len(xs), w * (hi[1] - lo[1]) / (hi[0] - lo[0]) * len(rows)),
    squeeze=False,
)
for i, (name, images, shown) in enumerate(rows):
    for j, x in enumerate(xs):
        ax, im = axes[i, j], images[x]
        pos = im[im > 0]
        top = np.percentile(pos, 98) if pos.size else 1
        ax.imshow(im, cmap="gray", origin="lower", extent=ext, vmin=0, vmax=top)
        outlines(ax, segs.get(x))
        near = np.abs(target[:, 0] - x) < 0.6
        ax.plot(*target[near, 1:].T, "+", c="cyan", ms=9, mew=1.5)
        if shown is not None:
            ax.plot(*shown[near, 1:].T, "o", mfc="none", c="lime", ms=8, mew=1.5)
        ax.set(xticks=[], yticks=[], xlim=ext[:2], ylim=ext[2:])
        if i == 0:
            ax.set_title(f"sagittal, x = {x:.2f} mm", fontsize=10)
        if j == 0:
            ax.set_ylabel(name, fontsize=10)
fig.tight_layout()

err = fit["MeanErrorUM"]
check = err.get("check")
trip = fit["RoundTripUM"]["after"]
facts = [
    (
        "landmarks",
        f"{fit['LandmarksFitted']} fitted, {fit['LandmarksChecked']} checked",
    ),
    ("raters", ", ".join(fit["Raters"])),
    ("protocol", f"{fit['Protocol']} revision {fit['ProtocolRevision'] or 1}"),
    ("radius", f"{fit['RadiusMM']:g} mm"),
]
verdict = (
    f"At the {fit['LandmarksChecked']} landmarks kept out of the fit, the mean error "
    f"went from {check['before']:.0f} to {check['after']:.0f} µm."
    if check
    else "No landmarks were kept out of the fit, so judge it by the left-out errors."
)
warnings = []
if check and check["after"] >= check["before"]:
    warnings.append(
        "The correction does not help at the checked landmarks: do not use it."
    )
if fit["InverseLastUpdateUM"] > 1:
    warnings.append("The inverse warp did not converge everywhere.")
if fit["LandmarksNotPlaced"]:
    warnings.append("Not placed: " + ", ".join(fit["LandmarksNotPlaced"]) + ".")
columns = {
    "landmark": "landmark",
    "use": "use",
    "n_placements": "placements",
    "spread_um": "spread",
    "before_um": "before",
    "after_um": "after",
    "left_out_um": "left out",
}
tab = lm.rename(columns=columns).sort_values(["use", "before"], ascending=[True, False])
um = "{:.0f}"
shift = pd.DataFrame(
    [
        {
            "distance": (
                f"{s['from_mm']}–{s['to_mm']} mm"
                if s["to_mm"]
                else f"over {s['from_mm']} mm"
            ),
            "mean": s["mean_um"],
            "95th percentile": s["p95_um"],
        }
        for s in fit["ShiftByDistance"]
    ]
)
body = f"""
<section><h2>Landmark errors</h2>
<p class="lm-note">{H.esc(verdict)} Errors are in µm, in tpl-{H.esc(p.name)} space.
<b>Fitted</b> landmarks are close after the correction by design; <b>left out</b> is the error
at each from a correction fitted to the others.</p>
{"".join(f'<p class="lm-note"><b>{H.esc(t)}</b></p>' for t in warnings)}
{H.table(tab, list(columns.values()), fmt={c: um for c in ("spread", "before", "after", "left out")})}
</section>
<section><h2>Before and after</h2>
<p class="lm-note">The {H.esc(p.stain)} template carried to tpl-{H.esc(p.template)}, with its atlas
outlines. Cyan +: the landmark in the protocol. Green circle: where the placed point lands.</p>
<img class="lm-fig" src="{H.png_uri(fig, dpi=110)}">
</section>
<section><h2>Warps</h2>
<p class="lm-note">How far the correction moves the brain (µm), by distance from the nearest
fitted landmark and within its reach of {fit["RadiusMM"]:g} mm. The landmarks do not test the
places far from them: if those were right before, use a smaller
<code>--template-landmarks-radius</code>, or place landmarks there too.</p>
{H.table(shift, list(shift.columns), fmt={c: um for c in ("mean", "95th percentile")})}
<p class="lm-note">Largest shift added: {fit["LargestShiftUM"]:.0f} µm. Smallest Jacobian determinant:
{fit["MinJacobian"]:.2f} (0 or less would be folding). There and back: median {trip["median"]:.1f} µm,
99th percentile {trip["p99"]:.1f} µm (starting warps: {fit["RoundTripUM"]["before"]["median"]:.1f} and
{fit["RoundTripUM"]["before"]["p99"]:.1f} µm).</p>
</section>"""
with open(snakemake.output.html, "w") as f:
    f.write(
        H.page(
            f"tpl-{p.name}: landmark correction to tpl-{p.template}",
            "SPIMquant template refinement",
            facts,
            body,
            snakemake.input.css,
        )
    )
