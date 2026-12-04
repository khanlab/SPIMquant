"""Landmark page of one rater on one scan (rule landmark_report_subject).

Summary of the TRE in template and subject space, a table per landmark, and for
each scored landmark two rows of crops: the registration image around the placed
point (+, green) with the template point mapped to the scan (x, magenta), and the
template around the template point (x, magenta) with the placement mapped to the
template (+, green).
"""

import json

import numpy as np
import pandas as pd

import landmark_html as H

tre = pd.read_csv(snakemake.input.tre, sep="\t")
with open(snakemake.input.summary) as f:
    summ = json.load(f)
TAGS = {
    "subject": "sub",
    "session": "ses",
    "sample": "sample",
    "acquisition": "acq",
    "acq": "acq",
}
scan = "_".join(
    f"{TAGS.get(k, k)}-{v}" for k, v in snakemake.wildcards.items() if k != "rater"
)

mri = summ.get("modality") == "MRI"
image = "MRI" if mri else "scan"
facts = [
    ("image", "MRI" if mri else "SPIM"),
    ("registration", summ.get("method")),
    ("rater", snakemake.wildcards.rater),
    ("protocol", summ.get("protocol")),
    ("template", summ.get("template")),
    ("scored", f"{summ['n_scored']} of {summ['n_placed']} clicks"),
]
for space in ("template", "subject"):
    st = summ.get(f"tre_{space}")
    if st:
        facts.append(
            (f"TRE {space}", f"median {st['median']:.0f} µm, 90 % {st['q90']:.0f} µm")
        )

ms = summ.get("mri_spim")
if ms:
    facts.append(("MRI to SPIM", f"median {ms['median']:.0f} µm ({ms['n']} points)"))

body = [
    '<section><h2>Summary</h2><p class="lm-note">TRE in template space: the placement mapped to the '
    "template with this scan's registration, against the protocol's template point. In subject space: the "
    "template point mapped to the scan, against the placement. Locked-plane landmarks are scored in-plane. "
    f"Mapping there and back moves a point by {summ.get('inverse_residual_um_median', float('nan')):.1f} µm "
    "(median): the warps' inverse consistency, a floor for both numbers.</p>"
]
if mri:
    body.append(
        '<p class="lm-note">These landmarks were placed on the MRI. They reach the template through the '
        "MRI-to-SPIM and then the SPIM-to-template registration, so the errors here hold both. 'Subject space' "
        "is the MRI. mri_spim_um: the MRI placement mapped to the SPIM scan, against the same landmark placed "
        "there; it tests the MRI-to-SPIM registration alone.</p>"
    )
if summ.get("not_in_protocol"):
    body.append(
        f'<p class="lm-note">Not in the protocol (not scored): {H.esc(", ".join(summ["not_in_protocol"]))}</p>'
    )
if summ.get("outside_field"):
    body.append(
        f'<p class="lm-note">Outside a warp\'s field (no displacement there): {H.esc(", ".join(summ["outside_field"]))}</p>'
    )

s = tre[tre["scored"]].sort_values("tre_template_um", ascending=False)
if len(s):
    body.append(
        H.table(
            s,
            [
                "landmark",
                "kind",
                "tre_template_um",
                "tre_subject_um",
                "dR_um",
                "dA_um",
                "dS_um",
                "inverse_residual_um",
            ]
            + (["mri_spim_um"] if "mri_spim_um" in s else []),
            fmt={
                c: "{:.0f}"
                for c in [
                    "tre_template_um",
                    "tre_subject_um",
                    "dR_um",
                    "dA_um",
                    "dS_um",
                    "mri_spim_um",
                ]
            }
            | {"inverse_residual_um": "{:.1f}"},
            bad={"tre_template_um": 300, "tre_subject_um": 300},
        )
    )
other = tre[~tre["scored"]]
if len(other):
    body.append(
        "<p class='lm-note'>Mapped but not scored in this version (probes, barrels, multi-click landmarks, or "
        "not in the protocol):</p>"
    )
    body.append(
        H.table(
            other,
            [
                "landmark",
                "kind",
                "click",
                "mapped_tpl_x_mm",
                "mapped_tpl_y_mm",
                "mapped_tpl_z_mm",
            ],
            fmt={
                c: "{:.3f}"
                for c in ["mapped_tpl_x_mm", "mapped_tpl_y_mm", "mapped_tpl_z_mm"]
            },
        )
    )
body.append("</section>")

if len(s):
    ref = H.Volume(snakemake.input.ref)
    tpl = H.Volume(snakemake.input.template)
    figs = []
    for _, r in s.iterrows():
        placed = [r.sub_x_mm, r.sub_y_mm, r.sub_z_mm]
        mapped_sub = [r.mapped_sub_x_mm, r.mapped_sub_y_mm, r.mapped_sub_z_mm]
        t = [r.tpl_x_mm, r.tpl_y_mm, r.tpl_z_mm]
        mapped_tpl = [r.mapped_tpl_x_mm, r.mapped_tpl_y_mm, r.mapped_tpl_z_mm]
        a = H.crops(
            ref,
            placed,
            [(placed, "lime", "placed"), (mapped_sub, "magenta", "template")],
            title=image,
        )
        b = H.crops(
            tpl,
            t,
            [(t, "magenta", "template"), (mapped_tpl, "lime", "placed")],
            title="template",
        )
        figs.append(
            f"<figure><img class='lm-fig' src='{a}'><img class='lm-fig' src='{b}'>"
            f"<figcaption>{H.esc(r.landmark)}: TRE {r.tre_template_um:.0f} µm (template), "
            f"{r.tre_subject_um:.0f} µm (subject)</figcaption></figure>"
        )
    body.append(
        "<section><h2>Landmarks</h2><p class='lm-note'>+ green: placement; x magenta: template point "
        "(2 mm crops, the scan in its own world frame aligned to RAS).</p>"
        f"<div class='lm-crops'>{''.join(figs)}</div></section>"
    )

with open(snakemake.output.html, "w") as f:
    f.write(
        H.page(
            f"Landmarks{' (MRI)' if mri else ''}: {scan}",
            "SPIMquant landmark TRE",
            facts,
            "".join(body),
            snakemake.input.css,
        )
    )
