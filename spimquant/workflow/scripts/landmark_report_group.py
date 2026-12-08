"""Group landmark report (rule landmark_report_group).

Gathers every scan's and rater's TRE table into one (landmarks_tre.tsv) and
writes a page with:
- TRE per landmark across scans (template and subject space),
- TRE per scan and rater,
- a map of median TRE per landmark on the template,
- placement differences where a scan has several raters or rating sessions
  (positions in the scan, so independent of registration).
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import landmark_html as H
import landmark_lib as L

tables = [L.read_tre(p) for p in snakemake.input.tre]
tre = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()
tre.drop(columns=["scan"], errors="ignore").to_csv(
    snakemake.output.tsv, sep="\t", index=False, float_format="%.4f"
)

NAMES = {
    "SPIM": "Landmarks placed on the SPIM scans",
    "MRI": "Landmarks placed on the MRI",
}
everything = tre
all_body = []
facts = [
    ("scans", tre["scan"].nunique() if len(tre) else 0),
    ("raters", tre["rater"].nunique() if len(tre) else 0),
    ("scored clicks", int(tre["scored"].sum()) if len(tre) else 0),
    (
        "method",
        (
            ", ".join(sorted(tre.get("method", pd.Series(dtype=str)).dropna().unique()))
            if len(tre)
            else ""
        ),
    ),
]
for modality in ("SPIM", "MRI"):
    tre = (
        everything[everything["modality"] == modality]
        if len(everything)
        else everything
    )
    if not len(tre):
        continue
    s = tre[tre["scored"]]
    body = [f"<h1>{NAMES[modality]}</h1>"]
    if len(s):
        body.append(
            "<p class='lm-note'>TRE median: "
            f"{s.tre_template_um.median():.0f} µm (template space), {s.tre_subject_um.median():.0f} µm (subject space). "
            + (
                "The template error goes through the MRI-to-SPIM and the SPIM-to-template registration."
                if modality == "MRI"
                else ""
            )
            + "</p>"
        )
    # ---- per landmark
    if len(s):
        per_lm = (
            s.groupby("landmark")
            .agg(
                n=("tre_template_um", "size"),
                template_median=("tre_template_um", "median"),
                template_q90=("tre_template_um", lambda v: np.percentile(v, 90)),
                subject_median=("tre_subject_um", "median"),
                bias_R=("dR_um", "median"),
                bias_A=("dA_um", "median"),
                bias_S=("dS_um", "median"),
                x_mm=("tpl_x_mm", "first"),
                y_mm=("tpl_y_mm", "first"),
                z_mm=("tpl_z_mm", "first"),
            )
            .sort_values("template_median", ascending=False)
            .reset_index()
        )
        order = per_lm.landmark.tolist()
        fig, ax = plt.subplots(figsize=(7.5, max(3, 0.22 * len(order))))
        ax.boxplot(
            [s.loc[s.landmark == l, "tre_template_um"] for l in order],
            vert=False,
            labels=order,
            widths=0.6,
        )
        ax.invert_yaxis()
        ax.set_xlabel("TRE in template space (µm)")
        ax.tick_params(labelsize=7)
        fig_box = H.png_uri(fig)
        body.append(
            "<section><h2>TRE per landmark</h2><p class='lm-note'>Across scans and raters. A landmark with a "
            "large median and a consistent bias (median dR, dA, dS) points at a systematic registration error "
            "there, or at a definition that raters read differently from the template.</p>"
            f"<img class='lm-fig' src='{fig_box}'>"
        )
        body.append(
            H.table(
                per_lm,
                [
                    "landmark",
                    "n",
                    "template_median",
                    "template_q90",
                    "subject_median",
                    "bias_R",
                    "bias_A",
                    "bias_S",
                ],
                fmt={
                    c: "{:.0f}"
                    for c in [
                        "template_median",
                        "template_q90",
                        "subject_median",
                        "bias_R",
                        "bias_A",
                        "bias_S",
                    ]
                },
                bad={"template_median": 300},
            )
        )
        body.append("</section>")

        # ---- map of median TRE on the template
        tv = H.Volume(snakemake.input.template)
        fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), facecolor="black")
        lo, hi = tv.window
        for ax, (axis, (i, j), title) in zip(
            axs,
            [
                (2, (0, 1), "axial (projection)"),
                (0, (1, 2), "sagittal (projection)"),
                (1, (0, 2), "coronal (projection)"),
            ],
        ):
            mip = tv.data.max(axis=axis).T
            aff = np.linalg.inv(tv.inv)
            ax.imshow(mip, cmap="gray", origin="lower", vmin=lo, vmax=hi)
            vox = (
                tv.inv
                @ np.c_[
                    per_lm[["x_mm", "y_mm", "z_mm"]].to_numpy(), np.ones(len(per_lm))
                ].T
            )[:3].T
            sc = ax.scatter(
                vox[:, i],
                vox[:, j],
                c=per_lm.template_median,
                cmap="inferno",
                s=40,
                edgecolors="w",
                linewidths=0.4,
                vmin=0,
                vmax=max(300, per_lm.template_median.max()),
            )
            ax.set_title(title, color="w", fontsize=8)
            ax.axis("off")
        cb = fig.colorbar(sc, ax=axs, fraction=0.02)
        cb.set_label("median TRE (µm)", color="w")
        cb.ax.tick_params(colors="w")
        body.append(
            f"<section><h2>Where the error is</h2><img class='lm-fig' src='{H.png_uri(fig)}'></section>"
        )

        # ---- per scan and rater
        per_scan = (
            s.groupby(["scan", "rater"])
            .agg(
                n=("tre_template_um", "size"),
                template_median=("tre_template_um", "median"),
                template_q90=("tre_template_um", lambda v: np.percentile(v, 90)),
                subject_median=("tre_subject_um", "median"),
                inverse_residual=("inverse_residual_um", "median"),
            )
            .sort_values("template_median", ascending=False)
            .reset_index()
        )
        body.append("<section><h2>TRE per scan and rater</h2>")
        body.append(
            H.table(
                per_scan,
                [
                    "scan",
                    "rater",
                    "n",
                    "template_median",
                    "template_q90",
                    "subject_median",
                    "inverse_residual",
                ],
                fmt={
                    "template_median": "{:.0f}",
                    "template_q90": "{:.0f}",
                    "subject_median": "{:.0f}",
                    "inverse_residual": "{:.1f}",
                },
                bad={"template_median": 300},
            )
        )
        body.append(
            "<p class='lm-note'>Per-scan pages: "
            + ", ".join(
                f"<code>{H.esc(p.split('/')[-1])}</code>"
                for p in snakemake.input.html
                if p.endswith("_mrilandmarks.html") == (modality == "MRI")
            )
            + " (in each scan's landmarks/ folder).</p></section>"
        )

    # ---- placement differences (several raters or sessions on a scan)
    if len(tre):
        pts = tre[tre["in_protocol"]].copy()
        rep = []
        for (scan, lm, click), g in pts.groupby(["scan", "landmark", "click"]):
            if g["rater"].nunique() < 2:
                continue
            p = g[["sub_x_mm", "sub_y_mm", "sub_z_mm"]].to_numpy(float) * 1000
            rep.append(
                dict(
                    scan=scan,
                    landmark=lm,
                    click=click,
                    n=len(g),
                    rms_um=float(np.sqrt(((p - p.mean(0)) ** 2).sum(1).mean())),
                )
            )
        if rep:
            rep = pd.DataFrame(rep)
            per = (
                rep.groupby("landmark")
                .rms_um.median()
                .sort_values(ascending=False)
                .reset_index()
            )
            body.append(
                "<section><h2>Placement differences</h2><p class='lm-note'>Where a scan has landmarks from "
                "several raters or rating sessions: the RMS distance of the placements from their mean, in the "
                "scan (no registration involved). Compare with the TRE: a landmark whose placements differ "
                "about as much as its TRE cannot tell registrations apart.</p>"
            )
            body.append(H.table(per, ["landmark", "rms_um"], fmt={"rms_um": "{:.0f}"}))
            body.append("</section>")

    if "mri_spim_um" in tre and tre["mri_spim_um"].notna().any():
        d = tre[tre["mri_spim_um"].notna()]
        per = (
            d.groupby("scan")
            .agg(
                n=("mri_spim_um", "size"),
                median=("mri_spim_um", "median"),
                q90=("mri_spim_um", lambda v: np.percentile(v, 90)),
            )
            .sort_values("median", ascending=False)
            .reset_index()
        )
        body.append(
            "<section><h2>MRI against SPIM</h2><p class='lm-note'>The same landmark placed on both images of a brain: "
            "the MRI placement mapped to the SPIM scan, against the SPIM placement (µm). It tests the MRI-to-SPIM "
            "registration alone, with no template point involved.</p>"
        )
        body.append(
            H.table(
                per,
                ["scan", "n", "median", "q90"],
                fmt={"median": "{:.0f}", "q90": "{:.0f}"},
                bad={"median": 300},
            )
        )
        per = (
            d.groupby("landmark")
            .mri_spim_um.median()
            .sort_values(ascending=False)
            .reset_index()
        )
        body.append(
            H.table(per, ["landmark", "mri_spim_um"], fmt={"mri_spim_um": "{:.0f}"})
        )
        body.append("</section>")
    all_body += body

if not all_body:
    all_body.append("<p>No landmarks were scored.</p>")
with open(snakemake.output.html, "w") as f:
    f.write(
        H.page(
            "Landmark registration accuracy",
            "SPIMquant group report",
            facts,
            "".join(all_body),
            snakemake.input.css,
        )
    )
