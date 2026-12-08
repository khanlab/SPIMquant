"""Registration methods (or runs) compared on the same landmarks.

Rules landmark_report_methods (methods of one run, tune_reg) and
landmark_report_compare (this run and --landmarks_compare outputs). Writes every
scored click of every method (tsv) and a page: errors per method on the clicks
all methods share, paired differences to the reference, and the errors by scan
and landmark.
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import landmark_html as H
import landmark_lib as L

labels = list(snakemake.params.labels)
reference = snakemake.params.reference

frames, info = [], {}
for path, sj, label in zip(snakemake.input.tre, snakemake.input.summary, labels):
    df = L.read_tre(path)
    df["method"] = label
    df["table"] = os.path.abspath(path)
    frames.append(df)
    with open(sj) as f:
        summ = json.load(f)
    info.setdefault(label, []).append(summ)
df = pd.concat(frames, ignore_index=True)

# the same protocol and template, or the errors do not compare
templates = {s.get("template") for v in info.values() for s in v}
if len(templates) > 1:
    raise ValueError(f"The runs were scored on different templates: {templates}")
protocols = {s.get("protocol") for v in info.values() for s in v}
shas = {
    s["protocol_sha256"] for v in info.values() for s in v if "protocol_sha256" in s
}
df = df[df["scored"]].copy()
df, moved = L.drop_moved_clicks(df)
df.drop(columns=["table"]).to_csv(
    snakemake.output.tsv, sep="\t", index=False, float_format="%.4f"
)

order_labels = list(dict.fromkeys(labels))
present = [m for m in order_labels if (df.method == m).any()]
if reference not in present and present:
    reference = present[0]

facts = [
    ("template", ", ".join(sorted(map(str, templates)))),
    ("methods", len(present)),
    ("scans", df.scan.nunique()),
    ("reference", reference),
]
body = [
    "<section><p class='lm-note'>Errors are distances from where a landmark was placed to where the "
    "registration says it should be (smaller is better). Every method is scored on the same clicks: a "
    "click that any method lacks is left out for all, and counted under 'left out'. 'Difference' is "
    f"the method minus {H.esc(reference)}, on the same clicks (negative: the method is better), with a 95 % "
    "interval from resampling scans. An interval that includes 0 does not show a difference.</p>"
]
if df.scan.nunique() < 5:
    body.append(
        f"<p class='lm-note'><b>Only {df.scan.nunique()} scan(s): too few to tell methods apart. "
        "Read the differences as hints.</b></p>"
    )
if moved:
    body.append(
        f"<p class='lm-note'><b>{len(moved)} click(s) were placed at different positions in different runs "
        "and are left out</b> (the landmarks changed between the runs).</p>"
    )
if len(protocols) > 1 or len(shas) > 1:
    body.append(
        "<p class='lm-note'><b>The runs used different landmark protocols or protocol versions</b> "
        f"({H.esc(', '.join(sorted(map(str, protocols))))}); their template points may differ.</p>"
    )
body.append("</section>")


def summary_table(d, value):
    res, common = L.compare_methods(d, reference, value)
    if not len(res):
        return None, None
    res["difference"] = [
        (
            "reference"
            if m == reference
            else (f"{x:+.0f}" if np.isnan(a) else f"{x:+.0f} ({a:+.0f} to {b:+.0f})")
        )
        for m, x, a, b in zip(res.method, res["diff"], res.diff_lo, res.diff_hi)
    ]
    res["better on"] = [
        "" if m == reference else f"{n} of {k} scans"
        for m, n, k in zip(res.method, res.scans_better, res.n_scans)
    ]
    res = res.rename(
        columns={
            "n_clicks": "clicks",
            "n_missing": "left out",
            "median": "median (µm)",
            "q90": "90 % (µm)",
            "mean_scan_median": "mean of scans (µm)",
            "difference": "difference (µm)",
        }
    )
    return res, common


def heat(table, title, xlabel):
    fig, ax = plt.subplots(
        figsize=(1.2 + 0.9 * table.shape[1], 1 + 0.24 * table.shape[0])
    )
    v = table.to_numpy(float)
    im = ax.imshow(
        v,
        aspect="auto",
        cmap="viridis",
        vmin=0,
        vmax=np.nanpercentile(v, 95) if np.isfinite(v).any() else 1,
    )
    for (r, c), x in np.ndenumerate(v):
        if np.isfinite(x):
            ax.text(c, r, f"{x:.0f}", ha="center", va="center", fontsize=6, color="w")
    ax.set_xticks(
        range(table.shape[1]), table.columns, rotation=40, ha="right", fontsize=7
    )
    ax.set_yticks(range(table.shape[0]), table.index, fontsize=7)
    ax.set_title(title, fontsize=9)
    fig.colorbar(im, ax=ax, fraction=0.04).set_label(xlabel, fontsize=7)
    return H.png_uri(fig)


NAMES = {
    "SPIM": "Landmarks placed on the SPIM scans",
    "MRI": "Landmarks placed on the MRI",
}
for modality in ("SPIM", "MRI"):
    d = df[df.modality == modality]
    if not len(d):
        continue
    body.append(f"<section><h2>{NAMES[modality]}</h2>")
    if modality == "MRI":
        body.append(
            "<p class='lm-note'>Template and subject (MRI) space errors go through both the MRI-to-SPIM and "
            "the SPIM-to-template registration.</p>"
        )
    for value, name in L.ERRORS.items():
        if value not in d or not d[value].notna().any():
            continue
        if value == "mri_spim_um":
            # depends on the MRI-to-SPIM registration only, not on the method compared
            notes = {
                json.dumps(s.get("registration", {}).get("mri_to_spim"), sort_keys=True)
                for v in info.values()
                for s in v
                if s.get("modality") == "MRI"
            }
            if len(notes) == 1:
                m = d.drop_duplicates(L.CLICK_KEY)[value]
                body.append(
                    "<h3>Error, MRI to SPIM</h3><p class='lm-note'>The same landmark placed on the MRI and "
                    "on the SPIM scan: the MRI placement mapped to the SPIM scan, against the SPIM placement. "
                    "It tests the MRI-to-SPIM registration only, which is the same for every method here "
                    f"({H.esc(next(iter(notes)))}): median {m.median():.0f} µm, 90 % "
                    f"{np.percentile(m, 90):.0f} µm over {len(m)} clicks.</p>"
                )
                continue
        res, common = summary_table(d, value)
        if res is None:
            body.append(
                f"<p class='lm-note'>{H.esc(name)}: no click is scored by every method.</p>"
            )
            continue
        body.append(f"<h3>Error, {H.esc(name)}</h3>")
        cols = [
            "method",
            "clicks",
            "left out",
            "median (µm)",
            "90 % (µm)",
            "mean of scans (µm)",
        ]
        cols += ["difference (µm)", "better on"]
        body.append(
            H.table(
                res,
                cols,
                fmt={c: "{:.0f}" for c in cols if "µm" in c and "difference" not in c},
            )
        )
        if value != "tre_template_um":
            continue
        methods = [m for m in present if m in common]
        fig, ax = plt.subplots(figsize=(7, 0.8 + 0.4 * len(methods)))
        ax.boxplot(
            [common[m] for m in methods], vert=False, widths=0.6, showfliers=True
        )
        ax.set_yticks(range(1, len(methods) + 1), methods)
        ax.invert_yaxis()
        ax.set_xlabel("TRE in template space (µm), clicks all methods share")
        ax.tick_params(labelsize=8)
        body.append(f"<img class='lm-fig' src='{H.png_uri(fig)}'>")
        flat = common[methods].reset_index()
        for by in ("scan", "landmark"):
            t = flat.groupby(by)[methods].median()
            t = t.loc[t.mean(axis=1).sort_values(ascending=False).index]
            body.append(
                f"<img class='lm-fig' src='{heat(t, f'Median TRE by {by}', 'µm')}'>"
            )
    body.append("</section>")

# what each method is
rows = []
for m in present:
    regs = {
        json.dumps(
            {
                k: v
                for k, v in (s.get("registration") or {}).items()
                if k != "mri_to_spim"
            },
            sort_keys=True,
        )
        for s in info[m]
    }
    out = sum(len(s.get("outside_field") or []) for s in info[m])
    rows.append(
        dict(
            method=m,
            registration=" | ".join(
                "; ".join(f"{k}: {v}" for k, v in json.loads(r).items())
                or "not recorded (made before this report)"
                for r in sorted(regs)
            ),
            **{"points outside a warp": out},
        )
    )
if rows:
    t = pd.DataFrame(rows)
    body.append("<section><h2>Methods</h2>")
    body.append(H.table(t, list(t.columns)))
    body.append(
        "<p class='lm-note'>A point outside a warp's field is not moved by it, so its error is not "
        "meaningful.</p></section>"
    )
if not len(df):
    body.append("<p>No landmarks were scored.</p>")
with open(snakemake.output.html, "w") as f:
    f.write(
        H.page(
            snakemake.params.title,
            "SPIMquant landmark comparison",
            facts,
            "".join(body),
            snakemake.input.css,
        )
    )
