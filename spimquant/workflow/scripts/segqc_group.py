"""Group segmentation QC page: every subject's masks and objects in one place.

Takes the JSONs that segqc_subject.py writes next to each subject's page and
writes group/qc/segqc.html and a table of the metrics (segqc.tsv). For each
stain x mask method x object method, the page shows every subject's metrics
as strip plots (outliers flagged with robust z-scores against the group),
their object size distributions on one axis, a sortable table, and the
selected subject's own page (linked by relative path, so the output folder
must be kept together).
"""

import html
import json
import os

import pandas as pd

from segqc_lib import MASK_METRICS, OBJECT_METRICS, VOLUME_LOG10_EDGES, robust_z

ASSETS = os.path.dirname(os.path.abspath(__file__))
MIN_SUBJECTS_FOR_OUTLIERS = 5


def _participant(label):
    return label.split("_")[0]


def _covariates(participants_tsv, labels, group_by):
    if not participants_tsv or not os.path.exists(participants_tsv) or not group_by:
        return [{} for _ in labels]
    df = pd.read_csv(participants_tsv, sep="\t", dtype=str).fillna("")
    df = df.drop_duplicates("participant_id").set_index("participant_id")
    out = []
    for label in labels:
        pid = _participant(label)
        row = df.loc[pid] if pid in df.index else {}
        out.append({k: row[k] for k in group_by if k in df.columns and pid in df.index})
    return out


def build_data(jsons, pages, html_dir, participants=None, group_by=(), outlier_z=3.0):
    subjects = []
    for path, page in zip(jsons, pages):
        with open(path) as f:
            s = json.load(f)
        s["page"] = os.path.relpath(page, html_dir)
        subjects.append(s)
    subjects.sort(key=lambda s: s["label"])
    keys = []
    for s in subjects:
        for a in s["analyses"]:
            key = (a["stain"], a["desc"], a.get("obj"))
            if key not in keys:
                keys.append(key)
    metric_keys = [m[0] for m in MASK_METRICS] + [m[0] for m in OBJECT_METRICS]
    directions = {m[0]: m[3] for m in MASK_METRICS + OBJECT_METRICS}
    analyses = []
    for stain, desc, obj in keys:
        values = {k: [] for k in metric_keys}
        hists = []
        for s in subjects:
            a = next(
                (
                    a
                    for a in s["analyses"]
                    if (a["stain"], a["desc"], a.get("obj")) == (stain, desc, obj)
                ),
                None,
            )
            metrics = dict((a or {}).get("metrics") or {})
            metrics["fieldfrac_pct"] = (a or {}).get("fieldfrac_pct")
            for k in metric_keys:
                values[k].append(metrics.get(k))
            hists.append((a or {}).get("volumeHist"))
        flags = {}
        if len(subjects) >= MIN_SUBJECTS_FOR_OUTLIERS:
            for k in metric_keys:
                z = robust_z(values[k])
                d = directions[k]
                flags[k] = [
                    (
                        None
                        if v is None
                        else bool(
                            (d in ("high", "both") and v > outlier_z)
                            or (d in ("low", "both") and v < -outlier_z)
                        )
                    )
                    for v in z
                ]
        analyses.append(
            {
                "stain": stain,
                "desc": desc,
                "obj": obj,
                "values": values,
                "flags": flags,
                "hists": hists,
            }
        )
    covs = _covariates(participants, [s["label"] for s in subjects], group_by)
    return {
        "subjects": [
            {"label": s["label"], "page": s["page"], "covariates": c}
            for s, c in zip(subjects, covs)
        ],
        "analyses": analyses,
        "metrics": [list(m) for m in MASK_METRICS + OBJECT_METRICS],
        "volumeEdges": VOLUME_LOG10_EDGES.tolist(),
        "groupBy": list(group_by),
        "outlierZ": outlier_z,
    }


def metrics_tsv(data, path):
    rows = []
    for a in data["analyses"]:
        for i, s in enumerate(data["subjects"]):
            row = {
                "subject": s["label"],
                "stain": a["stain"],
                "seg_method": a["desc"],
                "object_method": a["obj"] or "n/a",
            }
            for k, vals in a["values"].items():
                row[k] = vals[i]
                if a["flags"].get(k):
                    row[f"{k}_flag"] = a["flags"][k][i]
            rows.append(row)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False, na_rep="n/a")


def render(data, path, title):
    css = open(os.path.join(ASSETS, "groupqc_report.css")).read()
    css += open(os.path.join(ASSETS, "segqc_report.css")).read()
    js = open(os.path.join(ASSETS, "segqc_group.js")).read()
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    title = html.escape(title)
    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title} segmentation QC</title>
<style>{css}</style>
</head>
<body>
<header class="topbar"><div class="wrap">
<div class="brand"><p class="eyebrow">Segmentation QC · group</p><h1>{title}</h1></div>
<label class="ctl">Analysis <select id="analysis"></select></label>
<div class="picker"><button class="btn" id="prev" type="button" aria-label="Previous subject">←</button>
<select id="subject" aria-label="Subject"></select>
<button class="btn" id="next" type="button" aria-label="Next subject">→</button></div>
</div></header>
<main class="wrap" id="app"></main>
<div id="tip" class="tip" hidden></div>
<script type="application/json" id="segqc-group-data">{payload}</script>
<script>{js}</script>
</body>
</html>
"""
    with open(path, "w") as f:
        f.write(page)


if "snakemake" in globals():
    p = snakemake.params
    out = snakemake.output
    html_dir = os.path.dirname(os.path.abspath(out.html))
    data = build_data(
        snakemake.input.jsons,
        [os.path.abspath(x) for x in snakemake.input.pages],
        html_dir,
        participants=snakemake.input.participants or None,
        group_by=p.group_by,
        outlier_z=p.outlier_z,
    )
    render(data, out.html, p.title)
    metrics_tsv(data, out.tsv)
