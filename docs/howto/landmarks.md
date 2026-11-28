# Landmark registration accuracy

With `--landmarks_dir`, SPIMquant measures how well each scan's registration to
`--template` matches manual landmarks: the target registration error (TRE), in
template and in subject space.

## The landmarks dataset

The landmarks are a BIDS derivatives dataset, separate from the raw data, for
example written by the landmark page of the SPIM QC tool:

```
landmarks/
├── dataset_description.json          # "DatasetType": "derivative"
├── tpl-ABAv3/
│   └── tpl-ABAv3_desc-<protocol>_landmarks.json   # template protocol(s)
└── sub-<label>/[ses-<label>/]micr/
    ├── sub-<label>_..._desc-<rater>_landmarks.tsv  # placements of one rater
    └── sub-<label>_..._desc-<rater>_landmarks.json # sidecar: "Protocol": "<id>"
```

- **Placements** (`*_landmarks.tsv`): one row per click, with the columns
  `landmark`, `click`, `status` and the position `x0`, `y0`, `z0` as a level-0
  voxel index of the raw image (x is the fastest array axis; integers are voxel
  centres). Only rows with `status` `placed` are used. Positions do not depend
  on the orientation or on any registration.
- **Rater**: the `desc` entity. Several raters or rating sessions of a scan are
  separate files (`desc-ak`, `desc-akses2`); `--landmarks_raters` selects some.
- **Protocol**: the sidecar's `Protocol` names a template protocol in
  `tpl-<template>/` of the same dataset (a JSON file with `"space": "template"`
  and each landmark's `template_mm`, in the template's RAS mm). The template must
  be `--template`.
- A landmarks file is paired with the scan whose entities it shares (`sub-`,
  `ses-`, `sample-`, `acq-`); a file that matches no scan or several is skipped
  with a warning. Scans without landmarks are not affected.

## Running

```bash
spimquant BIDS OUT participant --landmarks_dir LANDMARKS     # per scan
spimquant BIDS OUT group --landmarks_dir LANDMARKS           # group report
```

To score landmarks on an earlier run without registering again, reuse its
transforms ([Reusing outputs](reuse_derivatives.md)):

```bash
spimquant BIDS OUT participant --landmarks_dir LANDMARKS \
  --reuse_derivatives EARLIER_OUT --reuse_outputs transforms brainmask \
  --until landmark_report_subject
```

## What is computed

For each scan and rater (`landmarks/*_desc-<rater>_tre.tsv`):

1. The placements are put in the subject world frame of the registration image
   (level `--registration_level`, its NIfTI affine): a level-0 index `i` is the
   level-L index `(i + 0.5) / f - 0.5`, with `f` the downsampling factor of each
   axis.
2. **TRE in template space**: the placement mapped to the template with
   `from-<template>_to-subject` (the composite warp of the selected registration
   method), against the protocol's template point.
3. **TRE in subject space**: the template point mapped to the scan with
   `from-subject_to-<template>`, against the placement.
4. Landmarks placed in a locked plane (`"view": {"kind": "plane"}`) are scored
   in-plane: the plane fixes the off-plane position, not the anatomy
   (`off_plane_um` keeps that component). Layer probes and barrels are mapped but
   not yet scored.
5. `inverse_residual_um`: how far a placement moves when mapped to the template
   and back; a floor for both TRE values.
6. Points outside a warp's field get no displacement and are flagged
   (`inside_sub2tpl`, `inside_tpl2sub`).

The scan's page (`*_landmarks.html`) has the TRE per landmark and, for each
landmark, crops of the registration image at the placement (with the template
point mapped to the scan) and of the template at the template point (with the
placement mapped to the template).

The group report (`group/landmarks/landmarks.html`, all rows in
`group/landmarks/landmarks_tre.tsv`) has the TRE per landmark across scans with
its median bias (`dR`, `dA`, `dS`), a map of the median TRE per landmark on the
template, the TRE per scan and rater, and, where a scan has several raters or
sessions, how far their placements are apart in the scan: a landmark whose
placements differ about as much as its TRE cannot tell registrations apart.
