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

- A **protocol id** may appear only once in `tpl-<template>/`: a protocol's
  revisions keep its id, so keep one revision there (the one the raters used).
  SPIMquant stops with an error if it finds two.

### Making the dataset with the SPIM QC tool

The landmark page of the SPIM QC tool
([khanlab.ca/mind-spim-qc](https://www.khanlab.ca/mind-spim-qc/)) places
landmarks on one image at a time and saves its files for you to put in the
dataset. For each scan:

1. Open the scan (`.ims`, OME-Zarr, or for MRI the NIfTI the landmarks are placed
   on), confirm its orientation (step 1), align the template (step 2), load the
   template protocol, enter your initials and place the landmarks (step 3).
2. **Save placements (TSV)**. This downloads
   `<image name>_desc-<rater>_landmarks.tsv` and its `.json` sidecar, named after
   the image (for example `sub-01_ses-exvivo_sample-brain_acq-4x_desc-ak_landmarks.tsv`
   for `sub-01_ses-exvivo_sample-brain_acq-4x_SPIM.ims`). Positions are level-0
   voxel indices of the lightsheet scan, or voxel indices of the NIfTI for MRI.
   Leave the file names as they are: SPIMquant pairs files with scans by them.
3. Move both files into the dataset: `sub-<label>/[ses-<label>/]micr/` for a
   lightsheet scan, `sub-<label>/[ses-<label>/]anat/` for an MRI.

Once per dataset:

4. Create `dataset_description.json`:
   ```json
   {"Name": "Manual landmarks", "BIDSVersion": "1.9.0", "DatasetType": "derivative"}
   ```
5. Copy the protocol JSON the raters loaded into `tpl-<template>/` (for example
   `tpl-ABAv3/tpl-ABAv3_desc-fTRE_landmarks.json`). Its `"protocol"` is the id the
   sidecars name.

Landmarks placed in 3D Slicer can be converted to the same files: load the
`.mrk.json` or `.fcsv` with "Import 3D Slicer markups" in step 3 (with the NIfTI
they were placed on, if it is not the image open), then save as above.

## Landmarks placed on the MRI

With `--register_to_mri`, landmarks placed on the same brain's MRI are scored
too. They go in the same dataset, in `anat/` (for example
`sub-<label>/ses-<label>/anat/sub-<label>_ses-<label>_acq-GRE_desc-<rater>_landmarks.tsv`).

- Positions are voxel indices of the MRI they were placed on. The sidecar names
  that image in `Sources` (a file of `--filter-mri`), or gives its full path in
  `SourceImagePath`.
- The MRI must be of the same session as the MRI that SPIMquant registers
  (another session is another head position); otherwise the file is skipped with
  a warning. Choose the session with `--filter-mri session=<label>`.
- They are scored on every SPIM scan of the subject (`landmarks/*_mritre.tsv`,
  `*_mrilandmarks.html`):
  - **against the template**: through the MRI-to-SPIM warp, then the
    SPIM-to-template warp, so the error holds both registrations;
  - **against the SPIM landmarks**: where the same rater placed the same landmark
    on the SPIM scan too, `mri_spim_um` is the distance between the MRI
    placement mapped to the SPIM scan and the SPIM placement. This tests the
    MRI-to-SPIM registration alone.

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

## Comparing registration methods and settings

**Methods in one run.** The `tune_reg` level registers every scan with each
method of `--registration_tune_methods`. With `--landmarks_dir` it also scores
each one (`landmarks/*_reg-<method>_desc-<rater>_tre.tsv`) and compares them in
`group/landmarks/landmarks_methods.html`:

```bash
spimquant BIDS OUT tune_reg --landmarks_dir LANDMARKS \
  --registration_tune_methods greedy greedySharp ants fireants
```

With `--via-template`, the methods register to the via template and are
scored through its warps to `--template`. With `--reg-cohort-template`, the
cohort-template warps (`viacohort`) are scored alongside.

**Separate runs.** Anything that needs its own run, such as another
`--template` route (`--via-template`, `--reg-cohort-template`), another
`--registration_level` or other registration settings, is compared at the group
level: name each earlier output folder with `--landmarks_compare`.

```bash
spimquant BIDS OUT group --landmarks_dir LANDMARKS \
  --landmarks_compare viaIba1=OUT_VIA cohort=OUT_COHORT
```

This writes `group/landmarks/landmarks_compare.html`, with this run as the
reference. Each folder must have been scored with the same landmarks (its
participant or `tune_reg` level run with `--landmarks_dir`); tables from its
`tune_reg` level appear as `NAME:<method>`.

How the reports compare:
- Every method is scored on the **same clicks**. A click that any method lacks
  (for example a scan one run did not include) is left out for all, and counted.
  Clicks placed at different positions in different runs are left out too.
- **Difference** is the method minus the reference on the same clicks: the
  median over scans of each scan's median difference (negative means the method
  is better). The 95 % interval resamples scans, because the clicks of one scan
  share its registration and are not independent. With fewer than five scans the
  report says the differences are only hints.
- Template-space and subject-space errors are reported separately, and MRI
  landmarks separately from SPIM ones. The direct MRI-to-SPIM error depends only
  on the MRI registration.
- Each method's settings (preset, template route, registration level, stains)
  are recorded in its `*tresummary.json` and listed in the report.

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

The group report (`group/landmarks/landmarks.html`, with a part each for SPIM and MRI landmarks, all rows in
`group/landmarks/landmarks_tre.tsv`) has the TRE per landmark across scans with
its median bias (`dR`, `dA`, `dS`), a map of the median TRE per landmark on the
template, the TRE per scan and rater, and, where a scan has several raters or
sessions, how far their placements are apart in the scan: a landmark whose
placements differ about as much as its TRE cannot tell registrations apart.
