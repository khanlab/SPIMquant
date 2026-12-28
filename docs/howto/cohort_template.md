# Cohort templates

SPIMquant can build a study-specific (cohort) SPIM template from your subjects,
and prepare it for use as a `--template` in later SPIMquant runs. This is the
recommended way to register, but it is not the default, as it needs a GPU and at
least 2 subjects (see [Registration Methods](registration_methods.md#choosing-a-route)).

The workflow is:

1. Subjects are affine-registered to `--template` (e.g. ABAv3), and each stain is
   resampled to template space at `--cohort-template-level` (default:
   `--registration_level`). No deformable registration or earlier SPIMquant run is
   needed, and the template's shape comes only from the subjects.
2. A multivariate template is built from these images with
   [FireANTs](https://github.com/rohitrango/FireANTs) on GPU. All stains are built
   jointly, so every stain template is in the same space.
3. The cohort template has its own shape, so the original template is registered to the cohort template, with
   `--cohort-template-reg-method`, by default `antsMulti` (see
   [Registration Methods](registration_methods.md)). The original atlases, brain
   mask and anat are warped into cohort template space with this registration.
4. Optionally, the `cohort_template_refine` level corrects that registration with
   [landmarks placed on the template](#correcting-the-warps-with-landmarks).
5. The `cohort_template_export` level writes a `template_description.json`, a
   SPIMquant `templates:` config entry, and optionally uploads everything to Zenodo.

## In one run: `--reg-cohort-template`

To register subjects to `--template` through a cohort template without the
separate `cohort_template` and `cohort_template_export` steps, add
`--reg-cohort-template` to a participant run:

```
spimquant /path/to/bids /path/to/output participant --reg-cohort-template
```

The cohort template is built in the same run, from all the subjects in it (steps 1
to 3 above, with the same `--cohort-template-*` options), and written to
`cohort_template/tpl-cohort/`. Each subject's warps to `--template` then chain its
affine to `--template`, its warp from the build, and the cohort template's
registration to `--template`, and are written as `desc-viacohort`. Unlike
`--template` with an exported cohort template, outputs stay in `--template` space
and use its atlases directly, so they can be compared with other runs registered
to it.

Since the template needs every subject, all subjects must be in the run (not one
`--participant_label` per job), and adding subjects later builds a new template.
To add subjects to a dataset without rebuilding, run with
`--reuse_derivatives <earlier output>`: subjects with `desc-viacohort` warps in it
reuse them, and the rest are registered with `--registration_method` (its
multichannel variant for a multi-stain template) to the cohort template in that
dataset, instead of a new one being built, so that every subject goes through
the same cohort template. With `--reuse_outputs transforms=<dataset>`, the
cohort template is taken from that dataset. See [Reusing Derivatives](reuse_derivatives.md).

The registration QC report of each subject (`xfm/*_desc-viacohort_regqc.html`)
shows its affine and its `desc-viacohort` warp, and the template's own
registration to `--template` has a report in `cohort_template/tpl-cohort/`.

`--template_crop` and cohort `--template`s are not supported with
`--reg-cohort-template`.

## Through a pre-built template: `--via-template`

To get the same benefit from a cohort template that was built earlier (your own,
exported as below, or a packaged one), pass it as `--via-template` and keep
`--template` as the standard template:

```
spimquant /path/to/bids /path/to/output participant \
    --template ABAv3 --via-template lecanemab \
    --configfile tpl-lecanemab_spimquant.yml
```

Each subject is registered directly to the via template, with
`--registration_method` (its multichannel variant when the subject has two or more
of the template's stains), and that warp is combined with the via template's warp
to `--template` into one subject<->template warp, `desc-via<name>` (e.g.
`desc-vialecanemab`). As with `--reg-cohort-template`, outputs stay in `--template`
space and use its atlases, but nothing is built, so it needs no GPU, works for a
single subject, and subjects can be run one `--participant_label` per job.

The via template's `templates:` entry must have its warps to and from `--template`:

```yaml
templates:
  lecanemab:
    xfms:
      ABAv3:
        from: tpl-lecanemab_from-ABAv3_to-lecanemab_desc-antsMulti_xfm.nii.gz
        to: tpl-lecanemab_from-lecanemab_to-ABAv3_desc-antsMulti_xfm.nii.gz
```

`cohort_template_export` writes this (and uploads the two warps to Zenodo with the
rest of the template). The config file it writes also sets `template:` to the
cohort template, so pass `--template` explicitly, as above, to override that.

The registration QC report of each subject is of its registration to the via
template (`xfm/*_to-<name>_desc-<method>_regqc.html`). The via template's own
registration to `--template` is shared by all subjects, so check its report (in
the template's `cohort_template/tpl-<name>/` directory) once: atlas labels can be no
more accurate than it is. The `tune_reg` level compares methods for the
registration to the via template.

The brain mask prior still comes from an affine registration to `--template`.
`--template_crop`, `--reg-cohort-template` and the `cohort_template` levels are not
supported with `--via-template`.

## Building the template

```
spimquant /path/to/bids /path/to/output cohort_template \
    --cohort-template-name lecanemab \
    --cohort-template-stains YoPro Iba1 Abeta \
    --cohort-template-n-gpus 2
```

This runs any registration that has not been run yet, so it can be run on a fresh
output directory or one with existing `participant` outputs.

Options:

- `--cohort-template-name`: the `tpl-` label of the new template (alphanumeric).
- `--cohort-template-stains`: stains to build from (default: all). The registration
  stain (e.g. YoPro) is always the first template channel, and is the image the
  original template is registered to. Stains with strong subject-specific signal
  (e.g. Abeta plaques) still contribute to the registration metric, so you may
  prefer to restrict this to anatomical stains.
- `--cohort-template-extra-inputs`: other SPIMquant output directories, from
  datasets registered to the same `--template`, to pool into the template. Subjects
  missing any of the stains are skipped.
- `--cohort-template-iterations`, `--cohort-template-n-gpus`: FireANTs settings.
  Other FireANTs parameters are in the `cohort_template:` section of
  `config/snakebids.yml`.

Outputs are in `<output>/cohort_template/`:

```
tpl-lecanemab/
├── tpl-lecanemab_stain-YoPro_SPIM.nii.gz          # one per stain, normalized to [0,1]
├── tpl-lecanemab_desc-rawintensity_stain-YoPro_SPIM.nii.gz   # with --cohort-template-warp-raw
├── tpl-lecanemab_anat.nii.gz                      # original anat, warped
├── tpl-lecanemab_desc-brain_mask.nii.gz           # original mask, warped
├── tpl-lecanemab_seg-<seg>_dseg.nii.gz/.tsv       # original atlases, warped
├── tpl-lecanemab_from-ABAv3_to-lecanemab_desc-greedy_xfm.nii.gz
├── tpl-lecanemab_from-lecanemab_to-ABAv3_desc-greedy_xfm.nii.gz
└── tpl-lecanemab_stain-YoPro_from-ABAv3_to-lecanemab_desc-greedy_regqc.html
tpl-ABAv3/
└── tpl-ABAv3_desc-lecanemab_stain-YoPro_SPIM.nii.gz   # cohort template in ABAv3 space
```

Check the `regqc.html` report to confirm the atlases line up with the cohort template.

Template building clips each subject image to robust percentiles and rescales it
to [0,1], and FireANTs sharpens and min-max normalizes the template, so the stain
templates do not keep the original intensities. The `desc-rawintensity` templates,
made with `--cohort-template-warp-raw`, do: each is the voxelwise mean of the subjects' un-normalized images (the
`space-<template>_desc-affine` SPIM images, which have no bias field correction or other
intensity changes), warped with the warps from the final template iteration. They
are in the same space as the stain templates but are not sharpened, so they look
slightly smoother. Use them when absolute intensity matters, e.g. with uniform
laser power settings across subjects; the stain templates remain the ones used for
registration.

FireANTs is only installed in the `gpu` pixi environment, so run this level from
it, e.g. `pixi run -e gpu spimquant ...`. It uses the fused CUDA ops if they are
installed, falling back to the plain implementation otherwise.

Shape averaging (`cohort_template.fireants.shape_avg`) is off by default: it adds
a full-resolution registration per iteration, runs out of memory at the 25um
ABAv3 resolution on a 40GB GPU, and in testing gave a worse subject fit than the
plain average. To lower memory use and run time, resample the subject images
before template building with e.g. `--cohort-template-resample-mm 0.05`, useful
when using a finer `--cohort-template-level`. On an 18-subject cohort, a 50um
template built in ~7 min vs ~50 min at 25um.

The fused CUDA ops (`fireants-fused-ops`, from the `akhanf/khanlab` channel) are
installed in the gpu environment and reduce FireANTs' GPU memory use.

## Preparing the template for SPIMquant

```
spimquant /path/to/bids /path/to/output cohort_template_export \
    --cohort-template-name lecanemab \
    --cohort-template-stains YoPro Iba1 Abeta
```

Use the same `cohort_template` options as when building. This writes
`tpl-lecanemab/template_description.json`, `tpl-lecanemab_buildinfo.tar.gz` (image
list, FireANTs config and logs), and `tpl-lecanemab_spimquant.yml`, a SPIMquant
config file that adds the template and selects it. The entry includes the
template's warps to and from the original template (`xfms:`), for
[`--via-template`](#through-a-pre-built-template-via-template).

To upload to Zenodo, create a draft upload on Zenodo and pass its deposition ID,
with a Zenodo access token in the environment:

```
export SNAKEMAKE_STORAGE_ZENODO_ACCESS_TOKEN=<token>
spimquant /path/to/bids /path/to/output cohort_template_export \
    --cohort-template-name lecanemab \
    --cohort-template-stains YoPro Iba1 Abeta \
    --cohort-template-zenodo-deposition 12345678
```

The config file then points at `https://zenodo.org/records/<id>/files/...` URLs,
which resolve once you publish the deposition. Without a deposition, it points at
the absolute paths of the exported files.

Before publishing, set the deposition's licence. The exported atlases are the
original template's atlases warped to the cohort template, so they keep that
atlas's terms: for ABAv3 (Allen CCFv3) that means research and non-commercial
use only, so use a non-commercial licence such as CC-BY-NC-4.0. See
[THIRD_PARTY_LICENSES.md](https://github.com/khanlab/SPIMquant/blob/main/THIRD_PARTY_LICENSES.md).

## Correcting the warps with landmarks

Labels can be no more accurate than the cohort template's own warp to `--template`,
and an error in it is the same in every subject. The folds of the cerebellum are the
usual place: they look alike, so a registration can settle on the wrong one.
Registering again tends to end in the same place. The `cohort_template_refine` level
corrects the warps with landmarks that you place once, on the template.

1. Get a protocol: a set of landmarks with their positions on `--template`, e.g.
   `cerebellum-folds` from
   [spimquant-fiducials](https://github.com/khanlab/spimquant-fiducials). About 15
   landmarks around the error are needed, as each corrects only its surroundings.
   Those marked `"use": "check"` are kept out of the fit, to test it.
2. In [mind-spim-qc](https://khanlab.ca/mind-spim-qc), open a stain template
   (`tpl-<name>_stain-<stain>_SPIM.nii.gz`), take the alignment from "Image is the
   template", load the protocol, place the landmarks and save the placements. Mark
   those you cannot find as absent. Placing them twice, or by two raters, shows how
   repeatable they are.
3. Run the level on the template you built, before or after exporting it:

    ```
    spimquant /path/to/bids /path/to/output cohort_template_refine \
        --cohort-template-name lecanemab \
        --template-landmarks tpl-lecanemab_*_landmarks.tsv \
        --template-landmarks-protocol tpl-ABAv3_desc-cerebellumfolds_landmarks.json
    ```

    or on a pre-built one, by giving `--via-template vachtchatyopro` instead of
    `--cohort-template-name`. The subjects are not processed, but the BIDS dataset
    must have one with a stain of the template.

4. Check `tpl-<name>_desc-refine_report.html`. The error at the **checked**
   landmarks should fall. That of the fitted ones always does.

The correction is a smooth displacement fitted to the landmarks and added to the
existing warps. It fades with distance, and is zero further than
`--template-landmarks-radius` from every landmark. By default this is the smallest
radius that predicts landmarks left out of the fit about as well as the best one, which
can be several mm. Structures next to the landmarks then move too, and the landmarks do
not show whether they should: the report lists how far, by distance. Look at them, and
if they were right before, use a smaller radius. Settings that would fold the warp are
not used. There is no intensity-based refinement afterwards, as it can undo the
correction.

Outputs are in `<output>/cohort_template_refine/`, and the template you started from is
not changed. `tpl-<name>/` has both warps, and the anat, brain mask and atlases warped
again with them, under the same file names as before. The stain templates are copied
unchanged, so subjects' registrations to the template stay valid. Only their
composition with the warps to `--template`, and what follows from it, has to be run
again. `rawintensity` templates are not copied, as they do not change.

To use the corrected template, pass `tpl-<name>_spimquant.yml` with `--configfile`,
together with `--via-template <name>` and `--template`. To publish it, create a new
version of the template's Zenodo record, and pass the draft's ID with
`--cohort-template-zenodo-deposition` as for the export. Files of the same name are
replaced.

## Using the template

Pass the config file to any SPIMquant run, in place of `--template`:

```
spimquant /path/to/bids /path/to/output participant \
    --configfile tpl-lecanemab_spimquant.yml
```

The registration stain must be one of the cohort template's stains (see
`--stains_for_reg`).

Packaged templates such as ABAv3 are registered to through their `anat` image. Only
cohort templates define stain templates. Subjects are registered directly to the
ones they have a stain for, using all of them when there are two or more (see
[Registration Methods](registration_methods.md)).

Subjects that were used to build the template are not registered again. Their
warps to the template are composed from the warps saved by the build, and from
their `desc-affine` warps to the original template in the dataset the template was
built in, and are written as `desc-cohort`. Other subjects are registered with
`--registration_method`, or its multichannel variant. This needs both of those to still be in place at
the paths in `tpl-lecanemab_spimquant.yml`, and a template built with a version of
SPIMquant that saves the inverse warps (`*_invwarp.nii.gz` in the build directory);
otherwise the subject is registered as usual.

To make the template a built-in `--template` choice, open a PR that moves its
`templates:` entry into `spimquant/config/snakebids.yml` (with the Zenodo URLs, or
paths relative to `spimquant/resources/` after copying `tpl-lecanemab` there), and
adds the name to the `--template` choices.
