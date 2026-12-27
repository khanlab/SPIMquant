# FAQ

### Do I need a GPU?

No. Without one, Abeta is segmented with `gmm+n3k1` instead of LANTERN (a
note is printed), and vesselFM runs on the CPU, which is fine for small
images but slow for a whole brain at full resolution (2.9 h on one A100 for a
339 GB brain). Use the `gpu` pixi environment on a GPU node for LANTERN,
vesselFM, FireANTs registration and building cohort templates. See
[Running SPIMquant](usage/running.md#gpu-steps).

### Which level should I segment at?

Level 0 (full resolution, the default) for objects such as plaques and cells.
Higher levels are coarser and much faster: each level halves the resolution,
at least in-plane, so level 1 has at most a quarter of the voxels of level 0.
Object counts depend on the level, because small objects merge or vanish at
coarser levels, so compare brains segmented at the same level.

### Registration failed or looks wrong. What do I check first?

Open `xfm/*_regqc.html`. A brain that is flipped or rotated by 90° means the
orientation is wrong (`--orientation`, or `OrientationStringXYZ` in the
sidecar; see [Input data](getting_started/input_data.md#stains-and-orientation)).
If only part of the brain was imaged, crop the template to one hemisphere with
`--template-crop left|right`. If the contrast differs a lot from the
template's, try another `--registration_method` or a
[cohort template](howto/cohort_template.md).

### A stain is not segmented.

Check that its name is in `--stains_for_seg` (case matters), or name it in
`--seg_method STAIN=METHOD`. The stains and methods are printed at the start
of every run.

### Can different stains use different methods?

Yes: `--seg_method Abeta=lantern Iba1=otsu+k3i2 --object_method Iba1=watershed`.
See [Segmentation](howto/segmentation.md#choosing-methods-per-stain).

### Which file do I use for statistics?

Per subject, `tabular/*_mergedsegstats.tsv` (one row per region, a column per
stain and metric). For the cohort, run the `group` level and use
`group/<label>/*_allsubjects.tsv`, which adds the columns of
`participants.tsv`. Object-level analyses start from
`tabular/*_regionprops.parquet`.

### Are the group p-values corrected for multiple comparisons?

No. See [Group analysis](usage/group_analysis.md#region-wise-statistics).

### Can I reuse registrations or segmentations from an earlier run?

Yes, with `--reuse-derivatives`. Brain masks and transforms are reused by
default; segmentation and vessel masks with `--reuse_outputs ... segmentation
vessels`. Each can come from a different earlier run
(`--reuse_outputs vessels=/path/to/run`). See
[Reusing outputs](howto/reuse_derivatives.md).

### Do two runs on the same image give the same result?

Nearly: registrations differ by far less than a voxel (see
[Repeatability](howto/registration_methods.md#repeatability)). Before the fix of
[#297](https://github.com/khanlab/SPIMquant/issues/297) they could differ by more, so
when comparing with an older run, reuse its registration with
`--reuse_outputs brainmask transforms`.

### "Lock directory exists"

A previous run was interrupted. If no other run is using the output
directory, add `--unlock` once, then run again.

### How do I report a problem?

Open an issue at <https://github.com/khanlab/SPIMquant/issues> with the
command (`spimquant --history OUT` shows it), the version
(`spimquant --version`) and the log of the failed job (`OUT/logs/`).
