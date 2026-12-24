# Segmentation Methods

SPIMquant segments each stain with a mask method (`--seg_method`) and splits the mask into objects with an object method (`--object_method`).  Both are chosen **per stain**, so a panel such as Abeta + Iba1 can use LANTERN for plaques and a GMM threshold with a watershed for microglia, and still be combined in one table, colocalized and compared by distance.

## Overview

For each segmented stain:

1. the image is intensity-corrected (`--correction-method`, below);
2. the **mask method** turns it into a binary mask at `--segmentation-level`
   (`seg/*_desc-{seg_method}_mask.ozx`, values 0/100);
3. the mask is downsampled to the registration level as a
   [field fraction](../reference/outputs.md#seg-fieldfrac-nii-gz) (percent of
   each voxel covered);
4. the **object method** splits the mask into objects, which are counted
   ([counts](../reference/outputs.md#seg-counts-nii-gz)) and measured
   ([per-object table](../reference/outputs.md#tabular-regionpropstats-tsv)).

---

## Choosing methods per stain

`--seg_method` and `--object_method` each take a list of specs.  A spec is either `STAIN=VALUE` for one stain, or a bare `VALUE` for every stain not named:

```bash
# defaults: Abeta by LANTERN (in the gpu env), every other stain by gmm+n3k1;
# objects as connected components
pixi run -e gpu spimquant /bids /output participant

# Iba1 by multi-Otsu; Abeta keeps its default
pixi run spimquant /bids /output participant --seg_method Iba1=otsu+k3i2

# one method for every stain, Abeta included
pixi run spimquant /bids /output participant --seg_method gmm+n2k2p5

# watershed objects for Iba1, so touching microglia count separately
pixi run spimquant /bids /output participant --object_method Iba1=watershed

# no objects for NeuN: field fraction only
pixi run spimquant /bids /output participant --object_method NeuN=none
```

Precedence, highest first: `STAIN=` on the command line, a bare value on the command line, the built-in per-stain defaults, the built-in default.  The built-in defaults are the `seg_method_defaults` and `object_method_defaults` config keys: Abeta (`abeta`, `Abeta`, `BetaAmyloid`) uses `lantern`, every other stain `gmm+n3k1`, and every stain `components`.  The methods each stain resolves to are printed when the workflow starts.

**GPU methods.**  Methods that need a GPU (`lantern`, and future models) are listed in the `gpu_seg_method_fallbacks` config key with a CPU method to use instead.  `--gpu auto` (default) checks whether the environment's torch is built with CUDA, i.e. whether SPIMquant runs in the `gpu` pixi environment (`pixi run -e gpu ...`).  This checks the environment, not the machine, so it holds on a GPU-less submit node whose jobs run on GPU nodes.  Without a GPU:

- a GPU method from the built-in defaults is replaced by its fallback, with a note (Abeta → `gmm+n3k1`);
- a GPU method given in `--seg_method` is an error, rather than a silent change of method or hours of CPU inference.

`--gpu yes` / `--gpu no` override the check.  GPU resources are only requested from the scheduler when a GPU is available.

Stains named in either option are segmented even if they are not in `--stains_for_seg`.

**Primary and comparison methods.**  A comma-separated list gives a stain several methods; the first is its **primary** method:

```bash
pixi run -e gpu spimquant /bids /output participant --seg_method Abeta=lantern,otsu+k3i2 --object_method Iba1=watershed,components
```

Every cross-stain result uses the primary methods: the aggregated objects, colocalization, object distances, the merged per-region table (`mergedsegstats`), featuremaps and group statistics.  Comparison methods get their own per-stain outputs (mask, field fraction, counts, objects, per-region `segstats.tsv`), so they can be compared with the primary on the same channel.

**File names.**  Per-stain files carry the methods: `desc-<seg method>` on masks and mask-derived maps, and also `obj-<object method>` on per-stain object outputs, e.g. `stain-Iba1_obj-watershed_desc-gmm+n3k1_regionprops.parquet`.  Cross-stain results carry neither, e.g. `seg-roi22_from-ABAv3_mergedsegstats.tsv`; the methods are recorded in the tables' `seg_method` / `object_method` columns.

---

## Intensity Correction

Bias-field correction is applied before segmentation to compensate for the spatially varying illumination typical of lightsheet microscopy.

### Gaussian (`correction_method: gaussian`)

A Gaussian blur is applied to the raw image at a coarse downsampled level to estimate the low-frequency illumination profile, which is then divided out.  This is fast and requires no extra memory, making it suitable for quick iteration or large datasets.

**Config key:** `correction_method: gaussian`

### N4 (`correction_method: n4`)

ANTs N4BiasFieldCorrection is applied.  N4 fits a smooth B-spline model of the bias field and is more accurate than Gaussian correction, especially for thicker sections or strong illumination gradients.

**Config key:** `correction_method: n4`

!!! tip
    Use `n4` when high quantitative accuracy is required.  Use `gaussian` for faster exploratory runs or when the illumination gradient is mild.

### None (`correction_method: none`) and log (`correction_method: log`)

No bias field: the raw intensities (`none`), or their `log1p` (`log`), set to zero outside the brain mask.  The image is read and written once, with no bias-field fit, upsampling or full-resolution intermediates, so this is much lighter than `n4`.  The brain mask is still applied because downstream steps treat zero as outside the brain.

These are meant for methods that respond to local contrast rather than absolute intensity, such as DoG blobs (`dog+...`) and ML models.  Thresholds in absolute intensity units (`th<value>`, a numeric `instance_h`, or its fallback) are then on the raw or log scale.  With `log`, the DoG pool threshold is applied as a ratio (`median + log(dog_pool_factor)`).

On marmoset pS129 aSyn crops, `dog+s3r4k6` masks from `none` agreed closely with those from N4-corrected intensities (median Dice 0.93; lowest, 0.75–0.81, where the bias field was far from typical).  `log` is not equivalent at the same `k`: in log space the DoG responds to relative contrast, which removed most detections in bright, high-background regions (median Dice 0.75), so it needs its own tuning.

**Config key:** `correction_method: none` (or `log`)

---

## Segmentation Methods

### Gaussian mixture tail (`--seg_method gmm+n3k1`)

The built-in default for every stain except amyloid-beta.  A histogram of
the corrected image is computed over the whole brain, between the 1st and
99.5th percentiles of the nonzero voxels (`--seg-hist-percentile-range`, bin
width `--seg-hist-bin-width`).  A Gaussian mixture with `n` components is
fitted to it, and the threshold is placed `k` standard deviations above the
mean of the brightest component:

    threshold = mean_n + k × sigma_n

With `gmm+n3k1`, three components (roughly background tissue, dimmer and
brighter signal) and one standard deviation above the brightest.  `k` may
use `p` as the decimal separator (`gmm+n2k2p5`: n = 2, k = 2.5).  The
histogram, the fitted components and the threshold are saved as
`seg/*_thresholds.png`; check it for each new stain or protocol.

**When to use:** Stains whose positive signal forms the bright tail of the
histogram (plaques, microglia, cells).  Because the threshold is set from
each brain's own histogram, it adapts to staining and imaging differences
between brains; this also means it marks the brightest part of the signal
in every brain, so a brain with no positive signal still gets a threshold.

### Threshold (`--seg_method th<value>`)

A fixed intensity threshold is applied to the (corrected) image.  Voxels above the threshold are classified as positive; all others are negative.

The threshold is part of the method name, e.g. `--seg_method Abeta=th500`.

**When to use:** Works well when the pathology signal is clearly brighter than background and the intensity scale is stable across subjects.  Simple to interpret and debug.

**Limitations:** Sensitive to residual intensity non-uniformities and to between-subject intensity variation.  May require manual threshold tuning per dataset.

### Multi-Otsu (`--seg_method otsu+k3i2`)

An unsupervised thresholding method that adapts to the intensity distribution of each image.

The method string encodes two parameters: `k` — the number of Otsu classes, and `i` — the threshold index to use for the binary classification.  For `otsu+k3i2`:

1. **Multi-Otsu thresholding** — Otsu's method is extended to find `k-1` thresholds that minimise within-class variance, splitting the histogram into `k` classes.  With `k=3` the image is divided into background, low-signal, and high-signal classes (2 thresholds).
2. **Binary classification** — the threshold at index `i` (1-based) is applied to produce the final binary mask.  With `i=2` this selects the second (higher) threshold, classifying only the brightest voxels as positive.

**Example:** `--seg_method Abeta=otsu+k3i2`

**When to use:** Preferred when the staining intensity varies across subjects or imaging sessions, because the threshold adapts automatically to each image.  Also more robust to residual illumination gradients.

**Limitations:** Can fail on images with unusual histograms (e.g. very sparse pathology that does not form a distinct peak) or when the background is very noisy.

### DoG blobs (`--seg_method dog+s3r4k6`)

Difference-of-Gaussians blob detection, for small punctate signal (e.g. pS129 alpha-synuclein inclusions) that is much dimmer than the brightest structures in the image.  Global histogram methods such as `gmm+n3k1` put their threshold in the bright tail, which picks up stain pooling on the brain surface and misses the puncta.  DoG responds to how much brighter a spot is than its surroundings, at a given size, rather than to absolute intensity.

The method string encodes three parameters, with `p` as the decimal separator (`dog+s2p5r4k6` → s=2.5):

- `s` — sigma of the inner Gaussian in **micrometres**, set to roughly the radius of the features of interest.  It is converted to voxels per axis, so anisotropic voxels are handled.
- `r` — ratio of the outer (background) to the inner sigma.
- `k` — threshold in robust standard deviations: `median + k × 1.4826 × MAD` of the DoG response, estimated from tissue voxels in a random subset of chunks.

The steps are:

1. **DoG response** `G(s) − G(r·s)`, computed chunkwise.  The bias-corrected image is zero outside the brain mask, so both blurs are mask-normalised (`G(I·M)/G(M)`); otherwise the brain edge would light up.
2. **Pool exclusion.**  Bright, large regions (e.g. stain pooling on the surface or in sulci) also give a DoG response along their rim.  On a pyramid level `dog_pool_level_offset` levels coarser than `segmentation_level`, connected components brighter than `dog_pool_factor` × the tissue median and larger than `dog_pool_min_volume_um3` are taken as pools.  Their mask is upsampled, refined at full resolution, dilated by `dog_pool_dilate_um`, and DoG-positive voxels inside it are dropped.  Bright puncta are kept: they are orders of magnitude smaller than the volume cutoff.

Besides the mask, the rule writes a `thresholds.png` QC histogram of the DoG response and a low-resolution `poolmask.nii.gz`.

**Example:**

```bash
pixi run spimquant /bids /output participant --seg_method aSyn=dog+s3r4k6
```

**Tuning:** `dog+s3r4k6` and the default `dog_pool_*` values were tuned on marmoset pS129 aSyn at 3.5 × 3.5 × 5 µm, where puncta are about 10–20 µm across at half maximum.  `s=3` also captures beaded neurite-like processes; `dog+s5r4k8` is more conservative and keeps only the most distinct puncta.  Lower `dog_pool_factor` if moderately bright surface signal still comes through.

**Limitations:** Large but genuine positive structures (bigger than a few times `r·s`) are suppressed by design, as are features within `dog_pool_dilate_um` of a pool.

#### Tuning report (`tune_dog`)

The `tune_dog` analysis level writes an HTML report (and a JSON of all numbers) per subject and stain, to help choose `s` and `k`:

```bash
pixi run spimquant /bids /output tune_dog --stains-for-seg aSyn --correction_method none
```

Output: `qc/..._stain-<stain>_level-<level>_desc-dog_tunereport.html`.  On a sample of `dog_tune_blocks` tissue-rich blocks (the first of the blocks dogthresh uses for its statistics, so k means the same as in a `dogthresh` run), for every `s` in `dog_tune_s_um` and `k` in `dog_tune_k` at `r = dog_tune_ratio`, it reports:

- **Contrast detection limits.**  Synthetic puncta (3D Gaussians of sd `dog_tune_spike_sd_um`) are added to background tissue at known contrast, i.e. peak height relative to the local (12 µm) background, and the contrast at which 50% and 90% are detected is found.  This translates k into "detects puncta that are X% brighter than their surroundings".
- **Noise FDR.**  Objects found in a structureless image with the measured, intensity-dependent noise, divided by objects found in the real image.  In the marmoset pS129 aSyn data this is negligible from s = 3 µm: the robust sd that sets the k units comes from real tissue texture, not camera noise, so k cannot be derived from noise and acts as a contrast criterion.
- **Object density and masked volume** per (s, k), and **montages** of the masks on three blocks.
- **Scale census**: the sd of the strongest blobs, from scale-space maxima of the Laplacian of Gaussian.
- **Suggested k** for each s: the largest k that detects `dog_tune_target_recall` of puncta of sd `dog_tune_target_spike_sd_um` at `dog_tune_target_contrast`, provided the noise FDR is at most `dog_tune_max_noise_fdr`.

k units depend on the image, so the same k corresponds to a different contrast in another subject: tune on representative subjects, then fix `s` and `k` for the study.

### LANTERN plaques (`--seg_method lantern`)

A 5-fold deep-learning ensemble for amyloid-beta plaques, downloaded from Hugging Face (`apooladi/lantern-<name>`, chosen with `--lantern_config`, default `abeta`).  Unlike the methods above it:

- reads **raw** intensities, not the bias-field-corrected image;
- runs on the grid nearest `plaque_iso_res` (~4 µm isotropic, the scale it was trained at); the mask at `segmentation_level` is that prediction upsampled;
- is the **built-in default for amyloid-beta** (`abeta`, `Abeta`, `BetaAmyloid`) when a GPU is available (see [GPU methods](#choosing-methods-per-stain)), and `gmm+n3k1` otherwise; it can be given for another stain (`--seg_method STAIN=lantern`), with a warning, as the ensembles are trained on amyloid-beta;
- requires a GPU.

Inference slides 128³ tiles over the volume at a stride of 64 (`plaque_tile`, `plaque_stride`), so each voxel is seen by up to 8 overlapping tiles.  Each of the 5 folds votes plaque / not plaque in every tile, and `--merge_mode` (config key `plaque_merge_mode`) decides how the tiles' vote counts are combined:

- `gaussian` (default) — a weighted mean in which each tile counts most near its centre and least near its edges.
- `average` — the plain mean over the tiles.  A tile that saw the voxel at its own edge, with little surrounding context (e.g. at the brain surface), is outvoted by the others.
- `max` — the highest count, as in the published LANTERN inference.  It recovers a plaque clipped at one tile's edge, but a single tile's confident mistake wins, which shows up as tiling artifacts.

The workflow saves the fold-vote fraction (`probseg`) and thresholds it downstream, so the threshold can be changed without re-running inference.  A voxel is plaque when at least `plaque_vote_threshold` of `plaque_n_folds` folds vote for it (default 3 of 5).  With `average`/`gaussian` the votes are fractional, and the cut is the midpoint below the threshold: a mean of at least 2.5 votes for the default.

**Which ensemble.** The default `abeta` is trained on every hand-reviewed amyloid-beta patch LANTERN has — 178 patches from 68 mice, pooled across the lecanemab, vaccine, ApoE, fibrinogen and MAPT/APOE cohorts — so it is the general-purpose choice.  The cohort-specific siblings (`ki3-abeta@v2` for lecanemab, `mapt_a-abeta` / `mapt_b-abeta` / `mapt_c-abeta`) remain available and run unchanged.  `abeta` is binary, so `--label_filter` does not apply to it; the MAPT ensembles are 3-class.  Its Hugging Face repo carries no tag, so the default tracks `main` — pass `abeta@<commit>` to pin a run against a later upload.

**Bottleneck conditioner.** Per-tile clip-and-z-score normalisation deliberately removes each tile's absolute brightness, which also hides information a plaque segmenter can use.  `abeta` therefore takes two extra inputs per tile — the mean and standard deviation of its **raw** intensities, as `log1p` and standardised with per-fold constants stored in the checkpoints — projects them to 32 features and mixes them into the network's bottleneck.  Nothing needs configuring: the script reads whether an ensemble wants them from the checkpoints themselves, measures them on each tile before normalisation, and errors out rather than guessing if a checkpoint and its metadata disagree.  Ensembles without a conditioner are unaffected.

Two optional filters run on the inference grid before upsampling:

- `--min_size` — drop plaque components smaller than this many voxels (default 4).
- `--label_filter` — 3-class ensembles only.  These also predict an "annotated false positive" class (bright non-plaque structure); plaques touching a false-positive component of at least `label_filter_size` voxels are dropped.  A voxel counts as false positive when at least `plaque_fp_min_votes` folds say so (default 1, "any fold").  This channel is merged with the same `--merge_mode`, so under `average`/`gaussian` a single tile's false-positive call is diluted and the filter removes fewer plaques than under `max`.

**Example:**

```bash
# LANTERN is the Abeta default; add gmm+n3k1 as a comparison on the same channel
pixi run -e gpu spimquant /bids /output participant --seg_method Abeta=lantern,gmm+n3k1
```

**When to use:** Amyloid-beta plaque segmentation where intensity-based thresholds struggle, e.g. with variable staining or bright non-plaque structure.

**Limitations:** Amyloid-beta only, needs a GPU, and results are only as good as the match between your data and the ensemble's training data.  `plaque_vote_threshold` was calibrated for `max` merging; the averaging modes (`gaussian`, the default, and `average`) take the midpoint cut described above rather than a separately recalibrated threshold.  Keep `segmentation_level` at or finer than `plaque_level`.

---

### Nuclei: acenuc + daepeaks (`--seg_method acenuc`, `--object_method daepeaks`)

Two deep-learning steps for nucleus stains, split like every other method into a mask and its objects:

- **`acenuc` (mask method)**: the foreground probability of ACE ([Attarpour et al., *Nature Methods* 2025](https://doi.org/10.1038/s41592-024-02583-1); the UNet + UNETR ensemble distributed with [MIRACL](https://miracl.readthedocs.io)), **fine-tuned per stain**. The weights per stain are in `models.acenuc.stains` (NeuN so far; `role: mask`). A stain without an entry uses the `models.acenuc.default` entry (NeuN), so e.g. `--seg_method Iba1=acenuc` runs the NeuN model; start-up prints which model each stain uses. Set `default: null` to allow only the listed stains. The probability is saved (`desc-acenuc_probseg`, uint8 0–100), and the mask is p ≥ 0.5 (`acenuc_mask_threshold`).
- **`daepeaks` (object method)**: a small centre-only network (MONAI UNet trained only on synthetic probability maps, never on real images; `models.daepeaks`, `role: objects`; other stains use its `default`, NeuN) turns the saved probability into a centre heatmap. Its peaks are the nuclei, so touching nuclei are counted separately. It finds nucleus centres; unlike `components` and `watershed`, it does not find each nucleus's voxels, so per-nucleus size is an estimate (see `nvoxels` below) and there are no shape or intensity columns. Use it for counts and density. It is **only valid with `acenuc`**, and it is `acenuc`'s default object method. Because it reads the saved probability map, it can be re-run with a new model or threshold without re-running ACE.

```bash
# NeuN nuclei: mask + one row per nucleus (counts, density, per-region tables)
pixi run -e gpu spimquant /bids /output participant --seg_method NeuN=acenuc
# the mask and field fraction only, no centre DAE
pixi run -e gpu spimquant /bids /output participant --seg_method NeuN=acenuc --object_method NeuN=none
```

**How it runs.** Both steps go through the shared tiled-inference engine:

- **Grid.** The models run on their own grid, `acenuc_voxel_um` (1.95 × 1.95 × 2.75 µm for the 4× lightsheet data). It is read from the coarsest pyramid level at or below `acenuc_level` that reaches that grid by integer block averaging. An Imaris pyramid, which halves z too, is read at level 0 and averaged 2 × 2 in x–y. An OME-Zarr that halves only x–y is read at level 1 as is. The mean is cast back to the input type, as the training data were made. `acenuc_reader: zarrnii` (default) runs zarrnii's `downsample` on each block's crop; `binned` is a dask coarsen. Their voxels are identical. Cropping before averaging reads 44 % less than averaging the whole level first (`load_near_isotropic`); see [Reading a downsampled grid block by block](deep_learning_models.md#reading-a-downsampled-grid-block-by-block).
- **Input.** Raw intensities. Each 512³ block is scaled by the 0.05 / 99.95 percentiles of its own core (`prepare_block`), as ACE was trained, not per tile.
- **ACE windows.** UNet on 128³ tiles with no overlap (ACE's ensemble convention). UNETR runs on 96³ windows inside each tile. The two models' logits are averaged.
- **Centre DAE.** 96³ tiles with 50% overlap and gaussian blending. Peaks are local maxima within 3 µm above 0.4, the checkpoint's readout (`daepeaks_threshold`, `daepeaks_radius_um`). A flat top counts once, and only peaks in a block's core count.
- **Precision.** float32, with cuDNN TF32 on and matmul TF32 off, set explicitly. These are the settings of MIRACL's ACE container, so results stay comparable with the original ACE.
- **Extra columns.** Each nucleus has `daepeaks_heat` (heatmap at the peak) and `daepeaks_p_ace` (ACE probability there), besides the [columns of every object table](#object-tables). `nvoxels` is the p > 0.5 object holding the peak divided by the peaks in it, counted on the models' grid; it is an estimate, cut at the block halo. `volume` is `nvoxels` × that grid's voxel volume (mm³), as for the other object methods; use it, not `nvoxels`, to compare sizes across methods.

**Where it runs.** Both steps run only inside NeuN's inference mask: by default the brain without the hippocampal region (`mid:CA`, `mid:DG`, `mid:FC`, `mid:IG`) and the cerebellum (`coarse:CB`), whose dense granule and pyramidal layers cannot be resolved into nuclei at this resolution. The entorhinal cortex and subiculum are kept: they are part of the coarse atlas's hippocampal formation but separate in `mid`. Nuclei outside the mask are dropped. To change it, see [Restricting deep-learning models to atlas regions](#restricting-deep-learning-models-to-atlas-regions).

**Speed.** On a whole 4× mouse brain (M11, NeuN), ACE took about 28 s per 512³ block on an L40S, about 5–6 h. Only about two thirds of the voxels in blocks that touch the brain are brain, so tile skipping and the default exclusions save part of that. Set `acenuc_n_gpus` / `daepeaks_n_gpus` for several GPUs.

!!! note "Optimisation under test"
    The defaults are deliberately conservative: one GPU, float32 (cuDNN TF32 on, matmul TF32 off, as the original ACE), 6 blocks in flight. Being tested: 2 GPUs per job (`acenuc_n_gpus`, `daepeaks_n_gpus`, with more blocks in flight, to see whether reading level 0 over NFS keeps up), bf16 autocast and matmul TF32 (faster, but must match the float32 counts), and larger tile batches. The defaults will change only once a setting is shown to give the same nuclei faster.

**Models, citation and licence.**
- **Citation.** `acenuc` is built on ACE; please cite: Attarpour A, Osmann J, Rinaldi A, et al. A deep learning pipeline for three-dimensional brain-wide mapping of local neuronal ensembles in teravoxel light-sheet microscopy. *Nature Methods* 22, 600–611 (2025). [doi:10.1038/s41592-024-02583-1](https://doi.org/10.1038/s41592-024-02583-1)
- **ACE weights.** Fine-tuned from MIRACL's ACE weights, which are under GPL-3.0. The architectures are vendored as plain PyTorch (`ace_arch.py`, Apache-2.0 from MONAI 0.9), so the weights load with no MIRACL install. For now `models.acenuc` holds paths on the Khan lab cluster, so `acenuc` runs only there until the weights are published.
- **Licence of the fine-tuned weights (our reading of GPL-3.0, not legal advice).** Fine-tuning modifies the original weights, so the fine-tuned weights are a modified version of a GPL-3.0 work:
    - **Distributing them is allowed** under GPL-3.0 itself (sections 2 and 5), and the plan is to publish them on Hugging Face, as LANTERN's are.
    - **That release must:**
        - be licensed GPL-3.0, with the licence text;
        - state prominently that the weights are modified (fine-tuned) from MIRACL's ACE weights, with the date (section 5a);
        - keep the original copyright and attribution, and cite the ACE paper;
        - make the corresponding source available: the architecture (`ace_arch.py`) and the fine-tuning code and configuration (section 1, "the preferred form of the work for making modifications").
    - **Before publishing:** check that the ACE weights carry no terms beyond MIRACL's GPL-3.0 code licence, and let the ACE authors know.
    - **Outputs are not covered:** the GPL does not cover what running the models produces (probability maps, masks, counts; section 2).
    - **SPIMquant stays MIT** because the weights are a separate download (`storage()`, as for LANTERN), not bundled in the repository or package. They must not be added to it.
- **Centre DAE.** Trained in spim-adapt and exported for SPIMquant; entirely ours, MIT, so it can be published without these conditions.
- **Adding a stain.** Add one entry to `models.acenuc.stains` and one to `models.daepeaks.stains`, then validate the result. Until then the stain runs with the default (NeuN) models, which are not validated on it.

**Validation and limitations.**
- **Validated for NeuN in cortex only.** On M11, the counts of 279 cortex blocks match the development pipeline (×0.999, recall and precision > 0.99). Finer structures are not resolvable at 1.95 × 1.95 × 2.75 µm, hence the default exclusions.
- **Counts are low.** Cortical counts are about half the published neuronal densities, and there are no hand counts yet.
- **GPU required.** Without a GPU, a default `acenuc` falls back to `gmm+n3k1` and `daepeaks` to `components` (`gpu_seg_method_fallbacks`, `gpu_object_method_fallbacks`). Asking for them on the command line without a GPU is an error.

---

### c-Fos+ cells: delivr (`--seg_method delivr`)

`delivr` runs the c-Fos cell network of DELiVR ([Kaltenecker et al., *Nature Methods* 2024](https://doi.org/10.1038/s41592-024-02245-2); code and weights at [erturklab/delivr_cfos](https://github.com/erturklab/delivr_cfos), MIT). It is a 3D MONAI BasicUNet trained on c-Fos immunolabelled, cleared whole mouse brains imaged at about 1.62 × 1.62 × 6 µm.

- **Mask method.** The sigmoid probability is saved (`desc-delivr_probseg`, uint8 0–100, at `delivr_level`), and the mask is p ≥ 0.5 (`delivr_mask_threshold`, DELiVR's own cut) at `segmentation_level`. Cells are counted from the mask by the generic object methods: `components` (default) or `watershed` for touching cells.
- **Grid.** The network runs on pyramid level `delivr_level` as is: level 0 of the 4× lightsheet data (1.625 × 1.625 × 4 µm) is close to its training data. A warning is printed when the in-plane voxel size is more than 25 % off.
- **Intensities.** Raw, as in DELiVR. The network instance-normalises every layer, so the intensity gain does not matter: halving or doubling the intensities gave identical masks on c-Fos crops of a 4× brain.
- **Tiling.** 64³ tiles at stride 32, merged with gaussian weights (DELiVR: 64 × 64 × 32 windows at 50 % overlap, gaussian-weighted). It runs only inside the stain's inference mask, like the other models.

```bash
pixi run -e gpu spimquant /bids /output participant --seg_method cFos=delivr
pixi run -e gpu spimquant /bids /output participant --seg_method cFos=delivr --object_method cFos=watershed
```

**Validation and limitations.**
- **Checked on one brain, not validated.** On cortex, hippocampus and thalamus crops of a 4× c-Fos brain (level 0) the mask picks out the bright c-Fos+ nuclei with few false positives; dimmer nuclei are often missed. The whole brain gave about 1.0 M cells (isocortex about 3,300 per mm³, left and right within 3 %), 14 % of them outside the atlas labels. No hand-count comparison yet.
- **Specific to c-Fos.** The network marks bright, cell-sized blobs; on other stains it runs but its output is not a c-Fos count.
- **GPU required.** Without a GPU, a default `delivr` falls back to `gmm+n3k1` (`gpu_seg_method_fallbacks`). Asking for it on the command line without a GPU is an error.
- **Citation.** Please cite: Kaltenecker D, Al-Maskari R, Negwer M, et al. Virtual reality-empowered deep-learning analysis of brain cells. *Nature Methods* (2024). [doi:10.1038/s41592-024-02245-2](https://doi.org/10.1038/s41592-024-02245-2)

---

### Axons: trailmap (`--seg_method trailmap`)

`trailmap` runs the axon network of TRAILMAP ([Friedmann et al., *PNAS* 2020](https://doi.org/10.1073/pnas.1918465117); code at [albert597/TRAILMAP](https://github.com/albert597/TRAILMAP), weights at [dfriedma/trailmap](https://huggingface.co/dfriedma/trailmap), MIT), a 3D U-Net trained on fluorescently labelled axons in cleared whole mouse brains imaged at 4.06 × 4.06 × 3 µm. The authors' 2021 weights are converted from Keras to PyTorch on first use; TensorFlow is not needed.

- **Mask method, no objects.** The probability is saved (`desc-trailmap_probseg`, uint8 0–100), and the mask is p ≥ `trailmap_mask_threshold` (0.5) at `segmentation_level`. Axons are not countable objects, so its default object method is `none` and the readout is **field fraction** (axon density per region). Field fraction comes from the whole mask: `regionprop_filters` apply only to object tables.
- **Grid.** It runs on the grid nearest to its training data (`trailmap_voxel_um`, 4.06 × 4.06 × 3 µm) that integer block averaging of the scan reaches within 35 % per axis (`trailmap_voxel_tol`): 3.25 × 3.25 × 2.75 µm for a 1.625 × 1.625 × 2.75 µm scan. A scan that cannot reach it stops with an error. Full resolution is too fine for it: on NFH and MOG crops of 4× scans, level 0 gave 23–59 % of the field fraction of the averaged grid.
- **Intensities.** Raw, divided by 65535, as in TRAILMAP. The network uses batch normalisation, so unlike `delivr` its output **depends on the intensity gain** (laser power, exposure, staining strength). Compare brains only when they were stained and imaged alike.
- **Tiling.** 64³ tiles at stride 36, of which the network predicts the central 36³. Up to the outermost 14 voxels of the image volume (about 45 µm in x and y, 40 µm in z) are not predicted and stay 0; this matters only where tissue touches the edge of the image.

```bash
pixi run -e gpu spimquant /bids /output participant --stains_for_seg TH --seg_method TH=trailmap
```

**Limitations.**
- **Works on some axon stains only.** Checked by eye on crops of three 4× brains and a fourth with cholinergic stains, not against manual tracing. On neurofilament (NFH) and myelin (MOG) it follows thin, separate fibres, but in thick bundles it marks only parts, and on low-contrast MOG in the thalamus it found nothing. On VAChT and ChAT it finds almost nothing (under 0.1 % of voxels), also with the intensities scaled up 4×. On PGP9.5 it marks a few short segments. Look at a crop before using it on a new stain.
- **Square holes in dense tissue.** Where fibres are dense or bright, whole 36-voxel tiles can come out empty; the original model does the same on the same tiles. Shifting the tiles by half a stride changed the masks to a Dice of 0.70–0.82, so read field fraction as an average over regions, not voxel by voxel.
- **Compared with `--fibres`.** On one NFH-stained whole brain at 4×, regional field fraction and the multiscale Frangi fibre density agreed only moderately (Spearman 0.67 over 102 regions). `trailmap` marked far more tissue (22 % against 5 %): it picks up thin fibres that the global Frangi threshold drops, reaches about 30 % almost everywhere in cortex, and misses visible fibres deep in the hindbrain. That was with `--fibre_threshold 0.05`, which explains most of the difference: at 0.01 the correlation was 0.81, with 12 % marked by Frangi. `trailmap` gives no orientation. The two are not interchangeable, and neither was validated against expert tracing.
- **Gain.** On NFH and MOG crops, halving the intensities lowered the mask's field fraction by 22–50 %, and doubling them raised it by 12–41 %.
- **GPU required.** Without a GPU, a default `trailmap` falls back to `gmm+n3k1` (`gpu_seg_method_fallbacks`). Asking for it on the command line without a GPU is an error.
- **Citation.** Please cite: Friedmann D, Pun A, Adams EL, et al. Mapping mesoscale axonal projections in the mouse brain using a 3D convolutional network. *PNAS* 117(20):11068–11075 (2020). [doi:10.1073/pnas.1918465117](https://doi.org/10.1073/pnas.1918465117)

---

### Nuclei: cellseg3d (`--seg_method cellseg3d+<variant>`)

`cellseg3d+<variant>` runs one of the pretrained models of CellSeg3D ([Achard et al., *eLife* 2025](https://doi.org/10.7554/eLife.99848); [AdaptiveMotorControlLab/CellSeg3D](https://github.com/AdaptiveMotorControlLab/CellSeg3D), code and [weights](https://huggingface.co/C-Achard/cellseg3d) MIT), trained on mesoSPIM whole-brain images of mouse cortex.

| `--seg_method` | Network | Training | F1 in the paper | Tiles/s (L40S) |
|---|---|---|---|---|
| `cellseg3d+segresnet` (suggested) | SegResNet | hand-labelled neurons | 0.74 | 422 |
| `cellseg3d+swinunetr` | SwinUNETR | hand-labelled neurons | 0.83 | 55 |
| `cellseg3d+wnet3d` | WNet3D encoder | self-supervised | 0.71 | 77 |

The F1 values are on the paper's own data, with 80 % of it for training. On our crops the order is different (see below).

- **Mask method.** The probability is saved (`desc-cellseg3d+<variant>_probseg`, uint8 0–100), and the mask is p ≥ 0.5 (`cellseg3d_mask_threshold`, per variant). Nuclei are counted from the mask by `components` (default) or `watershed`.
- **Probability.** It is the activation the models were trained with: a sigmoid, or for WNet3D the softmax of its foreground channel. CellSeg3D's napari plugin instead stretches each window's output to [0, 1] and thresholds that. On a window without cells this gives false positives (99 % of an empty crop with SwinUNETR), and overlapping windows end up on different scales. The plugin's thresholds (0.3, 0.4, 0.6) therefore do not apply here.
- **Grid.** `cellseg3d_voxel_um`, 1.95 × 1.95 × 2.75 µm, reached by integer block averaging as for `acenuc`. If the pyramid cannot reach it, the closest grid is used and a warning is printed (1.625 × 1.625 × 4 µm data are read at level 0 as is). This is not the training voxel size, 10.52 × 10.52 × 5 µm ([IDR idr0066](https://github.com/IDR/idr0066-voigt-mesospim)): the labelled neurons were about 10 × 5 × 5 voxels there, and nuclei are that size at about 2 µm. On coarser grids the models found far fewer nuclei.
- **Intensities.** Each 64³ tile is clipped to its 1st–99th percentile (WNet3D: rescaled to 0–100), as in CellSeg3D. For `segresnet` the image is first normalised to its local mean and standard deviation (`cellseg3d_local_contrast`, per variant; `cellseg3d_local_contrast_um`, 25 µm), which CellSeg3D does not do: on raw intensities the model misses most nuclei where contrast is low. It is off for `swinunetr`, which then finds nuclei in noise, and for `wnet3d`.
- **Tiling.** 64³ tiles at stride 48 (25 % overlap), merged with gaussian weights, only inside the stain's inference mask.

```bash
pixi run -e gpu spimquant /bids /output participant --seg_method YoPro=cellseg3d+segresnet
# compare the variants in one run
pixi run -e gpu spimquant /bids /output participant --seg_method YoPro=cellseg3d+segresnet,cellseg3d+swinunetr
```

**Validation and limitations.**

- **Checked on crops, not validated.** Three isocortex crops of one 4× brain; there are no hand counts. The references are `acenuc` + `daepeaks` centres (NeuN) and difference-of-gaussians peaks of the raw image (YoPro). `segresnet` was run without local contrast normalisation here; with it, it found as many of the reference nuclei on a separate cortex/striatum crop.

| | NeuN: reference nuclei in the mask | NeuN objects/mm³ (reference 52,700) | YoPro: reference nuclei in the mask | YoPro objects/mm³ (reference 68,600) |
|---|---|---|---|---|
| `segresnet` | 89 % | 20,100 | 97 % | 79,900 |
| `swinunetr` | 64 % | 22,300 | 82 % | 73,400 |
| `wnet3d` | 97 % | 16,000 | 100 % | 63,400 |

- **Touching nuclei merge.** In NeuN one object holds two to four reference nuclei, and `watershed` splits few of them, so NeuN counts are far too low. Use `acenuc` with `daepeaks` to count NeuN.
- **Deep, blurred tissue is undercounted.** Local contrast normalisation helps but does not recover nuclei the image does not resolve. Do not read low counts there, or left–right differences, as biology without checking the image. Whole-brain densities (objects/mm³, both hemispheres) of one 4× brain with `segresnet`:

    | | YoPro, raw input | YoPro, local contrast | NeuN, raw input | NeuN, local contrast |
    |---|---|---|---|---|
    | Isocortex | 52,100 | 55,600 | 14,100 | 16,100 |
    | Striatum | 53,100 | 62,300 | 14,900 | 20,100 |
    | Thalamus | 15,700 | 33,500 | 5,300 | 11,300 |
    | Hypothalamus | 8,400 | 31,700 | 6,400 | 12,400 |
    | Midbrain | 17,000 | 32,200 | 7,100 | 11,300 |
    | Pons | 3,800 | 15,200 | 3,000 | 5,800 |
    | Medulla | 20,700 | 35,900 | 5,600 | 8,000 |

- **Dense layers merge.** In the granule layer of the cerebellum no variant separates nuclei; counts there are far too low.
- **Run time.** `segresnet` took 3.5 h per stain on a whole 4× brain (about 1 TB per stain at full resolution, one L40S); the network itself is a small part of that. `swinunetr` and `wnet3d` have not been run on a whole brain; their runtime requests are estimates.
- **Other low-contrast results.** On raw intensities `swinunetr` also finds almost no nuclei in low-contrast tissue; `wnet3d` finds more of them but merges neighbours more.
- **GPU required.** Without a GPU, a default `cellseg3d` method falls back to `gmm+n3k1` (`gpu_seg_method_fallbacks`). Asking for it on the command line without a GPU is an error.
- **Citation.** Please cite: Achard C, Kousi T, Vidal M, et al. CellSeg3D, Self-supervised 3D cell segmentation for fluorescence microscopy. *eLife* (2025). [doi:10.7554/eLife.99848](https://doi.org/10.7554/eLife.99848)

---

### Vessels: vesselFM

The vessel stain (CD31, lectin) is segmented with vesselFM ([Wittmann et al., CVPR 2025](https://openaccess.thecvf.com/content/CVPR2025/html/Wittmann_vesselFM_A_Foundation_Model_for_Universal_3D_Blood_Vessel_Segmentation_CVPR_2025_paper.html)), unless `--no_vessels` is given. The weights come from `models.vesselfm.url` in the config, a URL or a local path, and are for non-commercial research use only (see `THIRD_PARTY_LICENSES.md`).

**The default checkpoint changed.** SPIMquant up to v0.14.0 used `vesselFM_base.pt`, which its authors have since removed from Hugging Face. The default is now their `vesselFM_all.pt`, pinned to a commit. The two do not give identical masks, so **do not mix them within a study**. On 20 cortical and subcortical crops of four 4× CD31 brains (level 0, threshold 0.5):

- where vessels are clearly visible (two brains) the same vessels are found (centreline Dice 0.89–0.96, Dice 0.83–0.93), and the vessel fraction is about 5 % higher (1–17 % by crop);
- in the two brains with dim or blurred deep tissue the masks differ more (vessel fraction 11 % and 17 % higher on average). In the worst crop, where hardly any vessel can be made out by eye, Dice is 0.27; neither mask is reliable there.

To continue a study started with the old checkpoint, use a copy of it, such as `resources/models/vesselfm.pt` in the output folder of an earlier run (sha256 `6da4fbd06dd9c3b597e5d50cc628deb3026919ff126d01afbd13ac8fe22ee10c`). Copy it somewhere outside the output folder and give its path in a `--configfile`:

```yaml
models:
  vesselfm:
    url: /path/to/vesselfm.pt
```

The weights are copied to `resources/models/` under their own file name, so a run in an existing output folder does not pick up the previous checkpoint by accident. If new vessel masks are needed there, the existing ones are recomputed with the new checkpoint too. `--reuse_outputs vessels` recomputes the vessels when `models.vesselfm.url` differs from that of the run being reused.

---

### Restricting deep-learning models to atlas regions

Every model run through the tiled-inference engine (`lantern`, `acenuc` / `daepeaks`, `delivr`, `cellseg3d`, `trailmap`, and vesselFM for the vessel stain) runs inside its stain's **inference mask**:

```
brain mask  AND  (--inference_regions, grown by inference_region_margin_um; else the whole brain)  AND NOT  --inference_exclude_regions
```

- **Per stain.** Both options take `STAIN=REGION[,REGION...]`, or a bare `REGION[,...]` for every stain not named, as `--seg_method` does. A stain with no regions uses the plain brain mask, as before, and its models do not wait for registration. Methods that do not run a model (gmm, otsu, th, dog) ignore the regions; start-up prints a note.
- **Blocks and tiles.** Blocks and tiles with no voxel of the mask are skipped, the models write 0 outside it, and objects outside it are dropped.
- **Naming regions.** A region is `[SEG:]NAME`: a name, abbreviation or label index of the atlas segmentation `SEG`, default `inference_regions_seg` (`coarse`). Without a hemisphere prefix a name means both hemispheres; `L_` / `R_` selects one.
- **Defaults.** `inference_default_exclude_regions` in the config, per stain. Only NeuN has defaults (the hippocampal region and the cerebellum; see the acenuc section above); every other stain runs on the whole brain.
- **Overrides.**
  - A stain named in `--inference_exclude_regions` gets that list instead of its defaults; other stains keep theirs.
  - Naming a default-excluded region in `--inference_regions` includes it.
  - An exclusion given on the command line always wins.
  - `STAIN=none` clears that stain's list.
- **Margins.** Included regions are grown by 100 µm (`inference_region_margin_um`) so registration error does not clip objects at their edge. Excluded regions use the exact atlas boundary. Each object is still assigned to its region by the registered atlas, so per-region counts stay correct at boundaries.
- **Reporting.** That stain's region tables get a `coverage` column: the fraction of each region inside the mask (`STAIN+coverage` in `mergedsegstats.tsv`). Values are as measured, so a region outside the mask reads 0 there, with coverage 0. The group statistics leave that stain's metrics out of regions with less than `--aux_min_coverage` (0.5) coverage, the same threshold as for the field of view of additional scans. The mask and a JSON file of the resolved labels are in `micr/` (`stain-<STAIN>_desc-inferenceroi_mask`).

```bash
# NeuN nuclei in the isocortex only
... --seg_method NeuN=acenuc --inference_regions NeuN=Isocortex
# NeuN on the whole brain, nothing excluded
... --seg_method NeuN=acenuc --inference_exclude_regions NeuN=none
# NeuN in both hemispheres' isocortex and hippocampus, but not the left isocortex
... --seg_method NeuN=acenuc --inference_regions NeuN=Isocortex,mid:CA,mid:DG --inference_exclude_regions NeuN=L_Isocortex
# plaques everywhere except the cerebellum; NeuN keeps its defaults
... --inference_exclude_regions Abeta=coarse:CB
```

## Post-Segmentation Cleaning

After the initial binary mask is produced, a cleaning step removes two classes of artefact:

1. **Edge objects** — connected components that touch the border of the field of view are removed, as these are typically cut-off tissue or slide artefacts rather than true pathology.
2. **Small objects** — objects smaller than `object_min_volume_um3` (50 µm³) are left out of the object tables, eliminating noise specks of a few voxels.

!!! note "Scale convention"
    The output mask is stored on a **0–100 scale** (not 0–1).  This is deliberate: when the mask is spatially downsampled to compute field fraction, the resulting values are directly interpretable as a percentage (0–100 %).

---

## Objects (`--object_method`)

Counts, density, the per-object tables, colocalization and object distances need the mask split into objects.  Field fraction comes from the mask itself and does not depend on this choice.  The object method is chosen per stain, with the same syntax as `--seg_method`.

- `components` (built-in default) — connected components.  Simple, but touching objects merge: in dense tissue a single "object" can be a network of hundreds of puncta, so counts are too low and sizes too large.  Compact plaques with several dense cores are kept whole.
- `watershed` — a seeded watershed assigns every mask voxel to a seed, so touching cells or puncta are counted separately:
    1. The corrected image is smoothed with a Gaussian of `instance_sigma_um` (3 µm).
    2. Seeds are local maxima of the smoothed image inside the mask, at least `instance_min_dist_um` (4 µm) apart, that rise at least **h** above the dip separating them from a brighter neighbour.  Every connected component gets at least one seed.
    3. The watershed floods the negated smoothed image within the mask.

  Objects have the [columns of every object table](#object-tables) plus `watershed_seed_x/y/z`, `watershed_mean_intensity`, `watershed_max_intensity`, `watershed_peak_intensity` and `watershed_elongation` (1 for a sphere; neurite-like segments are elongated).  Objects smaller than `object_min_volume_um3` are dropped, as for `components`.  The table's JSON sidecar records the parameters used, including h.  It reserves about twice the memory of `components`.
- `daepeaks` — nuclei as the peaks of a centre DAE run on the probability map of `--seg_method acenuc` (only with it, and its default there; see [Nuclei](#nuclei-acenuc-daepeaks-seg_method-acenuc-object_method-daepeaks)). One row per nucleus, with `daepeaks_heat` and `daepeaks_p_ace` columns. It detects centres, not each nucleus's voxels, so `volume` is an estimate: use it for counts and density. Needs a GPU.
- `none` — no objects: the stain gets field fraction and volume only. The default of `--seg_method trailmap`.

### Object tables

Each object method writes `tabular/*_stain-<stain>_obj-<object method>_desc-<seg method>_regionprops.parquet` (kept for every method, primary or comparison) with the same core columns:

| Column | Units | |
|---|---|---|
| `pos_x`, `pos_y`, `pos_z` | mm | centroid in subject physical space |
| `nvoxels` | voxels | size on the grid the method ran on: `segmentation_level`, or the models' grid for `daepeaks`, so it does not compare across methods |
| `volume` | mm³ | `nvoxels` × that grid's voxel volume; use it to compare sizes |
| `stain`, `seg_method`, `object_method` | | where the objects come from |

A method's own columns follow, prefixed with its name (`watershed_...`, `daepeaks_...`), so a column name never means different things for different methods once the stains are pooled.  The `..._regionprops.json` sidecar describes every column and records the method's parameters (`Parameters`), the grid it ran on (`GridVoxelSizeUmXYZ`) and the object count.

The old `cc` / `inst` names and the `+inst` suffix on `--seg_method` are rejected with a message naming the replacement.

**h**, the seed prominence, controls the trade-off: lower values split touching puncta more readily but also split single puncta on noise.  With `instance_h: auto` (default) it is `instance_h_noise_k` (3) × the noise sd, estimated as the 25th percentile, across tissue-rich chunks, of the robust sd of the high-pass residual outside the mask.  A number sets h directly in corrected-intensity units; `instance_h_fallback` (7) is used when the noise cannot be estimated.

Give both to compare them on the same masks (the first is primary):

```bash
pixi run spimquant /bids /output participant --seg_method aSyn=dog+s3r4k6 --object_method aSyn=watershed,components
```

Mask-only QC (segslices, ROI montages, z-profiles, patches) is made once per seg method; object-based QC once per seg method and object method.  The [segmentation QC report](segmentation_qc.md) shows every seg method and object method of a stain on one page, with the objects drawn on full-resolution crops.

**Validation** (marmoset pS129 aSyn, `dog+s3r4k6`): on synthetic puncta, instances found every isolated punctum with no false seeds, and split pairs of equally bright puncta from about 4σ apart, where connected components never split them.  On real dense cortex they gave 1.4–2.3× the connected-component count, and the largest instance was ~1×10⁵ µm³ against up to 6×10⁷ µm³ for connected components.  In sparse regions 6–11% of single puncta still get two seeds, and in tight clusters some puncta remain merged, so dense-region counts are still a lower bound.  Results are independent of the chunk size.

**Cost:** roughly the same as the DoG segmentation itself.  It reads the corrected image, so on an existing run whose corrected image has been removed, adding `watershed` recomputes the bias-field correction (and, as a consequence, the mask).

---

## Distances between objects

Every object of every stain with objects is written to one table, `tabular/*_space-<template>_regionprops.parquet`, from each stain's primary methods, with distance columns (all in mm, computed from subject-space centroids):

- `<stain>_dist` — for every stain with objects: distance to the nearest object of that stain (for objects of the same stain, the nearest *other* one).
- `<stain>_edgedist` — that distance minus the nearest object's equivalent-sphere radius (from its volume), clipped at 0: an approximate distance to its surface, so a cell touching a large plaque reads ~0 rather than the plaque's radius.
- `<stain>_sdt` — the signed distance transform of the vessel mask (when vessels are run) at the centroid: negative inside a vessel, positive outside.  Other stains' masks can be added with the `sdt_stains` config key; their SDT is costly at `segmentation_level` and saturates a few tens of voxels from the mask, so `<stain>_dist` is the better measure for sparse objects.

Their per-region means appear in the merged table as `<stain>+<other stain>_dist` etc.

---

## Per-Stain Configuration

The smallest object kept is `object_min_volume_um3` (50 µm³, a sphere of about 4.6 µm), the same for every stain, for `components` and for `watershed`. It is a volume, so it means the same size whatever the voxel size. It is deliberately low: it only drops specks of a few voxels. To keep larger objects only, filter the object tables on their `volume` column (mm³), or raise it in the config.

!!! note "Changed from earlier versions"
    `components` used to drop objects under 200 voxels (`regionprop_filters`; 100 for YoPro, 10 for cFos) and `watershed` those under 1000 µm³ (`instance_min_volume_um3`). 200 voxels is about 520 µm³ at 0.975 × 0.975 × 2.75 µm but 2100 µm³ at 1.625 × 1.625 × 4 µm, and both removed many nuclei. Counts and densities are higher than in earlier versions and should not be compared with them.

To change a stain's built-in methods for every run (e.g. once a model is validated for it), edit `seg_method_defaults` / `object_method_defaults`.

---

## Further Reading

- [Output Files Reference](../reference/outputs.md) — description of segmentation output files
- [How it works](../workflow_overview.md#5-segmentation) — where segmentation sits in the pipeline
- [Template-space data, crops and patches](template_space_outputs.md) — patches of the mask and image for review or training