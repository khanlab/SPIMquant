# Segmentation QC Report

The participant level writes one page per subject, `sub-*/qc/*_segqc.html`,
to check the masks and the objects counted from them: every segmented stain,
every mask method (`--seg_method`) and every object method
(`--object_method`) on one page. The group level gathers the subjects in
`group/qc/segqc.html`. Both are written by default; `--no_segqc` turns them
off.

| File | Contents |
|------|----------|
| `sub-*/qc/*_segqc.html` | The subject's page: one HTML file, with its images embedded |
| `sub-*/qc/*_segqc.json` | The subject's metrics and object size histograms, read by the group page |
| `group/qc/segqc.html` | The group page |
| `group/qc/segqc.tsv` | The metrics, one row per subject and method, with the outlier flags |

Objects are read from the object tables
(`tabular/*_obj-<method>_regionprops.parquet`): their centroids and volumes.
The label images of the objects are not saved, so the report shows each
object as the sphere of the same volume centred on its centroid, not its
shape. On a slice at distance dz from the centroid, an object of equivalent
radius r is a circle of radius √(r² − dz²); it is not drawn where dz > r.
Objects stretched along z by the point spread function reach slices where
their circle is not drawn.

## The subject page

Pick the stain and the mask method at the top.

**Summary.** For each mask method and object method:

| Metric | What a problem looks like |
|--------|---------------------------|
| Field fraction (%) | Mask volume (from the field fraction map) over tissue volume (the atlas labels) |
| Objects, density (per mm³ of tissue) | Too few or too many against other methods and subjects |
| Median volume, volume p95 (µm³), median diameter (µm) | Objects much larger than the cells or puncta stained |
| Tiny objects (%) | Objects of one or two voxels: high with a noisy mask or objects split into fragments |
| Volume in largest 1% (%) | Share of the total object volume in the largest 1% of objects: high when touching objects are fused |
| Object / mask volume | About 1 for `components` and `watershed` (less when small objects are filtered out); `daepeaks` objects are not made from the mask |

Below the table are the object volume histograms of every method on one
axis, and histograms of each method's own columns (`watershed_elongation`,
`daepeaks_p_ace`, ...).

**Overview.** Slices in subject space at the registration level, in three
planes (`segqc: slices`, 7 per plane). Choose the channel, an overlay (field
fraction of a mask method, object density, or mean object volume of an object
method, computed from the object table on the same grid), the atlas outlines
and the objects of one method as markers: those whose centroid is within half
a voxel of the slice, at most 2,500 per slice. A region where the mean
object volume is high and the density low has fused objects.

**Objects at full resolution.** Crops at the segmentation level
(`segqc: crops`, 8 per stain, of `crop_size` 256 × 256 voxels), at the
largest objects (where fused objects show), the densest places (where
splitting and fusing are hardest) and random objects (what most objects look
like), placed from the stain's primary objects. Each crop has `crop_slices`
(5) slices spread over `crop_depth_um` (20 µm), and their maximum projection.
Over any channel, turn on the outline of each mask method and the objects of
each object method, coloured by method or by volume. Comparing methods on the
same crop shows what one splits that another fuses. Hover over an object for
its volume, diameter, number of voxels and method columns; with `watershed`,
its seeds can be shown too. "Hide below" hides objects smaller than a volume.
Click a crop to enlarge it; its inset shows where it is in its slice. Each
crop has its own display range per channel.

## The group page

Pick the stain, mask method and object method, and a subject (from the list,
with the arrow buttons, or with ← and →). The page shows:

- every subject's metrics as dots, the selected subject highlighted, and
  in red those more than `groupqc: outlier_z` (3) robust SDs from the
  median in the direction that signals a problem (from 5 subjects);
- every subject's object volume histogram on one axis;
- the selected subject's own page;
- a sortable table of the metrics.

Subjects are coloured by the first `--groupqc_group_by` column of
`participants.tsv`. The subject pages are linked by relative paths, so the
group page works only inside the output folder.

## Settings and cost

In the config, `segqc:` sets the overview slices per plane, the number,
size and depth of the crops, and the image quality.

On a 0.98 × 0.98 × 2.75 µm mouse brain (NeuN, 4.7 million `watershed`
objects and 9.2 million `daepeaks` objects, raw image on network storage),
one subject took 5.7 minutes and 12.5 GB of memory; the page is 8.7 MB. The
object tables are read whole, so memory grows with the number of objects.
