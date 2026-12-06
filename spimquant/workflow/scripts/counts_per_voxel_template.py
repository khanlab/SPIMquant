import pandas as pd
from point_counts import counts_from_points
from zarrnii import ZarrNii

img = ZarrNii.from_nifti(snakemake.input.template)

if hasattr(snakemake.wildcards, "level"):
    img = img.downsample(level=int(snakemake.wildcards.level))

coords = list(snakemake.params.coord_column_names)
df = pd.read_parquet(
    snakemake.input.regionprops_parquet,
    columns=coords,
    filters=[("stain", "==", snakemake.wildcards.stain)],
)
points = df[coords].to_numpy()
del df

counts = counts_from_points(points, img)

# force atlas units (until zarrnii issue #203 fixed):
counts.ngff_image.axes_units = {
    "x": "millimeter",
    "y": "millimeter",
    "z": "millimeter",
}

counts.to_nifti(snakemake.output.counts_nii)
