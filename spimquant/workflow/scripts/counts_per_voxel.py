import pandas as pd
from point_counts import counts_from_points
from zarrnii import ZarrNii

level = int(snakemake.wildcards.level)
stain = snakemake.wildcards.stain

# only the grid (shape, affine) of the image is used, its data is not read
img = ZarrNii.from_file(
    snakemake.input.ref_spim,
    level=level,
    channel_labels=[stain],
    downsample_near_isotropic=True,
    **snakemake.params.zarrnii_kwargs,
)

coords = list(snakemake.params.coord_column_names)
points = pd.read_parquet(snakemake.input.regionprops_parquet, columns=coords).to_numpy()

counts = counts_from_points(points, img)

# force atlas units (until zarrnii issue #203 fixed):
counts.ngff_image.axes_units = {"x": "millimeter", "y": "millimeter", "z": "millimeter"}

counts.to_nifti(snakemake.output.counts_nii)
