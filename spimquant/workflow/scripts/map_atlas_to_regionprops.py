"""Map computed regionprops to atlas regions and generate labeled statistics.

This script takes computed regionprops from segmentation and maps them to atlas
regions, generating two outputs:
1. Labeled objects with their regionprops and corresponding atlas label assignments
2. Count statistics showing the number of objects per atlas region

The objects are passed to zarrnii as arrays, with text columns (stain, methods)
as categoricals: as Python lists (DataFrame.to_dict(orient="list")) they took
~5x the memory, ~10 GB for 9 million objects.
"""

import pyarrow.parquet as pq
from zarrnii import ZarrNiiAtlas

path = snakemake.input.regionprops_parquet
schema = pq.read_schema(path)
text_cols = [f.name for f in schema if str(f.type) in ("string", "large_string")]
df_in = pq.read_table(
    path,
    filters=[("stain", "==", snakemake.wildcards.stain)],
    read_dictionary=text_cols,
).to_pandas()
regionprops_dict = {col: df_in[col].values for col in df_in.columns}
del df_in

atlas = ZarrNiiAtlas.from_files(snakemake.input.dseg, snakemake.input.label_tsv)

df_regionprops, df_counts = atlas.label_region_properties(
    regionprops_dict,
    coord_column_names=snakemake.params.coord_column_names,
    include_names=True,
)
del regionprops_dict

df_regionprops.to_csv(snakemake.output.regionprops_tsv, sep="\t", index=False)
df_counts.to_csv(snakemake.output.counts_tsv, sep="\t", index=False)
