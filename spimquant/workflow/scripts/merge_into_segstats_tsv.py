"""
Merge segmentation statistic TSV tables, drop coordinate columns, and aggregate.

This script loads multiple TSV files containing segmentation statistics at
instance and aggregate levels. All tables are merged on ('index', 'name')
using an outer join. Columns ending with '_x', '_y', or '_z' are dropped.

After merging, rows sharing the same ('index', 'name') are collapsed.
Aggregation rules:
  - 'nvoxels' is summed across matching entries.
  - All other numeric columns are averaged.
  - Non-numeric columns (other than index/name) are preserved by first-occurrence.

Density is recomputed as count/volume if both are available.

With an ``analysis_coverage_tsv`` input (acenuc, which runs only inside its
analysis mask), a ``coverage`` column gives the fraction of each region that
was analysed, and the measured columns of regions below
``params.min_coverage`` are NA rather than 0: they were not measured.

Finally, the merged table is written to output.
"""

import pandas as pd
from functools import reduce

# fraction of each region inside the analysis mask (acenuc), handled separately
coverage_file = getattr(snakemake.input, "analysis_coverage_tsv", None) or None
if isinstance(coverage_file, (list, tuple)):
    coverage_file = coverage_file[0] if coverage_file else None

# read each TSV into a list of dataframes
dfs = [pd.read_csv(f, sep="\t") for f in snakemake.input if f != coverage_file]

# Objects carry their own physical volume, which would clash with the region
# volume (from the field fraction table): per region it is the mean object
# volume, objvolume.
object_table = getattr(snakemake.input, "regionprops_tsv", None)
dfs = [
    df.rename(columns={"volume": "objvolume"}) if f == object_table else df
    for f, df in zip([f for f in snakemake.input if f != coverage_file], dfs)
]

# per-object labels (which stain and methods), not per-region statistics
dfs = [
    df.drop(columns=["stain", "seg_method", "object_method"], errors="ignore")
    for df in dfs
]

# merge all on index + name
merged = reduce(
    lambda left, right: pd.merge(left, right, on=("index", "name"), how="outer"), dfs
)

# ---- drop unwanted coordinate columns ----
drop_cols = [c for c in merged.columns if c.endswith(("_x", "_y", "_z"))]
merged = merged.drop(columns=drop_cols)

# fill all columns except 'volume'
cols_to_fill = [c for c in merged.columns if c != "volume"]
merged[cols_to_fill] = merged[cols_to_fill].fillna(0)

# ---- aggregation rules ----
agg_dict = {}
for col in merged.columns:
    if col in ["index", "name"]:
        continue
    elif col == "nvoxels":
        agg_dict[col] = "sum"
    else:
        # mean for all other numeric columns,
        # 'first' for non-numeric to avoid errors
        agg_dict[col] = (
            "mean" if pd.api.types.is_numeric_dtype(merged[col]) else "first"
        )

merged = merged.groupby(["index", "name"], as_index=False).agg(agg_dict)

# recompute density if available
if "count" in merged.columns and "volume" in merged.columns:
    merged["density"] = merged["count"] / merged["volume"]

if hasattr(snakemake.params, "columns_to_drop"):
    merged = merged.drop(columns=snakemake.params.columns_to_drop)

if coverage_file is not None:
    coverage = pd.read_csv(coverage_file, sep="\t")[["index", "coverage"]]
    merged = merged.merge(coverage, on="index", how="left")
    min_cov = float(getattr(snakemake.params, "min_coverage", 0.5))
    not_measured = ~(merged["coverage"] >= min_cov)  # NaN coverage too
    measured = [
        c
        for c in merged.columns
        if c not in ("index", "name", "volume", "coverage")
        and pd.api.types.is_numeric_dtype(merged[c])
    ]
    merged[measured] = merged[measured].astype(float)
    merged.loc[not_measured, measured] = float("nan")
    cols = ["index", "name", "coverage"]
    merged = merged[cols + [c for c in merged.columns if c not in cols]]

merged.to_csv(snakemake.output.tsv, sep="\t", index=False)
