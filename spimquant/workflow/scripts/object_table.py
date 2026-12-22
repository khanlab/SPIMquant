"""The per-stain object table every object method writes.

``tabular/..._stain-<stain>_desc-<seg_method>_obj-<object_method>_regionprops.parquet``
has the same core columns whatever made it, so later steps (template
transform, distances, colocalization, region tables) and the release do not
depend on the method:

- ``pos_x``, ``pos_y``, ``pos_z``: centroid in subject physical space (mm)
- ``nvoxels``: object size in voxels of the grid the method ran on (which can
  differ between methods; compare sizes with ``volume``)
- ``volume``: ``nvoxels`` x that grid's voxel volume (mm^3)
- ``stain``, ``seg_method``, ``object_method``

(the names of the first four follow ``regionprop_outputs``). A method's own
columns are prefixed with its name (``watershed_elongation``,
``daepeaks_heat``), so the same name never means different things for
different methods once the stains are aggregated. Only the columns listed in
``METHOD_COLUMNS`` are allowed, so a new method has to declare them.

Next to the table, ``..._regionprops.json`` describes the columns (from the
config's ``column_descriptions``) and records the method, its parameters,
the grid it ran on and the object count.

Free of Snakemake and zarrnii, so it can be unit tested.
"""

import json

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

LABEL_COLUMNS = ("stain", "seg_method", "object_method")

# Each object method's own columns (unprefixed). None: any further columns of
# regionprop_outputs (components passes zarrnii's region properties through).
METHOD_COLUMNS = {
    "components": None,
    "watershed": (
        "seed_x",
        "seed_y",
        "seed_z",
        "mean_intensity",
        "max_intensity",
        "peak_intensity",
        "elongation",
    ),
    "daepeaks": ("heat", "p_ace"),
}

SCHEMA_VERSION = "1.0"

# Rows per parquet row group. Methods write block by block, often a few objects
# per block; written as they come, a 4.7M-object table had 53,699 row groups,
# a 571 MB file whose footer alone took ~800 MB to open.
ROW_GROUP_ROWS = 1 << 19


class ObjectTableError(ValueError):
    pass


def min_voxels(min_volume_um3, voxel_size_um):
    """The fewest voxels of size `voxel_size_um` that make `min_volume_um3`
    (at least 1): the size filter means the same on every grid."""
    n = float(min_volume_um3) / float(np.prod(voxel_size_um))
    return max(1, int(np.ceil(n - 1e-6)))


def core_names(output_properties):
    """(pos_x, pos_y, pos_z, nvoxels) as named by ``regionprop_outputs``."""
    pos = output_properties.get("centroid", "centroid")
    nvox = output_properties.get("area", "area")
    return [f"{pos}_x", f"{pos}_y", f"{pos}_z", nvox]


def method_column(object_method, name):
    """The table name of a method's own column."""
    return f"{object_method}_{name}"


def schema(object_method, output_properties, extra=()):
    """Arrow schema of a method's table: core, labels, then its own columns.

    ``extra`` are the method's own column names (unprefixed); they must be in
    ``METHOD_COLUMNS`` unless the method allows any.
    """
    if object_method not in METHOD_COLUMNS:
        raise ObjectTableError(
            f"object method {object_method!r} has no entry in METHOD_COLUMNS"
        )
    allowed = METHOD_COLUMNS[object_method]
    extra = list(extra) if extra else list(allowed or ())
    if allowed is not None:
        unknown = [c for c in extra if c not in allowed]
        if unknown:
            raise ObjectTableError(
                f"{object_method}: columns {unknown} are not declared in "
                "object_table.METHOD_COLUMNS"
            )
    fields = [pa.field(c, pa.float64()) for c in core_names(output_properties)]
    fields.append(pa.field("volume", pa.float64()))
    fields += [pa.field(c, pa.string()) for c in LABEL_COLUMNS]
    fields += [pa.field(method_column(object_method, c), pa.float64()) for c in extra]
    return pa.schema(fields)


class ObjectTableWriter:
    """Write a method's objects block by block.

    ``write(pos_xyz, nvoxels, **extra)`` takes the centroids (n x 3, mm), the
    sizes in voxels and the method's own columns (unprefixed); the volume and
    the label columns are filled in. Blocks are buffered and written in row
    groups of ``row_group_rows``.
    """

    def __init__(
        self,
        path,
        stain,
        seg_method,
        object_method,
        output_properties,
        voxel_volume_mm3,
        extra=None,
        row_group_rows=ROW_GROUP_ROWS,
    ):
        self.schema = schema(object_method, output_properties, extra)
        self.core = core_names(output_properties)
        self.labels = dict(
            stain=stain, seg_method=seg_method, object_method=object_method
        )
        self.object_method = object_method
        self.extra = [
            n[len(object_method) + 1 :]
            for n in self.schema.names[len(self.core) + 1 + len(LABEL_COLUMNS) :]
        ]
        self.voxel_volume_mm3 = float(voxel_volume_mm3)
        self.n_objects = 0
        self.row_group_rows = int(row_group_rows)
        self._pending = []
        self._n_pending = 0
        self._writer = pq.ParquetWriter(path, self.schema, compression="zstd")

    def write(self, pos_xyz, nvoxels, **extra):
        pos_xyz = np.asarray(pos_xyz, dtype=np.float64).reshape(-1, 3)
        n = len(pos_xyz)
        missing = set(self.extra) - set(extra)
        unknown = set(extra) - set(self.extra)
        if missing or unknown:
            raise ObjectTableError(
                f"{self.object_method}: columns missing {sorted(missing)}, "
                f"undeclared {sorted(unknown)}"
            )
        nvoxels = np.asarray(nvoxels, dtype=np.float64)
        cols = {self.core[i]: pos_xyz[:, i] for i in range(3)}
        cols[self.core[3]] = nvoxels
        cols["volume"] = nvoxels * self.voxel_volume_mm3
        for k, v in self.labels.items():
            cols[k] = pa.array([v] * n, type=pa.string())
        for k in self.extra:
            cols[method_column(self.object_method, k)] = np.asarray(
                extra[k], dtype=np.float64
            )
        self._pending.append(pa.table(cols, schema=self.schema))
        self._n_pending += n
        self.n_objects += n
        if self._n_pending >= self.row_group_rows:
            self._flush()

    def _flush(self):
        if self._pending:
            self._writer.write_table(
                pa.concat_tables(self._pending), row_group_size=self.row_group_rows
            )
            self._pending, self._n_pending = [], 0

    def close(self):
        self._flush()
        self._writer.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def standardize(
    df, stain, seg_method, object_method, output_properties, voxel_volume_mm3
):
    """A whole table (e.g. zarrnii's region properties) in the standard form.

    Adds ``volume`` and the labels, prefixes the method's own columns and
    orders the columns as ``schema`` does.
    """
    core = core_names(output_properties)
    missing = [c for c in core if c not in df.columns]
    if missing:
        raise ObjectTableError(f"{object_method}: table lacks columns {missing}")
    df = df.copy()
    df["volume"] = df[core[3]].astype("float64") * float(voxel_volume_mm3)
    for c in core:
        df[c] = df[c].astype("float64")
    for k, v in dict(
        stain=stain, seg_method=seg_method, object_method=object_method
    ).items():
        df[k] = v
    known = set(core) | {"volume"} | set(LABEL_COLUMNS)
    own = [c for c in df.columns if c not in known]
    sch = schema(object_method, output_properties, own)
    df = df.rename(columns={c: method_column(object_method, c) for c in own})
    return df[sch.names]


def check_table(columns, object_method, output_properties):
    """Raise unless ``columns`` are a valid table of ``object_method``."""
    core = core_names(output_properties) + ["volume", *LABEL_COLUMNS]
    missing = [c for c in core if c not in columns]
    if missing:
        raise ObjectTableError(f"{object_method}: missing core columns {missing}")
    if list(columns[: len(core)]) != core:
        raise ObjectTableError(f"{object_method}: core columns out of order")
    prefix = f"{object_method}_"
    own = list(columns[len(core) :])
    bad = [c for c in own if not c.startswith(prefix)]
    if bad:
        raise ObjectTableError(
            f"{object_method}: method columns must start with {prefix!r}: {bad}"
        )
    allowed = METHOD_COLUMNS[object_method]
    if allowed is not None:
        unknown = [c for c in own if c[len(prefix) :] not in allowed]
        if unknown:
            raise ObjectTableError(f"{object_method}: undeclared columns {unknown}")


def describe_column(name, column_descriptions):
    """The config's description of a column, or {}."""
    if name in column_descriptions:
        return dict(column_descriptions[name])
    return {}


def _jsonable(v):
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, (np.floating, float)):
        return float(v) if np.isfinite(v) else None
    if isinstance(v, np.integer):
        return int(v)
    return v


def write_sidecar(
    path,
    columns,
    column_descriptions,
    *,
    stain,
    seg_method,
    object_method,
    voxel_size_um,
    n_objects,
    parameters=None,
):
    """``..._regionprops.json``: the columns plus how the objects were made.

    Column entries come first, keyed by column name as in the other tabular
    sidecars; the method fields are capitalised BIDS-style keys.
    """
    out = {c: describe_column(c, column_descriptions) for c in columns}
    out.update(
        {
            "ObjectTableSchemaVersion": SCHEMA_VERSION,
            "Stain": stain,
            "SegMethod": seg_method,
            "ObjectMethod": object_method,
            "MethodColumns": [c for c in columns if c.startswith(f"{object_method}_")],
            "GridVoxelSizeUmXYZ": [float(v) for v in voxel_size_um],
            "ObjectCount": int(n_objects),
            "Parameters": _jsonable(parameters or {}),
        }
    )
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
