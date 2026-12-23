"""Map of the effective lateral resolution of one stain, in um (rule qc_effres).

The raw image is read at level 0 with ZarrNii (only the planes of a few axial slabs),
the resolution is measured in overlapping windows (see effres_lib.py for the
definition), and the window values are interpolated onto the grid of the brain mask
(--registration_level), so that the map lines up with the other maps of the subject.
Voxels outside the brain mask are 0.

Slabs are independent and run in parallel, one process per thread; each process reads
its own planes, a strip of rows at a time, to bound memory.
"""

import json
import multiprocessing
import os
import resource
import time
from concurrent.futures import ProcessPoolExecutor

import effres_lib as lib
import nibabel as nib
import numpy as np

_img = None  # level-0 image of the worker process


def _open(path, stain, kwargs, read_chunks=None):
    """Level 0 of the image, as a dask array of `read_chunks` (z, y, x) blocks.

    For an Imaris file, the default dask array has one task per native chunk
    (32 x 128 x 128): ~600k for a whole brain, which costs ~2 GB and ~8 s per
    process to build and slows every slice. Larger blocks read the same native
    chunks underneath (zarr), with a graph ~60 times smaller.
    """
    from zarrnii import ZarrNii

    if read_chunks and str(path).lower().endswith(".ims"):
        kwargs = {**kwargs, "chunks": (1, *(int(c) for c in read_chunks))}
    return ZarrNii.from_file(path, level=0, channel_labels=[stain], **kwargs)


def _init_worker(path, stain, kwargs, read_chunks):
    global _img
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _img = _open(path, stain, kwargs, read_chunks)


def _slab_task(job):
    """Window values (ny, nx) of one slab: NaN where the window is outside tissue."""
    planes, todo, ys, xs, w, pixel_um, p = job
    res = np.full((len(ys), len(xs)), np.nan, np.float32)
    rows = np.flatnonzero(todo.any(1))
    if not len(rows):
        return res
    spectra = lib.WindowSpectra(w)
    data = _img.data
    z_sl = slice(int(planes[0]), int(planes[-1]) + 1, int(p["plane_step"]))
    per_strip = max(1, int(p["strip_rows"]) // int(p["step"]))
    for r0 in range(0, len(rows), per_strip):
        block = rows[r0 : r0 + per_strip]
        ya, yb = int(ys[block[0]]), int(ys[block[-1]]) + w
        # kept in the stored dtype (uint16): only the windows in tissue are
        # converted to float32, one row of windows at a time
        strip = np.asarray(data[0, z_sl, ya:yb, :].compute(scheduler="synchronous"))
        for i in block:
            sel = np.flatnonzero(todo[i])
            v = spectra.windows(strip, int(ys[i]) - ya, xs)[:, sel]
            res[i, sel] = spectra.resolution(
                np.ascontiguousarray(v, dtype=np.float32),
                pixel_um,
                float(p["threshold"]),
                int(p["noise_planes"]),
            )
    return res


def main(smk):
    t0 = time.time()
    p = {**lib.DEFAULTS, **(smk.params.effres or {})}
    w, step = int(p["window"]), int(p["step"])
    stain = smk.wildcards.stain
    kwargs = smk.params.zarrnii_kwargs

    read_chunks = p.get("read_chunks")
    img = _open(smk.input.spim, stain, kwargs, read_chunks)
    n_z, n_y, n_x = (int(n) for n in img.data.shape[1:])
    scale = {d: float(img.scale[d]) for d in ("z", "y", "x")}
    # ZarrNii stores spacing in mm
    pixel_um, dz_um = scale["x"] * 1000.0, scale["z"] * 1000.0
    if abs(scale["y"] / scale["x"] - 1) > 0.01:
        print(f"warning: pixel not square in xy ({scale}); using the x size")
    chunk_z = int(img.data.chunks[1][0])
    del img  # the worker processes open their own

    mask_nii = nib.load(smk.input.mask)
    mask = np.asarray(mask_nii.dataobj).transpose(2, 1, 0) > 0  # NIfTI xyz -> zyx
    factors = np.array([n_z, n_y, n_x], float) / np.array(mask.shape, float)

    ys, xs = lib.window_starts(n_y, w, step), lib.window_starts(n_x, w, step)
    z_tissue = np.flatnonzero(mask.any((1, 2)))
    slabs = []
    if len(ys) and len(xs) and len(z_tissue):
        z_lo = int(z_tissue.min() * factors[0])
        z_hi = int(np.ceil((z_tissue.max() + 1) * factors[0]))
        slabs = lib.slab_planes(z_lo, z_hi, n_z, chunk_z, dz_um, p)
    print(
        f"{stain}: level 0 {n_z}x{n_y}x{n_x}, pixel {pixel_um:.3f} um, dz "
        f"{dz_um:.3f} um, z chunk {chunk_z}; grid {mask.shape}; {len(slabs)} slabs, "
        f"{len(ys)}x{len(xs)} windows each",
        flush=True,
    )

    jobs = []
    for planes in slabs:
        zl = min(int(np.mean(planes) / factors[0]), mask.shape[0] - 1)
        todo = lib.tissue_windows(mask[zl], ys, xs, w, factors[1:])
        jobs.append((planes, todo, ys, xs, w, pixel_um, p))
    n_windows = int(sum(j[1].sum() for j in jobs))
    print(f"{n_windows} windows in tissue", flush=True)

    res = np.full((len(slabs), len(ys), len(xs)), np.nan, np.float32)
    if jobs:
        workers = max(1, min(int(smk.threads), len(jobs)))
        with ProcessPoolExecutor(
            workers,
            mp_context=multiprocessing.get_context("fork"),
            initializer=_init_worker,
            initargs=(smk.input.spim, stain, kwargs, read_chunks),
        ) as ex:
            for i, r in enumerate(ex.map(_slab_task, jobs)):
                res[i] = r
                if (i + 1) % 10 == 0:
                    print(
                        f"{i + 1}/{len(jobs)} slabs, {time.time() - t0:.0f} s",
                        flush=True,
                    )

    zc = np.array([np.mean(s) for s in slabs])
    yc, xc = ys + (w - 1) / 2, xs + (w - 1) / 2
    out = lib.interpolate_to_grid(res, zc, yc, xc, mask, factors)

    nii = nib.Nifti1Image(out.transpose(2, 1, 0), mask_nii.affine)
    nii.header.set_xyzt_units(*mask_nii.header.get_xyzt_units())
    nii.header["descrip"] = b"effective lateral resolution (um)"
    nib.save(nii, smk.output.nii)

    meta = {
        "Description": (
            "Effective lateral resolution: finest in-plane half-period whose power "
            "exceeds `Threshold` x the white-noise floor in a local window of the raw "
            "image (blur and signal-to-noise ratio combined). 0 outside the brain mask."
        ),
        "Units": "um",
        "Stain": stain,
        "Level0PixelSize_um": pixel_um,
        "Level0PlaneSpacing_um": dz_um,
        "Window_px": w,
        "WindowStep_px": step,
        "PlanesPerSlab": int(p["planes"]),
        "PlaneStep_vox": int(p["plane_step"]),
        "NoisePlanes": int(p["noise_planes"]),
        "Threshold": float(p["threshold"]),
        "NoiseFloor": "sigma^2*sum(w^2), sigma = 1.4826*MAD(x-differences)/sqrt(2)",
        "Resolution": "pixel_um / (2 * fc), fc in cycles/pixel",
        "SlabPlanes": [s.tolist() for s in slabs],
        "WindowsInTissue": n_windows,
        "SpatialPrecision_um": step * pixel_um,
        "Interpolation": "normalised trilinear interpolation of log(res) between window centres",
        "WindowSummary": lib.summary(res),
        "MapSummary": lib.summary(out[mask]),
        "MaskCoverage": float((out[mask] > 0).mean()) if mask.any() else 0.0,
        "RunTime_s": round(time.time() - t0, 1),
        # largest resident memory of one worker process (Linux: kB)
        "PeakWorkerMemory_MB": round(
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024, 1
        ),
    }
    with open(smk.output.json, "w") as f:
        json.dump(meta, f, indent=1)
    np.savez_compressed(
        smk.output.windows, res_um=res, z0=zc, y0=yc, x0=xc, pixel_um=pixel_um
    )
    print(f"done in {time.time() - t0:.0f} s, median {meta['MapSummary']['median_um']}")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
