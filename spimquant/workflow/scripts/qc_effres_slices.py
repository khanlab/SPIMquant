"""Axial, coronal and sagittal slices of the effective resolution maps of one subject.

One row per stain, one column per plane, through the centre of the brain mask, in
subject space (RAS after reorientation to the closest canonical axes). The map is
drawn over the registration stain's level image, on a log colour scale shared by
all stains and subjects (`vmin`-`vmax` um, values outside are clipped), so that a
colour means the same resolution in every figure. Outside the brain mask the map
is transparent.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.ticker import NullFormatter

# plane name -> RAS axis held fixed
PLANES = (("axial", 2), ("coronal", 1), ("sagittal", 0))


def _canonical(path):
    img = nib.as_closest_canonical(nib.load(path))
    return np.asarray(img.dataobj, np.float32).squeeze(), img.header.get_zooms()[:3]


def _section(vol, axis, index):
    """2D section for display: rows = second remaining axis (flipped up), columns = first."""
    return np.take(vol, index, axis=axis).T


def _extent(shape, zooms, axis):
    """imshow extent in mm of a section across `axis`."""
    keep = [a for a in range(3) if a != axis]
    return [0, shape[keep[0]] * zooms[keep[0]], 0, shape[keep[1]] * zooms[keep[1]]]


def make_figure(maps, stains, background, mask, out, vmin=1.6, vmax=40.0, title=""):
    bg, zooms = _canonical(background)
    m, _ = _canonical(mask)
    m = m > 0
    if not m.any():
        m = bg > 0
    centre = (
        [int(round(c)) for c in np.argwhere(m).mean(0)]
        if m.any()
        else [s // 2 for s in m.shape]
    )
    inside = bg[m] if m.any() else bg.ravel()
    lo, hi = np.percentile(inside, [1, 99.5]) if inside.size else (0, 1)

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(alpha=0)
    norm = LogNorm(vmin=vmin, vmax=vmax, clip=True)

    widths = [_extent(m.shape, zooms, a)[1] for _, a in PLANES]
    fig, axs = plt.subplots(
        len(stains),
        3,
        figsize=(3.2 * 3, 3.0 * len(stains) + 0.6),
        gridspec_kw={"width_ratios": widths},
        squeeze=False,
    )
    image = None
    for row, (stain, path) in enumerate(zip(stains, maps)):
        res, _ = _canonical(path)
        if res.shape != m.shape:
            raise ValueError(f"{path} is not on the grid of {background}")
        valid = res[m & (res > 0)]
        median = float(np.median(valid)) if valid.size else float("nan")
        for col, (plane, axis) in enumerate(PLANES):
            ax = axs[row, col]
            ext = _extent(m.shape, zooms, axis)
            ax.imshow(
                _section(bg, axis, centre[axis]),
                cmap="gray",
                vmin=lo,
                vmax=hi,
                origin="lower",
                extent=ext,
                interpolation="nearest",
            )
            sec = _section(res, axis, centre[axis])
            sec_mask = _section(m, axis, centre[axis]) & (sec > 0)
            image = ax.imshow(
                np.ma.masked_where(~sec_mask, sec),
                cmap=cmap,
                norm=norm,
                origin="lower",
                extent=ext,
                interpolation="nearest",
            )
            ax.set_xticks([])
            ax.set_yticks([])
            if row == 0:
                ax.set_title(plane)
            if col == 0:
                ax.set_ylabel(f"{stain}\nmedian {median:.2f} um")
    cbar = fig.colorbar(
        image,
        ax=axs.ravel().tolist(),
        orientation="horizontal",
        fraction=0.04,
        pad=0.03,
    )
    ticks = [t for t in (2, 3, 5, 10, 20, 40) if vmin <= t <= vmax]
    cbar.set_ticks(ticks)
    cbar.set_ticklabels([str(t) for t in ticks])
    cbar.ax.xaxis.set_minor_formatter(NullFormatter())
    cbar.set_label("effective lateral resolution (um), lower is sharper")
    if title:
        fig.suptitle(title)
    fig.savefig(out, dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    smk = snakemake  # noqa: F821
    make_figure(
        maps=list(smk.input.maps),
        stains=list(smk.params.stains),
        background=smk.input.background,
        mask=smk.input.mask,
        out=smk.output.png,
        vmin=float(smk.params.vmin),
        vmax=float(smk.params.vmax),
        title=smk.params.title,
    )
