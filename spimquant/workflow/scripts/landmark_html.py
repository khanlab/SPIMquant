"""HTML pieces and figures shared by the landmark reports (self-contained pages,
styled with the group QC report's stylesheet)."""

import base64
import html
from io import BytesIO

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
from scipy import ndimage as ndi

EXTRA_CSS = """
table.lm { border-collapse: collapse; font-size: 13px; margin: 8px 0 18px; }
table.lm th, table.lm td { padding: 3px 10px; border-bottom: 1px solid rgba(127,127,127,.25); text-align: right; }
table.lm th:first-child, table.lm td:first-child { text-align: left; }
table.lm td.bad { color: #d9534f; font-weight: 600; }
.lm-crops { display: grid; grid-template-columns: repeat(auto-fill, minmax(420px, 1fr)); gap: 14px; }
.lm-crops figure { margin: 0; }
.lm-crops figcaption { font-size: 12px; opacity: .8; }
.lm-note { font-size: 13px; opacity: .85; max-width: 90ch; }
img.lm-fig { max-width: 100%; }
"""


def esc(s):
    return html.escape(str(s))


def png_uri(fig, dpi=90):
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def page(title, eyebrow, facts, body, css_path):
    with open(css_path) as f:
        css = f.read()
    facts_html = "".join(f"<span><b>{esc(k)}</b> {esc(v)}</span>" for k, v in facts)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>{esc(title)}</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>{css}{EXTRA_CSS}</style></head>
<body><header class="topbar"><div class="wrap"><div class="brand"><div class="eyebrow">{esc(eyebrow)}</div>
<h1>{esc(title)}</h1><div class="facts">{facts_html}</div></div></div></header>
<main class="wrap">{body}</main></body></html>
"""


def table(df, columns, fmt=None, bad=None):
    """HTML table of df[columns]; fmt: column -> format; bad: column -> threshold."""
    fmt = fmt or {}
    bad = bad or {}
    head = "".join(f"<th>{esc(c)}</th>" for c in columns)
    rows = []
    for _, r in df.iterrows():
        cells = []
        for c in columns:
            v = r[c]
            txt = (
                ""
                if v is None or (isinstance(v, float) and np.isnan(v))
                else (fmt[c].format(v) if c in fmt else str(v))
            )
            cls = (
                ' class="bad"'
                if c in bad
                and isinstance(v, (int, float))
                and not np.isnan(v)
                and v > bad[c]
                else ""
            )
            cells.append(f"<td{cls}>{esc(txt)}</td>")
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return f'<table class="lm"><thead><tr>{head}</tr></thead><tbody>{"".join(rows)}</tbody></table>'


class Volume:
    """An image resampled lazily on RAS-aligned planes (any orientation)."""

    def __init__(self, path):
        img = nib.load(path)
        self.data = np.asarray(img.dataobj, np.float32).squeeze()
        self.inv = np.linalg.inv(img.affine)
        m = self.data[self.data > 0]
        lo, hi = np.percentile(m, [1, 99.5]) if m.size else (0, 1)
        self.window = (lo, hi)

    def plane(self, center, u, v, half_mm, px=160):
        g = np.linspace(-half_mm, half_mm, px)
        U, V = np.meshgrid(g, g[::-1])
        pts = (
            np.asarray(center)
            + U[..., None] * np.asarray(u)
            + V[..., None] * np.asarray(v)
        )
        vx = (self.inv @ np.c_[pts.reshape(-1, 3), np.ones(px * px)].T)[:3]
        return ndi.map_coordinates(self.data, vx, order=1, cval=0).reshape(px, px)


# right, up per view (template RAS): as the landmark page
VIEWS = [
    ("coronal", (1, 0, 0), (0, 0, 1)),
    ("sagittal", (0, 1, 0), (0, 0, 1)),
    ("axial", (1, 0, 0), (0, 1, 0)),
]


def crops(vol, center, marks, half_mm=1.0, title=None, px=160):
    """Three RAS views around center; marks: [(point, color, label)]."""
    fig, axs = plt.subplots(1, 3, figsize=(6.3, 2.25))
    for ax, (nm, u, v) in zip(axs, VIEWS):
        im = vol.plane(center, u, v, half_mm, px)
        lo, hi = np.percentile(im, [1, 99.5]) if np.any(im) else vol.window
        ax.imshow(im, cmap="gray", vmin=lo, vmax=max(hi, lo + 1e-6))
        for p, color, label in marks:
            d = np.asarray(p) - np.asarray(center)
            x = (d @ np.asarray(u) / half_mm + 1) / 2 * (px - 1)
            y = (1 - d @ np.asarray(v) / half_mm) / 2 * (px - 1)
            if 0 <= x < px and 0 <= y < px:
                ax.plot(
                    x, y, "+" if label == "placed" else "x", color=color, ms=9, mew=1.6
                )
        ax.set_title(nm, fontsize=7)
        ax.axis("off")
    if title:
        fig.suptitle(title, fontsize=8)
    return png_uri(fig)
