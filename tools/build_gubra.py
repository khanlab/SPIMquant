#!/usr/bin/env python
"""Build the SPIMquant ``gubra`` template files from the Gubra LSFM atlas.

Source: https://github.com/Gubra-ApS/LSFM-mouse-brain-atlas (CC-BY-4.0), at
the commit pinned below. Reference: Perens et al. 2021, Neuroinformatics
19(3):433-446, doi:10.1007/s12021-020-09490-8.

Changes from the upstream files:

1. Voxel size set to 0.02 mm (the published template is 20 um isotropic; the
   upstream headers say 1 mm) and the origin moved so the midline is at
   x = 0 and the volume is centred in y and z. Voxels are not resampled and
   the axis directions are kept, so left is at negative x (RAS), as in ABAv3.
2. Labels renumbered from Allen structure IDs to the index numbers of the
   SPIMquant ABAv3 ``all`` atlas (left = index, right = index + 10000).
   Regions missing from that atlas, and root (index 0 in ABAv3), get new
   indices from 1327 up.
   Hemispheres are split at the midline (between voxels 230 and 231 in x).
3. Coarse/mid/fine levels: each region goes to its nearest ancestor (Allen
   ontology in ARA2_annotation_info.csv) among that level's regions, as
   listed in the ABAv3 level TSVs; regions without one are left at 0.

Needs nibabel, numpy and pandas. Usage:

    python build_gubra.py OUT_DIR [--cache DIR] [--abav3-tsv-dir DIR]
"""

import argparse
import hashlib
import urllib.request
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

COMMIT = "87c269e7f72cea865d12dd5be15917c6b1ec8912"
UPSTREAM = (
    "https://raw.githubusercontent.com/Gubra-ApS/LSFM-mouse-brain-atlas/"
    f"{COMMIT}/LSFM_atlas_files/"
)
UPSTREAM_FILES = [
    "gubra_template_olf.nii.gz",
    "gubra_tissue_mask_olf.nii.gz",
    "gubra_ano_olf.nii.gz",
    "ARA2_annotation_info.csv",
]
ABAV3 = "https://zenodo.org/records/18906782/files/tpl-ABAv3_seg-{seg}_dseg.tsv"
LEVELS = ["coarse", "mid", "fine"]
VOXEL_MM = 0.02
MIDLINE_I = 230.5  # upstream annotation is mirror-symmetric about i = 230.5
RIGHT_OFFSET = 10000
TPL = "tpl-gubra"


def fetch(url, dest):
    if not dest.exists():
        print(f"downloading {url}")
        tmp = dest.with_suffix(dest.suffix + ".part")
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(dest)
    return dest


def new_affine(img):
    """Same axis directions as upstream, 0.02 mm voxels, midline at x = 0."""
    signs = np.sign(np.diag(img.affine)[:3])
    shape = np.array(img.shape[:3])
    centre = (shape - 1) / 2.0
    centre[0] = MIDLINE_I
    aff = np.eye(4)
    aff[:3, :3] = np.diag(signs * VOXEL_MM)
    aff[:3, 3] = -aff[:3, :3] @ centre
    return aff


def save(data, aff, path, dtype):
    img = nib.Nifti1Image(data.astype(dtype), aff)
    img.set_qform(aff, code=1)
    img.set_sform(aff, code=1)
    img.header.set_xyzt_units("mm")
    img.to_filename(path)
    print(f"wrote {path}")


def hexcolor(r):
    return f"{int(r.red):02X}{int(r.green):02X}{int(r.blue):02X}"


def read_level_tsv(path):
    """(index, side, acronym) rows of an ABAv3 level TSV.

    Read by hand: some name fields of these TSVs contain tabs, so only the
    first (index) and last (abbreviation, e.g. L_FRP) columns are reliable.
    """
    rows = []
    for line in Path(path).read_text().splitlines()[1:]:
        f = line.split("\t")
        side, acr = f[-1].split("_", 1)
        rows.append((int(f[0]), side, acr))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("out_dir", type=Path)
    p.add_argument("--cache", type=Path, default=Path("upstream_cache"))
    p.add_argument(
        "--abav3-tsv-dir",
        type=Path,
        help="folder with tpl-ABAv3_seg-{all,coarse,mid,fine}_dseg.tsv "
        "(downloaded from Zenodo record 18906782 when absent)",
    )
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    a.cache.mkdir(parents=True, exist_ok=True)

    up = {f: fetch(UPSTREAM + f, a.cache / f) for f in UPSTREAM_FILES}
    aba = {}
    for seg in ["all"] + LEVELS:
        name = f"tpl-ABAv3_seg-{seg}_dseg.tsv"
        local = a.abav3_tsv_dir / name if a.abav3_tsv_dir else None
        aba[seg] = (
            local
            if local and local.exists()
            else fetch(ABAV3.format(seg=seg), a.cache / name)
        )
    for f, path in {**up, **aba}.items():
        print(f"  {hashlib.md5(path.read_bytes()).hexdigest()}  {path.name}")

    # --- template and mask: header change only ---
    tpl = nib.load(up["gubra_template_olf.nii.gz"])
    aff = new_affine(tpl)
    save(
        np.asanyarray(tpl.dataobj),
        aff,
        a.out_dir / f"{TPL}_anat.nii.gz",
        np.uint16,
    )
    mask = nib.load(up["gubra_tissue_mask_olf.nii.gz"])
    assert mask.shape == tpl.shape and np.allclose(mask.affine, tpl.affine)
    save(
        np.asanyarray(mask.dataobj) > 0,
        aff,
        a.out_dir / f"{TPL}_desc-brain_mask.nii.gz",
        np.uint8,
    )

    # --- labels ---
    ano = nib.load(up["gubra_ano_olf.nii.gz"])
    assert ano.shape == tpl.shape and np.allclose(ano.affine, tpl.affine)
    ano = np.asanyarray(ano.dataobj)
    ids, inv = np.unique(ano, return_inverse=True)
    inv = inv.reshape(ano.shape)
    ids_present = [int(i) for i in ids if i != 0]

    # hemisphere: left is i > MIDLINE_I (negative x)
    i_idx = np.arange(ano.shape[0])[:, None, None]
    assert np.sign(np.diag(new_affine(tpl))[0]) < 0
    left = np.broadcast_to(i_idx > MIDLINE_I, ano.shape)
    # voxel i mirrors to 2 * MIDLINE_I - i
    lo = int(2 * MIDLINE_I) - (ano.shape[0] - 1)
    half = ano[lo:]
    mirror = half[::-1]
    both = (half > 0) | (mirror > 0)
    sym = float(np.mean(half[both] == mirror[both]))
    print(f"mirror symmetry of labels about the midline: {sym:.4f}")
    assert sym > 0.999

    ont = pd.read_csv(up["ARA2_annotation_info.csv"])
    ont = ont.set_index("id")
    missing = [i for i in ids_present if i not in ont.index]
    assert not missing, f"Allen IDs not in ontology: {missing}"

    aba_all = pd.read_csv(aba["all"], sep="\t")
    aba_left = aba_all[aba_all["index"] < RIGHT_OFFSET]
    acr2idx = dict(zip(aba_left["abbreviation"].str[:-2], aba_left["index"]))
    nxt = int(aba_left["index"].max()) + 1
    # ABAv3 "root" is index 0 (background); gubra labels some voxels root,
    # so root gets a new index too (assigned last).
    acr2idx.pop("root", None)
    id2idx = {}
    for i in sorted(ids_present, key=lambda i: (ont.at[i, "acronym"] == "root", i)):
        acr = ont.at[i, "acronym"]
        if acr not in acr2idx:
            print(f"  not in ABAv3 all: {acr} (Allen {i}) -> {nxt}")
            acr2idx[acr] = nxt
            nxt += 1
        id2idx[i] = acr2idx[acr]

    def write_seg(seg, id2lab, table):
        """id2lab: Allen id -> (left label, right label); 0 = unlabelled."""
        lut_l = np.zeros(len(ids), np.uint16)
        lut_r = np.zeros(len(ids), np.uint16)
        for k, i in enumerate(ids):
            if i:
                lut_l[k], lut_r[k] = id2lab.get(int(i), (0, 0))
        out = np.where(left, lut_l[inv], lut_r[inv])
        save(out, aff, a.out_dir / f"{TPL}_seg-{seg}_dseg.nii.gz", np.uint16)
        present = set(np.unique(out)) - {0}
        table = table[table["index"].isin(present)].sort_values("index")
        assert set(table["index"]) == present, f"{seg}: labels without TSV row"
        table.to_csv(
            a.out_dir / f"{TPL}_seg-{seg}_dseg.tsv", sep="\t", index=False
        )
        print(f"  {seg}: {len(present)} labels in image and TSV")
        return out

    # seg-all
    rows = []
    for i in ids_present:
        r = ont.loc[i]
        for side, off, sfx in (("left", 0, "L"), ("right", RIGHT_OFFSET, "R")):
            rows.append(
                {
                    "index": id2idx[i] + off,
                    "name": f"{side} {r['name']}",
                    "abbreviation": f"{r.acronym}-{sfx}",
                    "color": hexcolor(r),
                }
            )
    out_all = write_seg(
        "all",
        {i: (id2idx[i], id2idx[i] + RIGHT_OFFSET) for i in ids_present},
        pd.DataFrame(rows),
    )
    assert np.array_equal(out_all > 0, ano > 0)

    # levels
    acr2id = {acr: i for i, acr in ont["acronym"].items()}
    parent = ont["parent_id"].to_dict()
    for seg in LEVELS:
        grp = {}  # Allen id of group region -> {"L": index, "R": index}
        for idx, side, acr in read_level_tsv(aba[seg]):
            assert acr in acr2id, f"{seg}: acronym {acr} not in ontology"
            grp.setdefault(acr2id[acr], {})[side] = idx
        id2lab = {}
        for i in ids_present:
            n = i
            while n in ont.index and n not in grp:
                n = parent.get(n)
                n = None if pd.isna(n) else int(n)
            if n in grp:
                id2lab[i] = (grp[n]["L"], grp[n]["R"])
        rows = []
        for g, sides in grp.items():
            r = ont.loc[g]
            for side in ("L", "R"):
                rows.append(
                    {
                        "index": sides[side],
                        "name": f"{side}_{r['name']}",
                        "abbreviation": f"{side}_{r.acronym}",
                        "color": hexcolor(r),
                    }
                )
        unl = [ont.at[i, "acronym"] for i in ids_present if i not in id2lab]
        print(f"  {seg}: {len(unl)} regions unlabelled, e.g. {unl[:8]}")
        empty = sorted(
            ont.at[g, "acronym"]
            for g in grp
            if not any(id2lab.get(i, (0, 0))[0] == grp[g]["L"] for i in id2lab)
        )
        if empty:
            print(f"  {seg}: level regions absent from gubra: {empty}")
        write_seg(seg, id2lab, pd.DataFrame(rows))


if __name__ == "__main__":
    main()
