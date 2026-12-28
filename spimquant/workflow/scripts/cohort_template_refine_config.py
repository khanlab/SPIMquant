"""Config file with the templates: entry of a landmark-corrected template."""

import copy
import os

import yaml

p = snakemake.params
name, orig, zenodo = p.name, p.orig_template, p.zenodo_deposition
files = {os.path.basename(f): f for f in snakemake.input.files}


def ref(fname):
    if zenodo is not None:
        return f"https://zenodo.org/records/{zenodo}/files/{fname}"
    return os.path.abspath(files[fname])


entry = copy.deepcopy(dict(p.entry))
entry["anat"] = ref(f"tpl-{name}_anat.nii.gz")
if f"tpl-{name}_desc-brain_mask.nii.gz" in files:
    entry["mask"] = ref(f"tpl-{name}_desc-brain_mask.nii.gz")
entry["spim_templates"] = {
    s: ref(f"tpl-{name}_stain-{s}_SPIM.nii.gz") for s in entry["spim_templates"]
}
entry["atlases"] = {
    s: {ext: ref(f"tpl-{name}_seg-{s}_dseg.{suffix}") for ext, suffix in kinds}
    for kinds in [(("dseg", "nii.gz"), ("tsv", "tsv"))]
    for s in entry["atlases"]
    if f"tpl-{name}_seg-{s}_dseg.nii.gz" in files
}
if "default_segs" in entry:
    entry["default_segs"] = [s for s in entry["default_segs"] if s in entry["atlases"]]
# the warps to other templates, if any, are not corrected
entry["xfms"] = {
    orig: {k: ref(os.path.basename(v)) for k, v in entry["xfms"][orig].items()}
}

with open(snakemake.output.config_snippet, "w") as f:
    f.write(
        f"# SPIMquant config for tpl-{name} with its warps to tpl-{orig} corrected by\n"
        "# landmarks (cohort_template_refine). It replaces the entry of that name:\n"
        f"#   spimquant ... --configfile {os.path.basename(f.name)} \\\n"
        f"#     --template {orig} --via-template {name}\n"
        + (
            f"# Files are in Zenodo deposition {zenodo}; the URLs resolve once it is\n"
            "# published.\n"
            if zenodo is not None
            else ""
        )
    )
    yaml.safe_dump({"templates": {name: entry}}, f, sort_keys=False)
