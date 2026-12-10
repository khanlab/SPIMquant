# Third-party licences

SPIMquant's code is MIT-licensed (see [LICENSE](LICENSE)). The templates,
atlases and model weights it uses are not part of that licence: each keeps
the licence and citation terms of its source, listed here. Several allow only
non-commercial use. Outputs made with them (for example atlas labels and
region tables in template space) may carry the same terms, so check the entry
for the template or model you run with.

Remote files are downloaded on first use; files under `spimquant/resources/`
are distributed with SPIMquant.

## Templates and atlases

### ABAv3 (`--template ABAv3`, the default)

- Files: [Zenodo 18906782](https://zenodo.org/records/18906782) (record
  licence CC-BY-4.0), prepared for SPIMquant from the Allen Mouse Brain Common
  Coordinate Framework v3 (CCFv3), with grouped parcellations by Amr Eed.
- Source terms: the [Allen Institute Terms of Use](https://alleninstitute.org/terms-of-use/)
  allow use and derivative works "for research or other noncommercial
  purposes"; redistribution for commercial purposes needs the Allen
  Institute's written permission. Its
  [citation policy](https://alleninstitute.org/citation-policy/) asks you to
  cite: Allen Institute (2004). Allen Mouse Brain Atlas [dataset]. Available
  from mouse.brain-map.org.
- Cite also: Wang Q, et al. The Allen Mouse Brain Common Coordinate Framework:
  A 3D Reference Atlas. *Cell* 181(4):936–953, 2020.
  doi:[10.1016/j.cell.2020.04.007](https://doi.org/10.1016/j.cell.2020.04.007)

### gubra (`--template gubra`)

- Files: [Zenodo 25031307](https://doi.org/10.5281/zenodo.25031307),
  CC-BY-4.0, made with [`tools/build_gubra.py`](tools/build_gubra.py) from the
  [Gubra LSFM mouse brain atlas](https://github.com/Gubra-ApS/LSFM-mouse-brain-atlas)
  (CC-BY-4.0), commit `87c269e`.
- Changes from the source: voxel size set to 20 µm and the origin centred
  (voxels not resampled); labels split into left and right and renumbered to
  the ABAv3 atlas numbers; coarse, mid and fine levels added by grouping
  regions under their Allen-ontology ancestors. The record description lists
  the details. Gubra ApS and the original authors did not make or endorse
  these changes.
- The annotation was transferred from the Allen CCFv3, so the Allen terms
  under ABAv3 may also apply to the labels.
- Cite: Perens J, Salinas CG, Skytte JL, Roostalu U, Dahl AB, Dyrby TB,
  Wichern F, Barkholt P, Vrang N, Jelsing J, Hecksher-Sørensen J. An Optimized
  Mouse Brain Atlas for Automated Mapping and Quantification of Neuronal
  Activity Using iDISCO+ and Light Sheet Fluorescence Microscopy.
  *Neuroinformatics* 19(3):433–446, 2021.
  doi:[10.1007/s12021-020-09490-8](https://doi.org/10.1007/s12021-020-09490-8)

### DSURQE (`--template DSURQE`)

- Files: downloaded from the Mouse Imaging Centre (Toronto),
  <https://www.mouseimaging.ca/repo/DSURQE_40micron/>.
- Licence: none stated in that repository.
- Cite the atlases it combines, as listed in its
  [notes](https://www.mouseimaging.ca/repo/DSURQE_40micron/notes_on_DSURQE_atlas):
  Dorr et al. 2008, Steadman et al. 2014, Ullmann et al. 2013 and Richards et
  al. 2011, with additions by Egan (2015, olfactory bulb) and Qiu (2016,
  medial amygdala and medial preoptic area).

### MBMv3 (`--template MBMv3`, in `spimquant/resources/tpl-MBMv3/`)

- Source: Marmoset Brain Mapping v3, <https://marmosetbrainmapping.org/>
  (NeuroImage, 2021).
- Licence: none stated on the project site; no licence file is distributed
  with these files.

### turone (`--template turone`, in `spimquant/resources/tpl-turone/`)

- Licence: NITRC "Free For Non-Commercial Use Only" and Non-Commercial
  Software License Agreement; full text in
  [`LICENSE.txt`](spimquant/resources/tpl-turone/LICENSE.txt).
- Cite (required by that licence): Barrière DA, et al. Brain orchestration of
  pregnancy and maternal behavior in mice: A longitudinal morphometric study.
  *NeuroImage* 230:117776, 2021.
  doi:[10.1016/j.neuroimage.2021.117776](https://doi.org/10.1016/j.neuroimage.2021.117776)

### MouseIn (`--register_to_mri`, in `spimquant/resources/tpl-MouseIn/`)

- Source: In Vivo MP2RAGE Templates of the C57Bl6/J Mouse Brain (Kim E,
  MacNicol E, Cash D), <https://osf.io/szyqe/>.
- Licence: the bundled [`LICENSE`](spimquant/resources/tpl-MouseIn/LICENSE)
  is CC-BY-SA-4.0; its `template_description.json` gives
  CC-BY-NC-SA-4.0. Follow the more restrictive (non-commercial) terms until
  this is resolved.

### Lightsheet cohort templates (`--via-template`)

Built with SPIMquant from lightsheet data; their atlases are ABAv3 atlases
warped to the cohort template, so the Allen terms under ABAv3 apply to them.

| Template | Files | Record licence |
|---|---|---|
| vachtchatyopro | [Zenodo 24200821](https://zenodo.org/records/24200821) | MIT |
| NeuN10 | [Zenodo 24202310](https://zenodo.org/records/24202310) | CC-BY-4.0 |
| YoPro99 | [Zenodo 24246603](https://zenodo.org/records/24246603) | MIT |
| Iba1sixty | [Zenodo 24568241](https://zenodo.org/records/24568241) | MIT |
| CD31 | Zenodo 24570359 | not publicly available |

## Model weights

### vesselFM (vessel segmentation)

- Weights: <https://huggingface.co/bwittmann/vesselFM> (`vesselFM_base.pt`),
  under the "vesselFM Open RAIL++-M" licence distributed with them: use
  "solely for research purposes" and "solely for non-commercial use", and its
  use-based restrictions must be passed on with any redistribution. Code
  (<https://github.com/bwittmann/vesselFM>): GPL-3.0.
- Cite: Wittmann B, Wattenberg Y, Amiranashvili T, Shit S, Menze B. vesselFM:
  A Foundation Model for Universal 3D Blood Vessel Segmentation. CVPR 2025,
  pp. 20874–20884.

### LANTERN (plaque segmentation)

- Weights: `apooladi/lantern-*` on Hugging Face (e.g.
  <https://huggingface.co/apooladi/lantern-abeta>), CC-BY-NC-4.0.

### ACE (`--seg_method acenuc`)

- Fine-tuned from the ACE weights distributed with MIRACL (GPL-3.0); the
  fine-tuned weights are not yet published.
- Cite: Attarpour A, et al. *Nature Methods*, 2025.
  doi:[10.1038/s41592-024-02583-1](https://doi.org/10.1038/s41592-024-02583-1)
