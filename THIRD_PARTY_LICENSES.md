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

- Files: [Zenodo 25060743](https://doi.org/10.5281/zenodo.25060743),
  CC-BY-NC-4.0, prepared for SPIMquant from the Allen Mouse Brain Common
  Coordinate Framework v3 (CCFv3), with grouped parcellations by Amr Eed.
  (The first version, Zenodo 18906782, was listed as CC-BY-4.0, which the
  Allen terms below do not allow.)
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

- Files: not distributed with SPIMquant. They are downloaded at run time from
  the Mouse Imaging Centre (Toronto),
  <https://www.mouseimaging.ca/repo/DSURQE_40micron/>, and the label table is
  generated from them during the run.
- Licence: no licence file is provided with the atlas. See
  <https://www.mouseimaging.ca/research/mouse_atlas.html>.
- Cite: Dorr AE, Lerch JP, Spring S, Kabani N, Henkelman RM. High resolution
  three dimensional brain atlas using an average magnetic resonance image of
  40 adult C57Bl/6j mice. *NeuroImage* 42(1):60–69, 2008. The atlas also
  combines Steadman et al. 2014, Ullmann et al. 2013 and Richards et al. 2011,
  with additions by Egan (2015) and Qiu (2016); see its
  [notes](https://www.mouseimaging.ca/repo/DSURQE_40micron/notes_on_DSURQE_atlas).

### MBMv3 (`--template MBMv3`, in `spimquant/resources/tpl-MBMv3/`)

- Source: Marmoset Brain Mapping v3, <https://marmosetbrainmapping.org/>
  (NeuroImage, 2021).
- Licence: [CC-BY-NC-SA-4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/),
  per the project site: resources made public on MarmosetBrainMapping.org may
  be shared, used and modified with attribution to the Marmoset Brain Mapping
  Project and a link to <https://marmosetbrainmapping.org/>. Non-commercial
  use only; modified versions must use the same licence.
- Cite the Marmoset Brain Mapping publications in work that uses these files.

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
- Licence: [CC-BY-NC-SA-4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/),
  as given in the template's TemplateFlow description
  (`template_description.json`). The bundled
  [`LICENSE`](spimquant/resources/tpl-MouseIn/LICENSE) file copied from OSF
  says CC-BY-SA-4.0; the TemplateFlow licence is the one followed here.

### Lightsheet cohort templates (`--via-template`)

Built with SPIMquant from lightsheet data. Their atlases are ABAv3 atlases
warped to the cohort template, derived from the Allen CCFv3, so the Allen
terms under ABAv3 apply and the records are CC-BY-NC-4.0. (Earlier versions
were listed as MIT or CC-BY-4.0.)

| Template | Files | Record licence |
|---|---|---|
| vachtchatyopro | [Zenodo 25060744](https://doi.org/10.5281/zenodo.25060744) | CC-BY-NC-4.0 |
| NeuN10 | [Zenodo 25060751](https://doi.org/10.5281/zenodo.25060751) | CC-BY-NC-4.0 |
| YoPro99 | [Zenodo 25060754](https://doi.org/10.5281/zenodo.25060754) | CC-BY-NC-4.0 |
| Iba1sixty | [Zenodo 25060755](https://doi.org/10.5281/zenodo.25060755) | CC-BY-NC-4.0 |
| CD31 | [Zenodo 25060757](https://doi.org/10.5281/zenodo.25060757) | CC-BY-NC-4.0 |

New cohort templates exported with `cohort_template_export` contain the same
Allen-derived atlases: give their Zenodo records a non-commercial licence
such as CC-BY-NC-4.0.

## Model weights

### vesselFM (vessel segmentation)

- Weights: <https://huggingface.co/bwittmann/vesselFM> (`vesselFM_all.pt`),
  under the "vesselFM Research and Noncommercial Model License" distributed
  with them (based on OpenRAIL++-M): no use for purposes other than research or
  for commercial purposes, which also applies to the outputs, and these
  restrictions must be passed on with any redistribution. Code
  (<https://github.com/bwittmann/vesselFM>): GPL-3.0.
- Cite: Wittmann B, Wattenberg Y, Amiranashvili T, Shit S, Menze B. vesselFM:
  A Foundation Model for Universal 3D Blood Vessel Segmentation. CVPR 2025,
  pp. 20874–20884.

### LANTERN (plaque segmentation)

- Weights: `apooladi/lantern-*` on Hugging Face (e.g.
  <https://huggingface.co/apooladi/lantern-abeta>), CC-BY-NC-4.0.

### CellSeg3D (`--seg_method cellseg3d+<variant>`)

- Weights: <https://huggingface.co/C-Achard/cellseg3d>, MIT. Code:
  <https://github.com/AdaptiveMotorControlLab/CellSeg3D>, MIT; the WNet3D
  encoder is vendored in `spimquant/workflow/scripts/cellseg3d_arch.py`, with
  its licence.
- Cite: Achard C, et al. CellSeg3D, Self-supervised 3D cell segmentation for
  fluorescence microscopy. eLife (2025). doi:10.7554/eLife.99848

### ACE (`--seg_method acenuc`)

- Fine-tuned from the ACE weights distributed with MIRACL (GPL-3.0); the
  fine-tuned weights are not yet published.
- Cite: Attarpour A, et al. *Nature Methods*, 2025.
  doi:[10.1038/s41592-024-02583-1](https://doi.org/10.1038/s41592-024-02583-1)

### TRAILMAP (`--seg_method trailmap`)

- Weights: <https://huggingface.co/dfriedma/trailmap>
  (`AXON_model_210409.hdf5`), MIT; code
  (<https://github.com/albert597/TRAILMAP>): MIT.
- Cite: Friedmann D, et al. Mapping mesoscale axonal projections in the mouse
  brain using a 3D convolutional network. *PNAS* 117(20):11068–11075, 2020.
  doi:[10.1073/pnas.1918465117](https://doi.org/10.1073/pnas.1918465117)
