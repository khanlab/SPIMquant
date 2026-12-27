# Contributing

Bug reports, questions and pull requests are welcome at
<https://github.com/khanlab/SPIMquant>.

## Setup

```bash
git clone https://github.com/khanlab/SPIMquant.git
cd SPIMquant
pixi install -e dev
```

## Checks

CI (`.github/workflows/test.yml`) runs these on pull requests that are
ready for review, not on drafts; run them before opening one:

```bash
pixi run -e dev quality_check        # black, isort, snakefmt (quality_fix to fix)
pixi run -e dev test                 # unit tests of the workflow scripts (~6 min)
pixi run -e dev test-fast            # the same without the slow tests (~1 min)
pixi run -e dev test-cov             # with a coverage report (coverage.xml)
pixi run spimquant tests/bids_ds /tmp/out participant -n   # the workflow builds
```

To run the formatting checks on every commit, set up the pre-commit hooks
once; `git commit` then reformats staged files that need it (add them again
and commit):

```bash
pixi run -e dev pre-commit install
```

The dry runs in `.github/workflows/test.yml` cover the main options (MRI
registration, cohort templates, fibres, job groups for SLURM). A pull request
that adds an option should add a dry run that uses it.

## Code layout

| Path | Contents |
|---|---|
| `spimquant/run.py` | The BIDS App entry point (snakebids). |
| `spimquant/config/snakebids.yml` | CLI options (`parse_args`), defaults, templates. |
| `spimquant/workflow/Snakefile` | Configuration logic and the target rules of each analysis level. |
| `spimquant/workflow/rules/*.smk` | Rules, by stage. |
| `spimquant/workflow/scripts/` | Python scripts run by the rules. |
| `tests/` | Unit tests and the small test datasets. |
| `docs/` | This documentation. |

Rules write BIDS-style names with `bids()`; files kept for the user go under
the output directory (`root`), and temporary ones are marked `temp()`.
Resources (`mem_mb`, `runtime`) of heavy rules scale with the image size; see
[Running SPIMquant](usage/running.md#resources) for how to measure them.

## Test on real data

`tests/test_testdata.py` runs the whole participant level on a small real brain
(26 µm, 122 MB; [doi.org/10.5281/zenodo.25588128](https://doi.org/10.5281/zenodo.25588128))
and checks the registration, region volumes, plaque load, objects and vessels. It
needs about 25 minutes with 32 cores and a GPU, and 20 GB of memory. That is too
much for the CI runners, so it is skipped there. Run it before merging changes
to the workflow, and before a release:

```bash
curl -LO https://zenodo.org/records/25588129/files/spim-brain-26um_bids.zip
export SPIMQUANT_TESTDATA=$PWD
export SPIMQUANT_TESTDATA_CMD="pixi run -e gpu spimquant" SPIMQUANT_TESTDATA_ARGS="--gpu yes"
pixi run -e dev pytest tests/test_testdata.py -v
```

On a Slurm cluster, put the last three lines in a job script:

```bash
#!/bin/bash
#SBATCH --cpus-per-task=32 --mem=64G --gres=gpu:1 --time=2:00:00
```

Set `SPIMQUANT_TESTDATA_OUT` to a folder to keep the output and look at the
reports. A second run continues from that output, so use a new folder to test
everything again.

## Documentation

Most reference pages are generated from the code when the docs are built:
the command-line reference from the parser, the templates and configuration
keys from `spimquant/config/snakebids.yml`, and the output files and
workflow graphs from dry runs of the test dataset. What you need to do when
you change the workflow:

| You changed | Do |
|---|---|
| A CLI option or its help text | Give the option a `group:` from `parse_args_groups` in `snakebids.yml`; the [command-line reference](reference/cli.md) and `--help` are built from it. Write help text for users, with units and the default. |
| A config key without a CLI option | Put a comment above it in `snakebids.yml`; it becomes the description in the [configuration reference](reference/config.md). |
| Rules or output files | Nothing to commit: the output list and workflow graphs are made from dry runs on every docs build. Run `pixi run docs-introspect` to refresh them locally. On a pull request, the summary of the CI `docs` job lists the outputs and rules it adds, removes or changes. |
| A new output suffix, folder, template or analysis level | Describe it in `docs/gen/descriptions.yml`. `pixi run -e docs docs-check` lists what is missing; CI runs it too. |
| A new optional output | Add a scenario that turns it on to `docs/gen/scenarios.yml`, then as above. |
| QC reports or figures | Refresh the [example outputs](examples/index.md) from a full-resolution run: see `AGENTS.md`. |
| Behaviour described in a guide | Update the guide (`docs/howto/`, `docs/usage/`). |

Build and preview the site with:

```bash
pixi run -e docs docs-serve    # http://127.0.0.1:8000
pixi run -e docs docs-build    # strict: fails on broken links
```

Write as in the existing pages: say what an option does, to which files, with
the numbers a user needs. No marketing adjectives, no restating headings.
