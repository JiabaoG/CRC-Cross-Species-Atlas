# CRC Cross-Species Single-Cell Atlas

## Overview

This repository accompanies the colorectal cancer atlas manuscript. It binds analysis code and author-verified manuscript figures to the study's human and mouse single-cell resources, orthologue mappings, and gene expression programmes (GEPs). The discovery catalogue contains 65 candidate GEPs, of which 51 were retained and 30 are primary. All 30 primary mouse programmes use a fixed human-reference robust Z-score for the main model comparison. Detection-complexity-matched percentiles are separate sensitivity results.

## Data access

The companion data archive is reserved on Zenodo under DOI [10.5281/zenodo.24578875](https://doi.org/10.5281/zenodo.24578875). The record is awaiting publication. Its files and access conditions will be available through the record when released. Use the companion resource manifest to identify files by name, dimensions, version and SHA256. Access to upstream inputs and linked metadata remains subject to their applicable terms.

| Use | Required resources |
| --- | --- |
| Browse or analyse the atlas | Deduplicated Human V2 standardised atlas (914,305 cells × 84,522 features) or Mouse standardised master (315,460 × 18,796), plus the release-matched data dictionary and sidecars. Both masters store original sparse CSR counts, validated cell-type annotations and UMAP coordinates. The human source feature map distinguishes unmeasured features from observed zero counts. |
| Replay mouse GEP scoring | The exact mouse CSR counts object and its approved bundled input lock. Supply the full authoritative atlas roster and bound sample metadata, the ordered mouse feature axis, six ordered orthologue backgrounds and effective signatures, 1,500 Top50 slots, model keys and fixed calibration references. The default lock is for the original production counts. For the standardised master, use the bundled master-specific lock and its matched sidecars. |
| Recreate historical fitting | Recover the source matrices, ordered feature maps, original and retained cell rosters, and fit-specific environment and parameter records. The standardised masters serve downstream use. Historical fit input is separately versioned, including the Human V1 input and V2 5,000-feature training snapshot. The Mouse fit invocation and checkpoint-to-latent conversion remain incompletely documented. |
| Verify the main result or draw figures | Use the manuscript data tables and plot-specific input families identified in the companion Data Records and the [figure map](Figure_to_code_mapping.tsv). Patient-level observations, complete MC38 derivatives and live browser payloads require separate approval. |

There are no study count matrices or participant-level test fixtures in this repository. Keep outputs derived from authorised input in its approved environment.

## Installation

Create a separate environment for the task you plan to run. For mouse scoring, the tested macOS arm64 environment used Python 3.13.2 and NumPy 2.2.6, SciPy 1.15.3, h5py 3.14.0, pandas 2.2.3 and tqdm 4.70.1.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r environments/scoring-requirements.txt
```

Fixed-rZ replay was tested with Python 3.13.2 and uses the standard library. Checks for the Figure 6 and Human S1a–b renderers used Python 3.12.14 and [the figure requirements](environments/figures_requirements.txt). Additional archival renderers declare their plotting dependencies in the module notes. Historical Windows GPU training and Linux graph computation have separate [environment records](environments/). Those records describe the original runs and are not a common environment lock for the entire repository.

## Quick start

Run from the repository root. The repository tests use synthetic fixtures.

```bash
python -m unittest discover -s tests/scoring -p 'test_*.py' -v
```

**Mouse scoring scope.** `recompute_gep.py` reproduces the manuscript scoring procedure on the original counts or the validated standardised master. Use the corresponding bundled lock and the full authoritative roster in both commands. A supplied `--lock` must match one of the verified release locks byte for byte. Each command independently checks the full roster against the lock's canonical digest. The scorer also verifies the exact retained cell set and authoritative identity fields for each selected sample. The [synthetic CLI tests](tests/scoring/test_scoring_cli.py) exercise these checks with separately bound fixtures. Independent new cohorts are outside the release contract.

- **Matrix and axis.** Supply H5AD CSR raw counts with the locked shape, byte size and complete ordered `obs` and `var` axes. The supplied lock binds the original 315,460 × 18,796 object. The ordered mouse feature table must match the Ensembl IDs and their one-to-one gene-symbol mapping. `--verify-counts-sha` additionally checks the entire H5AD against its locked digest.
- **Scoring resources.** Supply the six locked, ordered orthologue backgrounds and matching effective signatures, including all 30 programmes, 1,500 Top50 positions and 1,163 effective programme–gene memberships. The fixed human reference and lineage eligibility rules remain unchanged.
- **Sample records.** Prepare `mouse_cells.tsv.gz` and `mouse_samples.tsv` from the full authoritative roster and the bound sample metadata. Every selected sample must have the exact retained cells. Matrix row, cell ID, dataset, sample, model, tissue and the reference major and detailed annotations must agree with the authority. The scoring lineage is checked against the recorded lineage selection rules. See the [scoring data dictionary](workflow/scoring/DATA_DICTIONARY.md) for field definitions.

For an authorised replay, set **B_RESOURCE** to the root containing the matching `data/` tree, **COUNTS_H5AD** to its bound CSR counts file, **ATLAS_ROSTER** to the complete keyed roster, **MODEL_UID** to a model key from the model mapping, **LOCK** to the matching JSON input contract, and **WORK** to a new private output location. For original counts use `workflow/scoring/config/frozen_contract.json`. For the standardised master use `workflow/scoring/config/standardised_master_contract.json` and the matched resource. Both contracts bind the same canonical reference roster.

```bash
python workflow/scoring/code/prepare_mouse_inputs.py \
  --resource "$B_RESOURCE" --lock "$LOCK" --atlas-roster "$ATLAS_ROSTER" \
  --model-uid "$MODEL_UID" --out "$WORK/inputs"

python workflow/scoring/code/recompute_gep.py \
  --resource "$B_RESOURCE" --lock "$LOCK" --counts "$COUNTS_H5AD" \
  --atlas-roster "$ATLAS_ROSTER" \
  --cells "$WORK/inputs/mouse_cells.tsv.gz" \
  --samples "$WORK/inputs/mouse_samples.tsv" \
  --out "$WORK/scores" --verify-counts-sha
```

The replay writes `signature_coverage.tsv`, `signature_feature_matching.tsv`, `cell_scores.tsv.gz`, `sample_scores.tsv`, `model_summary.tsv` and `run_receipt.json`. NA values retain their eligibility or failure reason. The [scoring data dictionary](workflow/scoring/DATA_DICTIONARY.md) gives keys, units, gates and output schemas. Formal replay requires `--verify-counts-sha`, which reads the full H5AD and records `FULL_SHA256_VERIFIED`. Without it, the receipt records `STRUCTURE_ONLY` and retains all structural and authoritative roster checks.

For a lightweight replay of the main calibration, set **A_DATA** to the authorised `data/` directory with `scores/`, `orthology/` and `figures/Figure6/`. Use a new output directory. The script starts from the archived sample summaries and reference constants.

```bash
python workflow/model_comparison/reproduce_frozen.py \
  --data "$A_DATA" --out "$WORK/fixed-rz-replay"
```

This writes `model_medians_rebuilt.tsv`, `model_coverage_rebuilt.tsv`, `Figure6c_replay.svg` and `verification.json`. It verifies the established keys, eligibility, calibration and model summaries.

## Analysis workflow

See the [stage and input guide](docs/Workflow_scope.md). Data preparation and quality control bind observations and features by their source keys. The integration and annotation records distinguish historically executed code, source labels, curated cell type mappings and display-only aliases. Historical cNMF code and decisions are documented by lineage. Mouse scoring preserves the three distinct rank-tie implementations. Fixed human reference constants and the original sample gates remain part of the frozen contract. Human and mouse access permissions are recorded per asset.


The supplementary producer notes cover [QC, Mouse integration and annotations](docs/qc_integration_annotation_production.md), [cNMF, enrichment and orthologues](docs/programmes_orthology_production.md), and [Figure 2–5/S2–4 and external support](docs/figures_external_production.md). The [historical implementation limits](docs/Historical_implementation_limits.tsv) list unavailable or manual steps.

## Reproducing manuscript figures

Use [Figure_to_code_mapping.tsv](Figure_to_code_mapping.tsv) to match current manuscript PDFs to panel-specific inputs, production code and candidate entries. For exact author layouts, use the manuscript PDFs and their archived layout records.

- **Figure 6.** A standalone command renders the audited three-panel producer PDF and PNG from the SHA256-bound source bundle. It uses the archived reference PDF for colour and geometry, with locally installed, authorised Arial fonts and Poppler. The later Illustrator layout is tracked separately.
- **Human S1a–b.** The standalone `--human-only` command renders both panels from the archived S1 marker-summary bundle and locally installed, authorised Arial fonts. It requires no archived panel PDF.
- **Mouse S1c.** The manuscript assembly takes the approved archived Mouse vector PDF and its companion PNG, then combines them with the rendered Human panels. That assembly preserves the accepted Mouse artwork.

See the [figure renderer instructions](workflow/figures/README.md) for commands and asset requirements. The figure map records additional recovered producers and manual steps. For Figure 4b, six T-cell programmes underwent a targeted V2 replay and the other 21 non-B programmes retain their previously verified values after input-membership and plotted-value checks. Figure 4c records the three paired B-cell-state validation contrasts separately.

## Validation and limitations

[Reproducibility_status.tsv](Reproducibility_status.tsv) distinguishes prior production evidence, verified entry points, syntax and CLI checks, synthetic tests and the remaining missing inputs. The fixed-rZ A-level replay checks the archived sample and model tables. The B-level mouse scorer has a prior controlled BA end-to-end validation. The repository tests exercise the same portable kernels with synthetic data. Compatible source bundles are required for approved real-data replay. The Mouse 57-batch scVI fit invocation, its direct checkpoint-to-latent binding and the exact historical MGI release remain unverified. See the [historical implementation limits](docs/Historical_implementation_limits.tsv) for other missing inputs and manual steps. A full run from sequencing reads or a complete replay of every historical discovery and layout operation has not been verified.

Some historical Figure 2 and Figure 4 assembly artefacts and their dependent archive test are not included. Access requires separate authorisation. The archive entries are documented in [Figure_to_code_mapping.tsv](Figure_to_code_mapping.tsv).

## Interactive atlas

See the [Shiny instructions](workflow/shiny/README.md) for the code-only application and the approved local aggregate-payload interface. The application dependencies were tested with R 4.5.1, shiny 1.13.0, jsonlite 2.0.0, digest 0.6.39, htmltools 0.5.9 and httpuv 1.6.16. Install the listed R packages in an isolated library. Check the versions against [the environment snapshot](environments/shiny-environment.tsv). Use approved release archives if the packages from your configured repository differ from the observed versions.

```bash
Rscript -e 'install.packages(c("shiny", "jsonlite", "digest", "htmltools", "httpuv"))'
```

The code-only application implements the verified atlas interface. The private browser data and the study-specific payload require separate authorisation.

## Citation and licence

The project code is available for inspection. Copyright ownership and permission for a software reuse licence are awaiting author confirmation. A software archive DOI and the complete citation details will be added when available. Cite the companion data record and the corresponding software archive.

External software and reference resources retain their own terms. The historical upstream CRC atlas code is referenced at [revision 82c15ecc](https://github.com/icbi-lab/crc-atlas/tree/82c15ecc2ea36baa0c4cffe8818bf58e21dcfc48), which carries the [BSD 3-Clause Clear licence](https://github.com/icbi-lab/crc-atlas/blob/82c15ecc2ea36baa0c4cffe8818bf58e21dcfc48/LICENSE). The upstream repository and dependency distributions are obtained separately. The environment records identify the external packages used in the recorded analyses. Data, reference gene sets and locally installed fonts remain subject to their applicable licences and access conditions.
