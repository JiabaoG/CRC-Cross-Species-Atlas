# Mouse GEP replay data dictionary

## Input data

| File/argument | Keys | Matrix/fields and meaning |
|---|---|---|
| Bundled lock | Byte identity to one approved contract | Binds file bytes, shape, both H5AD axes, authoritative roster digest, frozen resource hashes, lineage rules and reference parameters. Use the production or standardised-master contract as applicable. |
| Full authoritative roster (`--atlas-roster`) | Matrix row and unique cell ID | All 315,460 frozen rows in matrix order, covering all 76 bound samples. See the canonical projection below. Both counts contracts share this roster. |
| Counts H5AD | `obs` cell ID × `var` gene ID | `/X` CSR nonnegative integer raw counts. `/obs/_index` binds roster row index to cell ID. `/var/_index` binds to the frozen 18,796 Ensembl gene IDs in position order. |
| `mouse_cells.tsv.gz` | `cell_id` or `atlas_row_0based` | Full selected records with cell ID and row position, dataset/sample/model/tissue keys, frozen major/detailed labels, `sample_group_key`, and `projection_cell_lineage`. Blank lineage means no score under the frozen six rules. |
| `mouse_samples.tsv` | `sample_uid`, `sample_group_key` | `dataset_uid`, `model_uid`, `tissue_status`, `n_retained_cells`, `treatment_status`, `condition`, `timepoint`, `implantation_site`. The latter four were unpopulated for this frozen scoring grouping and appear as `UNKNOWN`. |
| Mouse feature axis | `feature_index_0based`, `gene_id` | Unique Ensembl ID, exact Mouse gene symbol and original matrix order. |
| Effective background TSVs | `lineage` (path) and background table row | Human and Mouse gene pair with `pair_id`. A pair ID identifies an orthologue pair. The row position determines ranking column order. |
| Effective signature and Top50 membership TSVs | `lineage`, `GEP`, `rank` | Original human gene, projected Mouse symbol where mapped, frozen inclusion and reason. Role, `signature_TopN`, `max_rank` and equal weighting are frozen. |
| Human calibration parameters | `lineage`, `GEP` | `eligible_human_patients`, `human_reference_median`, `unscaled_MAD`, `MAD_multiplier`, `robust_scale`, `scale_rule`, `scale_method`, `raw_version`, `reference_provenance`. The driver reads center and scale and validates raw version. |
| Figure 6 model mapping | `model_uid` | Frozen dataset, model identity, and number of source tumour sample records. |

The authority is the release-bound full cell roster. Its canonical SHA256 covers these eight TSV fields in order: `atlas_row_0based`, `cell_id`, `dataset_uid`, `sample_uid`, `model_uid`, `tissue_status`, `major_cell_type`, `detailed_cell_type`. Each full matrix row is serialized as a compact UTF-8 JSON array of eight strings with no ASCII escaping of Unicode, followed by LF. Rows follow their zero-based matrix positions. Extra display or coordinate columns and gzip container details are outside this projection. The expected digest lives in the approved release locks. Scoring compares the submitted IDs and all eight values to the exact selected-sample projection.

`sample_group_key` is the first 20 hex characters of SHA256 over the original JSON-encoded eight-value list in this order. `dataset_uid`, `sample_uid`, `model_uid`, `tissue_status`, `treatment_status`, `condition`, `timepoint`, `implantation_site`. With the last four set to `UNKNOWN`, the frozen 76 keys match their production score rows.

## Scoring outputs

| File | Keys | Values |
|---|---|---|
| `signature_coverage.tsv` | `lineage`, `GEP` | `top50_slots`, effective background size, `effective_signature_n`, exclusions, `weight_per_signature_gene`, score version. |
| `signature_feature_matching.tsv` | `lineage`, `GEP`, human `rank` | All 1,500 slots, mapping, effective status, ordered background position, Mouse feature ID, fixed weight and missing/exclusion reason. |
| `cell_scores.tsv.gz` | `cell_id`, `sample_uid`, `lineage`, `GEP` | Original raw score with float32 provenance, positive background detection count, positive signature detection count. Created inside `WORK` only. |
| `sample_scores.tsv` | `lineage`, `GEP`, `sample_uid` | Sample group key and frozen metadata, scored lineage cell count, technical eligibility, `raw_score` (median), `detection_complexity` (median number of detected effective-background genes), calibrated rZ, availability, true zero and reason. |
| `model_summary.tsv` | `model_uid`, `lineage`, `GEP` | Number of supplied and frozen tumour sample records, full/partial scope, record counts with raw/eligible/calibrated scores, exact available sample UID set, unavailable reasons, median of available rZ. |
| `run_receipt.json` | Run-level | Selected and scored cell counts, bytes and optional H5AD SHA read, checksums of selection files and lock, canonical authoritative roster SHA256, `counts_validation`, runtime dependencies, bounded source rows read, output coverage. |

`AVAILABLE` indicates a finite calibrated score. `BELOW_TECHNICAL_COUNT_GATE` retains a raw median. `NO_SCORED_LINEAGE_RECORD` has no raw score or grouping key on the sample–GEP output row. `INVALID_HUMAN_REFERENCE_SCALE` and `NONFINITE_RAW_SCORE` are unavailable states with invalid calibration inputs. `NONFINITE_CALIBRATED_SCORE` denotes a non-finite rZ after the established input and scale checks. It has an `NA` calibrated value and is unavailable. Explicit numeric 0 denotes a measured score of zero. Missing value is encoded as `NA`. In Figure 6, `n_source_sample_records` counts the sample records with lineage raw scores, while `n_figure6_tumor_records` counts all tumour records in scope.

`counts_validation` is `FULL_SHA256_VERIFIED` when the entire H5AD matches the locked SHA256. In `STRUCTURE_ONLY` mode the receipt's `full_counts_SHA256_checked` is null. File size, CSR structure, locked axes and roster checks still apply. Use full SHA256 mode for formal reproducibility acceptance.

## Validation summaries

- `cell_comparison_by_GEP.tsv` reports aggregate errors and exact membership, depth, signature detection and zero status across cell positions. It contains no cell identifiers.
- `sample_comparison.tsv` and `model_comparison.tsv` compare key-level frozen and recomputed values, numerical errors and the availability masks. Model rows additionally check source-data coverage and contributor keys.
- `verification.json` aggregates the comparison and records tolerances. `rc2_runtime_diagnostic` describes the bitwise local original-vs-port check and the archived Linux comparison.
- `Frozen_scoring_and_reference_contract_30.tsv` provides the 30 programme memberships counts, production version, minimum sample gate and applied reference constants in one indexed file.
