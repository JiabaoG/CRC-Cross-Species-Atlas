# Programme and orthologue production stages

## cNMF fits, K screening and repeatability

[Lineage parameters](../config/cNMF_lineage_method_parameters.tsv) record settings used in the historical fits and distinguish observed parameters from unresolved software defaults. [Programme decisions](../config/GEP_role_decision_evidence.tsv) document the frozen 65-programme catalogue and its 51 retained and 30 primary entries. The 51 include 30 primary, 4 secondary and 17 contextual programmes.

The extracts below contain the code portions of executed cells. Original notebooks, expression or usage matrices and study-level identifiers stay in their authorised locations. Excerpt headings give the producer notebook filename, zero-based cell position, executed cell number and one-based source lines. Each fit uses an anchor and four queries drawn from the same cohort. Historic environments and frozen input data are prerequisites for running the original workflow.

| Lineage | Observed screen and retained rank | Saved repeatability definition | Replay boundary |
|---|---|---|---|
| [TAM](../workflow/programmes/production/TAM_cNMF.md) | Anchor K4–20, 20 fits per K, then K9, K15 and K16 at 100 fits each. Final K16 with 50 fits for each of four additional draws, 300 cells capped per patient. | Hungarian assignment of full-spectrum Spearman. Use the same match for native patient-mean usage rank correlation and Top50 Jaccard. Summarise four comparisons by the median. | Installed cNMF 1.7.1 reported. Query-specific optimiser internals and the exact installation hash are missing. |
| [Fibroblast](../workflow/programmes/production/Fibroblast_cNMF.md) | Anchor K4–12, 50 fits per K, then K5/K7/K12 at 100 each. Final K7 with 50 fits on each query, 100 cells capped per patient. | Report unrestricted anchor-wise maximum spectra Spearman, allowing many-to-one matches. Use Hungarian matches for native patient-mean usage correlation and Top50 Jaccard. Summarise by the median. | Exact source-pool assignment, installed cNMF environment and fine/query optimiser details are incomplete. |
| [Epithelial](../workflow/programmes/production/Epithelial_cNMF.md) | Anchor K6–16 then K17–20, with 100 fits per K. Final K16 with 100 fits per query, 500 cells capped per patient and allocated across available specimens. | Hungarian assignment of full-spectrum Spearman. Match patient median of cell-normalised usage and Top50 Jaccard on the same pairs. Summarise by the median. | Installed cNMF package build, internal normalisation and unlogged optimiser arguments are unverified. |
| [T cell](../workflow/programmes/production/T_cell_cNMF.md) | Anchor K5–18, 50 fits per K. Candidate K11–14 reviewed. Final K13 with 100 fits per query, 150 cells capped per patient within CD4/CD8. | Hungarian assignment using Spearman on the shared gene axis. Match patient mean of cell-normalised usage and Top50 Jaccard. Summarise by the mean. | Installed cNMF 1.7.1 reported. The unique reason for selecting K13, query consensus arguments beyond recorded density and the installed source hash are unavailable. |
| [B cell](../workflow/programmes/production/B_cell_cNMF.md) | Each of five draws K4–12 at 30 fits per K, then K6/K7 at 100 per K. Final K7. Five draws cap each patient at 300 cells. | Hungarian assignment based on Pearson on the fixed HVG axis, then report Spearman for the assigned spectra. Pair the patient median of cell-normalised usage and Top50 Jaccard using those assignments. Summarise by the median. | Installed cNMF 1.7.1 reported. The precise K6/K7 decision rule, exact installed source hash and complete local 28-row matched-pair table are unavailable. |
| [Endothelial](../workflow/programmes/production/Endothelial_cNMF.md) | Anchor K3–12, 100 fits per K. K5–7 reviewed. Compare K6 and K7 across five draws with 100 fits, and retain K6. Draws cap patients at 75 cells. | Independent maximum spectra Spearman with reciprocal-best audit. No one-to-one assignment. The same pairs give patient median of cell-normalised usage correlation and gene-set overlap. Summarise by the mean. | Installed cNMF version and implicit normalisation and solver settings are unverified. |

[Matching and worker addendum](../workflow/programmes/production/fit_worker_and_repeatability_addendum.md) records the coarse TAM worker dispatch, the Fibroblast unconstrained metrics and the B-cell usage/Spearman reporting code. Staged cNMF preparation and combination code may rely on separately launched workers. Original worker shells, licensed upstream data and the exact cNMF installation are not bundled. No new fits were performed for this release.

## Functional annotation and enrichment

[Producer excerpts](../workflow/programmes/production/enrichment_producers.md) cover historical full-spectrum GSEA for TAM, Fibroblast, Epithelial, T-cell and Endothelial programmes and Enrichr ORA for B-cell signatures. The full retained set has 45 GSEA and 6 ORA programmes, with 171 observed programme–database branches and 239,782 pathway rows. Native historical output contributes 224,035 rows. The separate three-contextual TAM production run contributes 15,747 rows. Its [production entry](../workflow/programmes/tam_retained3/code/run_completion.py) is retained with recorded parameters.

- Historical prerank uses the complete human fitted gene axis, 1,000 permutations, a 10–500 intersected set size and effective seed 0. The T-cell producer retained a different fallback literal that was superseded before the saved execution.
- The B-cell producer uses the supplied 5,000-gene background, three named Enrichr libraries and independent Top50 and Top100 branches. Top50 is the primary branch. The historical remote library bytes and effective background recalculation are unverified.
- The current GMT snapshots and the historical run are not proven byte-identical. The recovered runtimes are incomplete for some lineages. Original GMT/report bytes and pathway libraries are not included. Obtain them under the applicable provider terms.
- Frozen programme roles, duplicate-free branch keys, observed term counts and result provenance can be checked without rerunning enrichment.

```sh
python workflow/programmes/production/validate_retained_enrichment.py --source-data "$RETAINED51_SOURCE_DATA"
```

Use the original authorised Source Data directory with its retained catalogue, per-programme summary, branch table, pathway file and category matrix. This read-only command reports checksums and counts. It passed on the frozen version, including the 663 programme–category combinations and eight unverified categories. It does not recreate the individual native GSEA or ORA results.

## Human–mouse orthologues

The [historical MGI notebook excerpts](../workflow/orthology/production/historical_mgi_notebook.md) implement strict bidirectional uniqueness before filtering for availability in exact feature axes. Historical code uses curated nomenclature aliases where confirmed. The [historical effective-lineage excerpts](../workflow/orthology/production/effective_lineage_axis_excerpts.md) then bind exact feature IDs, check historical signature membership, and require explicit approval for removing unavailable pairs. Effective backgrounds retain their original order for score replay.

The [local MGI CLI](../workflow/orthology/production/build_strict_mgi_background.py) is a path-parameterised adaptation of that parent-table rule. Supply a checksummed permitted MGI report, the historical Human and Mouse feature-symbol axes, the original orthology mouse-intersection symbols and the ordered, curated Human alias table when needed. Each feature file is a TSV with one unique nonmissing symbol per row in the gene_symbol column. Alias rows contain historical_human_symbol and current_human_symbol. The report is read from disk and the CLI performs no download.

```sh
python workflow/orthology/production/build_strict_mgi_background.py \
  --mgi-report "$MGI_REPORT" --mgi-report-sha256 "$MGI_SHA256" \
  --human-features "$HUMAN_FEATURES" --mouse-features "$MOUSE_FEATURES" \
  --mouse-intersection "$MOUSE_INTERSECTION" --approved-human-aliases "$ALIASES" --out "$OUT"
```

The reported historical global strict MGI count is 17,092, and the archived parent feature-restricted count is 13,587. The exact report release and full-file digest used historically are unresolved. The CLI reproduces the rule on supplied inputs and was tested on invented homology classes. It cannot establish identity to a contemporary report or recreate the six ordered effective backgrounds without their historical inputs and reviewed exclusions.

Downstream scoring already uses the exact frozen data tables and does not depend on rebuilding the MGI source. The 30 primary programmes span 1,500 ranked slots, of which 1,163 enter scoring. View the [scoring workflow](../workflow/scoring/README.md) for the scoreable definitions and three numerical kernels. cNMF spectra weights document the human discovery programmes. The effective rank-score signatures use equal member weights.
