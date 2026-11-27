# Workflow stages and inputs

Use the approved companion manifest to fetch files. Supply inputs as command-line paths or as the documented environment variables. The basename and order of frozen file families are part of their contracts.

| Stage | Candidate entry or evidence | Required inputs and result |
| --- | --- | --- |
| Input preparation | `workflow/preparation/assemble_complete_source_counts.py` and its two helpers. Use the `prepare` subcommand of `workflow/integration/human_windows/run_v2.py` for V2. | Source-authorised count groups, ordered source mappings, V1 roster and manifest, and the approved V2 pair removals. Produces bounded sparse union counts, the verified roster and training axis. |
| Quality control | `workflow/qc/README.md` | Use the Human gate and selected dataset-specific archives under workflow/qc/production/. Match their documented source stage; see the frozen pass roster. |
| Human scVI and UMAP | `workflow/integration/human_windows/run_v2.py` and `workflow/integration/human_linux/validate_rebuild.py` | Bound V1 lineage, 5,000-feature input snapshot and frozen cell metadata; a 30-dimensional saved representation, and graph/UMAP with recorded parameters. For graph QA use `--validate-only`. |
| Mouse scVI and annotations | `workflow/qc/README.md`, `workflow/annotation/build_master.py` | Use the frozen latent, annotation contract and ordered arrays. The builder writes and checks an exact CSR master with the frozen labels and UMAP. |
| Human cNMF and GEP roles | `config/cNMF_lineage_method_parameters.tsv`, `config/GEP_role_decision_evidence.tsv` | Read the six lineage-specific methods, documented seeds and input evidence, and 65 frozen programme decisions. See `workflow/programmes/README.md`. |
| Functional enrichment | `workflow/programmes/tam_retained3/code/run_completion.py --bundle /path/to/approved/bundle --output new-output --dry-run` | Use the unmodified authorised TAM completion bundle including the matching manifest, original config, spectra and three GMTs. Recorded parameters in this repository are for reading. |
| External human support | `workflow/external_support/replay_fig4.py --help` | Controlled T-cell score tables, B-cell counts and gene map, and approved roster evidence. The entry validates the V1 baseline before replaying the selected V2 branches. |
| Orthologues | `workflow/orthology/README.md` and `check_programmes` in the model replay | Frozen per-lineage ordered background and membership. The validation checks 1,500 ranked programme–gene positions and 1,163 effective entries. |
| Rank scoring and calibration | `workflow/scoring/README.md` | Six input branches, exact ordered backgrounds, membership and ref parameters. The three established rank/tie policies remain distinct. |
| Model comparison | `workflow/model_comparison/reproduce_frozen.py` | Approved frozen sample scores, reference constants, alternative outputs, and Figure 6 source tables. Outputs checked model medians, availability and a diagnostic SVG. |
| Alternative calibration | `workflow/calibration_sensitivity/run_cross_calibration.py --help` | Approved historical patient- and sample-level inputs, pilot archive and recorded sensitivity dependencies. It does not replace the primary rZ product. |
| Figures and Shiny | Module READMEs and the figure-to-code table | Frozen figure tables and optionally an approved app payload. Tracked final artwork can include separate author layout steps. |

Use the environment snapshot per stage. A single dependency list would conflate Windows GPU training, Linux graph generation, GSEA, Python scoring/figures and R Shiny. The tested portable scoring and figure environments are listed separately.

## Recovered producer documentation

- [Source QC and annotation producers](qc_integration_annotation_production.md) identify portable Python/R stages, exact label harmonisation, and the observed Mouse scVI graph and checkpoint boundary.
- [Programme producer and orthologue evidence](programmes_orthology_production.md) includes six lineage-specific cNMF histories, actual enrichment fragments, a frozen table validator and a guarded strict-MGI recovery entry.
- [Figures and external cohort support](figures_external_production.md) covers the recovered Figure 2–5 and S2–4 render/patch stages, original Figure 4 producer fragments and current manual artwork dependencies.
- [Historical implementation limits](Historical_implementation_limits.tsv) lists remaining unknown inputs and manual selections at each requested stage.
