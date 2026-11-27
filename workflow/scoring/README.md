# Mouse primary GEP scoring

These scripts reproduce the frozen mouse rank-scoring method for all 30 primary gene expression programmes (GEPs). The six lineage contracts preserve the published background order, signature membership, sample gates and fixed human-reference robust Z-score constants. The four RC2 lineages use the original stable ordinal kernels, TAM averages weights within ties, and B cells score at the average rank.

The three scoring kernels, reference parameters and matching rules retain the previously validated implementation. The implementation independently binds cell and sample identities and rejects non-finite calibrated values. The supporting regression tests generate artificial counts, orthologue pairs and sample records. Test data are created in a temporary directory and require no external downloads or study matrices. Follow the data access terms to obtain inputs for a study replay.

## Dependencies

Use Python 3.11–3.13 and install the pinned packages in a dedicated environment.

```sh
python -m pip install -r environments/scoring-requirements.txt
python -m unittest discover -s tests/scoring -p 'test_*.py' -v
```

Run these commands from the repository root. The synthetic tests cover the cutoff tie rules, retained zero scores, calibration and sample gating, full model summarisation and frozen input checks across all six lineages. The tested environment was Python 3.13.2 on macOS arm64. Minor cell-level float32 differences can occur across BLAS implementations.

## Replay on authorised inputs

Use a verified copy of the release, including the two bundled contracts. `config/frozen_contract.json` binds the original counts and `config/standardised_master_contract.json` binds the validated standardised master. An explicit `--lock` path must contain an exact copy of one of these contracts. A caller-generated digest or contract cannot substitute for the bundled authority. Use the matching resource directory with its locked files, original integer CSR counts in `X` and the complete authorised `Mouse_final_keyed_roster_and_all_UMAP.tsv.gz` roster. The roster is distributed separately under its access terms.

Preparation and scoring each verify the full canonical roster. Scoring independently joins the selected cells to the authoritative projection and checks the exact complete set for every selected sample. It compares the cell ID and matrix row, dataset, sample, model, tissue and both frozen annotations, then applies the established lineage and eligibility rules. The two counts files share the canonical roster digest and retain separate file identities. See the [data dictionary](DATA_DICTIONARY.md) for the projection and schemas. Model summaries report whether the selected records cover the full frozen tumour scope.

The example below passes paths through shell variables. Set `RESOURCE` to the authorised resource root, `ATLAS_ROSTER` to the complete authorised cell roster, `COUNTS_H5AD` to the matching counts file, `MODEL_UID` to the model key, and `WORK` to a new private output directory. Set `LOCK` to the bundled contract for the selected counts file. Both commands use the same authorised `ATLAS_ROSTER`.

```sh
python workflow/scoring/code/prepare_mouse_inputs.py \
  --resource "$RESOURCE" --lock "$LOCK" --atlas-roster "$ATLAS_ROSTER" \
  --model-uid "$MODEL_UID" --out "$WORK/inputs"
python workflow/scoring/code/recompute_gep.py \
  --resource "$RESOURCE" --lock "$LOCK" --counts "$COUNTS_H5AD" \
  --atlas-roster "$ATLAS_ROSTER" --cells "$WORK/inputs/mouse_cells.tsv.gz" \
  --samples "$WORK/inputs/mouse_samples.tsv" \
  --out "$WORK/scores" --verify-counts-sha
```

Formal acceptance uses `--verify-counts-sha` and requires a `FULL_SHA256_VERIFIED` receipt. A `STRUCTURE_ONLY` receipt records that the whole H5AD digest was not checked. Keep outputs containing cell and sample identifiers in the environment approved for those data. Model-level medians use available tumour sample records. An unavailable score carries a reason code and an `NA` value. A true zero is finite.

This module starts from bound counts and authorised metadata. The synthetic checks exercise the scoring workflow and its invariants. They do not establish whole-atlas retraining or permissions to release the source data. The full resource index distinguishes the frozen study assets from publication candidates.
