"""Assemble Figure 4a V2 plotting tables from the certified V1/V2 census.

This script reconciles the published census and sample ledger without
re-running annotation, eligibility sensitivity analyses or GEP scoring.
"""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


STUDY_FILE = "Figure4A_study_lineage_counts_verified.tsv"
COHORT_FILE = "Figure4_external_cohort_counts_verified.tsv"
SAMPLE_FILE = "Figure4_eligible_sample_support_verified.tsv"
ATLAS_FILE = "Figure4_Human_V2_atlas_summary.tsv"
OUT_VERSION = "Human V2 main: retained verified Joanito KUL5 records"
SOURCE_VERSION = (
    "Frozen Figure 4 V1 plotting inputs reconciled to "
    "Human_External_dedup_sensitivity_20261124/Figure4a_before_after.tsv"
)
STATUS_NO_RECORDS = "NO_ELIGIBLE_RECORDS_NOT_BIOLOGICAL_ZERO"


def read_tsv(path, **kwargs):
    return pd.read_csv(path, sep="\t", keep_default_na=False, **kwargs)


def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def scope_estimates(samples, scope):
    within_study = scope == "study"
    fields = ["lineage", "study_id"] if within_study else ["lineage"]
    estimates = samples.groupby(fields, sort=False).agg(
        unique_patient_ids=("patient_uid", "nunique"),
        samples=("sample_uid", "nunique"),
        cells=("n_lineage_cells", "sum"),
    )
    if not within_study:
        study_patient = samples[["lineage", "study_id", "patient_uid"]].drop_duplicates()
        estimates["study_patient_combinations"] = study_patient.groupby("lineage").size()
        estimates["studies"] = samples.groupby("lineage")["study_id"].nunique()
        estimates["datasets"] = samples.groupby("lineage")["dataset"].nunique()
    return estimates


def atlas_reconciliation(dedup, atlas):
    manifest = read_tsv(
        dedup / "Deduplicated_cell_manifest.tsv.gz",
        usecols=["cell_id", "dataset", "keep_v2_main", "duplicate_component_id", "paired_source_cell_ids"],
    )
    assert len(manifest) == 606747 and manifest.cell_id.is_unique
    kept = manifest.keep_v2_main.eq(1)
    excluded = manifest.loc[~kept]
    assert len(excluded) == 3916
    assert excluded.duplicate_component_id.is_unique and (excluded.duplicate_component_id != "").all()
    assert excluded.dataset.eq("Borras_2023_KUL5_CD45Pos").all()
    assert excluded.paired_source_cell_ids.str.startswith("Joanito_2022_KUL5-").all()
    assert excluded.paired_source_cell_ids.isin(manifest.loc[kept, "cell_id"]).all()
    frozen = read_tsv(atlas / "Human_final_annotations_V2.tsv.gz", usecols=["cell_id", "source", "dataset"])
    assert len(frozen) == 914305 and frozen.cell_id.is_unique
    assert frozen.source.value_counts().to_dict() == {"external": 602831, "human": 311474}
    external = frozen.loc[frozen.source == "external", ["cell_id", "dataset"]]
    assert set(external.cell_id) == set(manifest.loc[kept, "cell_id"])
    assert external.dataset.nunique() == 21 and frozen.dataset.nunique() == 25
    receipts = read_tsv(atlas / "Human_cohort_counts_V2.tsv").set_index("cohort")
    assert (receipts.loc["External", ["n_cells_V1", "n_cells_V2"]].tolist() ==
            [len(manifest), len(external)])
    assert receipts.loc["Discovery", ["n_cells_V1", "n_cells_V2"]].tolist() == [311474, 311474]
    return pd.DataFrame([
        {"scope": "Human atlas", "V1_cells": 918221, "V2_cells": 914305, "V2_minus_V1": -3916,
         "displayed_in_panel_a": False},
        {"scope": "Discovery", "V1_cells": 311474, "V2_cells": 311474, "V2_minus_V1": 0,
         "displayed_in_panel_a": False},
        {"scope": "External cohort", "V1_cells": 606747, "V2_cells": 602831, "V2_minus_V1": -3916,
         "displayed_in_panel_a": False},
    ])


def prepare_panel_a(project, out, lost_sample_suffix):
    old = project / "Figure4_final_review_20261117" / "Source_Data"
    dedup = project / "Human_External_dedup_sensitivity_20261124"
    atlas = project / "Human_scVI_V2_validation_20261124"
    v1_study = read_tsv(old / STUDY_FILE)
    v1_cohort = read_tsv(old / COHORT_FILE)
    v1_sample = read_tsv(old / SAMPLE_FILE)
    touched = read_tsv(dedup / ".work" / "Figure4a_touched_sample_cells.tsv")
    census = read_tsv(dedup / "Figure4a_before_after.tsv")
    atlas_summary = atlas_reconciliation(dedup, atlas)
    sample_key = ["lineage", "sample_uid", "dataset", "study_id", "patient_uid"]
    cohort_key = ["lineage"]
    study_key = ["lineage", "study_id"]
    count_fields = {
        "unique_patient_ids": "patients",
        "samples": "sample_records",
        "cells": "cells",
    }
    assert len(v1_sample) == 1213 and not v1_sample.duplicated(sample_key).any()
    assert len(v1_study) == 102 and not v1_study.duplicated(study_key).any()
    assert len(v1_cohort) == 6 and not v1_cohort.duplicated(cohort_key).any()
    assert len(census) == len(v1_study) + len(v1_cohort)
    assert ((touched.v1_cells >= 10) == touched.v1_eligible).all()
    assert ((touched.v2_main_cells >= 10) == touched.v2_main_eligible).all()
    assert not touched.duplicated(sample_key).any()
    affected = touched[touched.v1_cells != touched.v2_main_cells]
    updated_sample = v1_sample.merge(
        affected[sample_key + ["v1_cells", "v2_main_cells", "v1_eligible", "v2_main_eligible"]],
        how="left", on=sample_key, validate="one_to_one",
    )
    joined = updated_sample.v1_cells.notna()
    assert (updated_sample.loc[joined, "n_lineage_cells"] == updated_sample.loc[joined, "v1_cells"]).all()
    assert joined.sum() == affected.v1_eligible.sum()
    assert not (affected.v2_main_eligible & ~affected.v1_eligible).any()
    lost = updated_sample.loc[joined & updated_sample.v2_main_eligible.eq(False)]
    assert len(lost) == 1
    assert lost.iloc[0]["lineage"] == "B cell"
    assert str(lost.iloc[0]["sample_uid"]).endswith(lost_sample_suffix)
    assert lost.iloc[0]["v1_cells"] == 10 and lost.iloc[0]["v2_main_cells"] == 8
    updated_sample.loc[joined, "n_lineage_cells"] = updated_sample.loc[joined, "v2_main_cells"].astype(int)
    updated_sample = updated_sample.loc[~updated_sample.index.isin(lost.index), v1_sample.columns]
    assert updated_sample.n_lineage_cells.min() >= 10 and len(updated_sample) == 1212
    updated_sample["source_version"] = OUT_VERSION
    updated_sample["verification_status"] = "VERIFIED"
    updated_sample["reason"] = "V2 main census reconciled against the certified sample-level gate effects"
    assert updated_sample.eligible_ge10.all()

    results = {}
    comparison = []
    for scope, v1_table, keys in (
        ("study", v1_study, study_key),
        ("cohort", v1_cohort, cohort_key),
    ):
        reference = census.loc[census.scope == scope].set_index(keys)
        originals = v1_table.set_index(keys)
        assert set(reference.index) == set(originals.index)
        reference = reference.reindex(originals.index)
        v2_table = originals.copy()
        orig = scope_estimates(v1_sample, scope).reindex(originals.index, fill_value=0)
        target = scope_estimates(updated_sample, scope).reindex(originals.index, fill_value=0)
        fields = count_fields if scope == "study" else count_fields | {
            "study_patient_combinations": "study_patient_memberships",
        }
        for published_name, audit_name in fields.items():
            assert orig[published_name].equals(originals[published_name])
            assert orig[published_name].equals(reference["v1_" + audit_name])
            assert target[published_name].equals(reference["v2_main_" + audit_name])
            v2_table[published_name] = reference["v2_main_" + audit_name]
            for idx, n_v1 in originals[published_name].items():
                lineage, study = idx if scope == "study" else (idx, "ALL")
                n_v2 = int(v2_table.loc[idx, published_name])
                comparison.append({
                    "panel": "4a", "scope": scope, "lineage": lineage, "study_id": study,
                    "metric": published_name, "V1": int(n_v1), "V2": n_v2, "V2_minus_V1": n_v2 - int(n_v1),
                    "shown_in_panel_a": (published_name == "unique_patient_ids" if scope == "study"
                                          else published_name != "study_patient_combinations"),
                })
        if scope == "study":
            expected_status = v2_table.samples.gt(0).map({True: "ELIGIBLE_RECORDS", False: STATUS_NO_RECORDS})
            assert originals.display_status.equals(expected_status)
        else:
            assert target.studies.equals(originals.studies) and target.datasets.equals(originals.datasets)
            v2_table["verification_scope"] = SOURCE_VERSION
        v2_table["source_version"] = OUT_VERSION
        v2_table["verification_status"] = "VERIFIED"
        v2_table["reason"] = (
            "V1 certified eligible-sample census reconciled to existing verified V2 main sample effects"
        )
        results[scope] = v2_table.reset_index()[v1_table.columns]

    differences = pd.DataFrame(comparison)
    changed_visible = differences.loc[differences.shown_in_panel_a & differences.V2_minus_V1.ne(0)]
    assert set(map(tuple, changed_visible[["V1", "V2"]].values.tolist())) == {
        (200390, 196531), (186, 185), (40203, 40193),
    }
    out.mkdir(parents=True, exist_ok=False)
    filenames = {
        STUDY_FILE: results["study"], COHORT_FILE: results["cohort"], SAMPLE_FILE: updated_sample,
        ATLAS_FILE: atlas_summary, "Figure4a_V1_V2_coverage_comparison.tsv": differences,
    }
    for name, table in filenames.items():
        table.to_csv(out / name, sep="\t", index=False)
    (out / "Figure4a_QA.json").write_text(json.dumps({
        "status": "PASS", "displayed_values_updated": changed_visible.to_dict(orient="records"),
        "historical_V1_eligible_sample_lineage_rows": len(v1_sample),
        "V2_main_eligible_sample_lineage_rows": len(updated_sample),
        "verified_lost_B_cell_sample": True,
        "lost_B_cell_sample_cells_V1": 10,
        "lost_B_cell_sample_cells_V2": 8,
        "study_patient_tiles": "all 102 retained exactly",
        "total_human_atlas_counts": atlas_summary.to_dict(orient="records"),
        "premade_census_sha256": sha256(dedup / "Figure4a_before_after.tsv"),
        "frozen_V2_annotation_sha256": sha256(atlas / "Human_final_annotations_V2.tsv.gz"),
    }, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--lost-sample-suffix", required=True)
    args = parser.parse_args()
    prepare_panel_a(args.project_root, args.out, args.lost_sample_suffix)

