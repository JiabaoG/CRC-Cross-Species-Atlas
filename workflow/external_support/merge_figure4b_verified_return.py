#!/usr/bin/env python3
"""Join a complete V1-validated T-cell replay to the non-T invariant Figure 4b evidence."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

KEY = ["lineage", "program_id", "scenario", "level", "stratum"]


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def merge(local_table, returned):
    assert not local_table.duplicated(KEY).any() and not returned.duplicated(KEY).any()
    assert set(returned["lineage"]) == {"T cell"}
    assert set(returned["scenario"]) == {"V1","V2_MAIN","V2_RECIPROCAL"}
    assert set(returned["replay_status"]) == {"RECOMPUTED_WITH_FROZEN_CELL_SCORES_V1_CHECKED"}
    full = returned.rename(columns={"rho_v1": "rho_v1_replayed"})
    full["level"] = full["level"].replace({"DATASET": "STRATUM"})
    l_t = local_table.loc[local_table.lineage.eq("T cell")].set_index(KEY, verify_integrity=True)
    right = full.set_index(KEY, verify_integrity=True)
    assert set(l_t.index) == set(right.index), "Missing or unexpected T-cell keys"
    right = right.reindex(l_t.index)
    pooled = l_t.index.get_level_values("level") == "POOLED"
    np.testing.assert_allclose(l_t.loc[pooled, "rho_v1"], right.loc[pooled, "rho_v1_replayed"],
                               atol=5.00001e-7, rtol=0, equal_nan=True)
    np.testing.assert_allclose(l_t.loc[~pooled, "rho_v1"], right.loc[~pooled, "rho_v1_replayed"],
                               atol=2e-12, rtol=0, equal_nan=True)
    for counts in ["n_patients_v1","n_patients_after"]:
        np.testing.assert_array_equal(l_t[counts], right[counts])
    known_frozen = l_t["rho_after"].notna()
    np.testing.assert_allclose(l_t.loc[known_frozen & ~pooled, "rho_after"],
                               right.loc[known_frozen & ~pooled, "rho_after"], atol=2e-12, rtol=0)
    has_bounds = l_t["rho_after_provable_min"].notna()
    assert (right.loc[has_bounds, "rho_after"] >= l_t.loc[has_bounds, "rho_after_provable_min"]-2e-12).all()
    assert (right.loc[has_bounds, "rho_after"] <= l_t.loc[has_bounds, "rho_after_provable_max"]+2e-12).all()
    for col in ["rho_after","delta_rho","n_evaluable_strata_after","replay_status",
                "p_value_v1","p_value_after","rho_v1_replayed"]:
        l_t[col] = right[col]
    l_t["reason"] = "Historical 200,390 per-cell rank table, verified V1 and re-applied MIN10 plus patient aggregation"
    return pd.concat([local_table.loc[~local_table.lineage.eq("T cell")], l_t.reset_index()],
                     ignore_index=True).sort_values(KEY).reset_index(drop=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("local-table", "return-table", "return-receipt", "manifest", "output"):
        p.add_argument(f"--{k}", type=Path, required=True)
    args = p.parse_args()
    assert not args.output.exists()
    receipt = json.loads(args.return_receipt.read_text())
    assert receipt["evidence"]["manifest"]["sha256"] == file_sha256(args.manifest)
    assert receipt["v1_checks"] == {
        "primary_pooled_replay_count": 6,
        "all_candidate_strata_replay_count": 171,
        "all_sample_counts_match": True,
    }
    exact = merge(pd.read_csv(args.local_table, sep="\t"), pd.read_csv(args.return_table, sep="\t"))
    exact.to_csv(args.output, sep="\t", index=False, na_rep="NA", mode="x")


if __name__ == "__main__":
    main()
