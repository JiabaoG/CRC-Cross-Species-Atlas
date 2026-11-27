#!/usr/bin/env python3
"""Replay the historical T-cell Figure 4b branch using its frozen per-cell output."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PROGRAMMES = tuple(f"GEP{n}" for n in (1, 2, 3, 4, 5, 6, 8, 9, 12))
SAMPLE_KEY = ["dataset", "patient_id", "patient_uid", "sample_uid"]
MIN_T_CELLS = 10


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def denominator_tables(map50_path, map100_path):
    result = {}
    for limit, path in [(50, map50_path), (100, map100_path)]:
        table = pd.read_csv(path, sep="\t")
        for programme in PROGRAMMES:
            part = table.loc[table["GEP"] == programme]
            assert len(part) == limit
            assert set(part["rank"]) == set(range(1, limit + 1))
            unique = part.loc[part["mapping_status"] == "unique", "external_col_idx"].astype(int)
            assert len(unique) == unique.nunique() and len(unique) > 0
            result[programme, limit] = set(unique)
    assert all(result[g, 50] < result[g, 100] for g in PROGRAMMES)
    return {k: len(v) for k, v in result.items()}


def read_scores(path, denominators):
    columns = [f"{g}_Top{n}_rank1500" for g in PROGRAMMES for n in (50, 100)]
    data = pd.read_csv(path, sep="\t", usecols=["cell_id", *SAMPLE_KEY, *columns],
                       dtype={**{k: str for k in ["cell_id", *SAMPLE_KEY]},
                              **{k: "float32" for k in columns}})
    assert len(data) == 200390 and data["cell_id"].is_unique
    assert not data[["cell_id", *SAMPLE_KEY]].isna().any().any()
    scores = data[columns].to_numpy()
    assert np.isfinite(scores).all() and scores.min() >= 0 and scores.max() <= 1
    return attach_tail(data, denominators)


def attach_tail(data, denominators):
    data = data.copy()
    for program in PROGRAMMES:
        n50, n100 = (denominators[program, n] for n in (50, 100))
        core = data[f"{program}_Top50_rank1500"].astype(float)
        combined = data[f"{program}_Top100_rank1500"].astype(float)
        tail = (combined * n100 - core * n50) / (n100 - n50)
        assert np.isfinite(tail).all() and tail.min() > -1e-6
        data[f"{program}_Rank51to100_rank1500"] = tail.clip(lower=0)
    return data


def read_masks(path, scores):
    keep = ["keep_v1", "keep_v2_main", "keep_v2_reciprocal"]
    manifest = pd.read_csv(path, sep="\t", usecols=["cell_id", "dataset", "patient_uid", "sample_uid", *keep],
                           dtype={"cell_id": str, **{key: "int8" for key in keep}})
    assert len(manifest) == 606747 and manifest["cell_id"].is_unique
    assert (manifest["keep_v1"] == 1).all()
    assert manifest[keep].isin([0, 1]).all().all()
    matched = manifest.set_index("cell_id").loc[scores["cell_id"]]
    for key in ["dataset", "patient_uid", "sample_uid"]:
        assert (matched[key].to_numpy() == scores[key].to_numpy()).all(), key
    return {
        "V1": matched["keep_v1"].to_numpy(dtype=bool),
        "V2_MAIN": matched["keep_v2_main"].to_numpy(dtype=bool),
        "V2_RECIPROCAL": matched["keep_v2_reciprocal"].to_numpy(dtype=bool),
    }


def rho_and_p(x, y):
    if len(x) < 3 or x.nunique() < 2 or y.nunique() < 2:
        return np.nan, np.nan
    result = spearmanr(x, y)
    return float(result.statistic), float(result.pvalue)


def stats_for(data, keep, programs=PROGRAMMES, pooled_only=False):
    score_cols = [f"{g}_{block}_rank1500" for g in programs for block in ("Top50", "Rank51to100")]
    retained = data.loc[keep, ["cell_id", *SAMPLE_KEY, *score_cols]]
    by_sample = retained.groupby(SAMPLE_KEY, observed=True)["cell_id"].transform("size")
    selected = retained.loc[by_sample >= MIN_T_CELLS]
    samples = selected.groupby(SAMPLE_KEY, observed=True)[score_cols].median().reset_index()
    patients = samples.groupby(["patient_id", "patient_uid"], observed=True)[score_cols].median().reset_index()
    if not pooled_only:
        stratified = samples.groupby(["dataset", "patient_id", "patient_uid"], observed=True)[score_cols].median().reset_index()
    assert patients["patient_uid"].is_unique
    evidence = []
    for program in programs:
        core, tail = (f"{program}_{block}_rank1500" for block in ("Top50", "Rank51to100"))
        rho, p = rho_and_p(patients[core], patients[tail])
        evidence.append(dict(program_id=program, level="POOLED", stratum="ALL",
                             n_patients=len(patients), rho=rho, p_value=p,
                             n_evaluable_strata=np.nan, included=True))
        if pooled_only:
            continue
        sub = []
        for label, rows in stratified.groupby("dataset", observed=True):
            assert rows["patient_uid"].is_unique
            rho, p = rho_and_p(rows[core], rows[tail])
            sub.append(dict(program_id=program, level="DATASET", stratum=label, n_patients=len(rows),
                            rho=rho, p_value=p, n_evaluable_strata=np.nan,
                            included=len(rows)>=5 and np.isfinite(rho)))
        included = [r["rho"] for r in sub if r["included"]]
        evidence.extend([
            dict(program_id=program, level="STRATIFIED_MEDIAN", stratum="ALL", n_patients=len(patients),
                 rho=float(np.median(included)) if included else np.nan,
                 p_value=np.nan, n_evaluable_strata=len(included), included=bool(included)),
            *sub
        ])
    attr = {"n_scored_cells_before_gate": len(retained), "n_cells_after_gate": len(selected),
            "eligible_samples": len(samples), "pooled_patients": len(patients),
            "eligible_datasets": samples["dataset"].nunique()}
    return pd.DataFrame(evidence), attr


def check_v1(data, v1, plot_path, stratum_path, eligibility_path):
    exp_counts = pd.read_csv(eligibility_path, sep="\t").set_index(SAMPLE_KEY)["n_Tcells"].sort_index()
    got_counts = data.groupby(SAMPLE_KEY, observed=True).size().sort_index()
    assert exp_counts.equals(got_counts.rename("n_Tcells")), "V1 sample roster or count drift"
    ref = pd.read_csv(plot_path, sep="\t").query("lineage == 'T cell'")
    assert set(ref["program_id"]) == set(PROGRAMMES[:6])
    for row in ref.itertuples(index=False):
        group = v1[v1["program_id"] == row.program_id].set_index("level")
        pooled = group.loc["POOLED"]; strata = group.loc["STRATIFIED_MEDIAN"]
        assert pooled["n_patients"] == row.n_unique_patients, row.program_id
        # Figure 4b source has six decimal places for T cell pooled results.
        if not np.isclose(float(pooled["rho"]), row.pooled_patient_spearman_rho, atol=5.00001e-7, rtol=0):
            raise ValueError(f"{row.program_id} V1 pooled rho differs: {pooled['rho']} vs {row.pooled_patient_spearman_rho}")
        assert float(strata["n_evaluable_strata"]) == row.n_evaluable_strata, row.program_id
        assert np.isclose(float(strata["rho"]), row.stratified_median_spearman_rho, atol=2e-12, rtol=0), row.program_id
    strata = pd.read_csv(stratum_path, sep="\t").rename(columns={"GEP": "program_id", "dataset": "stratum"})
    assert set(strata["program_id"]) == set(PROGRAMMES)
    got = v1.loc[v1["level"] == "DATASET"].merge(strata, on=["program_id", "stratum"], validate="1:1")
    assert len(got) == len(strata) == len(v1.loc[v1["level"] == "DATASET"])
    assert (got["n_patients_x"] == got["n_patients_y"]).all()
    assert np.allclose(got["rho"], got["Spearman_rho"], atol=2e-12, rtol=0, equal_nan=True)
    return {"primary_pooled_replay_count": len(ref), "all_candidate_strata_replay_count": len(got),
            "all_sample_counts_match": True}


def format_comparison(scored):
    index = ["program_id", "level", "stratum"]
    baseline = scored["V1"].set_index(index)
    result = []
    for branch, values in scored.items():
        x = baseline.join(values.set_index(index), how="outer", lsuffix="_v1", rsuffix="_after")
        count_cols = ["n_patients_v1", "n_patients_after"]
        is_dataset = x.index.get_level_values("level") == "DATASET"
        for column in count_cols:
            x.loc[is_dataset & x[column].isna(), column] = 0
        x["delta_rho"] = x["rho_after"] - x["rho_v1"]
        x["scenario"] = branch
        x["lineage"] = "T cell"
        x["stratification_unit"] = "dataset"
        x["replay_status"] = "RECOMPUTED_WITH_FROZEN_CELL_SCORES_V1_CHECKED"
        result.append(x.reset_index())
    return pd.concat(result, ignore_index=True)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scores", type=Path, required=True)
    for k in ("manifest", "top50-map", "top100-map", "plot-baseline", "strata-baseline", "eligibility-baseline", "outdir"):
        p.add_argument(f"--{k}", type=Path, required=True)
    return p.parse_args(argv)


def prepare_v1(a):
    if a.outdir.exists():
        raise FileExistsError(a.outdir)
    denom = denominator_tables(a.top50_map, a.top100_map)
    scores = read_scores(a.scores, denom)
    masks = read_masks(a.manifest, scores)
    v1, scope = stats_for(scores, masks["V1"])
    v1_checks = check_v1(scores, v1, a.plot_baseline, a.strata_baseline, a.eligibility_baseline)
    print(f"V1 PASS: {v1_checks}", flush=True)
    pooled = v1.loc[v1.program_id.isin(PROGRAMMES[:6]) & v1.level.eq("POOLED")]
    return scores, masks, pooled, scope, v1_checks


def finish(a, prepared):
    scores, masks, v1, v1_scope, v1_checks = prepared
    scored, sizes = {"V1": v1}, {"V1": v1_scope}
    for branch in ("V2_MAIN", "V2_RECIPROCAL"):
        print(f"START {branch}", flush=True)
        scored[branch], sizes[branch] = stats_for(scores, masks[branch], PROGRAMMES[:6], pooled_only=True)
    expected = [(200390, 253, 147), (196531, 253, 147), (196518, 251, 147)]
    actual = [tuple(scope[key] for key in ("n_cells_after_gate", "eligible_samples", "pooled_patients"))
              for scope in sizes.values()]
    if actual != expected:
        raise ValueError(f"T-cell eligibility differs from frozen-roster checks: {actual}")
    a.outdir.mkdir()
    table = format_comparison(scored)
    table["stratification_unit"] = "pooled across datasets"
    if len(table) != 18 or not np.isfinite(table[["rho_v1", "rho_after"]].to_numpy()).all():
        raise ValueError("Expected 18 finite pooled programme-by-scenario results")
    table.to_csv(a.outdir/"Figure4b_Tcell_pooled_replay.tsv", sep="\t", index=False, na_rep="NA")
    evidence = {key: {"path": str(value), "sha256": sha256(value)}
                for key, value in vars(a).items() if key != "outdir"}
    (a.outdir/"Tcell_replay_receipt.json").write_text(
        json.dumps({"v1_checks": v1_checks, "sizes": sizes, "evidence": evidence,
                    "scoring_population_dependency": "fixed per-cell integer ranks and fixed V1 feature maps; original >=10 sample gate reapplied",
                    "producer": "07human_t0911.ipynb C030 lines 533-1240, 1341-1696",
                    "numpy": np.__version__, "pandas": pd.__version__}, indent=2)+"\n")
    print(a.outdir)

