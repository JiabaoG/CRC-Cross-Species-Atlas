"""Compare calibration branches using frozen mouse sample records and model medians.

The full-record comparison allows method-specific sample availability. The
common-record comparison intersects samples before aggregating within each model.
The coverage diagnostic fixes the model set as well as the ranking denominator
when comparing full-available and common-record medians for the same method.
"""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import median
import csv
import json
import math


METHODS = (
    ("rz", "fixed_human_reference_robust_z"),
    ("cp125", "conditional_percentile_1.25"),
    ("cp140", "conditional_percentile_1.4"),
)
LABEL = dict(METHODS)
COMPARISONS = (("rz", "cp125"), ("rz", "cp140"), ("cp125", "cp140"))
SCOPES = ("resource_76", "figure6_tumor_63")


def finite(value):
    return value is not None and math.isfinite(value)


def present(rows, field):
    return [r for r in rows if finite(r[field])]


def median_field(rows, field):
    return median(r[field] for r in rows) if rows else None


def quantile(values, q):
    if not values:
        return None
    ordered = sorted(values)
    pos = q * (len(ordered) - 1)
    lo = math.floor(pos)
    hi = math.ceil(pos)
    return ordered[lo] + (ordered[hi] - ordered[lo]) * (pos - lo)


def counts_json(values):
    return json.dumps(dict(sorted(Counter(values).items())), ensure_ascii=False, separators=(",", ":"))


def keys(rows):
    return ";".join(r["sample_uid"] for r in rows)


def field_map(rows, field, key="sample_uid"):
    return {r[key]: r[field] for r in rows}


def rank(values):
    """Rank high to low, averaging exact ties as in the frozen pilot."""
    order = sorted(values, key=values.get, reverse=True)
    ranks = {}
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[i]] == values[order[j]]:
            j += 1
        for k in order[i:j]:
            ranks[k] = (i + 1 + j) / 2
        i = j
    return ranks


def rank_rho(a, b):
    if a.keys() != b.keys():
        raise ValueError("Spearman sample or model keys do not match")
    n = len(a)
    if n < 3:
        return None
    r_a, r_b = rank(a), rank(b)
    midpoint = (n + 1) / 2
    ss_a = sum((r_a[k] - midpoint) ** 2 for k in a)
    ss_b = sum((r_b[k] - midpoint) ** 2 for k in a)
    if not ss_a or not ss_b:
        return None
    return sum((r_a[k] - midpoint) * (r_b[k] - midpoint) for k in a) / math.sqrt(ss_a * ss_b)


def pair_counts(a, b):
    counts = {
        "same_strict_order": 0,
        "strict_reversal": 0,
        "tied_in_both": 0,
        "tie_in_A_only": 0,
        "tie_in_B_only": 0,
    }
    for p, q in combinations(a, 2):
        sign_a = (a[p] > a[q]) - (a[p] < a[q])
        sign_b = (b[p] > b[q]) - (b[p] < b[q])
        if sign_a == sign_b:
            counts["same_strict_order" if sign_a else "tied_in_both"] += 1
        elif not sign_a:
            counts["tie_in_A_only"] += 1
        elif not sign_b:
            counts["tie_in_B_only"] += 1
        else:
            counts["strict_reversal"] += 1
    return counts


def paired_method_values(rows, a, b):
    a_score, b_score = f"{a}_score", f"{b}_score"
    a_only = []
    b_only = []
    joint = []
    for r in rows:
        has_a = finite(r[a_score])
        has_b = finite(r[b_score])
        if has_a and has_b:
            joint.append(r)
        elif has_a:
            a_only.append(r)
        elif has_b:
            b_only.append(r)
    return a_only, b_only, joint


def absence_reasons(rows, method):
    return counts_json(str(r[f"{method}_status"]) for r in rows if not finite(r[f"{method}_score"]))


def subtract_ranks(a, b, model):
    return a[model] - b[model] if model in a and model in b else None


def model_available(rows, field):
    return len({r["model_uid"] for r in rows if r["figure6_tumor_scope"] and finite(r[field])})


def coverage_rows(program, scope, rows):
    for method, label in METHODS:
        score = f"{method}_score"
        avail = present(rows, score)
        conditional = method != "rz"
        match_key = f"{method}_n_matches"
        match_all = [int(r[match_key]) for r in rows if conditional and
                     r["technical_eligible"] and finite(r[match_key])]
        match_avail = [int(r[match_key]) for r in avail if conditional and finite(r[match_key])]
        n_models = model_available(avail, score)
        yield dict(
            **program, scope=scope, method=label,
            n_samples_total=len(rows), n_raw_scores=len(present(rows, "raw_score")),
            n_technical_eligible=sum(r["technical_eligible"] for r in rows),
            n_samples_available=len(avail), n_samples_missing=len(rows)-len(avail),
            unavailable_status_counts=absence_reasons(rows, method),
            n_models_available_figure6=n_models if scope == SCOPES[1] else None,
            n_models_missing_figure6=17-n_models if scope == SCOPES[1] else None,
            n_candidates_matched_count_recorded=len(match_all) if conditional else None,
            matched_reference_count_distribution_technical_eligible=counts_json(match_all) if conditional else None,
            matched_reference_count_distribution_available=counts_json(match_avail) if conditional else None,
            matched_references_min_available=min(match_avail) if match_avail else None,
            matched_references_Q25_available=quantile(match_avail,.25),
            matched_references_median_available=median(match_avail) if match_avail else None,
            matched_references_Q75_available=quantile(match_avail,.75),
            matched_references_max_available=max(match_avail) if match_avail else None,
            n_distinct_available_scores=len({r[score] for r in avail}),
            n_exact_percentile_zero=sum(r[score] == 0 for r in avail) if conditional else None,
            n_exact_percentile_one=sum(r[score] == 1 for r in avail) if conditional else None,
        )


def analyse_models(program, by_model, models, a, b):
    a_score, b_score = f"{a}_score", f"{b}_score"
    label = f"{a}_vs_{b}"
    all_rows = []
    all_common_tumour = []
    for m in models:
        model_id = m["model_uid"]
        samples = by_model[model_id]
        a_only, b_only, common = paired_method_values(samples, a, b)
        all_common_tumour.extend(common)
        a_valid = present(samples, a_score)
        b_valid = present(samples, b_score)
        all_rows.append(dict(
            **program, comparison=label, model_uid=model_id,
            model_label=m.get("model_label", m.get("display_label", model_id)),
            dataset_uid=m.get("dataset_uid"), figure6_order=m["figure6_order"],
            method_A=LABEL[a], method_B=LABEL[b], n_figure6_tumor_records=len(samples),
            n_lineage_raw=len(present(samples, "raw_score")),
            n_technical_eligible=sum(r["technical_eligible"] for r in samples),
            n_A_available=len(a_valid), n_B_available=len(b_valid), n_common_samples=len(common),
            n_A_only=len(a_only), n_B_only=len(b_only),
            median_A_full=median_field(a_valid, a_score), median_B_full=median_field(b_valid, b_score),
            median_A_common_samples=median_field(common, a_score),
            median_B_common_samples=median_field(common, b_score),
            A_available_sample_UIDs=keys(a_valid), B_available_sample_UIDs=keys(b_valid),
            common_sample_UIDs=keys(common), A_only_sample_UIDs=keys(a_only), B_only_sample_UIDs=keys(b_only),
            A_unavailable_status_counts=absence_reasons(samples, a),
            B_unavailable_status_counts=absence_reasons(samples, b),
        ))

    a_full = field_map(present(all_rows, "median_A_full"), "median_A_full", "model_uid")
    b_full = field_map(present(all_rows, "median_B_full"), "median_B_full", "model_uid")
    joint_models = a_full.keys() & b_full.keys()
    a_full_joint = {k: a_full[k] for k in a_full if k in joint_models}
    b_full_joint = {k: b_full[k] for k in a_full_joint}
    common_models = [r for r in all_rows if r["n_common_samples"]]
    a_common = field_map(common_models, "median_A_common_samples", "model_uid")
    b_common = field_map(common_models, "median_B_common_samples", "model_uid")
    a_full_for_coverage = {k: a_full[k] for k in a_common}
    b_full_for_coverage = {k: b_full[k] for k in b_common}

    a_rank_full, b_rank_full = rank(a_full), rank(b_full)
    a_rank_joint, b_rank_joint = rank(a_full_joint), rank(b_full_joint)
    a_rank_coverage, b_rank_coverage = rank(a_full_for_coverage), rank(b_full_for_coverage)
    a_rank_common, b_rank_common = rank(a_common), rank(b_common)
    for r in all_rows:
        m = r["model_uid"]
        r.update(
            rank_A_all_available_models=a_rank_full.get(m), rank_B_all_available_models=b_rank_full.get(m),
            rank_A_full_samples_joint_models=a_rank_joint.get(m), rank_B_full_samples_joint_models=b_rank_joint.get(m),
            rank_shift_B_higher_full_samples_joint_models=subtract_ranks(a_rank_joint, b_rank_joint, m),
            rank_A_full_samples_common_sample_model_set=a_rank_coverage.get(m),
            rank_B_full_samples_common_sample_model_set=b_rank_coverage.get(m),
            rank_A_common_samples=a_rank_common.get(m), rank_B_common_samples=b_rank_common.get(m),
            rank_shift_B_higher_common_samples=subtract_ranks(a_rank_common, b_rank_common, m),
            rank_shift_A_after_restricting_samples=subtract_ranks(a_rank_coverage, a_rank_common, m),
            rank_shift_B_after_restricting_samples=subtract_ranks(b_rank_coverage, b_rank_common, m),
        )

    summary = dict(
        **program, comparison=label, method_A=LABEL[a], method_B=LABEL[b],
        n_A_available_models=len(a_full), n_B_available_models=len(b_full),
        n_models_shared_full_samples=len(joint_models), n_models_shared_common_samples=len(common_models),
        models_A_only=";".join(k for k in a_full if k not in b_full),
        models_B_only=";".join(k for k in b_full if k not in a_full),
        models_shared_without_common_samples=";".join(k for k in a_full_joint if k not in a_common),
        n_common_sample_records=sum(r["n_common_samples"] for r in common_models),
        n_A_only_sample_records=sum(r["n_A_only"] for r in all_rows),
        n_B_only_sample_records=sum(r["n_B_only"] for r in all_rows),
        rho_sample_common_figure6=rank_rho(field_map(all_common_tumour, a_score),
                                          field_map(all_common_tumour, b_score)),
        rho_model_full_samples_shared_models=rank_rho(a_full_joint, b_full_joint),
        rho_model_common_samples=rank_rho(a_common, b_common),
        rho_model_full_on_common_sample_model_set=rank_rho(a_full_for_coverage, b_full_for_coverage),
        rho_model_A_full_vs_common_samples=rank_rho(a_full_for_coverage, a_common),
        rho_model_B_full_vs_common_samples=rank_rho(b_full_for_coverage, b_common),
        n_models_with_A_coverage_rank_shift=sum(a_rank_coverage[k] != a_rank_common[k] for k in a_common),
        n_models_with_B_coverage_rank_shift=sum(b_rank_coverage[k] != b_rank_common[k] for k in b_common),
        max_abs_rank_shift_full_samples=max((abs(a_rank_joint[k]-b_rank_joint[k]) for k in a_full_joint), default=None),
        max_abs_rank_shift_common_samples=max((abs(a_rank_common[k]-b_rank_common[k]) for k in a_common), default=None),
        full_samples_model_comparisons_json=json.dumps(pair_counts(a_full_joint, b_full_joint), sort_keys=True),
        common_samples_model_comparisons_json=json.dumps(pair_counts(a_common,b_common), sort_keys=True),
    )
    return all_rows, summary


def association_row(program, scope, analysis_set, rows, field, key="sample_uid", species="Mouse"):
    usable = [r for r in rows if finite(r[field]) and finite(r["detection_complexity"])]
    score = field_map(usable, field, key)
    depth = field_map(usable, "detection_complexity", key)
    n = len(score)
    rho = rank_rho(score, depth)
    if n < 3:
        status = "FEWER_THAN_3_FINITE_PAIRED_VALUES"
    elif rho is None:
        status = "CONSTANT_SCORE_OR_COMPLEXITY"
    else:
        status = "AVAILABLE_DESCRIPTIVE"
    return dict(**program, species=species, scope=scope, analysis_set=analysis_set,
                score_type=LABEL[field[:-6]] if field.endswith("_score") and field != "raw_score" else "raw",
                n_records_in_analysis_set=len(rows), n_finite_paired_records=n,
                n_distinct_scores=len(set(score.values())), n_distinct_complexity=len(set(depth.values())),
                spearman_rho=rho, status=status)


def associations(program, scope, rows):
    yield association_row(program, scope, "raw_all", rows, "raw_score")
    yield association_row(program, scope, "raw_technical_eligible",
                          [r for r in rows if r["technical_eligible"]], "raw_score")
    for method, _ in METHODS:
        field = method + "_score"
        available = present(rows, field)
        yield association_row(program, scope, f"{method}_available", available, "raw_score")
        yield association_row(program, scope, f"{method}_available", available, field)
    for a, b in COMPARISONS:
        _, _, common = paired_method_values(rows, a, b)
        # Pair eligibility requires both scores. Complexity can also be missing, so
        # apply its finite mask before emitting any of the three correlations.
        common = [r for r in common if finite(r["detection_complexity"]) and finite(r["raw_score"])]
        for field in ("raw_score", f"{a}_score", f"{b}_score"):
            yield association_row(program, scope, f"common_samples_{a}_vs_{b}", common, field)


def window_effect(program, scope, rows):
    old_only, new_only, common = paired_method_values(rows, "cp125", "cp140")
    prev_n = sum(finite(r["cp125_score"]) for r in rows)
    new_n = sum(finite(r["cp140_score"]) for r in rows)
    if old_only:
        raise ValueError(f"Nested windows lost valid records for {program} in {scope}")
    deltas = [r["cp140_score"] - r["cp125_score"] for r in common]
    match_gains = [r["cp140_n_matches"] - r["cp125_n_matches"] for r in rows
                   if finite(r["cp125_n_matches"]) and finite(r["cp140_n_matches"])]
    if any(d < 0 for d in match_gains):
        raise ValueError(f"Nested windows decreased candidate counts for {program}")
    return dict(
        **program, scope=scope, n_records=len(rows), n_available_1_25=prev_n, n_available_1_4=new_n,
        n_common_available=len(common), n_gained=len(new_only), n_lost=len(old_only),
        gained_sample_UIDs=keys(new_only), gained_previous_status_counts=counts_json(r["cp125_status"] for r in new_only),
        lost_sample_UIDs=keys(old_only), lost_new_status_counts=counts_json(r["cp140_status"] for r in old_only),
        n_candidate_match_counts_comparable=len(match_gains),
        median_candidate_matches_added=median(match_gains) if match_gains else None,
        max_candidate_matches_added=max(match_gains,default=None),
        common_sample_percentile_rank_rho=rank_rho(field_map(common,"cp125_score"),field_map(common,"cp140_score")),
        n_common_samples_percentile_unchanged=sum(d == 0 for d in deltas),
        median_paired_percentile_change=median(deltas) if deltas else None,
        median_abs_paired_percentile_change=median(map(abs,deltas)) if deltas else None,
        q25_paired_percentile_change=quantile(deltas,.25), q75_paired_percentile_change=quantile(deltas,.75),
        max_abs_paired_percentile_change=max(map(abs,deltas),default=None),
        n_figure6_models_1_25=model_available(rows,"cp125_score") if scope == SCOPES[1] else None,
        n_figure6_models_1_4=model_available(rows,"cp140_score") if scope == SCOPES[1] else None,
        unavailable_status_counts_1_25=absence_reasons(rows,"cp125"),
        unavailable_status_counts_1_4=absence_reasons(rows,"cp140"),
    )


def write_tsv(path, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: "NA" if v is None else v for k,v in row.items()} for row in rows)


def write_comparison_tables(samples, models, outdir, human_refs=None):
    """Write the model, coverage, detection-complexity and window comparisons.

    Inputs are numeric dict records. Optional human_refs maps (lineage,GEP)
    to the eligible (PID, score, complexity) tuples used for matching.
    """
    outdir = Path(outdir)
    groups = defaultdict(list)
    model_ids = {m["model_uid"] for m in models}
    if len(models) != 17 or len(model_ids) != 17:
        raise ValueError("Expected 17 distinct models in the frozen crosswalk")
    for r in samples:
        groups[(r["lineage"], r["GEP"])].append(r)
    if len(groups) != 30:
        raise ValueError("Expected 30 GEP rows in the frozen programme roster")
    all_models, summaries, coverage, depth, windows = [], [], [], [], []
    sample_sets = None
    for (lineage, gep), rows in groups.items():
        program = dict(lineage=lineage, GEP=gep)
        ids = {r["sample_uid"] for r in rows}
        tumour = [r for r in rows if r["figure6_tumor_scope"]]
        tumour_ids = {r["sample_uid"] for r in tumour}
        if len(rows) != 76 or len(ids) != 76 or len(tumour) != 63 or len(tumour_ids) != 63:
            raise ValueError(f"Invalid sample grid for {lineage}/{gep}")
        if sample_sets is None:
            sample_sets = ids, tumour_ids
        elif sample_sets != (ids, tumour_ids):
            raise ValueError(f"Sample grid changed for {lineage}/{gep}")
        by_model = defaultdict(list)
        for r in tumour:
            by_model[r["model_uid"]].append(r)
        if set(by_model) != model_ids:
            raise ValueError(f"Tumour model grid changed for {lineage}/{gep}")
        if human_refs is not None:
            patients = [dict(PID=pid, raw_score=score, detection_complexity=complexity)
                        for pid,score,complexity in human_refs[lineage,gep]]
            if len({p["PID"] for p in patients}) != len(patients):
                raise ValueError(f"Duplicate Human reference PID for {lineage}/{gep}")
            depth.append(association_row(program,"eligible_human_reference","human_reference_raw",
                                         patients,"raw_score",key="PID",species="Human"))
        for scope, subset in zip(SCOPES,(rows,tumour),strict=True):
            coverage.extend(coverage_rows(program, scope, subset))
            depth.extend(associations(program, scope, subset))
            windows.append(window_effect(program,scope,subset))
        for a,b in COMPARISONS:
            model_rows, summary = analyse_models(program, by_model, models, a, b)
            all_models.extend(model_rows)
            summaries.append(summary)
    # Append the model-level window rank check on the Figure 6 rows only.
    window_model = {(r["lineage"],r["GEP"]):r for r in summaries if r["comparison"]=="cp125_vs_cp140"}
    for w in windows:
        model = window_model[w["lineage"],w["GEP"]] if w["scope"] == SCOPES[1] else {}
        for field in ("n_models_shared_full_samples", "n_models_shared_common_samples",
                      "rho_model_full_samples_shared_models", "rho_model_common_samples",
                      "models_A_only", "models_B_only", "max_abs_rank_shift_common_samples"):
            w["matching_window_" + field] = model.get(field)
    for name, rows in (
        ("Calibration_model_rank_comparison.tsv",all_models),
        ("Calibration_rank_summary.tsv",summaries),
        ("Calibration_coverage_summary.tsv",coverage),
        ("Detection_complexity_association.tsv",depth),
        ("Matching_window_sensitivity.tsv",windows),
    ):
        write_tsv(outdir/name,rows)
    return dict(model_rank_comparison=all_models, rank_summary=summaries, coverage=coverage,
                detection_association=depth, window_sensitivity=windows)

