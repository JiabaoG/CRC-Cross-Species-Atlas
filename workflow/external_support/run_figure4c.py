"""Recompute Figure 4c with the historical B-cell score and pairing rules.

This script uses the exact 606747 x 28476 historical counts H5AD, NOT the
separately recovered counts object. The known historical study/sample/cell
units and full-library n_counts column are mandatory.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

PROGRAMS = ["GEP1", "GEP2", "GEP3", "GEP4", "GEP5", "GEP7"]
FIGURE_PROGRAMS = ["GEP1", "GEP3", "GEP4"]
META = ["study_id", "sample_uid", "patient_uid", "atlas_cell_type_fine"]
CONTRAST = {
    "GEP1": ("GEP1_memory_vs_naive", "B cell memory", "B cell naive"),
    "GEP3": ("GEP3_GC_vs_activated", "GC B cell", "B cell activated"),
    "GEP4": ("GEP4_GC_vs_activated", "GC B cell", "B cell activated"),
}
DISPLAY_SCENARIOS = ["V1", "V2_main", "V2_reciprocal"]
ROUND_TRIP_ATOL = 3e-7


def read_text_vector(node):
    if isinstance(node, h5py.Dataset):
        return node.asstr()[:]
    if "categories" not in node or "codes" not in node:
        raise ValueError(f"Unsupported H5AD text structure: {node.name}")
    categories = node["categories"].asstr()[:]
    codes = node["codes"][:]
    if codes.min(initial=0) < -1 or codes.max(initial=0) >= len(categories):
        raise ValueError(f"Out-of-range categorical codes: {node.name}")
    out = np.full(len(codes), None, dtype=object)
    valid = codes >= 0
    out[valid] = categories[codes[valid]]
    return out


def read_table(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def selection_from_manifest(path, ids):
    df = pd.read_csv(path, sep="\t", usecols=["cell_id", "keep_v2_main", "keep_v2_reciprocal"])
    if len(df) != len(ids) or not df.cell_id.is_unique or not pd.Index(ids).is_unique:
        raise ValueError("Manifest and historical atlas cell IDs must be unique and have equal length")
    df = df.set_index("cell_id")
    if not df.index.difference(pd.Index(ids)).empty:
        raise ValueError("Manifest contains IDs missing from historical atlas")
    keep = {}
    for name, col in (("V2_main", "keep_v2_main"), ("V2_reciprocal", "keep_v2_reciprocal")):
        values = df.loc[ids, col].astype(str).str.lower().map({"true": True, "false": False, "1": True, "0": False})
        if values.isna().any() or not values.any():
            raise ValueError(f"Missing or non-boolean {col}")
        keep[name] = values.to_numpy(dtype=bool)
    keep["V1"] = np.ones(len(ids), dtype=bool)
    return keep


def signature_support(sig50, sig100, gene_map, var_ids):
    for size, frame in ((50, sig50), (100, sig100)):
        for name in PROGRAMS:
            part = frame[frame.program.eq(name)]
            if sorted(part.consensus_rank) != list(range(1, size + 1)) or not part.gene.is_unique:
                raise ValueError(f"Invalid frozen signature: {name} Top{size}")
    gene_map = gene_map[["gene_symbol", "ensembl_id"]].copy()
    gene_map[["gene_symbol", "ensembl_id"]] = gene_map[["gene_symbol", "ensembl_id"]].astype(str)
    union = set(sig100.loc[sig100.program.isin(PROGRAMS), "gene"].astype(str))
    if len(union) != 497:
        raise ValueError(f"Expected 497 frozen signature genes, got {len(union)}")
    mp = gene_map[gene_map.gene_symbol.isin(union) & ~gene_map.gene_symbol.str.startswith("ENSG")]
    if mp.groupby("gene_symbol").ensembl_id.nunique().gt(1).any():
        raise ValueError("Ambiguous frozen signature gene mapping")
    mapping = mp.drop_duplicates("gene_symbol").set_index("gene_symbol").ensembl_id.to_dict()
    symbols = sorted(mapping)
    if len(symbols) != 460 or len(set(mapping.values())) != 460:
        raise ValueError(f"Unexpected historical measurable set: {len(symbols)}")
    if not pd.Index(var_ids).is_unique or len(var_ids) != 28476:
        raise ValueError("Historical feature axis is not 28476 unique IDs")
    cols = pd.Index(var_ids).get_indexer([mapping[g] for g in symbols])
    if (cols < 0).any():
        raise ValueError("Measured symbol missing from exact historical axis")
    col_by_symbol = {g: i for i, g in enumerate(symbols)}
    score_terms = {}
    for name in PROGRAMS:
        part = sig50[sig50.program.eq(name) & sig50.gene.isin(symbols)].sort_values("consensus_rank")
        positions = np.array([col_by_symbol[g] for g in part.gene], dtype=int)
        weights = (50 - part.consensus_rank.to_numpy(dtype=float) + 1) / 50
        if len(positions) == 0:
            raise ValueError(f"No measured genes for {name}")
        score_terms[name] = (positions, weights)
    if {p: len(v[0]) for p, v in score_terms.items()} != dict(zip(PROGRAMS, [47, 48, 45, 48, 43, 49])):
        raise ValueError("Historical Top50 measurement coverage did not reproduce")
    return symbols, cols, score_terms


def selected_dense_counts(matrix, source_rows, columns, block_rows):
    """Only densify selected genes and requested block rows, not all genes."""
    shape = tuple(matrix.attrs["shape"])
    encoding = matrix.attrs.get("encoding-type")
    if encoding != "csr_matrix" or shape != (606747, 28476):
        raise ValueError(f"Expected historical CSR shape (606747, 28476), got {encoding} {shape}")
    ptr = matrix["indptr"][:]
    if len(ptr) != shape[0] + 1 or len(matrix["data"]) != len(matrix["indices"]) or ptr[-1] != len(matrix["data"]):
        raise ValueError("Historical CSR indices and data do not bind")
    out = np.empty((len(source_rows), len(columns)), dtype=np.float32)
    for first in range(0, shape[0], block_rows):
        stop = min(shape[0], first + block_rows)
        left, right = np.searchsorted(source_rows, [first, stop])
        if left == right:
            continue
        q, r = ptr[first], ptr[stop]
        x = sparse.csr_matrix(
            (matrix["data"][q:r], matrix["indices"][q:r], ptr[first:stop+1] - q),
            shape=(stop-first, shape[1]),
        )
        out[left:right] = x[source_rows[left:right]-first][:, columns].toarray()
    if not np.isfinite(out).all() or out.min(initial=0) < 0 or not np.allclose(out, np.rint(out), atol=1e-6, rtol=0):
        raise ValueError("Historical score matrix should contain finite nonnegative integer-like counts")
    return out


def read_inputs(args, signatures, gene_map):
    with h5py.File(args.source, "r") as f:
        obs = f["obs"]
        ids = read_text_vector(obs[obs.attrs.get("_index", "_index")])
        keep = selection_from_manifest(args.manifest, ids)
        b_idx = np.flatnonzero(read_text_vector(obs["atlas_cell_type_coarse"]) == "B cell")
        if len(b_idx) != 40358:
            raise ValueError("Expected 40358 historical coarse B cells")
        var = f["var"]
        var_ids = read_text_vector(var[var.attrs.get("_index", "_index")])
        symbols, cols, weights = signature_support(*signatures, gene_map, var_ids)
        if any(not isinstance(obs[k], (h5py.Dataset, h5py.Group)) for k in META):
            raise ValueError("Unsupported metadata storage")
        df = pd.DataFrame({k: read_text_vector(obs[k])[b_idx] for k in META})
        df["cell_id"] = ids[b_idx]
        df["n_counts"] = obs["n_counts"][:][b_idx].astype(np.float64)
        if df[META].isna().any().any() or not np.isfinite(df.n_counts).all() or df.n_counts.min() <= 0:
            raise ValueError("Historical B-cell labels or full-library n_counts invalid")
        for name, mask in keep.items():
            df[name] = mask[b_idx]
        raw = selected_dense_counts(f["X"], b_idx, cols, args.block_rows)
    return df, symbols, raw, weights


def sample_state_pairs(meta, scores, name):
    programs = list(scores.columns)
    sample_state = scores.copy()
    for key in META:
        sample_state[key] = meta[key].to_numpy()
    state_sizes = sample_state.groupby(META, observed=True).size().rename("n_state_cells")
    state_scores = sample_state.groupby(META, observed=True)[programs].median()
    sample_state = state_scores.join(state_sizes, validate="one_to_one")
    sample_state = sample_state.loc[sample_state.n_state_cells >= 5].reset_index()
    pidcols = ["study_id", "patient_uid"]
    patient_state = sample_state.groupby(pidcols + [META[-1]], observed=True)[programs].median()
    pairs = []
    for prog, (contrast, target, reference) in CONTRAST.items():
        wide = patient_state[prog].unstack()
        wide = wide.reindex(columns=[target, reference]).dropna().reset_index()
        wide = wide.rename(columns={target: "target_score", reference: "reference_score"})
        wide["paired_delta"] = wide.target_score-wide.reference_score
        wide["program_id"] = prog
        wide["contrast"] = contrast
        wide["target_state"] = target
        wide["reference_state"] = reference
        wide["version"] = name
        if wide.patient_uid.duplicated().any():
            raise ValueError(f"Patient repeated across studies within {prog}, {name}")
        pairs.append(wide)
    return sample_state, pd.concat(pairs, ignore_index=True)


def run_scenario(meta, raw, symbols, weights, version):
    kept = meta[version]
    eligible_by_sample = meta.loc[kept, "sample_uid"].value_counts()
    eligible = kept & meta.sample_uid.map(eligible_by_sample).ge(10)
    if not eligible.any():
        raise ValueError(f"No eligible B cells in {version}")
    used = meta.loc[eligible].reset_index(drop=True)
    data = np.log1p(raw[eligible] / used.n_counts.to_numpy()[:, None] * 1e4).astype(np.float32)
    mu = data.mean(axis=0, dtype=np.float64)
    sd = data.std(axis=0, dtype=np.float64, ddof=0)
    if (sd < 1e-8).any():
        sd = np.where(sd < 1e-8, 1.0, sd)
    z = ((data - mu) / sd).astype(np.float32)
    score_vals = {}
    programs = PROGRAMS if version == "V1" else FIGURE_PROGRAMS
    for prog in programs:
        cols, weights_one = weights[prog]
        values = ((z[:, cols] @ weights_one) / weights_one.sum()).astype(np.float32)
        # Historical notebook writes float32 scores to TSV, then reads them as float64 for medians.
        score_vals[prog] = values.astype(str).astype(np.float64)
    states, pairs = sample_state_pairs(used, pd.DataFrame(score_vals), version)
    scope = {
        "n_B_before_gate": int(kept.sum()),
        "n_B_eligible": int(eligible.sum()),
        "n_eligible_samples": int(used.sample_uid.nunique()),
        "n_eligible_patients": int(used.patient_uid.nunique()),
        "n_eligible_studies": int(used.study_id.nunique()),
    }
    sample = meta.sample_uid.str.contains(os.environ["CRC_FIG4_BORRAS_TARGET_SAMPLE_REGEX"], regex=True)
    scope["designated_borras_sample_n_B"] = int((sample & kept).sum())
    scope["designated_borras_sample_eligible"] = bool((sample & eligible).any())
    scope["designated_borras_sample_state_counts"] = {
        str(k): int(v) for k, v in meta.loc[sample & kept, META[-1]].value_counts().items()
    }
    norm = pd.DataFrame({"version": version, "gene_symbol": symbols, "mean": mu, "sd_used": sd})
    return states, pairs, scope, norm


def two_sided_sign(positive, negative):
    n = positive + negative
    if not n:
        return 1.0
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(min(positive, negative)+1)) / 2**n)


def aggregate_pairs(pairs, scenario_scope, status):
    rows = []
    for p in FIGURE_PROGRAMS:
        q = pairs[pairs.program_id.eq(p)]
        d = q.paired_delta.to_numpy()
        pos, neg, zero = int((d > 0).sum()), int((d < 0).sum()), int((d == 0).sum())
        if len(d) < 1 or pos+neg+zero != len(d):
            raise ValueError(f"No finite paired deltas for {p}")
        lo, median, hi = np.quantile(d,[.25,.5,.75])
        rows.append({
            "program_id": p, "contrast": CONTRAST[p][0], "version": q.version.iloc[0],
            "status": status, "n_pairs": len(d), "n_unique_patients": int(q.patient_uid.nunique()), 
            "n_paired_studies": int(q.study_id.nunique()), "positive": pos, "zero": zero, "negative": neg,
            "nonzero_sign_n": pos + neg, "median_delta": median, "Q25": lo, "Q75": hi,
            "IQR_width": hi-lo, "p_two_sided_exact_sign": two_sided_sign(pos, neg),
            "designated_borras_sample_n_B": scenario_scope["designated_borras_sample_n_B"],
            "designated_borras_sample_eligible": scenario_scope["designated_borras_sample_eligible"],
            "designated_borras_pair_present": bool(((q.study_id == "Borras_2023_Cell_Discov") & 
                                              q.patient_uid.str.endswith(os.environ["CRC_FIG4_BORRAS_TARGET_PATIENT_SUFFIX"])).any())
        })
    p_holm = 0.0
    for i, r in enumerate(sorted(rows, key=lambda row: row["p_two_sided_exact_sign"])):
        p_holm = min(1.0, max(p_holm, (len(rows)-i)*r["p_two_sided_exact_sign"]))
        r["p_Holm"] = p_holm
    return pd.DataFrame(rows)


def baseline_check(ss, pairs, summary, frozen):
    legacy = read_table(frozen / "010_ExternalCRC_Bcell_sampleState_programScores_ge5_v1.tsv")
    if legacy.duplicated(META).any():
        raise ValueError("Duplicate frozen sample-state IDs")
    old = legacy.set_index(META).sort_index()
    new = ss.set_index(META).sort_index()
    if not new.index.equals(old.index) or not np.array_equal(new.n_state_cells, old.n_state_cells):
        raise ValueError("Frozen sample/state keys or counts did not reproduce")
    e = abs(new[PROGRAMS].to_numpy()-old[[f"{p}_score_Top50" for p in PROGRAMS]].to_numpy())
    if not (e.max() <= ROUND_TRIP_ATOL):
        raise ValueError(f"Frozen sample-state scores did not reproduce (max abs diff {e.max():.9g})")
    source = read_table(frozen / "Figure4C_Bcell_patient_deltas_verified.tsv")
    keys = ["program_id", "study_id", "patient_uid"]
    a, b = [dt.set_index(keys).sort_index() for dt in (source, pairs)]
    if not a.index.equals(b.index):
        raise ValueError("Frozen pairing keys did not reproduce")
    err = abs(a.paired_delta.to_numpy()-b.paired_delta.to_numpy())
    if not (err.max() <= ROUND_TRIP_ATOL and np.array_equal(np.sign(a.paired_delta), np.sign(b.paired_delta))):
        raise ValueError("Frozen patient-score differences or signs did not reproduce")
    expected = read_table(frozen / "Figure4C_sign_tests.tsv").set_index("GEP").loc[FIGURE_PROGRAMS]
    for field in ("positive", "zero", "negative", "p_two_sided_exact_sign", "p_Holm"):
        if not np.allclose(summary[field], expected[field], atol=0, rtol=1e-14):
            raise ValueError(f"Frozen sign or Holm statistics did not reproduce: {field}")
    reference_quantiles = a.groupby(level="program_id").paired_delta.quantile([.25, .5, .75]).unstack().loc[FIGURE_PROGRAMS]
    if not np.allclose(summary[["Q25", "median_delta", "Q75"]], reference_quantiles,
                       atol=ROUND_TRIP_ATOL, rtol=0):
        raise ValueError("Frozen paired medians or quartiles did not reproduce")
    if not np.array_equal(summary.n_pairs, expected.n):
        raise ValueError("Frozen pair counts did not reproduce")
    return {"n_frozen_states": len(old), "n_frozen_pairs": len(a),
            "maximum_abs_sample_score_error": float(e.max()), "maximum_abs_pair_error": float(err.max()),
            "match_signs_and_holm": True, "match_paired_quartiles": True}


def write_results(args, db, pair_rows, state_rows, norms, receipt):
    args.output_dir.mkdir(parents=True, exist_ok=False)
    out = args.output_dir
    merged = pd.concat(db, ignore_index=True)
    frozen = merged[merged.version.eq("V1")].set_index("program_id")
    for field in ("n_pairs", "median_delta", "Q25", "Q75", "IQR_width", "p_Holm"):
        merged[f"{field}_change_vs_V1"] = merged[field] - merged.program_id.map(frozen[field])
    merged.to_csv(out / "Figure4c_before_after.tsv", sep="\t", index=False)
    pd.concat(pair_rows, ignore_index=True).to_csv(out / "Figure4c_pair_evidence.tsv.gz", sep="\t", index=False)
    pd.concat(state_rows, ignore_index=True).to_csv(out / "Figure4c_sample_state_evidence.tsv.gz", sep="\t", index=False)
    pd.concat(norms, ignore_index=True).to_csv(out / "Figure4c_renormalisation.tsv", sep="\t", index=False)
    (out / "Figure4c_QA.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False)+"\n")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--gene-map", type=Path, required=True)
    parser.add_argument("--sig50", type=Path, required=True)
    parser.add_argument("--sig100", type=Path, required=True)
    parser.add_argument("--frozen-source-dir", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--block-rows", type=int, default=512)
    args = parser.parse_args(argv)
    if not 1 <= args.block_rows <= 4096 or args.output_dir.exists():
        parser.error("Block rows must be bounded and output directory must not yet exist")
    if args.source.name != "human_crc_external_primary_naive_M0_nonPelka_counts_v1.h5ad":
        parser.error("Choose the bound historical counts object with its original basename")
    return args


def prepare_v1(args):
    source_stat = args.source.stat()
    sig = read_table(args.sig50), read_table(args.sig100)
    meta, symbols, raw, weights = read_inputs(args, sig, read_table(args.gene_map))
    ss, pairs, scope, norm = run_scenario(meta, raw, symbols, weights, "V1")
    if tuple(scope[k] for k in ("n_B_eligible", "n_eligible_samples", "n_eligible_patients", "n_eligible_studies")) != (40203, 186, 126, 14):
        raise ValueError(f"Historical B eligibility not reproduced: {scope}")
    summary = aggregate_pairs(pairs, scope, "V1_REPRODUCED")
    baseline = baseline_check(ss, pairs, summary, args.frozen_source_dir)
    print(f"V1 PASS: {baseline}", flush=True)
    return meta, symbols, raw, weights, source_stat, ss, pairs, scope, norm, summary, baseline


def finish(args, prepared):
    meta, symbols, raw, weights, source_stat, ss, pairs, scope, norm, summary, baseline = prepared
    db, pair_rows, state_rows, norms = [summary], [pairs], [ss.assign(version="V1")], [norm]
    by_scenario = {"V1": scope}
    expected = {"V2_main": (40193, 185, 126, [58, 71, 71]),
                "V2_reciprocal": (40201, 186, 126, [58, 72, 72])}
    for name in DISPLAY_SCENARIOS[1:]:
        print(f"START {name}", flush=True)
        ss, pairs, scope, norm = run_scenario(meta, raw, symbols, weights, name)
        summary = aggregate_pairs(pairs, scope, "EXACT_HISTORICAL_INPUT_REPLAY")
        actual = (*[scope[k] for k in ("n_B_eligible", "n_eligible_samples", "n_eligible_patients")],
                  summary.n_pairs.tolist())
        if actual != expected[name]:
            raise ValueError(f"B-cell eligibility/pairs differ from frozen-roster checks for {name}: {actual}")
        db.append(summary)
        pair_rows.append(pairs)
        state_rows.append(ss.assign(version=name))
        norms.append(norm)
        by_scenario[name] = scope
    after_stat = args.source.stat()
    if (after_stat.st_size, after_stat.st_mtime_ns) != (source_stat.st_size, source_stat.st_mtime_ns):
        raise ValueError("Historical count file changed during replay")
    bound_files = [args.gene_map, args.sig50, args.sig100, args.manifest]
    bound_files.extend(args.frozen_source_dir / key for key in [
        "010_ExternalCRC_Bcell_sampleState_programScores_ge5_v1.tsv",
        "Figure4C_Bcell_patient_deltas_verified.tsv", "Figure4C_sign_tests.tsv",
    ])
    receipt = {
        "input_sha256": {str(p): sha256(p) for p in bound_files},
        "historical_counts": {
            "path": str(args.source), "bytes": source_stat.st_size, "mtime_ns": source_stat.st_mtime_ns,
            "bounded_counts_payload_sha256": hashlib.sha256(memoryview(raw).cast("B")).hexdigest(),
            "bounded_counts_row_order_sha256": hashlib.sha256("\n".join(meta.cell_id).encode()).hexdigest(),
            "bounded_counts_column_order": symbols, "bounded_counts_dtype": raw.dtype.str,
            "bounded_counts_shape": raw.shape,
        },
        "source_counts_matrix": "/X", "library_column": "obs/n_counts",
        "normalization": "CP10k log1p then eligible-B cohort per-gene mean and population SD recomputed",
        "top50_rank_score": "original (51-rank)/50 weights normalized over measurable signature",
        "sample_min_B": 10, "sample_state_min_B": 5, "baseline": baseline,
        "analysis_units_by_scenario": by_scenario,
    }
    write_results(args, db, pair_rows, state_rows, norms, receipt)

