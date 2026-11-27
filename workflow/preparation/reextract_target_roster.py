#!/usr/bin/env python3
"""Read-only re-extraction of the historical CRC atlas cell roster.

This is a targeted raw-count recovery, NOT an independent replay of the
authors' scAR/SOLO/annotation decisions. No cell is filtered by QC here.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from rebuild_counts import Source, gene_index, mapping_module, verify_file, ensure_var_gene_id, digest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DEFAULT_SOURCE = ROOT / "source_extracted_v1"
DEFAULT_MANIFEST = HERE / "rebuild_manifest.tsv"
DEFAULT_CROSSWALK = ROOT / "stage2A_inputs/audit/old_to_source_cell_crosswalk_verified.tsv.gz"
DEFAULT_GTF = HERE / "reference/gencode.v44.annotation.gtf.gz"
DEFAULT_OUT = ROOT / "outputs/stage4_target_roster"
REQUIRED_CROSSWALK = {"role", "source_dataset", "source_cell_id", "source_row_zero_based",
                      "old_cell_id", "match_method"}
DROPLET = {"10x", "10x 3' v1", "10x 3' v2", "10x 3' v3", "10x 5' v1",
           "10x 5' v2", "10x 5' v3", "TruDrop", "GEXSCOPE Singleron", "DNBelab C4"}
WELL = {"Microwell-seq", "SMARTer (C1)", "Smart-seq2",
        "scTrio-seq2_Dong_protocol", "scTrio-seq2_Tang_protocol"}


def manifest(path: Path, role: str) -> list[dict]:
    manifest_role = "discovery" if role == "human" else role
    rows = [r for r in csv.DictReader(path.open(), delimiter="\t") if r["role"] == manifest_role]
    if len(rows) != (21 if role == "external" else 4):
        raise ValueError(f"Expected 21 external or 4 discovery files, found {len(rows)}")
    if len(set(r["dataset"] for r in rows)) != len(rows):
        raise ValueError("Duplicate dataset in manifest")
    return rows


def roster(path: Path, role: str, rows: list[dict]) -> pd.DataFrame:
    x = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not REQUIRED_CROSSWALK <= set(x.columns):
        raise ValueError(f"Crosswalk lacks {REQUIRED_CROSSWALK - set(x.columns)}")
    x = x.loc[x.role == role].copy()
    if len(x) != (606747 if role == "external" else 311474):
        raise ValueError(f"Unexpected historical {role} roster length: {len(x)}")
    if set(x.source_dataset) != {r["dataset"] for r in rows}:
        raise ValueError("Crosswalk and manifest dataset sets disagree")
    if x[["source_dataset", "source_row_zero_based"]].duplicated().any():
        raise ValueError("Repeated source row in crosswalk")
    if x[["source_dataset", "source_cell_id"]].duplicated().any():
        raise ValueError("Repeated source cell ID within dataset")
    if x.old_cell_id.duplicated().any() or x.old_cell_id.eq("").any():
        raise ValueError("Duplicate/blank old atlas cell ID")
    x["source_row_zero_based"] = pd.to_numeric(x.source_row_zero_based, errors="raise").astype(np.int64)
    if (x.source_row_zero_based < 0).any():
        raise ValueError("Negative source row")
    return x


def preflight(args):
    rows = manifest(args.manifest, args.role)
    target = roster(args.crosswalk, args.role, rows)
    info = []
    for r in rows:
        p = args.source_root / r["relative_path"]
        if not p.is_file():
            raise FileNotFoundError(p)
        q = target[target.source_dataset == r["dataset"]]
        info.append({"dataset": r["dataset"], "target_count": len(q),
                     "source_h5ad": str(p), "source_file_bytes": p.stat().st_size,
                     "max_source_row": int(q.source_row_zero_based.max())})
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(info).to_csv(args.out / f"{args.role}_roster_preflight.tsv", sep="\t", index=False)
    print(json.dumps({"role": args.role, "n_target": len(target), "n_datasets": len(rows),
                      "unique_old_ids": target.old_cell_id.nunique(),
                      "unique_source_rows": len(target[["source_dataset", "source_row_zero_based"]].drop_duplicates())}))


def platform_mt_cutoff(platform: str) -> float | None:
    if platform == "BD Rhapsody":
        return 60.0
    if platform in DROPLET:
        return 40.0
    if platform in WELL:
        return 100.0  # actual executable branch in 20-Filter_mito.py
    return None


def extract_one(args, entry: dict, q: pd.DataFrame, annotation: tuple):
    dataset = entry["dataset"]
    src_path = args.source_root / entry["relative_path"]
    target_path = args.out / "per_dataset_source" / f"{dataset}-source-counts.h5ad"
    merge_path = args.out / "per_dataset_harmonized" / f"{dataset}-ensg-counts.h5ad"
    ledger_path = args.out / "ledgers" / f"{dataset}-matching.json"
    for p in (target_path, merge_path, ledger_path):
        p.parent.mkdir(parents=True, exist_ok=True)
    if target_path.exists() and merge_path.exists() and ledger_path.exists():
        ledger = json.loads(ledger_path.read_text())
        if ledger["target_count"] == len(q) and ledger["source_file_bytes"] == src_path.stat().st_size:
            verify_file(merge_path, expected_role=args.role)
            print(f"RESUME {dataset}: {len(q)} matched cells", flush=True)
            return ledger
        raise ValueError(f"Existing checkpoint is not compatible with roster: {dataset}")
    if any(p.exists() for p in (target_path, merge_path, ledger_path)):
        raise ValueError(f"Incomplete checkpoint for {dataset}; inspect before rerun")
    q = q.sort_values("source_row_zero_based", kind="stable").reset_index(drop=True)
    selected = q.source_row_zero_based.to_numpy(np.int64)
    by_id, symbols, mt_catalog, gtf_meta = annotation
    source = Source(src_path)
    try:
        if source.shape[0] != int(entry["source_rows_expected"]):
            raise ValueError(f"Source row count changed for {dataset}")
        if selected[-1] >= source.shape[0]:
            raise ValueError(f"Crosswalk source row out of range for {dataset}")
        mt_mask, mt_info, feature_rows, _, _ = mapping_module().map_mito_features(
            source.var, by_id, symbols, mt_catalog)
        full_mt = mt_info["mito_mapping_status"] == "COMPLETE_CHRM"
        partial_mt = mt_info["mito_mapping_status"] == "PARTIAL_CHRM_DIAGNOSTIC"
        names = [r["gencode_gene_name"] or str(r["source_feature_id"]) for r in feature_rows]
        hb_mask = np.asarray([bool(re.search(r"^HB[^(P)]", n)) for n in names])
        ribo_mask = np.asarray([n.startswith(("RPS", "RPL")) for n in names])
        projection, ensg_var, dropped_features, collapsed_features = gene_index(source.var)
        original_var = source.var.copy()
        original_var.index = original_var.index.astype(str)
        if not original_var.index.is_unique:
            raise ValueError(f"Source feature IDs not unique in {dataset}")
        original_var["source_feature_id"] = original_var.index.astype(str)
        original_var["gene_id"] = original_var.index.astype(str)
        original_var["harmonized_gene_id"] = [r["gencode_gene_id"] for r in feature_rows]
        original_var["gencode_gene_name"] = names
        original_var["gencode_chromosome"] = [r["gencode_chr"] for r in feature_rows]
        original_var["is_mito_chrm"] = np.asarray(mt_mask if mt_mask is not None else
                                                    [False] * source.shape[1], dtype=bool)
        original_var["is_hemoglobin"] = hb_mask
        original_var["is_ribosomal"] = ribo_mask
        np.asarray(feature_rows, dtype=object)  # mapping evaluated before any write
        pd.DataFrame(feature_rows).to_csv(args.out / "gene_mapping" /
                  f"{dataset}-source-to-gencode.tsv", sep="\t", index=False)
        blocks, observations, matched_rows = [], [], []
        mismatch = []
        for start in range(0, source.shape[0], args.chunk_rows):
            stop = min(start + args.chunk_rows, source.shape[0])
            left = int(np.searchsorted(selected, start, side="left"))
            right = int(np.searchsorted(selected, stop, side="left"))
            if left == right:
                continue
            local = selected[left:right] - start
            block_obs = source.read_obs(start, stop).iloc[local].reset_index(drop=True)
            expected = q.iloc[left:right].reset_index(drop=True)
            equal = block_obs.source_cell_id.astype(str).to_numpy() == expected.source_cell_id.to_numpy()
            if "source_sample_id" in expected and expected.source_sample_id.ne("").any():
                equal &= ((expected.source_sample_id.eq("").to_numpy()) |
                          (block_obs.sample_id.astype(str).to_numpy() ==
                           expected.source_sample_id.to_numpy()))
            if not equal.all():
                for i in np.flatnonzero(~equal):
                    mismatch.append({"source_row": int(selected[left + i]),
                                     "expected_id": expected.source_cell_id.iloc[i],
                                     "observed_id": block_obs.source_cell_id.iloc[i]})
                continue
            if set(block_obs.dataset.astype(str)) != {dataset}:
                raise ValueError(f"Dataset metadata mismatch in {dataset} rows {start}:{stop}")
            if set(block_obs.study_id.astype(str)) != {entry["study_id_expected"]}:
                raise ValueError(f"Study metadata mismatch in {dataset} rows {start}:{stop}")
            if "matrix_type" in block_obs and set(block_obs.matrix_type.astype(str)) != {"raw counts"}:
                raise ValueError(f"Source X is not declared raw counts in {dataset}")
            x = source.read_x(start, stop)[local, :].tocsr()
            if x.data.size and (not np.isfinite(x.data).all() or (x.data < 0).any() or
                                not np.allclose(x.data, np.rint(x.data), rtol=0, atol=1e-6)):
                raise ValueError(f"Noninteger/negative source count in {dataset}, rows {start}:{stop}")
            if x.data.size and x.data.max() > np.iinfo(np.int32).max:
                raise ValueError("Count value exceeds int32")
            x.data = np.rint(x.data).astype(np.int32)
            totals = np.asarray(x.sum(axis=1)).ravel().astype(np.int64)
            features = np.diff(x.indptr).astype(np.int32)
            def pct(mask):
                v = np.asarray(x[:, mask].sum(axis=1)).ravel()
                return np.where(totals > 0, 100 * v / np.maximum(totals, 1), np.nan)
            block_obs["old_cell_id"] = expected.old_cell_id.to_numpy()
            block_obs["source_row_zero_based"] = selected[left:right]
            block_obs["match_method"] = expected.match_method.to_numpy()
            block_obs["source_h5ad"] = entry["relative_path"]
            block_obs["source"] = args.role
            raw_barcode = block_obs.get("original_obs_names", block_obs.source_cell_id).astype(str)
            valid_barcode = ~raw_barcode.str.lower().isin(["", "nan", "none", "null"])
            block_obs["barcode"] = np.where(valid_barcode, raw_barcode, block_obs.source_cell_id)
            block_obs["barcode_provenance"] = np.where(valid_barcode, "original_obs_names",
                                                        "source_cell_id_fallback")
            block_obs["sample_uid"] = dataset + ":" + block_obs.sample_id.astype(str)
            block_obs["patient_uid"] = block_obs.study_id.astype(str) + ":" + block_obs.patient_id.astype(str)
            block_obs["technical_batch"] = np.where(
                block_obs.get("multiplex_batch", pd.Series([""] * len(block_obs))).astype(str).isin(["", "nan"]),
                block_obs.sample_uid, dataset + ":" +
                block_obs.get("multiplex_batch", pd.Series([""] * len(block_obs))).astype(str))
            block_obs["nCount_source"] = totals
            block_obs["nFeature_source"] = features
            block_obs["pct_counts_hb"] = pct(hb_mask)
            block_obs["pct_counts_ribo"] = pct(ribo_mask)
            block_obs["pct_counts_mt_complete"] = pct(mt_mask) if full_mt else np.nan
            block_obs["pct_counts_mt_partial_diagnostic"] = pct(mt_mask) if partial_mt else np.nan
            block_obs["mt_mapping_status"] = mt_info["mito_mapping_status"]
            cutoff = block_obs.platform.astype(str).map(platform_mt_cutoff)
            block_obs["author_mt_threshold_pct"] = cutoff
            if args.role == "external":
                block_obs["author_premerge_400counts_100genes_pass"] = (totals >= 400) & (features >= 100)
            else:
                block_obs["discovery_200_9000_feature_diagnostic_pass"] = ((features > 200) & (features < 9000))
                block_obs["discovery_mt30_diagnostic_pass"] = pd.Series(
                    np.where(full_mt, block_obs.pct_counts_mt_complete < 30, pd.NA), dtype="boolean")
            block_obs["author_platform_mt_pass"] = pd.Series(
                np.where(full_mt & cutoff.notna(), block_obs.pct_counts_mt_complete < cutoff, pd.NA),
                dtype="boolean")
            block_obs["author_late_mt50_pass"] = pd.Series(
                np.where(full_mt, block_obs.pct_counts_mt_complete < 50, pd.NA), dtype="boolean")
            block_obs.index = pd.Index(block_obs.old_cell_id.astype(str), name="cell_id")
            for col in block_obs.columns:
                if block_obs[col].dtype == object:
                    block_obs[col] = block_obs[col].astype(str)
            blocks.append(x)
            observations.append(block_obs)
            matched_rows.extend(selected[left:right].tolist())
        ledger = {"role": args.role, "dataset": dataset, "source_h5ad": str(src_path),
                  "source_file_bytes": src_path.stat().st_size, "source_rows": source.shape[0],
                  "target_count": len(q), "source_matched_count": len(matched_rows),
                  "unmatched_count": len(q) - len(matched_rows),
                  "duplicated_or_ambiguous_count": len(mismatch), "mismatches": mismatch[:100],
                  "mt_mapping_status": mt_info["mito_mapping_status"],
                  "chrM_coverage": mt_info["chrM_gene_coverage_fraction"],
                  "n_non_ensg_features_not_in_harmonized_matrix": dropped_features,
                  "n_duplicate_ensg_features_collapsed": collapsed_features,
                  "source_features": source.shape[1], "harmonized_ensg_features": len(ensg_var)}
        ledger_path.write_text(json.dumps(ledger, indent=2))
        if len(matched_rows) != len(q) or mismatch:
            raise ValueError(f"Source matching incomplete/ambiguous for {dataset}; see {ledger_path}")
        matrix = sparse.vstack(blocks, format="csr")
        obs = pd.concat(observations, axis=0)
        if not obs.index.is_unique or len(obs) != len(q) or not np.array_equal(np.asarray(matched_rows), selected):
            raise ValueError("Source row ordering/uniqueness failure")
        raw = ad.AnnData(X=matrix, obs=obs, var=original_var)
        raw.uns["provenance"] = {"purpose": "historical roster raw-count re-extraction; no QC filtering",
                                 "source_h5ad": str(src_path), "crosswalk": str(args.crosswalk),
                                 "gencode_v44_md5": gtf_meta["observed_md5"]}
        raw.write_h5ad(target_path, compression="lzf")
        mapped = (matrix @ projection).tocsr()
        mapped.sum_duplicates(); mapped.eliminate_zeros()
        if mapped.data.size and mapped.data.max() > np.iinfo(np.int32).max:
            raise ValueError("Harmonized count exceeds int32")
        mapped.data = mapped.data.astype(np.int32)
        obs["nCount_harmonized_ensg"] = np.asarray(mapped.sum(axis=1)).ravel().astype(np.int64)
        out = ad.AnnData(X=mapped, obs=obs, var=ensg_var)
        out.uns["provenance"] = {"purpose": "source integer counts mapped to versionless ENSG; no QC filtering",
                                 "source_h5ad": str(src_path), "original_counts_h5ad": str(target_path),
                                 "dropped_non_ensg_features": dropped_features}
        out.write_h5ad(merge_path, compression="lzf")
        verify_file(merge_path, expected_role=args.role)
        print(f"DONE {dataset}: {len(q)} matched; {source.shape[1]} raw features, "
              f"{len(ensg_var)} harmonized genes", flush=True)
        return ledger
    finally:
        source.close()


def extract(args):
    rows = manifest(args.manifest, args.role)
    target = roster(args.crosswalk, args.role, rows)
    chosen = [r for r in rows if not args.dataset or r["dataset"] == args.dataset]
    if not chosen:
        raise ValueError(f"Dataset not in {args.role} manifest: {args.dataset}")
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "gene_mapping").mkdir(exist_ok=True)
    annotation = mapping_module().read_gencode_v44(args.gtf)
    ledgers = []
    for r in chosen:
        ledgers.append(extract_one(args, r, target[target.source_dataset == r["dataset"]], annotation))
    pd.DataFrame([{k: v for k, v in x.items() if k != "mismatches"} for x in ledgers]).to_csv(
        args.out / f"{args.role}_matching_partial.tsv", sep="\t", index=False)


def add_numeric_obs_columns(path: Path, columns: dict[str, np.ndarray]):
    with h5py.File(path, "r+") as h:
        group = h["obs"]
        order = [x.decode() if isinstance(x, bytes) else str(x)
                 for x in group.attrs.get("column-order", [])]
        for name, values in columns.items():
            if name not in group:
                ad.io.write_elem(group, name, np.asarray(values, dtype=np.float64))
                order.append(name)
        group.attrs["column-order"] = np.asarray(order, dtype=h5py.string_dtype("utf-8"))


def complete_author_qc_metrics(raw_path: Path, mapped_path: Path):
    """Add the author's reproducible top-20 and log1p QC descriptions.

    These are metrics only; no counts are transformed and no cells are filtered.
    """
    with h5py.File(raw_path, "r") as h_raw, h5py.File(mapped_path, "r") as h_mapped:
        if ("pct_counts_in_top_20_genes" in h_raw["obs"] and
                "pct_counts_in_top_20_genes" in h_mapped["obs"]):
            return
    a = ad.read_h5ad(raw_path, backed="r")
    try:
        top20 = np.empty(a.n_obs, dtype=np.float64)
        for start in range(0, a.n_obs, 1024):
            x = a.X[start:start + 1024, :].tocsr()
            total = np.asarray(x.sum(axis=1)).ravel()
            for i in range(x.shape[0]):
                v = x.data[x.indptr[i]:x.indptr[i + 1]]
                best = v.sum() if len(v) <= 20 else np.partition(v, len(v) - 20)[-20:].sum()
                top20[start + i] = 100 * best / total[i] if total[i] > 0 else np.nan
        cols = {"pct_counts_in_top_20_genes": top20,
                "log1p_total_counts": np.log1p(a.obs.nCount_source.to_numpy(dtype=np.float64)),
                "log1p_n_genes_by_counts": np.log1p(a.obs.nFeature_source.to_numpy(dtype=np.float64))}
    finally:
        a.file.close()
    add_numeric_obs_columns(raw_path, cols)
    add_numeric_obs_columns(mapped_path, cols)


def merge(args):
    rows = manifest(args.manifest, args.role)
    target = roster(args.crosswalk, args.role, rows)
    files, ledgers = [], []
    for r in rows:
        dataset = r["dataset"]
        p = args.out / "per_dataset_harmonized" / f"{dataset}-ensg-counts.h5ad"
        q = args.out / "ledgers" / f"{dataset}-matching.json"
        if not p.is_file() or not q.is_file():
            raise FileNotFoundError(f"Missing completed dataset checkpoint for {dataset}")
        ledger = json.loads(q.read_text())
        if ledger["source_matched_count"] != ledger["target_count"] or ledger["unmatched_count"]:
            raise ValueError(f"Unmatched target cells in {dataset}")
        raw = args.out / "per_dataset_source" / f"{dataset}-source-counts.h5ad"
        complete_author_qc_metrics(raw, p)
        files.append(str(p)); ledgers.append(ledger)
    if sum(r["source_matched_count"] for r in ledgers) != len(target):
        raise ValueError("Merged roster does not equal independently matched per-dataset counts")
    output = args.out / ("external_606747_source_counts.h5ad" if args.role == "external" else
                         "discovery_311474_source_counts.h5ad")
    if output.exists():
        raise FileExistsError(output)
    temporary = output.with_name("." + output.stem + ".assembling.h5ad")
    if temporary.exists():
        temporary.unlink()
    ad.experimental.concat_on_disk(files, str(temporary), join="outer", max_loaded_elems=50_000_000)
    ensure_var_gene_id(temporary)
    report = verify_file(temporary, expected_role=args.role)
    if report["n_cells"] != len(target):
        raise ValueError("Merged cell count disagrees with roster")
    merged = ad.read_h5ad(temporary, backed="r")
    try:
        observed = pd.Index(merged.obs_names.astype(str))
        if set(observed) != set(target.old_cell_id):
            raise ValueError("Merged historical cell IDs are not exactly the target roster")
        match = merged.obs[["dataset", "source_cell_id", "source_row_zero_based",
                            "old_cell_id", "sample_id", "patient_id", "source_h5ad",
                            "match_method"]].copy()
        match.to_csv(args.out / f"{args.role}_old_atlas_to_source_one_to_one.tsv", sep="\t",
                     index_label="cell_id")
        group = merged.obs.groupby(["study_id", "dataset", "sample_id"], observed=True)
        qc_gate = ("author_premerge_400counts_100genes_pass" if args.role == "external" else
                   "discovery_200_9000_feature_diagnostic_pass")
        sample = group.agg(n_cells=("old_cell_id", "size"),
                           median_nCount=("nCount_source", "median"),
                           median_nFeature=("nFeature_source", "median"),
                           median_pct_hb=("pct_counts_hb", "median"),
                           median_pct_ribo=("pct_counts_ribo", "median"),
                           median_pct_top20=("pct_counts_in_top_20_genes", "median"),
                           median_pct_mt_complete=("pct_counts_mt_complete", "median"),
                           median_pct_mt_partial_diagnostic=("pct_counts_mt_partial_diagnostic", "median"),
                           premerge_or_discovery_count_gate_pass=(qc_gate, "sum"),
                           author_platform_mt_pass=("author_platform_mt_pass", "sum"),
                           author_late_mt50_pass=("author_late_mt50_pass", "sum"),
                           mt_status=("mt_mapping_status", "first"))
        for metric in ("nCount_source", "nFeature_source", "pct_counts_hb",
                       "pct_counts_mt_complete", "pct_counts_mt_partial_diagnostic"):
            sample[f"{metric}_q25"] = group[metric].quantile(.25)
            sample[f"{metric}_q75"] = group[metric].quantile(.75)
        sample["author_platform_mt_evaluable"] = group["author_platform_mt_pass"].count()
        sample["author_late_mt50_evaluable"] = group["author_late_mt50_pass"].count()
        sample.to_csv(args.out / f"{args.role}_per_sample_QC.tsv", sep="\t")
        qc_cols = ["nCount_source", "nFeature_source", "log1p_total_counts",
                   "log1p_n_genes_by_counts", "pct_counts_in_top_20_genes", "pct_counts_mt_complete",
                   "pct_counts_mt_partial_diagnostic", "pct_counts_hb", "pct_counts_ribo",
                   qc_gate, "author_platform_mt_pass", "author_late_mt50_pass", "mt_mapping_status"]
        if args.role == "human":
            qc_cols.append("discovery_mt30_diagnostic_pass")
        qc = merged.obs[qc_cols]
        qc.to_csv(args.out / f"{args.role}_per_cell_QC.tsv.gz", sep="\t", compression="gzip",
                  index_label="cell_id")
    finally:
        merged.file.close()
    os.replace(temporary, output)
    pd.DataFrame([{k: v for k, v in x.items() if k != "mismatches"} for x in ledgers]).to_csv(
        args.out / f"{args.role}_cell_flow.tsv", sep="\t", index=False)
    if args.role == "external":
        qc_path = args.out / "external_606747_QC_counts.h5ad"
        if qc_path.exists():
            raise FileExistsError(qc_path)
        # The source-count file already carries independently recalculated QC columns.
        # Clone/reflink when supported; otherwise this is an ordinary full copy.
        import subprocess
        if subprocess.run(["cp", "-c", str(output), str(qc_path)], capture_output=True).returncode != 0:
            subprocess.run(["cp", "--reflink=auto", str(output), str(qc_path)],
                           check=True)
        verify_file(qc_path, expected_role="external")
    print(json.dumps({"role": args.role, "output": str(output), "shape": [report["n_cells"], report["n_genes"]],
                      "matched": sum(r["source_matched_count"] for r in ledgers),
                      "unmatched": sum(r["unmatched_count"] for r in ledgers)}, indent=2))


def joint(args):
    from assemble_complete_source_counts import add_var_columns, verify_complete
    ext = args.out / "external_606747_QC_counts.h5ad"
    dis = args.out / "discovery_311474_source_counts.h5ad"
    for p in (ext, dis):
        if not p.is_file():
            raise FileNotFoundError(p)
    old = ad.read_h5ad(ext, backed="r")
    new = ad.read_h5ad(dis, backed="r")
    try:
        if old.n_obs != 606747 or new.n_obs != 311474:
            raise ValueError("Incorrect historical external/discovery roster sizes")
        if set(old.obs_names) & set(new.obs_names):
            raise ValueError("Discovery and external old cell IDs overlap")
        if set(old.obs.source_cell_id.astype(str)) & set(new.obs.source_cell_id.astype(str)):
            raise ValueError("Discovery and external source cell IDs overlap")
    finally:
        old.file.close(); new.file.close()
    output = args.out / "human_joint_918221_source_counts_QC.h5ad"
    if output.exists():
        raise FileExistsError(output)
    temporary = output.with_name("." + output.stem + ".assembling.h5ad")
    if temporary.exists():
        temporary.unlink()
    ad.experimental.concat_on_disk([str(ext), str(dis)], str(temporary), join="outer",
                                   max_loaded_elems=50_000_000)
    add_var_columns(temporary)
    report = verify_complete(temporary, 918221)
    if report["shape"][0] != 918221:
        raise ValueError("Joint cell count mismatch")
    os.replace(temporary, output)
    print(json.dumps(report, indent=2))


def compare_discovery(args):
    historical = roster(args.crosswalk, "human", manifest(args.manifest, "human"))
    new_path = args.out.parent / "stage3_rebuild/discovery_reprocessed_counts.h5ad"
    if not new_path.is_file():
        raise FileNotFoundError(f"New 311482 comparison object is absent: {new_path}")
    new = ad.read_h5ad(new_path, backed="r")
    try:
        if new.n_obs != 311482:
            raise ValueError(f"Expected 311482 new Pelka cells, observed {new.n_obs}")
        current = new.obs[["dataset", "source_cell_id"]].copy()
    finally:
        new.file.close()
    prior = historical[["source_dataset", "source_cell_id"]].rename(
        columns={"source_dataset": "dataset"})
    old_ids = set(map(tuple, prior.to_numpy()))
    new_ids = set(map(tuple, current.to_numpy()))
    differences = ([{"dataset": d, "source_cell_id": c, "difference": "old_only"}
                    for d, c in sorted(old_ids - new_ids)] +
                   [{"dataset": d, "source_cell_id": c, "difference": "new_only"}
                    for d, c in sorted(new_ids - old_ids)])
    if len(old_ids) != 311474 or len(new_ids) != 311482:
        raise ValueError("Discovery source identities are not unique")
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(differences).to_csv(args.out / "discovery_311474_vs_311482_ID_differences.tsv",
                                     sep="\t", index=False)
    summary = {"historical_discovery": len(old_ids), "new_reprocessed_discovery": len(new_ids),
               "old_only": len(old_ids - new_ids), "new_only": len(new_ids - old_ids),
               "net_difference": len(new_ids) - len(old_ids), "automatically_added": 0}
    (args.out / "discovery_311474_vs_311482_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=["preflight", "extract", "merge", "joint", "compare-discovery"])
    p.add_argument("--role", choices=["external", "human"], default="external")
    p.add_argument("--dataset")
    p.add_argument("--source-root", type=Path, default=DEFAULT_SOURCE)
    p.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    p.add_argument("--crosswalk", type=Path, default=DEFAULT_CROSSWALK)
    p.add_argument("--gtf", type=Path, default=DEFAULT_GTF)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--chunk-rows", type=int, default=10000)
    args = p.parse_args()
    if args.chunk_rows < 1:
        p.error("--chunk-rows must be positive")
    if args.command == "preflight": preflight(args)
    elif args.command == "extract": extract(args)
    elif args.command == "merge": merge(args)
    elif args.command == "joint": joint(args)
    else: compare_discovery(args)


if __name__ == "__main__":
    main()
