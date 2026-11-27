#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Human CRC scVI: the deduplicated 914,305-cell roster.

Called by run_v2.py after source, roster and annotation checks.

Outputs:
  preflight.json, dataset_batch_counts.csv, metadata_missingness.csv,
  hvg_seurat_v3_5000.tsv, human_scvi_5000hvg_counts.h5ad,
  scvi_model/, training_history_*.csv, human_scvi_latent_metadata.h5ad,
  training_manifest.json

The training counts are extracted by HDF5/CSR chunks; the complete 84,522-feature
matrix is NEVER fully loaded into RAM. Importantly, observed nonzero expression
is NOT proof that a source measured an unobserved gene. The optional standardized
feature-presence TSV allows explicit source-level measurement coverage filtering.
"""

import argparse
import gc
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

def log(msg):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def dump_json(path, payload):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False, default=str)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--input", type=Path, required=True, help="Verified V2 RAW-count H5AD")
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--mode", choices=["all", "prepare", "train"], default="all")
    p.add_argument("--hvg", type=int, default=5000)
    p.add_argument("--hvg-sample-per-dataset", type=int, default=3000,
                   help="Only for HVG selection. All cells are used in training.")
    p.add_argument("--hvg-min-dataset-cells", type=int, default=1000,
                   help="Tiny sources skipped ONLY during HVG selection")
    p.add_argument("--hvg-flavor", choices=["seurat_v3", "seurat_v3_paper"], default="seurat_v3")
    p.add_argument("--batch-key", default="dataset_uid")
    p.add_argument("--author-feature-policy", choices=["report", "require"], default="report",
                   help="report=do not automatically exclude author-ineligible genes; require=restrict HVG candidates")
    p.add_argument("--presence-tsv", type=Path, default=None,
                   help="Optional standardized TSV: dataset_uid, gene_id, measured (0/1)")
    p.add_argument("--min-measured-fraction", type=float, default=0.80,
                   help="Apply only when --presence-tsv is supplied; weighted by cell counts")
    p.add_argument("--strict-measurement", action="store_true",
                   help="Require --presence-tsv; otherwise don't start training")
    p.add_argument("--epochs", type=int, default=200)
    p.add_argument("--batch-size", type=int, default=256)
    p.add_argument("--latent", type=int, default=30)
    p.add_argument("--hidden", type=int, default=128)
    p.add_argument("--layers", type=int, default=2)
    p.add_argument("--dropout", type=float, default=0.1)
    p.add_argument("--patience", type=int, default=20)
    p.add_argument("--accelerator", choices=["auto", "gpu", "cpu", "mps"], default="auto")
    p.add_argument("--devices", type=int, default=1, help="Use 1 GPU first; multi-GPU needs DDP validation")
    p.add_argument("--cpu-threads", type=int, default=12)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--chunk-cells", type=int, default=2000)
    p.add_argument("--force-prepare", action="store_true")
    p.add_argument("--force-train", action="store_true")
    return p.parse_args()


def bool_series(col):
    return col.astype("string").str.strip().str.lower().isin(["true", "1", "yes", "t"])


def measurement_eligibility(var, obs, args):
    """Use an explicitly sourced measurement manifest; never infer measurement from zeros."""
    base = np.ones(len(var), dtype=bool)
    author_used = False
    if "author_analysis_feature_eligible" in var.columns:
        author_flag = bool_series(var["author_analysis_feature_eligible"]).to_numpy(dtype=bool)
        author_used = True
        if args.author_feature_policy == "require":
            base &= author_flag
    report = {"author_analysis_feature_eligible_used": author_used,
              "author_eligible_n": int(author_flag.sum()) if author_used else None,
              "author_feature_policy": args.author_feature_policy,
              "measurement_coverage_certified": False,
              "presence_manifest": None,
              "measurement_fraction_threshold": args.min_measured_fraction}
    if args.presence_tsv is None:
        if args.strict_measurement:
            raise RuntimeError("--strict-measurement requires --presence-tsv")
        log("WARNING: No standardized source feature-presence file. "
            "Gene measurement coverage is UNVERIFIED. Training will remain PROVISIONAL.")
        return base, report, None

    table = pd.read_csv(args.presence_tsv, sep="\t", dtype={"dataset_uid": "string", "gene_id": "string"})
    needed = {"dataset_uid", "gene_id", "measured"}
    if not needed.issubset(table.columns):
        raise ValueError(f"presence TSV must have {sorted(needed)}")
    datasets = obs[args.batch_key].astype(str).value_counts(sort=False)
    actual = set(datasets.index)
    known = set(table["dataset_uid"].dropna().astype(str))
    if known != actual:
        raise ValueError(f"Presence TSV datasets do not match: missing={sorted(actual-known)}, "
                         f"extra={sorted(known-actual)}")
    if table.duplicated(["dataset_uid", "gene_id"]).any():
        raise ValueError("Presence TSV contains duplicate (dataset_uid, gene_id) rows")
    measured = bool_series(table["measured"])
    ids = var.index.astype(str)
    if len(set(ids) & set(table["gene_id"].dropna().astype(str))) == 0:
        raise ValueError("gene_id in presence TSV must match merged var_names EXACTLY")
    # A compact weighted sum over source-specific positive feature IDs.
    weighted = pd.Series(0.0, index=ids)
    for dataset, subset in table.loc[measured].groupby("dataset_uid", observed=True):
        measured_genes = pd.Index(subset["gene_id"].astype(str)).intersection(ids)
        weighted.loc[measured_genes] += float(datasets[str(dataset)])
    fractions = weighted.to_numpy() / float(len(obs))
    base &= fractions >= args.min_measured_fraction
    report.update({"measurement_coverage_certified": True,
                   "presence_manifest": str(args.presence_tsv.resolve()),
                   "eligible_after_coverage_n": int(base.sum()),
                   "unknown_feature_ids_in_presence": int(len(set(table["gene_id"].astype(str))-set(ids)))})
    return base, report, pd.DataFrame({"gene_id": ids, "weighted_measured_fraction": fractions})


def prepare(args, prepared):
    import anndata as ad
    import scanpy as sc
    import h5py

    if not args.input.is_file():
        raise FileNotFoundError(f"Input not found: {args.input}. On another machine, copy H5AD or set --input.")
    if prepared.exists() and not args.force_prepare:
        log(f"Prepared file already exists. Reuse: {prepared}")
        return
    backed = ad.read_h5ad(args.input, backed="r")
    try:
        n, p = backed.shape
        obs = backed.obs.copy()
        var = backed.var.copy()
        log(f"Input: {n:,} cells x {p:,} features; X.dtype={backed.X.dtype}; X is backed")
        if (n, p) != (914305, 84522):
            raise ValueError(f"Expected the deduplicated roster (914305, 84522); got {(n, p)}")
        if not obs.index.is_unique or not var.index.is_unique:
            raise ValueError("Duplicate cell or gene IDs")
        if args.batch_key not in obs or obs[args.batch_key].isna().any():
            raise ValueError(f"{args.batch_key} missing or contains NA")
        if not np.issubdtype(backed.X.dtype, np.integer):
            raise ValueError("Expected integer RAW counts in .X; do not train on normalized data")
        key = args.batch_key
        batches = obs[key].astype(str)
        counts = batches.value_counts().sort_index()
        if len(counts) != 25:
            raise ValueError(f"Expected 25 source dataset batches; got {len(counts)}")
        counts.rename_axis(key).reset_index(name="n_cells").to_csv(
            args.outdir / "dataset_batch_counts.csv", index=False)
        missing = pd.DataFrame({"column": obs.columns,
                                "n_missing": [int(obs[c].isna().sum()) for c in obs.columns]})
        missing["missing_fraction"] = missing.n_missing / len(obs)
        missing.to_csv(args.outdir / "metadata_missingness.csv", index=False)
        for field in ["cohort_origin", "specimen_type", "platform", "enrichment_cell_types",
                      "SOLO_status", "technical_batch_status", "human_major"]:
            if field in obs.columns:
                cross = pd.crosstab(batches, obs[field].astype("string").fillna("NA"))
                cross.to_csv(args.outdir / f"batch_by_{field}.csv")
        metadata = {"n_cells": n, "n_genes": p, "X_dtype": str(backed.X.dtype),
                    "batch_key": key, "batch_counts": counts.to_dict(),
                    "cohort_origin": obs["cohort_origin"].astype(str).value_counts().to_dict()
                                     if "cohort_origin" in obs else None,
                    "specimen_type": obs["specimen_type"].astype(str).value_counts().to_dict()
                                     if "specimen_type" in obs else None,
                    "columns": list(obs.columns)}
        allowed, cov_report, coverage_table = measurement_eligibility(var, obs, args)
        metadata["gene_eligibility"] = cov_report
        if coverage_table is not None:
            coverage_table.to_csv(args.outdir / "measured_gene_coverage.tsv", sep="\t", index=False)
        dump_json(args.outdir / "preflight.json", metadata)
        candidates = np.flatnonzero(allowed)
        if len(candidates) < args.hvg:
            raise ValueError(f"Eligible feature count {len(candidates)} < --hvg {args.hvg}")
        # Balanced sampling is ONLY used to choose HVGs. No cells are removed from training.
        rng = np.random.default_rng(args.seed)
        all_batch_strings = batches.to_numpy()
        hvg_rows = []
        hvgs_skipped = {}
        for d, n_cells in counts.items():
            if n_cells < args.hvg_min_dataset_cells:
                hvgs_skipped[d] = int(n_cells)
                continue
            idx = np.flatnonzero(all_batch_strings == d)
            sampled = rng.choice(idx, size=min(args.hvg_sample_per_dataset, len(idx)), replace=False)
            hvg_rows.extend(sampled.tolist())
        if not hvg_rows:
            raise ValueError("No datasets large enough for HVG selection")
        rows = np.asarray(sorted(hvg_rows), dtype=np.int64)
        log(f"Selecting HVG on balanced {len(rows):,} cells, {len(candidates):,} candidate genes; "
            f"small datasets excluded from HVG stage only: {hvgs_skipped}")
        # Bounded reads, not one gigantic backed fancy slice.
        blocks = []
        for j in range(0, len(rows), args.chunk_cells):
            part = backed.X[rows[j:j+args.chunk_cells], :]
            if sparse.issparse(part):
                part = part[:, candidates].tocsr()
                if part.data.size and (np.min(part.data) < 0 or not np.all(np.isfinite(part.data))):
                    raise ValueError("Invalid count values in HVG sample")
            else:
                part = sparse.csr_matrix(np.asarray(part)[:, candidates])
            blocks.append(part)
        sampled_X = sparse.vstack(blocks, format="csr")
        del blocks
        sampled_obs = obs.iloc[rows][[key]].copy()
        sampled_obs[key] = sampled_obs[key].astype("category")
        hvg_data = ad.AnnData(X=sampled_X, obs=sampled_obs, var=var.iloc[candidates].copy())
        log("Running batch-aware Seurat v3 HVG (raw counts; scikit-misc required)")
        sc.pp.highly_variable_genes(hvg_data, n_top_genes=args.hvg,
                                   flavor=args.hvg_flavor, batch_key=key,
                                   subset=False, check_values=False)
        hvg_names = hvg_data.var_names[hvg_data.var["highly_variable"].to_numpy()]
        if len(hvg_names) != args.hvg:
            raise ValueError(f"Expected exactly {args.hvg} HVGs, got {len(hvg_names)}")
        hvg_stats = hvg_data.var.loc[hvg_names].copy()
        hvg_stats.insert(0, "selected_var_name", hvg_names.astype(str))
        hvg_stats.to_csv(args.outdir / f"hvg_{args.hvg_flavor}_{args.hvg}.tsv", sep="\t", index=False)
        if "author_analysis_feature_eligible" in hvg_stats.columns:
            eligible_selected = bool_series(hvg_stats["author_analysis_feature_eligible"]).sum()
            log(f"Author feature flag among HVGs: eligible={int(eligible_selected)}, "
                f"noneligible={len(hvg_stats)-int(eligible_selected)} "
                f"(policy={args.author_feature_policy})")
        selected_cols = np.flatnonzero(var.index.isin(hvg_names))
        log(f"HVG selected: {len(selected_cols)} genes. Build ALL-cell counts by bounded HDF5 chunks")
        del sampled_X, hvg_data
        gc.collect()
        # Placeholder: tiny 0-nnz CSR. Then fill the H5AD X CSR datasets in-place.
        # This avoids holding both the full 22k-gene and 5k-gene matrices in RAM.
        stub = ad.AnnData(X=sparse.csr_matrix((n, len(selected_cols)), dtype=np.int32),
                          obs=obs, var=var.iloc[selected_cols].copy())
        stub.uns["training_provenance"] = {
            "source_input": str(args.input), "source_shape": [n, p],
            "n_hvg_selection_cells": int(len(rows)),
            "hvg_flavor": args.hvg_flavor,
            "hvg_batch_key": args.batch_key,
            "hvg_small_batches_skipped": str(hvgs_skipped),
            "measurement_coverage_certified": bool(cov_report["measurement_coverage_certified"]),
            "warning": "Source level feature measurement unverified unless presence TSV supplied"}
        tmp = prepared.with_name(prepared.name + ".partial")
        if tmp.exists():
            tmp.unlink()
        with ad.settings.override(allow_write_nullable_strings=True):
            stub.write_h5ad(tmp)
        del stub
        gc.collect()
        with h5py.File(tmp, "r+") as f:
            g = f["X"]
            if g.attrs.get("encoding-type") not in ["csr_matrix", b"csr_matrix"]:
                raise RuntimeError("Unexpected h5ad X encoding. Expected csr_matrix")
            for name in ["data", "indices", "indptr"]:
                del g[name]
            d_data = g.create_dataset("data", shape=(0,), maxshape=(None,),
                                      dtype=np.int32, chunks=(262144,))
            d_indices = g.create_dataset("indices", shape=(0,), maxshape=(None,),
                                         dtype=np.int32, chunks=(262144,))
            d_ptr = g.create_dataset("indptr", shape=(n + 1,), dtype=np.int64,
                                     chunks=(min(n + 1, 131072),))
            d_ptr[0] = 0
            offset = 0
            for lo in range(0, n, args.chunk_cells):
                hi = min(n, lo + args.chunk_cells)
                block = backed.X[lo:hi, :]
                if sparse.issparse(block):
                    block = block[:, selected_cols].tocsr()
                else:
                    block = sparse.csr_matrix(np.asarray(block)[:, selected_cols])
                block.sum_duplicates()
                block.eliminate_zeros()
                if (block.data.size and (np.min(block.data) < 0 or not np.all(np.isfinite(block.data)))):
                    raise ValueError(f"Negative/nonfinite raw counts in rows {lo}:{hi}")
                if not np.issubdtype(block.data.dtype, np.integer):
                    raise ValueError("Non-integer counts encountered")
                empty = np.flatnonzero(np.diff(block.indptr) == 0)
                if len(empty):
                    raise ValueError(f"Cells with zero counts on the selected HVGs at rows {lo + empty[:10]}")
                new = offset + block.nnz
                d_data.resize((new,))
                d_indices.resize((new,))
                d_data[offset:new] = block.data.astype(np.int32, copy=False)
                d_indices[offset:new] = block.indices.astype(np.int32, copy=False)
                d_ptr[lo+1:hi+1] = block.indptr[1:].astype(np.int64, copy=False) + offset
                offset = new
                if lo == 0 or hi % 50000 < args.chunk_cells or hi == n:
                    log(f"Prepared count rows {hi:,}/{n:,}; nnz={offset:,}")
            log(f"H5AD CSR written, nnz={offset:,}; bytes without compression ~{offset * 8 / (1024**3):.1f} GiB")
        with h5py.File(tmp, "r") as check:
            ptr = check["X/indptr"][:]
            if (tuple(check["X"].attrs["shape"]) != (n, args.hvg)
                    or ptr.size != n + 1 or ptr[-1] != check["X/data"].size
                    or not (np.diff(ptr) > 0).all()):
                raise ValueError("Prepared counts failed shape or per-cell nonzero checks")
        os.replace(tmp, prepared)
        log(f"Prepared training file: {prepared}")
    finally:
        backed.file.close()


def train(args, prepared):
    import anndata as ad
    import scanpy as sc
    import scvi
    import torch
    if not prepared.is_file():
        raise FileNotFoundError(f"No prepared file at {prepared}. Run --mode prepare first.")
    model_dir = args.outdir / "scvi_model"
    if model_dir.exists() and not args.force_train:
        raise RuntimeError(f"Model directory already exists: {model_dir}; refusing to overwrite. "
                           "Use a NEW --outdir, or --force-train if intentional")
    torch.set_num_threads(max(1, args.cpu_threads))
    scvi.settings.seed = args.seed
    if torch.cuda.is_available():
        torch.set_float32_matmul_precision("high")
        for i in range(torch.cuda.device_count()):
            prop = torch.cuda.get_device_properties(i)
            log(f"CUDA GPU {i}: {prop.name}; VRAM={prop.total_memory/1024**3:.1f} GiB")
    else:
        log("CUDA unavailable. accelerator=auto will use CPU/MPS if supported; CPU training may be slow")
        if args.accelerator == "gpu":
            raise RuntimeError("--accelerator gpu requested but torch.cuda.is_available() is False")
    log(f"Read prepared ALL-cell input: {prepared}")
    adata = ad.read_h5ad(prepared)
    if not sparse.isspmatrix_csr(adata.X):
        adata.X = sparse.csr_matrix(adata.X)
    if adata.shape != (914305, 5000) or not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Expected 914,305 cells and 5,000 unique HVGs")
    if (not np.issubdtype(adata.X.dtype, np.integer) or (adata.X.data < 0).any()
            or not (np.diff(adata.X.indptr) > 0).all()):
        raise ValueError("Expected nonnegative integer counts with at least one entry per cell")
    if adata.obs[args.batch_key].isna().any() or adata.obs[args.batch_key].nunique() != 25:
        raise RuntimeError("Expected 25 non-missing dataset batches")
    adata.obs[args.batch_key] = adata.obs[args.batch_key].astype("category")
    log(f"Training data: {adata.n_obs:,} cells x {adata.n_vars:,} HVGs, "
        f"nnz={adata.X.nnz:,}, {adata.obs[args.batch_key].nunique()} batches")
    scvi.model.SCVI.setup_anndata(adata, batch_key=args.batch_key)
    model = scvi.model.SCVI(adata, n_hidden=args.hidden, n_latent=args.latent,
                            n_layers=args.layers, dropout_rate=args.dropout,
                            dispersion="gene", gene_likelihood="nb")
    config = {"source": str(prepared), "batch_key": args.batch_key,
              "n_cells": int(adata.n_obs), "n_hvg": int(adata.n_vars),
              "architecture": {"n_hidden": args.hidden, "n_latent": args.latent,
                               "n_layers": args.layers, "dropout_rate": args.dropout,
                               "dispersion": "gene", "gene_likelihood": "nb"},
              "training": {"max_epochs": args.epochs, "batch_size": args.batch_size,
                           "train_size": 0.9, "early_stopping": True,
                           "early_stopping_patience": args.patience,
                           "accelerator": args.accelerator, "devices": args.devices,
                           "cpu_threads": args.cpu_threads, "seed": args.seed},
              "versions": {"python": sys.version, "platform": platform.platform(),
                           "numpy": np.__version__, "anndata": ad.__version__,
                           "scanpy": sc.__version__, "scvi_tools": scvi.__version__,
                           "torch": torch.__version__},
              "source_level_measurement": "See preflight.json for measurement certification status"}
    dump_json(args.outdir / "training_manifest.json", config)
    log("Starting model.train; full cells in the AnnData, 90% train split + 10% validation")
    model.train(max_epochs=args.epochs, batch_size=args.batch_size,
                accelerator=args.accelerator, devices=args.devices,
                train_size=0.9, early_stopping=True,
                early_stopping_monitor="elbo_validation",
                early_stopping_patience=args.patience,
                check_val_every_n_epoch=1)
    log("Training completed. Save model and history before latent inference")
    model.save(model_dir, overwrite=True, save_anndata=False)
    for name, frame in model.history.items():
        try:
            frame.to_csv(args.outdir / ("training_history_" + str(name) + ".csv"))
        except Exception as exc:
            log(f"Could not export history {name}: {exc}")
    log("Computing latent space for all cells")
    latent = model.get_latent_representation(batch_size=args.batch_size).astype(np.float32)
    if latent.shape != (adata.n_obs, args.latent) or not np.isfinite(latent).all():
        raise RuntimeError(f"Invalid latent: shape={latent.shape}")
    # Small metadata + embedding file. Raw gene counts remain in prepared counts H5AD.
    out_latent = ad.AnnData(X=sparse.csr_matrix((adata.n_obs, 0), dtype=np.float32),
                           obs=adata.obs.drop(columns=[x for x in adata.obs.columns
                                                      if x.startswith("_scvi_")], errors="ignore").copy())
    out_latent.obsm["X_scVI"] = latent
    out_latent.uns["training_manifest_file"] = str(args.outdir / "training_manifest.json")
    latent_path = args.outdir / "human_scvi_latent_metadata.h5ad"
    tmp_latent = latent_path.with_suffix(".partial.h5ad")
    with ad.settings.override(allow_write_nullable_strings=True):
        out_latent.write_h5ad(tmp_latent, compression="gzip", compression_opts=1)
    os.replace(tmp_latent, latent_path)
    log(f"Latent + all metadata: {latent_path}; X_scVI={latent.shape}")
    log(f"Saved model directory: {model_dir}")


if __name__ == "__main__":
    raise SystemExit("Use run_v2.py as the workflow entry point.")
