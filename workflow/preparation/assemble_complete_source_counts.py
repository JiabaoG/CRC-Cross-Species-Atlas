#!/usr/bin/env python3
"""Assemble lossless source-count matrices for the verified historical roster.

Versionless ENSG identifiers are shared between datasets. Features without an
unambiguous gene mapping receive dataset-specific SRC feature IDs, so no source
count is silently removed. QC metrics were computed on the original matrices.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from reextract_target_roster import manifest, roster

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ENSG = re.compile(r"^ENSG\d+$")


def read_mapping(path: Path, n_features: int) -> pd.DataFrame:
    m = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if len(m) != n_features or not np.array_equal(
            m.feature_index.astype(int).to_numpy(), np.arange(n_features)):
        raise ValueError(f"Feature mapping does not align with original source var: {path}")
    return m


def keys_and_projection(var: pd.DataFrame, mapping: pd.DataFrame, dataset: str):
    raw_ids = var.index.astype(str).to_numpy()
    fallback = var["ensembl"].astype(str).to_numpy() if "ensembl" in var else raw_ids
    keys, methods = [], []
    for i, (raw, second) in enumerate(zip(raw_ids, fallback)):
        a, b = raw.split(".")[0], second.split(".")[0]
        if ENSG.fullmatch(a) and ENSG.fullmatch(b) and a != b:
            raise ValueError(f"Conflicting Ensembl IDs in {dataset}: {raw} / {second}")
        if ENSG.fullmatch(a) or ENSG.fullmatch(b):
            keys.append(a if ENSG.fullmatch(a) else b)
            methods.append("source_Ensembl_versionless")
        elif (mapping.mapping_status.iloc[i] == "mapped" and
              ENSG.fullmatch(mapping.gencode_gene_id.iloc[i])):
            keys.append(mapping.gencode_gene_id.iloc[i])
            methods.append("GENCODE_v44_unambiguous_source_symbol")
        else:
            keys.append(f"SRC__{dataset}__F{i:06d}")
            methods.append("dataset_specific_unmapped_source_feature")
    unique = pd.Index(keys).unique()
    loc = unique.get_indexer(keys)
    projection = sparse.csr_matrix((np.ones(len(keys), dtype=np.int8),
                                    (np.arange(len(keys)), loc)),
                                   shape=(len(keys), len(unique)))
    gene_symbols = dict(zip(mapping.gencode_gene_id, mapping.gencode_gene_name))
    out_var = pd.DataFrame(index=pd.Index(unique, name="feature_id"))
    out_var["feature_id"] = unique.astype(str)
    out_var["gene_id"] = [x if ENSG.fullmatch(x) else "" for x in unique]
    out_var["feature_type"] = ["ENSG" if ENSG.fullmatch(x) else "unmapped_source_feature" for x in unique]
    out_var["gene_symbol"] = [gene_symbols.get(x, "") if ENSG.fullmatch(x) else "" for x in unique]
    provenance = pd.DataFrame({"dataset": dataset, "source_feature_index": np.arange(len(keys)),
                               "source_feature_id": raw_ids, "complete_feature_id": keys,
                               "mapping_method": methods})
    return projection, out_var, provenance


def per_dataset(args, entry: dict):
    dataset = entry["dataset"]
    source = args.out / "per_dataset_source" / f"{dataset}-source-counts.h5ad"
    dest = args.out / "per_dataset_complete" / f"{dataset}-complete-counts.h5ad"
    ledger = args.out / "ledgers" / f"{dataset}-matching.json"
    if dest.exists():
        with h5py.File(dest, "r") as h:
            shape = h["X"].attrs["shape"]
        if int(shape[0]) == json.loads(ledger.read_text())["target_count"]:
            print(f"RESUME complete {dataset}: {shape[0]} cells", flush=True)
            return str(dest)
        raise ValueError(f"Existing complete checkpoint has wrong shape: {dest}")
    if not source.is_file() or not ledger.is_file():
        raise FileNotFoundError(f"Missing original source-count checkpoint: {dataset}")
    a = ad.read_h5ad(source)
    mapping = read_mapping(args.out / "gene_mapping" / f"{dataset}-source-to-gencode.tsv", a.n_vars)
    if list(a.var_names.astype(str)) != mapping.source_feature_id.tolist():
        raise ValueError(f"Source feature IDs differ from GENCODE mapping in {dataset}")
    projection, var, provenance = keys_and_projection(a.var, mapping, dataset)
    x = (a.X @ projection).tocsr()
    x.sum_duplicates(); x.eliminate_zeros()
    if x.data.size and ((x.data < 0).any() or
                        not np.allclose(x.data, np.rint(x.data), atol=1e-6, rtol=0)):
        raise ValueError(f"Noninteger/negative mapped counts: {dataset}")
    if x.data.size and x.data.max() > np.iinfo(np.int32).max:
        raise ValueError(f"Count exceeds int32 in {dataset}")
    x.data = np.rint(x.data).astype(np.int32)
    total = np.asarray(x.sum(axis=1)).ravel().astype(np.int64)
    if not np.array_equal(total, a.obs.nCount_source.to_numpy(dtype=np.int64)):
        raise ValueError(f"Source count total changed during gene mapping in {dataset}")
    obs = a.obs.copy()
    obs["nCount_complete"] = total
    b = ad.AnnData(X=x, obs=obs, var=var)
    b.uns["provenance"] = {"source_count_h5ad": str(source),
                           "mapping": "versionless ENSG or dataset-specific SRC feature ID",
                           "source_count_retained": True, "cells_filtered": 0}
    dest.parent.mkdir(parents=True, exist_ok=True)
    b.write_h5ad(dest, compression="lzf")
    provenance.to_csv(args.out / "gene_mapping" / f"{dataset}-complete-feature-map.tsv",
                      sep="\t", index=False)
    print(f"DONE complete {dataset}: {b.n_obs} x {b.n_vars}; "
          f"{sum(var.feature_type == 'unmapped_source_feature')} source-specific features", flush=True)
    return str(dest)


def add_var_columns(path: Path):
    with h5py.File(path, "r+") as h:
        g = h["var"]
        ids = np.asarray(ad.io.read_elem(g[g.attrs["_index"]]), dtype=str)
        if not pd.Index(ids).is_unique:
            raise ValueError("Merged feature IDs duplicate")
        vals = {"feature_id": ids,
                "gene_id": np.asarray([x if ENSG.fullmatch(x) else "" for x in ids], dtype=object),
                "feature_type": np.asarray(["ENSG" if ENSG.fullmatch(x) else
                                            "unmapped_source_feature" for x in ids], dtype=object)}
        order = [x.decode() if isinstance(x, bytes) else str(x)
                 for x in g.attrs.get("column-order", [])]
        for key, values in vals.items():
            if key not in g:
                ad.io.write_elem(g, key, values)
                order.append(key)
        g.attrs["column-order"] = np.asarray(order, dtype=h5py.string_dtype("utf-8"))


def verify_complete(path: Path, expected: int):
    a = ad.read_h5ad(path, backed="r")
    try:
        if a.n_obs != expected or not a.obs_names.is_unique or not a.var_names.is_unique:
            raise ValueError(f"Invalid complete-count H5AD shape/IDs: {path}")
        if "feature_id" not in a.var or not np.array_equal(
                a.var.feature_id.astype(str).to_numpy(), a.var_names.astype(str).to_numpy()):
            raise ValueError("Feature ID provenance is absent")
        if not {"study_id", "dataset", "sample_id", "patient_id", "source_cell_id",
                "barcode", "old_cell_id", "source_h5ad", "nCount_source"} <= set(a.obs):
            raise ValueError("Required source/QC metadata absent")
        for start in range(0, a.n_obs, 2048):
            x = a.X[start:start + 2048, :]
            if not sparse.issparse(x) or (x.data.size and (
                    (x.data < 0).any() or not np.issubdtype(x.data.dtype, np.integer))):
                raise ValueError(f"Noninteger/dense counts at row {start}")
            totals = np.asarray(x.sum(axis=1)).ravel().astype(np.int64)
            if not np.array_equal(totals, a.obs.nCount_source.iloc[start:start + len(totals)].to_numpy()):
                raise ValueError(f"Count total differs from original source at row {start}")
        return {"path": str(path), "shape": [a.n_obs, a.n_vars],
                "datasets": int(a.obs.dataset.nunique()), "studies": int(a.obs.study_id.nunique()),
                "all_original_source_count_totals_preserved": True,
                "unmapped_source_specific_features": int((a.var.feature_type ==
                                                           "unmapped_source_feature").sum())}
    finally:
        a.file.close()


def assemble(args):
    rows = manifest(args.manifest, args.role)
    cross_role = args.role
    target = roster(args.crosswalk, cross_role, rows)
    files = [per_dataset(args, r) for r in rows]
    label = "external_606747" if args.role == "external" else "discovery_311474"
    build = args.out / f".{label}_lossless_build.h5ad"
    if build.exists():
        build.unlink()
    ad.experimental.concat_on_disk(files, str(build), join="outer", max_loaded_elems=50_000_000)
    add_var_columns(build)
    result = verify_complete(build, len(target))
    a = ad.read_h5ad(build, backed="r")
    try:
        if set(a.obs_names) != set(target.old_cell_id):
            raise ValueError("Lossless merged cell roster differs from historical atlas")
    finally:
        a.file.close()
    print(json.dumps(result, indent=2), flush=True)
    return build


def promote(args):
    label = "external_606747" if args.role == "external" else "discovery_311474"
    build = args.out / f".{label}_lossless_build.h5ad"
    expected = 606747 if args.role == "external" else 311474
    result = verify_complete(build, expected)
    final = args.out / f"{label}_source_counts.h5ad"
    if args.role == "external":
        qc = args.out / "external_606747_QC_counts.h5ad"
        if qc.exists(): qc.unlink()
    if final.exists(): final.unlink()
    os.replace(build, final)
    result["path"] = str(final)
    if args.role == "external":
        qc = args.out / "external_606747_QC_counts.h5ad"
        if subprocess.run(["cp", "-c", str(final), str(qc)], capture_output=True).returncode != 0:
            subprocess.run(["cp", "--reflink=auto", str(final), str(qc)], check=True)
        verify_complete(qc, expected)
    (args.out / f"{label}_lossless_QA.json").write_text(json.dumps(result, indent=2))
    print(json.dumps({"promoted": str(final), **result}, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=["assemble", "promote", "verify", "verify-joint"])
    p.add_argument("--role", choices=["external", "human"], default="external")
    p.add_argument("--manifest", type=Path, default=HERE / "rebuild_manifest.tsv")
    p.add_argument("--crosswalk", type=Path, default=ROOT /
                   "stage2A_inputs/audit/old_to_source_cell_crosswalk_verified.tsv.gz")
    p.add_argument("--out", type=Path, default=ROOT / "outputs/stage4_target_roster")
    args = p.parse_args()
    if args.command == "assemble": assemble(args)
    elif args.command == "promote": promote(args)
    elif args.command == "verify-joint":
        print(json.dumps(verify_complete(args.out / "human_joint_918221_source_counts_QC.h5ad",
                                         918221), indent=2))
    else:
        label = "external_606747" if args.role == "external" else "discovery_311474"
        print(json.dumps(verify_complete(args.out / f"{label}_source_counts.h5ad",
                                         606747 if args.role == "external" else 311474), indent=2))


if __name__ == "__main__":
    main()
