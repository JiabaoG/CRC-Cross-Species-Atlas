#!/usr/bin/env python3
"""Build sparse, integer-count CRC H5ADs from author loader-stage H5ADs.

This is a subset rebuild, not a claim that scAR/SOLO/seed/scANVI were replayed.
Source H5ADs are opened read-only. All checkpoints are new files.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
STAGE2A = Path(os.environ.get("STAGE2A_HELPER", str(HERE.parent /
                 "stage2A_audit_20261026/audit_stage2A_h5ads.py")))
CORE = ("study_id", "dataset", "sample_id", "patient_id", "platform")
OPTIONAL = ("sample_type", "sample_tissue", "medical_condition", "enrichment_cell_types",
            "treatment_status_before_resection", "original_obs_names", "multiplex_batch",
            "matrix_type", "tumor_source", "anatomic_location", "cell_type_study")
ENSG = re.compile(r"^ENSG\d+$")


def mapping_module():
    spec = importlib.util.spec_from_file_location("stage2a_mapping", STAGE2A)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        for part in iter(lambda: handle.read(4 << 20), b""):
            h.update(part)
    return h.hexdigest()


def decode(values):
    arr = np.asarray(values)
    if arr.dtype.kind == "S" or arr.dtype.kind == "O":
        return np.asarray([x.decode("utf-8") if isinstance(x, bytes) else str(x)
                           for x in arr], dtype=object)
    return arr


class Source:
    def __init__(self, path):
        self.path = Path(path)
        self.f = h5py.File(path, "r")
        if not isinstance(self.f["X"], h5py.Group) or set(self.f["X"]) != {"data", "indices", "indptr"}:
            raise ValueError("Expected CSR H5AD X, refusing dense/full-memory input")
        self.shape = tuple(int(x) for x in self.f["X"].attrs["shape"])
        if self.f["X"].attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("Expected CSR count matrix")
        self.var = ad.io.read_elem(self.f["var"])
        if len(self.var) != self.shape[1]:
            raise ValueError("Var/feature count mismatch")
        for name in CORE:
            if name not in self.f["obs"]:
                raise ValueError(f"Missing required obs field: {name}")
        self.categories = {}
        for name in CORE + OPTIONAL:
            if name in self.f["obs"] and isinstance(self.f["obs"][name], h5py.Group):
                grp = self.f["obs"][name]
                if grp.attrs.get("encoding-type") == "categorical":
                    self.categories[name] = decode(grp["categories"][:])

    def read_obs(self, start, stop):
        grp = self.f["obs"]
        result = {"source_cell_id": decode(grp[grp.attrs.get("_index", "_index")][start:stop])}
        for name in CORE + OPTIONAL:
            if name not in grp:
                continue
            node = grp[name]
            if name in self.categories:
                codes = node["codes"][start:stop]
                cats = self.categories[name]
                result[name] = np.asarray([str(cats[c]) if c >= 0 else "" for c in codes], dtype=object)
            else:
                result[name] = decode(node[start:stop]).astype(str)
        return pd.DataFrame(result)

    def read_x(self, start, stop):
        grp = self.f["X"]
        ptr = grp["indptr"][start:stop + 1].astype(np.int64)
        lo, hi = int(ptr[0]), int(ptr[-1])
        x = sparse.csr_matrix((grp["data"][lo:hi], grp["indices"][lo:hi], ptr - lo),
                              shape=(stop - start, self.shape[1]))
        x.sum_duplicates()
        x.eliminate_zeros()  # Scanpy n_genes counts expressed features, not stored zeros
        return x

    def close(self):
        self.f.close()


def gene_index(var):
    # Versionless Ensembl is the author harmonization key; never infer a symbol-only ID.
    raw = var.index.astype(str)
    fallback = var["ensembl"].astype(str).to_numpy() if "ensembl" in var else raw
    ids = []
    for first, second in zip(raw, fallback):
        a, b = first.split(".")[0], second.split(".")[0]
        if ENSG.fullmatch(a) and ENSG.fullmatch(b) and a != b:
            raise ValueError(f"Conflicting source Ensembl IDs: {first} versus {second}")
        ids.append(a if ENSG.fullmatch(a) else b if ENSG.fullmatch(b) else "")
    keep = np.asarray([bool(x) for x in ids])
    ids = np.asarray(ids, dtype=object)
    unique = pd.Index(ids[keep]).unique().to_numpy()
    positions = pd.Index(unique).get_indexer(ids[keep])
    projection = sparse.csr_matrix((np.ones(int(keep.sum()), dtype=np.int8),
                                    (np.flatnonzero(keep), positions)),
                                   shape=(len(ids), len(unique)))
    symbol_col = next((c for c in ("symbol", "GeneSymbol", "gene_name") if c in var), None)
    symbols = var[symbol_col].astype(str).to_numpy() if symbol_col else np.full(len(var), "")
    symbol_map = {}
    for idx, gene in enumerate(ids):
        if gene and gene not in symbol_map:
            symbol_map[gene] = symbols[idx]
    out_var = pd.DataFrame(index=pd.Index(unique, name="gene_id"))
    out_var["gene_id"] = unique
    out_var["gene_symbol"] = [symbol_map.get(g, "") for g in unique]
    return projection, out_var, int((~keep).sum()), int(keep.sum() - len(unique))


def make_obs(block, keep, role, dataset):
    block = block.loc[keep].copy()
    for name in CORE:
        if block[name].eq("").any():
            raise ValueError(f"Missing {name} for retained {dataset} cells")
    block["source"] = role
    raw_barcode = block.get("original_obs_names", block["source_cell_id"]).astype(str)
    valid_barcode = ~raw_barcode.str.lower().isin(["", "nan", "none", "null"])
    block["barcode"] = np.where(valid_barcode, raw_barcode, block["source_cell_id"])
    block["barcode_provenance"] = np.where(valid_barcode, "original_obs_names", "source_cell_id_fallback")
    block["sample_uid"] = dataset + ":" + block["sample_id"].astype(str)
    block["patient_uid"] = block["study_id"].astype(str) + ":" + block["patient_id"].astype(str)
    block["patient_uid_harmonized"] = block["patient_uid"]
    # Exact cross-study patient identity correction in author's Harmonize_datasets.py.
    if dataset == "Borras_2023_KUL5_CD45Pos":
        approved_ids = tuple(os.environ["CRC_BORRAS_JOANITO_RECONCILED_PATIENTS"].split(","))
        if len(approved_ids) != 2 or len(set(approved_ids)) != 2 or not all(approved_ids):
            raise ValueError("Use the two exact harmonized IDs from the approved crosswalk")
        for patient in approved_ids:
            block.loc[block["patient_id"].astype(str) == patient, "patient_uid_harmonized"] = (
                "Joanito_2022_Nat_Genet:" + patient)
    if "multiplex_batch" in block:
        batch = block["multiplex_batch"].astype(str)
        block["technical_batch"] = np.where(batch.ne("") & batch.ne("nan"),
                                             dataset + ":" + batch,
                                             block["sample_uid"])
    else:
        block["technical_batch"] = block["sample_uid"]
    block.index = pd.Index([f"{role}|{dataset}|{s}" for s in block["source_cell_id"]],
                           name="cell_id")
    for name in block.columns:
        block[name] = block[name].astype(str)
    return block


def author_scope_mask(obs, dataset):
    """Only source-selection rules that affect this project's 21 inputs."""
    mask = np.ones(len(obs), dtype=bool)
    if dataset == "Chen_2024":
        if "sample_tissue" not in obs:
            raise ValueError("Chen source lacks author's sample_tissue filter field")
        mask &= obs["sample_tissue"].astype(str).to_numpy() != "small intestine"
    elif dataset == "MUI_Innsbruck":
        if "sample_tissue" not in obs or "sample_type" not in obs:
            raise ValueError("MUI source lacks sample_tissue/sample_type")
        tissue = obs["sample_tissue"].astype(str).str.lower()
        mask &= ~tissue.isin(["nan", "", "none"]).to_numpy()
        # The upstream BD branch removes tagged Multiplets before its BD seed model.
        mask &= obs["sample_type"].astype(str).to_numpy() != "Multiplet"
    return mask


def study(args):
    import warnings
    # Avoid thousands of tiny output H5ADs when the loader includes millions of
    # mostly empty background barcodes (Lee/Guo). Still read only one CSR block.
    if args.chunk_rows == 10000:
        with h5py.File(args.input, "r") as peek:
            if int(peek["X"].attrs["shape"][0]) > 1_000_000:
                args.chunk_rows = 100000
    args.outdir.mkdir(parents=True, exist_ok=True)
    final = args.outdir / f"{args.dataset}-counts.h5ad"
    chunks = args.outdir / f".{args.dataset}.chunks"
    ledger = args.outdir / f"{args.dataset}-cell_flow.json"
    if final.exists():
        raise FileExistsError(f"Refusing to overwrite {final}")
    if ledger.exists():
        raise FileExistsError("Ledger exists without final H5AD; inspect incomplete run")
    chunks.mkdir(exist_ok=True)
    state_path = chunks / "state.json"
    state = {"source": str(args.input.resolve()), "source_bytes": args.input.stat().st_size,
             "source_mtime_ns": args.input.stat().st_mtime_ns, "dataset": args.dataset,
             "role": args.role, "chunk_rows": args.chunk_rows, "gencode_md5": digest(args.gtf, "md5")}
    if state_path.exists():
        if json.loads(state_path.read_text()) != state:
            raise ValueError("Incomplete chunks belong to different inputs/settings")
    else:
        state_path.write_text(json.dumps(state, indent=2))
    source = Source(args.input)
    try:
        if args.expected_source_rows is not None and source.shape[0] != args.expected_source_rows:
            raise ValueError(f"Source row count changed for {args.dataset}: {source.shape[0]}")
        mapping = mapping_module()
        by_id, symbols, mt_catalog, gtf_meta = mapping.read_gencode_v44(args.gtf)
        mt_mask, mt_info, _, _, _ = mapping.map_mito_features(source.var, by_id, symbols, mt_catalog)
        full_mt = mt_info["mito_mapping_status"] == "COMPLETE_CHRM"
        if not full_mt:
            warnings.warn(f"{args.dataset}: incomplete chrM mapping; MT filter skipped, logged deviation")
        projection, var, n_nonensg, n_collapsed = gene_index(source.var)
        if n_nonensg == len(source.var):
            raise ValueError("No Ensembl gene IDs; cannot harmonize")
        stats_cells = np.zeros(len(var), dtype=np.int64)
        stats_counts = np.zeros(len(var), dtype=np.int64)
        paths = []
        counts = {"input_barcodes": source.shape[0], "pass_author_scope": 0,
                  "pass_premerge_400_100": 0,
                  "pass_platform_mt": 0, "removed_mt": 0, "unknown_platform": 0,
                  "n_non_ensg_features": n_nonensg, "n_duplicate_ensg_collapsed": n_collapsed}
        for start in range(0, source.shape[0], args.chunk_rows):
            stop = min(start + args.chunk_rows, source.shape[0])
            x = source.read_x(start, stop)
            if x.data.size and (not np.isfinite(x.data).all() or (x.data < 0).any() or
                                not np.allclose(x.data, np.rint(x.data), rtol=0, atol=1e-6)):
                raise ValueError(f"Noninteger/negative source counts in {start}:{stop}")
            total = np.asarray(x.sum(axis=1)).ravel()
            feature = np.diff(x.indptr)  # after sum_duplicates, equivalent to Scanpy n_genes
            obs = source.read_obs(start, stop)
            if set(obs["dataset"].astype(str)) != {args.dataset}:
                raise ValueError(f"Source dataset labels disagree with manifest: {args.dataset}, {start}:{stop}")
            if "matrix_type" in obs and set(obs["matrix_type"].astype(str)) != {"raw counts"}:
                raise ValueError(f"Source X is not declared raw counts: {args.dataset}, {start}:{stop}")
            scope = author_scope_mask(obs, args.dataset) if args.role == "external" else np.ones(stop - start, bool)
            counts["pass_author_scope"] += int(scope.sum())
            pre = scope & (total >= (400 if args.role == "external" else 0)) & (feature >= (100 if args.role == "external" else 0))
            if args.role == "discovery":
                pre = scope & (feature > 200) & (feature < 9000)
            counts["pass_premerge_400_100"] += int(pre.sum())
            if full_mt:
                mt = np.asarray(x[:, mt_mask].sum(axis=1)).ravel()
                pct = np.divide(100 * mt, total, out=np.full(len(total), np.inf), where=total > 0)
                if args.role == "discovery":
                    mt_pass = pct < 30
                else:
                    platform = obs["platform"].astype(str)
                    threshold = platform.map(mapping.PLATFORM_MT_CUTOFF)
                    unknown = threshold.isna().to_numpy()
                    counts["unknown_platform"] += int((pre & unknown).sum())
                    if np.any(pre & unknown):
                        raise ValueError(f"Unknown platform MT threshold at {start}:{stop}")
                    mt_pass = pct < threshold.fillna(-1).to_numpy(dtype=float)
            else:
                mt_pass = np.ones(len(pre), dtype=bool)
            keep = pre & mt_pass
            counts["removed_mt"] += int((pre & ~mt_pass).sum())
            counts["pass_platform_mt"] += int(keep.sum())
            if not keep.any():
                continue
            y = (x[keep, :] @ projection).tocsr()
            y.sum_duplicates()
            y.eliminate_zeros()
            if y.data.size and y.data.max() > np.iinfo(np.int32).max:
                raise OverflowError("Count exceeds int32")
            y.data = y.data.astype(np.int32)
            stats_cells += np.asarray((y != 0).sum(axis=0)).ravel().astype(np.int64)
            stats_counts += np.asarray(y.sum(axis=0)).ravel().astype(np.int64)
            ob = make_obs(obs, keep, args.role, args.dataset)
            ob["nCount_source"] = total[keep].astype(np.int64)
            ob["nFeature_source"] = feature[keep].astype(np.int32)
            part = ad.AnnData(X=y, obs=ob, var=var.copy())
            chunk_file = chunks / f"chunk_{start:09d}.h5ad"
            if chunk_file.exists():
                old = ad.read_h5ad(chunk_file, backed="r")
                try:
                    if old.shape != part.shape or not old.obs_names.equals(part.obs_names) or not old.var_names.equals(part.var_names):
                        raise ValueError(f"Stale resume chunk: {chunk_file}")
                finally:
                    old.file.close()
            else:
                part.write_h5ad(chunk_file, compression="lzf")
            paths.append(chunk_file)
            print(f"{args.dataset}: {stop}/{source.shape[0]} rows; kept {counts['pass_platform_mt']}", flush=True)
        if not paths:
            raise ValueError("No cells survived; no output H5AD")
        assembling = args.outdir / f".{args.dataset}.assembling.h5ad"
        if assembling.exists():
            assembling.unlink()  # our incomplete derived output; source and completed checkpoints untouched
        if len(paths) == 1:
            import shutil
            shutil.copy2(paths[0], assembling)
        else:
            ad.experimental.concat_on_disk([str(p) for p in paths], str(assembling), join="outer",
                                           max_loaded_elems=50_000_000)
            ensure_var_gene_id(assembling)
        stats = pd.DataFrame({"gene_id": var.index, "n_cells": stats_cells,
                              "total_counts": stats_counts})
        stats.to_csv(args.outdir / f"{args.dataset}-gene_stats.tsv", sep="\t", index=False)
        deviations = ["author_seed_annotations_not_replayed", "SOLO_deferred_until_joint_model"]
        if args.dataset in {"Guo_2022", "Lee_2020_KUL3", "MUI_Innsbruck"}:
            deviations.append("original_scAR_raw_pair_not_reconstructed_or_denoised")
        if args.dataset in {"Li_2017", "Zhang_2018_CD3Pos", "Zhang_2020_CD45Pos_CD45Neg"}:
            deviations.append("original_full_length_length_scaling_skipped_to_preserve_raw_counts")
        if not full_mt:
            deviations.append("incomplete_chrM_MT_filter_not_applied")
        counts.update({"dataset": args.dataset, "role": args.role, "source_path": str(args.input),
                       "source_bytes": args.input.stat().st_size, "source_mtime_ns": args.input.stat().st_mtime_ns,
                       "gencode_md5": gtf_meta["observed_md5"], "mito_mapping_status": mt_info["mito_mapping_status"],
                       "deviations": deviations})
        verify_file(assembling, expected_role=args.role)
        os.replace(assembling, final)
        ledger.write_text(json.dumps(counts, indent=2), encoding="utf-8")
        for path in chunks.glob("*.h5ad"):
            path.unlink()
        state_path.unlink()
        chunks.rmdir()
        print(json.dumps({"output": str(final), **counts}, indent=2))
    finally:
        source.close()


def verify_file(path, expected_role=None):
    with h5py.File(path, "r") as handle:
        if not isinstance(handle["X"], h5py.Group) or handle["X"].attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("Output X must be CSR sparse counts")
    a = ad.read_h5ad(path, backed="r")
    try:
        if a.n_obs == 0 or a.n_vars == 0 or not a.obs_names.is_unique or not a.var_names.is_unique:
            raise ValueError("Empty H5AD or duplicate cell/gene IDs")
        required = {"study_id", "dataset", "sample_id", "patient_id", "source", "barcode",
                    "source_cell_id", "sample_uid", "patient_uid", "technical_batch"}
        if not required <= set(a.obs):
            raise ValueError(f"Missing obs: {required - set(a.obs)}")
        if "gene_id" not in a.var or not a.var["gene_id"].is_unique:
            raise ValueError("Missing or duplicate var gene_id")
        if expected_role and set(a.obs["source"].astype(str)) != {expected_role}:
            raise ValueError("Wrong source role")
        for start in range(0, a.n_obs, 2048):
            x = a.X[start:start + 2048, :]
            v = x.data if sparse.issparse(x) else np.asarray(x)
            if v.size and (not np.isfinite(v).all() or (v < 0).any() or
                           not np.allclose(v, np.rint(v), atol=1e-6, rtol=0)):
                raise ValueError(f"Invalid counts at {start}")
        result = {"path": str(path), "n_cells": a.n_obs, "n_genes": a.n_vars,
                  "n_studies": a.obs["study_id"].nunique(),
                  "n_datasets": a.obs["dataset"].nunique(), "integer_nonnegative": True}
        print(json.dumps(result))
        return result
    finally:
        a.file.close()


def ensure_var_gene_id(path):
    """On-disk outer concat drops var columns; restore the exact index as gene_id."""
    with h5py.File(path, "r+") as f:
        var = f["var"]
        ids = np.asarray(ad.io.read_elem(var[var.attrs["_index"]]), dtype=str)
        if not pd.Index(ids).is_unique or not all(ENSG.fullmatch(x) for x in ids):
            raise ValueError("Merged gene index is not unique versionless ENSG")
        if "gene_id" not in var:
            ad.io.write_elem(var, "gene_id", ids)
        existing = [str(x) for x in var.attrs.get("column-order", [])]
        if "gene_id" not in existing:
            var.attrs["column-order"] = np.asarray(existing + ["gene_id"],
                                                     dtype=h5py.string_dtype("utf-8"))


def merge(args):
    rows = list(csv.DictReader(args.manifest.open(), delimiter="\t"))
    selected = [r for r in rows if r["role"] == args.role]
    if len(selected) != (21 if args.role == "external" else 4):
        raise ValueError(f"Expected {'21 external' if args.role == 'external' else '4 discovery'} rows")
    files = [args.per_study / f"{r['dataset']}-counts.h5ad" for r in selected]
    if any(not x.is_file() for x in files):
        raise FileNotFoundError([str(x) for x in files if not x.is_file()])
    if args.output.exists():
        raise FileExistsError(args.output)
    for f in files:
        verify_file(f, expected_role=args.role)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name("." + args.output.stem + ".assembling.h5ad")
    if temporary.exists():
        temporary.unlink()
    ad.experimental.concat_on_disk([str(x) for x in files], str(temporary), join="outer",
                                   max_loaded_elems=50_000_000)
    ensure_var_gene_id(temporary)
    result = verify_file(temporary, expected_role=args.role)
    expected_studies = 17 if args.role == "external" else 1
    expected_datasets = 21 if args.role == "external" else 4
    if result["n_studies"] != expected_studies or result["n_datasets"] != expected_datasets:
        raise ValueError(f"Merged study/dataset identity mismatch: {result}")
    expected_cells = sum(json.loads((args.per_study / f"{r['dataset']}-cell_flow.json").read_text())
                         ["pass_platform_mt"] for r in selected)
    if result["n_cells"] != expected_cells:
        raise ValueError("Merged H5AD cell count differs from per-dataset ledgers")
    os.replace(temporary, args.output)


def joint(args):
    for f in (args.external, args.discovery):
        verify_file(f)
    if args.output.exists():
        raise FileExistsError(args.output)
    ext = ad.read_h5ad(args.external, backed="r")
    dis = ad.read_h5ad(args.discovery, backed="r")
    try:
        overlap = set(ext.obs["source_cell_id"].astype(str)) & set(dis.obs["source_cell_id"].astype(str))
        if overlap:
            raise ValueError(f"Discovery/external source cell IDs overlap: {len(overlap)}")
    finally:
        ext.file.close()
        dis.file.close()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name("." + args.output.stem + ".assembling.h5ad")
    if temporary.exists():
        temporary.unlink()
    ad.experimental.concat_on_disk([str(args.external), str(args.discovery)], str(temporary),
                                   join="outer", max_loaded_elems=50_000_000)
    ensure_var_gene_id(temporary)
    result = verify_file(temporary)
    if result["n_datasets"] != 25 or result["n_studies"] != 18:
        raise ValueError("Expected 25 datasets/18 studies in joint counts")
    os.replace(temporary, args.output)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    s = sub.add_parser("study")
    s.add_argument("--input", type=Path, required=True)
    s.add_argument("--dataset", required=True)
    s.add_argument("--role", choices=["external", "discovery"], required=True)
    s.add_argument("--outdir", type=Path, required=True)
    s.add_argument("--gtf", type=Path, required=True)
    s.add_argument("--chunk-rows", type=int, default=10000)
    s.add_argument("--expected-source-rows", type=int)
    s.set_defaults(func=study)
    m = sub.add_parser("merge")
    m.add_argument("--manifest", type=Path, required=True)
    m.add_argument("--per-study", type=Path, required=True)
    m.add_argument("--role", choices=["external", "discovery"], required=True)
    m.add_argument("--output", type=Path, required=True)
    m.set_defaults(func=merge)
    j = sub.add_parser("joint")
    j.add_argument("--external", type=Path, required=True)
    j.add_argument("--discovery", type=Path, required=True)
    j.add_argument("--output", type=Path, required=True)
    j.set_defaults(func=joint)
    v = sub.add_parser("verify")
    v.add_argument("path", type=Path)
    v.set_defaults(func=lambda a: verify_file(a.path))
    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
