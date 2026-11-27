"""Windows entry point for the historical Human CRC scVI workflow with a frozen pair roster."""
import argparse
import gc
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time

import anndata as ad
from anndata.io import read_elem, write_elem
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

import historical_trainer_adapted as historical


V1_DIR = None
V1_COUNTS = None
V1_SHA = "2988c0b388dc00a1326d3a7a50a30c8b891216db73a73456c6dc7f6b8a602023"
V1_BYTES = 14968910048
PRESENCE = None
PRESENCE_SHA = "3aa59eec0169d6a38c5aa6df70abb1a754cbbf993b6bf1654968bd6a09226419"
TARGET = None
DROPPED_DATASET = "Borras_2023_KUL5_CD45Pos"
RETAINED_DATASET = "Joanito_2022_KUL5"
SOURCE_SHAPE = (918221, 84522)
TARGET_SHAPE = (914305, 84522)
PAIR_COUNT = 3916
SOURCE_COUNTS = {"human": 311474, "external": 602831}
CHUNK = 2000
RAW_NAME = "human_deduplicated_914305_source_counts.h5ad"
COUNTS_NAME = "human_scvi_5000hvg_counts.h5ad"
INTEGRATED_NAME = "human_scvi_914305_HVG5000_latent30.h5ad"
FROZEN_LABELS = ["human_major_v3", "human_detailed_harmonized_v1"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fingerprint(path):
    stamp = path.stat()
    sha = digest(path)
    after = path.stat()
    require((stamp.st_size, stamp.st_mtime_ns) == (after.st_size, after.st_mtime_ns),
            f"File changed during verification: {path}")
    return {"path": str(path.resolve()), "size_bytes": stamp.st_size, "sha256": sha}


def write_json(path, data):
    tmp = path.with_suffix(path.suffix + ".partial")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def table(path):
    logical_suffix = Path(path.stem).suffix if path.suffix.lower() == ".gz" else path.suffix
    require(logical_suffix.lower() in (".tsv", ".csv"), "Expected a TSV or CSV table")
    sep = "\t" if logical_suffix.lower() == ".tsv" else ","
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")


def check_ids(values, label):
    ids = pd.Index(values, dtype="string")
    require(not ids.isna().any(), f"{label} contains missing IDs")
    require(not (ids.str.strip() != ids).any() and not (ids == "").any(),
            f"{label} contains blank IDs or surrounding whitespace")
    require(ids.is_unique, f"{label} contains repeated IDs")
    return ids


def retained_rows(obs, roster, keep_column, drop_column, pair_count=PAIR_COUNT):
    require(keep_column != drop_column and {keep_column, drop_column} <= set(roster.columns),
            f"Pair roster must have {keep_column!r} and {drop_column!r} columns")
    require(len(roster) == pair_count, f"Expected {pair_count} confirmed pairs, got {len(roster)}")
    ids = check_ids(obs.index, "V1 obs_names")
    keep_ids = check_ids(roster[keep_column], "Retained IDs")
    drop_ids = check_ids(roster[drop_column], "Excluded IDs")
    require(keep_ids.intersection(drop_ids).empty, "Retained and excluded IDs overlap")
    keep_pos, drop_pos = ids.get_indexer(keep_ids), ids.get_indexer(drop_ids)
    require((keep_pos >= 0).all() and (drop_pos >= 0).all(),
            f"Roster IDs absent from V1 obs_names: keep={int((keep_pos < 0).sum())}, "
            f"drop={int((drop_pos < 0).sum())}")
    for positions, dataset in [(keep_pos, RETAINED_DATASET), (drop_pos, DROPPED_DATASET)]:
        matched = obs.iloc[positions]
        require(matched["dataset"].eq(dataset).all() and matched["source"].eq("external").all(),
                f"Expected all paired records on this side to come from external {dataset}")
    mask = np.ones(len(obs), dtype=bool)
    mask[drop_pos] = False
    pairs = roster.copy()
    metadata = ["dataset", "source", "source_cell_id", "study_id", "source_h5ad",
                "sample_uid", "patient_uid", "enrichment_cell_types"]
    for prefix, positions in [("v1_retained", keep_pos), ("v1_excluded", drop_pos)]:
        for column in metadata:
            target = f"{prefix}_{column}"
            require(target not in pairs, f"Reserved pair evidence column: {target}")
            pairs[target] = obs[column].iloc[positions].to_numpy()
    require("v1_enrichment_labels_differ" not in pairs, "Reserved enrichment conflict column")
    left = pd.Series(pairs["v1_retained_enrichment_cell_types"], dtype="string")
    right = pd.Series(pairs["v1_excluded_enrichment_cell_types"], dtype="string")
    pairs["v1_enrichment_labels_differ"] = (left.notna() & right.notna() & left.ne(right)).fillna(False)
    return mask, pairs


def write_filtered_counts(backed, mask, obs, destination, chunk_size=CHUNK):
    """Slice CSR by row blocks, retaining the full feature axis and metadata."""
    partial = destination.with_suffix(".partial.h5ad")
    require(not destination.exists() and not partial.exists(), f"Counts output already exists: {destination}")
    stub = ad.AnnData(sparse.csr_matrix((len(obs), backed.n_vars), dtype=backed.X.dtype),
                     obs=obs, var=backed.var.copy())
    with ad.settings.override(allow_write_nullable_strings=True):
        stub.write_h5ad(partial)
    del stub
    with h5py.File(partial, "r+") as out:
        x = out["X"]
        for key in ("data", "indices", "indptr"):
            del x[key]
        data = x.create_dataset("data", (0,), maxshape=(None,), chunks=(262144,), dtype=backed.X.dtype)
        indices = x.create_dataset("indices", (0,), maxshape=(None,), chunks=(262144,), dtype=np.int32)
        ptr = x.create_dataset("indptr", (len(obs) + 1,), dtype=np.int64)
        ptr[0] = 0
        offset = row = 0
        hashes = [hashlib.sha256() for _ in range(3)]
        for start in range(0, backed.n_obs, chunk_size):
            stop = min(backed.n_obs, start + chunk_size)
            keep = mask[start:stop]
            if not keep.any():
                continue
            block = backed.X[start:stop, :]
            require(sparse.isspmatrix_csr(block), "Expected source X to yield CSR blocks")
            if not keep.all():
                block = block[keep]
            require((np.diff(block.indptr) > 0).all(), f"Empty count row near source rows {start}:{stop}")
            require((block.data >= 0).all(), f"Negative V1 count near source rows {start}:{stop}")
            require((block.indices >= 0).all() and (block.indices < backed.n_vars).all(),
                    f"Column index outside V1 feature axis near rows {start}:{stop}")
            end = offset + block.nnz
            data.resize((end,))
            indices.resize((end,))
            data[offset:end] = block.data
            indices[offset:end] = block.indices
            endpoints = block.indptr[1:].astype("<i8") + offset
            ptr[row + 1:row + block.shape[0] + 1] = endpoints
            for hasher, entries in zip(hashes, (block.data.astype("<i4", copy=False),
                                                block.indices.astype("<i4", copy=False), endpoints)):
                hasher.update(entries)
            offset = end
            row += block.shape[0]
            if stop % 50000 < chunk_size or stop == backed.n_obs:
                historical.log(f"V2 rows written: {row:,}/{len(obs):,}")
        require(row == len(obs) and ptr[-1] == data.size == indices.size == offset,
                "V2 CSR dimensions and row pointers disagree")
        # Match SciPy's index widths on disk when the complete index range fits.
        if offset <= np.iinfo(np.int32).max:
            compact_ptr = ptr[:].astype(np.int32)
            del x["indptr"]
            x.create_dataset("indptr", data=compact_ptr)
    result = ad.read_h5ad(partial, backed="r")
    try:
        require(result.shape == (len(obs), backed.n_vars) and result.obs_names.equals(obs.index)
                and result.var_names.equals(backed.var_names), "V2 readback order or shape differs")
    finally:
        result.file.close()
    os.rename(partial, destination)
    return offset, [hasher.hexdigest() for hasher in hashes]


def verify_count_axes(raw_path, counts_path, expected_storage_hashes):
    raw = ad.read_h5ad(raw_path, backed="r")
    hvg = ad.read_h5ad(counts_path, backed="r")
    try:
        require(raw.shape == TARGET_SHAPE and hvg.shape == (914305, 5000) and
                raw.obs_names.equals(hvg.obs_names), "V2 raw and HVG cell axes differ")
        cols = raw.var_names.get_indexer(hvg.var_names)
        require((cols >= 0).all() and (np.diff(cols) > 0).all(), "V2 selected feature axis differs")
        for label in FROZEN_LABELS:
            require(raw.obs[label].equals(hvg.obs[label]), f"HVG subset changed the frozen label {label}")
        hashes = [hashlib.sha256() for _ in range(3)]
        offset = 0
        for lo in range(0, raw.n_obs, CHUNK):
            hi = min(lo + CHUNK, raw.n_obs)
            block = raw.X[lo:hi, :]
            for hasher, entries in zip(hashes, (block.data.astype("<i4", copy=False),
                                                block.indices.astype("<i4", copy=False),
                                                block.indptr[1:].astype("<i8") + offset)):
                hasher.update(entries)
            offset += block.nnz
            selected = block[:, cols].tocsr()
            selected.sum_duplicates()
            selected.eliminate_zeros()
            prepared = hvg.X[lo:hi, :]
            require(prepared.dtype == np.int32 and np.array_equal(selected.indptr, prepared.indptr)
                    and np.array_equal(selected.indices, prepared.indices)
                    and np.array_equal(selected.data, prepared.data),
                    f"V2 HVG counts mismatch at rows {lo}:{hi}")
            if hi % 100000 < CHUNK or hi == raw.n_obs:
                historical.log(f"V2 counts verified: {hi:,}/{raw.n_obs:,} cells")
        require([h.hexdigest() for h in hashes] == expected_storage_hashes, "V1 retained sparse bytes differ from V2 raw readback")
        return {"raw_csr_retained_v1_matches_v2": True, "candidate_hvg_coordinates_and_counts_exact": True,
                "rows_verified": raw.n_obs, "storage_sha256": dict(zip(["data", "indices", "indptr_after_zero"], expected_storage_hashes))}
    finally:
        raw.file.close()
        hvg.file.close()


def workflow_args(outdir, mode):
    # Keep the arguments from the successful Windows run, including native threads.
    options = ["--input", str(outdir / RAW_NAME), "--outdir", str(outdir), "--mode", mode,
               "--batch-key", "dataset", "--hvg", "5000", "--hvg-flavor", "seurat_v3",
               "--hvg-sample-per-dataset", "3000", "--hvg-min-dataset-cells", "1000",
               "--presence-tsv", str(PRESENCE), "--min-measured-fraction", "1.0",
               "--strict-measurement", "--accelerator", "gpu", "--devices", "1",
               "--seed", "42", "--latent", "30", "--hidden", "128", "--layers", "2", "--dropout", "0.1",
               "--epochs", "200", "--batch-size", "256", "--patience", "20", "--cpu-threads", "12"]
    original = sys.argv
    try:
        sys.argv = [str(Path(historical.__file__)), *options]
        args = historical.parse_args()
    finally:
        sys.argv = original
    manifest = json.loads((V1_DIR / "training_manifest.json").read_text(encoding="utf-8"))
    expected = [
        ("batch_key", args.batch_key, manifest["batch_key"]),
        ("n_hvg", args.hvg, manifest["n_hvg"]),
    ]
    for field, actual in {"n_hidden": args.hidden, "n_latent": args.latent, "n_layers": args.layers,
                          "dropout_rate": args.dropout, "dispersion": "gene", "gene_likelihood": "nb"}.items():
        expected.append((field, actual, manifest["architecture"][field]))
    for field, actual in {"max_epochs": args.epochs, "batch_size": args.batch_size,
                          "train_size": 0.9, "early_stopping": True, "early_stopping_patience": args.patience,
                          "accelerator": args.accelerator, "devices": args.devices,
                          "cpu_threads": args.cpu_threads, "seed": args.seed}.items():
        expected.append((field, actual, manifest["training"][field]))
    differences = [(field, candidate, recorded) for field, candidate, recorded in expected
                   if candidate != recorded]
    require(not differences, f"Resolve V2 vs V1 manifest differences before proceeding: {differences}")
    return args


def selected_genes(path):
    selected = pd.read_csv(path, sep="\t", usecols=["selected_var_name"], dtype=str)["selected_var_name"]
    ids = check_ids(selected, path.name)
    require(len(ids) == 5000, f"Expected 5,000 unique HVGs in {path}")
    return ids


def prepare(args):
    require(args.roster.is_file(), f"Formal deduplication roster missing: {args.roster}")
    acceptance = json.loads((args.outdir / "handoff_acceptance.json").read_text(encoding="utf-8"))
    verified = acceptance["zip_member_sha256"]
    for path in (args.roster, args.remove_ids, args.annotations):
        require(digest(path) == verified.get(path.name), f"Not the verified handoff file: {path.name}")
    require(not any((args.outdir / name).exists() for name in
                    (RAW_NAME, COUNTS_NAME, "v2_preparation.json", "scvi_model")), "Preparation targets already exist")
    hvg_args = workflow_args(args.outdir, "prepare")
    historical.log("Verifying original V1 counts SHA-256")
    require(V1_COUNTS.stat().st_size == V1_BYTES, "V1 source file size differs")
    original = fingerprint(V1_COUNTS)
    require(original["size_bytes"] == V1_BYTES and original["sha256"] == V1_SHA, "V1 source SHA-256 differs")
    coverage = fingerprint(PRESENCE)
    require(coverage["sha256"] == PRESENCE_SHA, "Source coverage manifest differs from the historical run")
    roster_before = fingerprint(args.roster)
    roster = table(args.roster)
    source = ad.read_h5ad(V1_COUNTS, backed="r")
    try:
        require(source.shape == SOURCE_SHAPE and source.X.dtype == np.int32, "Unexpected V1 source shape or dtype")
        require(source.var_names.is_unique and not source.obs["dataset"].isna().any()
                and source.obs["dataset"].nunique() == 25, "Unexpected V1 feature axis or dataset labels")
        require(source.raw is None and not any(len(x) for x in
                [source.layers, source.obsm, source.obsp, source.varm, source.varp, source.uns]),
                "Unexpected V1 auxiliary matrix or metadata slots")
        mask, pairs = retained_rows(source.obs, roster, args.keep_id_column, args.drop_id_column)
        # The single-column removal list is the authority for the actual filter.
        removed = check_ids(table(args.remove_ids)["cell_id"], "Formal removal IDs")
        formal_mask = ~source.obs_names.isin(removed)
        require(len(removed) == PAIR_COUNT and np.array_equal(formal_mask, mask)
                and np.array_equal(source.obs_names[~formal_mask].to_numpy(), removed.to_numpy()),
                "Formal removal IDs differ from the validated pair list or V1 order")
        mask = formal_mask
        retained = source.obs.iloc[np.flatnonzero(mask)].copy()
        frozen = pd.read_csv(args.annotations, sep="\t", usecols=["cell_id", *FROZEN_LABELS],
                             dtype=str, keep_default_na=False).set_index("cell_id")
        labels = frozen.loc[retained.index]
        for key in FROZEN_LABELS:
            require(key not in retained.columns, f"Existing freeze column would be overwritten: {key}")
            retained[key] = pd.Categorical(labels[key])
        require([retained[k].nunique() for k in FROZEN_LABELS] == [10, 39], "Unexpected retained frozen labels")
        counts_by_source = {str(k): int(v) for k, v in retained["source"].value_counts().items()}
        require(counts_by_source == SOURCE_COUNTS and len(retained) == TARGET_SHAPE[0],
                f"Unexpected filtered source counts: {counts_by_source}")
        batches = {str(k): int(v) for k, v in retained["dataset"].value_counts().items()}
        require(set(batches) == set(source.obs["dataset"].unique()) and len(batches) == 25,
                f"Unexpected retained dataset categories: {len(batches)}")
        require(batches[DROPPED_DATASET] == int(source.obs["dataset"].eq(DROPPED_DATASET).sum()) - PAIR_COUNT,
                "Unexpected Borràs count after filtering")
        require(fingerprint(args.roster) == roster_before, "Roster changed while it was read")
        raw_path = args.outdir / RAW_NAME
        nnz, storage_hashes = write_filtered_counts(source, mask, retained, raw_path)
    finally:
        source.file.close()
    pairs.to_csv(args.outdir / "verified_kul5_pair_provenance.tsv", sep="\t", index=False)
    historical.prepare(hvg_args, args.outdir / COUNTS_NAME)
    count_verification = verify_count_axes(raw_path, args.outdir / COUNTS_NAME, storage_hashes)
    old = selected_genes(V1_DIR / "hvg_seurat_v3_5000.tsv")
    new = selected_genes(args.outdir / "hvg_seurat_v3_5000.tsv")
    common = len(old.intersection(new))
    overlap = {"v1_hvg": len(old), "v2_hvg": len(new), "shared": common,
               "v1_only": len(old.difference(new)), "v2_only": len(new.difference(old)),
               "jaccard": common / len(old.union(new))}
    write_json(args.outdir / "hvg_overlap_v1_v2.json", overlap)
    preflight = json.loads((args.outdir / "preflight.json").read_text(encoding="utf-8"))
    eligibility = preflight["gene_eligibility"]
    require(eligibility["measurement_coverage_certified"] and eligibility["eligible_after_coverage_n"] == 12642,
            "Strict common measured-feature set differs from V1")
    write_json(args.outdir / "v2_preparation.json",
               {"status": "prepared", "source_v1": original, "presence_manifest": coverage,
                "formal_pair_roster": roster_before, "kept_id_column": args.keep_id_column,
                "excluded_id_column": args.drop_id_column, "excluded_cell_count": PAIR_COUNT,
                "retained_source_counts": counts_by_source, "retained_dataset_counts": batches,
                "pair_enrichment_conflicts": int(pairs["v1_enrichment_labels_differ"].sum()),
                "raw_nnz": nnz, "raw_v2": fingerprint(raw_path),
                "prepared_counts": fingerprint(args.outdir / COUNTS_NAME), "hvg_overlap": overlap,
                "count_verification": count_verification})


def map_annotations(annotations, target_ids, v1_ids):
    source_ids = check_ids(annotations.index, "Frozen annotation IDs")
    require(annotations.shape[1] > 0, "Frozen annotation object contains no annotation columns")
    require(annotations.columns.is_unique, "Frozen annotation object contains repeated columns")
    target_ids = check_ids(target_ids, "V2 obs_names")
    locations = source_ids.get_indexer(target_ids)
    require((locations >= 0).all(), f"Frozen annotations are missing {int((locations < 0).sum())} V2 IDs")
    extra = source_ids.difference(target_ids)
    outside_v1 = extra.difference(v1_ids)
    mapped = annotations.iloc[locations].copy()
    require(np.array_equal(mapped.index.to_numpy(), target_ids.to_numpy()), "Annotation mapping changed cell order")
    return mapped, len(extra) - len(outside_v1), len(outside_v1)


def verify_annotations(args):
    require((args.outdir / "v2_preparation.json").is_file(), "Run V2 preparation before mapping frozen annotations")
    frozen = fingerprint(args.annotations)
    if args.annotations.suffix.lower() == ".h5ad":
        with h5py.File(args.annotations, "r") as source:
            annotations = read_elem(source["obs"])
    else:
        require(args.annotation_id_column is not None, "Specify --annotation-id-column for a table")
        annotations = pd.read_csv(args.annotations, sep="\t", usecols=[args.annotation_id_column, *FROZEN_LABELS],
                                  dtype=str, keep_default_na=False)
    if args.annotation_id_column is not None:
        require(args.annotation_id_column in annotations, "Frozen annotation ID column missing")
        annotations = annotations.set_index(args.annotation_id_column)
    with h5py.File(V1_COUNTS, "r") as ref, h5py.File(args.outdir / COUNTS_NAME, "r") as target:
        v1_ids = read_elem(ref["obs"][ref["obs"].attrs["_index"]])
        target_ids = read_elem(target["obs"][target["obs"].attrs["_index"]])
    mapped, excluded, outside_v1 = map_annotations(annotations, target_ids, pd.Index(v1_ids))
    with h5py.File(args.outdir / COUNTS_NAME, "r") as target:
        for key, size in zip(FROZEN_LABELS, (10, 39)):
            require(mapped[key].nunique() == size and np.array_equal(
                mapped[key].to_numpy(), np.asarray(read_elem(target["obs"][key]), dtype=str)),
                f"Prepared counts and handoff frozen labels differ: {key}")
            mapped[key] = pd.Categorical(mapped[key])
    require(fingerprint(args.annotations) == frozen, "Frozen annotation source changed while it was read")
    mapped_path = args.outdir / "frozen_annotations_mapped.h5ad"
    require(not mapped_path.exists(), f"Mapped annotations already exist: {mapped_path}")
    partial = mapped_path.with_suffix(".partial.h5ad")
    with ad.settings.override(allow_write_nullable_strings=True):
        ad.AnnData(obs=mapped, shape=(len(mapped), 0)).write_h5ad(partial, compression="lzf")
    os.rename(partial, mapped_path)
    write_json(args.outdir / "annotation_mapping.json",
               {"status": "verified", "frozen_annotations": frozen, "id_column": args.annotation_id_column,
                "matched_retained_cells": len(mapped), "extra_excluded_v1_cells": excluded,
                "extra_annotation_cells_outside_v1": outside_v1,
                "columns": list(mapped.columns), "mapped_annotations": fingerprint(mapped_path)})


def export_integrated(outdir):
    counts_path = outdir / COUNTS_NAME
    result = outdir / INTEGRATED_NAME
    latent_path = outdir / "human_scvi_latent_metadata.h5ad"
    tmp = result.with_suffix(".partial.h5ad")
    require(not result.exists(), f"Integrated output already exists: {result}")
    counts = ad.read_h5ad(counts_path, backed="r")
    latent = ad.read_h5ad(latent_path, backed="r")
    try:
        embedding = np.asarray(latent.obsm["X_scVI"])
        require(counts.shape == (914305, 5000) and counts.obs_names.equals(latent.obs_names),
                "Counts and latent cell axes disagree")
        require(embedding.shape == (914305, 30) and np.isfinite(embedding).all(), "Invalid latent matrix")
        import scvi
        model = scvi.model.SCVI.load(outdir / "scvi_model", adata=counts, accelerator="cpu")
        require(model.is_trained, "Saved model is not trained")
        obs_ids = counts.obs_names.copy()
    finally:
        counts.file.close()
        latent.file.close()
    if tmp.exists():
        prep = json.loads((outdir / "v2_preparation.json").read_text(encoding="utf-8"))
        require(digest(tmp) == prep["prepared_counts"]["sha256"],
                "Existing temporary H5AD differs from the verified prepared counts")
        historical.log("Reusing the verified byte-for-byte copy of prepared counts")
    else:
        shutil.copyfile(counts_path, tmp)
    annotation_path = outdir / "frozen_annotations_mapped.h5ad"
    with h5py.File(annotation_path, "r") as annotation, h5py.File(tmp, "r+") as dest:
        mapped = read_elem(annotation["obs"])
        original_obs = read_elem(dest["obs"])
        # H5AD can encode either object-string or nullable-string indexes.
        require(np.array_equal(mapped.index.to_numpy(), original_obs.index.to_numpy()),
                "Frozen annotation cell order differs at export")
        for key in FROZEN_LABELS:
            require(np.array_equal(mapped[key].astype(str), original_obs[key].astype(str)),
                    f"Frozen label differs in integrated H5AD: {key}")
        write_elem(dest["obsm"], "X_scVI", embedding)
        write_elem(dest["uns"], "frozen_annotations_file", str(annotation_path))
        written_annotation_columns = FROZEN_LABELS
    integrated = ad.read_h5ad(tmp, backed="r")
    try:
        require(integrated.shape == (914305, 5000) and integrated.obs_names.equals(obs_ids)
                and np.array_equal(integrated.obsm["X_scVI"], embedding)
                and set(written_annotation_columns) <= set(integrated.obs.columns), "Integrated H5AD readback failed")
    finally:
        integrated.file.close()
    os.rename(tmp, result)
    historical.log(f"Verified integrated H5AD: {result}")


def resource_sample(target):
    import psutil
    result = subprocess.run(
        ["nvidia-smi", "--query-gpu=utilization.gpu,memory.total,memory.used,memory.free,temperature.gpu",
         "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=12, check=True,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    gpu = [float(field.strip()) for field in result.stdout.splitlines()[0].split(",")]
    memory = psutil.virtual_memory()
    return {"timestamp": time.strftime("%Y-%m-%d %H:%M:%S"), "g_free_gib": round(shutil.disk_usage(target).free / 2**30, 3),
            "ram_total_gib": round(memory.total / 2**30, 3), "ram_available_gib": round(memory.available / 2**30, 3),
            "rss_gib": round(psutil.Process().memory_info().rss / 2**30, 3),
            "gpu_utilization_percent": gpu[0], "gpu_total_mib": gpu[1], "gpu_used_mib": gpu[2],
            "gpu_free_mib": gpu[3], "gpu_temp_c": gpu[4]}


def monitor_resources(target, stop):
    with (target / "resource_monitor.jsonl").open("a", encoding="utf-8", buffering=1) as log:
        while not stop.is_set():
            try:
                sample = resource_sample(target)
            except (OSError, subprocess.SubprocessError, ValueError, IndexError) as error:
                sample = {"timestamp": time.strftime("%Y-%m-%d %H:%M:%S"), "monitor_error": str(error)}
            print(json.dumps(sample), file=log, flush=True)
            stop.wait(45)


def train(args):
    import scvi
    import torch
    from lightning.pytorch.callbacks import Callback

    require(torch.cuda.is_available(), "A CUDA GPU is required")
    require(not (args.outdir / "scvi_model").exists(), "V2 model already exists")
    screening = json.loads((args.outdir / "bounded_duplicate_screen.json").read_text(encoding="utf-8"))
    acceptance = json.loads((args.outdir / "handoff_acceptance.json").read_text(encoding="utf-8"))
    require(screening["status"] == "COMPLETE_NO_NEW_CREDIBLE_CANDIDATES"
            and not screening["credible_new_candidates"]
            and screening["v1"]["ordered_cell_id_sha256"] == acceptance["ordered_id_digests"]["ordered_V1"],
            "Duplicate review is incomplete or flagged a new credible candidate")
    initial = resource_sample(args.outdir)
    require(initial["g_free_gib"] >= 12 and initial["ram_available_gib"] >= 12
            and initial["gpu_free_mib"] >= 2048, f"Insufficient starting resources: {initial}")
    prep = json.loads((args.outdir / "v2_preparation.json").read_text(encoding="utf-8"))
    annotation = json.loads((args.outdir / "annotation_mapping.json").read_text(encoding="utf-8"))
    require(prep["status"] == "prepared" and prep["source_v1"]["sha256"] == V1_SHA
            and prep["excluded_cell_count"] == PAIR_COUNT
            and prep["retained_source_counts"] == SOURCE_COUNTS
            and prep["count_verification"]["raw_csr_retained_v1_matches_v2"]
            and prep["count_verification"]["candidate_hvg_coordinates_and_counts_exact"],
            "V2 preparation receipt does not match this run")
    require(annotation["status"] == "verified" and annotation["matched_retained_cells"] == 914305,
            "Frozen annotation mapping is incomplete")
    counts = args.outdir / COUNTS_NAME
    require(fingerprint(counts) == prep["prepared_counts"], "Prepared counts differ from V2 receipt")
    mapped = args.outdir / "frozen_annotations_mapped.h5ad"
    require(fingerprint(mapped) == annotation["mapped_annotations"], "Mapped annotations differ from receipt")
    with h5py.File(counts, "r") as c, h5py.File(mapped, "r") as a:
        require(np.array_equal(read_elem(c["obs"][c["obs"].attrs["_index"]]),
                               read_elem(a["obs"][a["obs"].attrs["_index"]])),
                "Mapped annotation cell order differs from prepared counts")

    class EpochProgress(Callback):
        def on_train_start(self, trainer, pl_module):
            self.tick = time.monotonic()

        def on_train_epoch_end(self, trainer, pl_module):
            now = time.monotonic()
            elbo = trainer.callback_metrics.get("elbo_validation")
            historical.log(f"Epoch {trainer.current_epoch + 1}/{trainer.max_epochs} complete "
                           f"({now - self.tick:.1f}s), validation ELBO={elbo}")
            epoch = trainer.current_epoch + 1
            if epoch == 1 or epoch % 10 == 0 or trainer.should_stop:
                checkpoint = args.outdir / "checkpoints"
                checkpoint.mkdir(exist_ok=True)
                temp = checkpoint / "last.ckpt.partial"
                trainer.save_checkpoint(temp)
                os.replace(temp, checkpoint / "last.ckpt")
                write_json(checkpoint / "last_checkpoint.json", {"completed_epoch": epoch})
            self.tick = now

    original_train = scvi.model.SCVI.train

    def train_with_windows_csr(model, *positional, **options):
        x = model.adata.X
        if x.indptr.dtype == np.int64 and x.indices.dtype == np.int32:
            require(x.indptr[0] == 0 and x.indptr[-1] == x.nnz and x.nnz <= np.iinfo(np.int32).max,
                    "CSR row pointers cannot be aligned to int32")
            ptr = x.indptr.astype(np.int32)
            require(np.array_equal(ptr, x.indptr), "Lossy CSR row-pointer conversion")
            x.indptr = ptr
            historical.log("Aligned in-memory CSR index widths to int32")
        options["callbacks"] = list(options.get("callbacks", [])) + [EpochProgress()]
        options["enable_progress_bar"] = False
        return original_train(model, *positional, **options)

    scvi.model.SCVI.train = train_with_windows_csr
    stop = threading.Event()
    monitor = threading.Thread(target=monitor_resources, args=(args.outdir, stop), daemon=True)
    monitor.start()
    try:
        historical.train(workflow_args(args.outdir, "train"), counts)
        gc.collect()
        export_integrated(args.outdir)
    finally:
        stop.set()
        monitor.join(timeout=15)
        scvi.model.SCVI.train = original_train


def main():
    global V1_DIR, V1_COUNTS, PRESENCE, TARGET
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v1-run", type=Path, required=True, help="Directory containing the bound V1 training manifest")
    parser.add_argument("--v1-counts", type=Path, required=True, help="Verified V1 all-feature counts H5AD")
    parser.add_argument("--presence", type=Path, required=True, help="Bound source-feature presence table")
    parser.add_argument("--outdir", type=Path, required=True)
    sub = parser.add_subparsers(dest="action", required=True)
    prep = sub.add_parser("prepare", help="Verify V1, filter exact roster pairs, and recompute HVGs")
    prep.add_argument("--roster", required=True, type=Path)
    prep.add_argument("--remove-ids", required=True, type=Path)
    prep.add_argument("--annotations", required=True, type=Path)
    prep.add_argument("--keep-id-column", default="keep_cell_id")
    prep.add_argument("--drop-id-column", default="drop_cell_id")
    annotation = sub.add_parser("verify-annotations", help="Map the latest frozen annotation by exact cell ID")
    annotation.add_argument("--annotations", required=True, type=Path)
    annotation.add_argument("--annotation-id-column")
    sub.add_parser("train", help="Train GPU scVI after preparation and annotation verification")
    sub.add_parser("export", help="Reopen completed training outputs and export the integrated H5AD")
    args = parser.parse_args()
    V1_DIR, V1_COUNTS, PRESENCE, TARGET = args.v1_run, args.v1_counts, args.presence, args.outdir
    require(TARGET.resolve() != V1_DIR.resolve() and V1_DIR.resolve() not in TARGET.resolve().parents,
            "Choose an independent V2 output directory outside the V1 run")
    require(args.outdir.resolve() == TARGET.resolve(), f"Expected independent V2 directory: {TARGET}")
    args.outdir.mkdir(parents=True, exist_ok=True)
    lock = args.outdir / "v2_run.lock"
    with lock.open("x", encoding="utf-8") as handle:
        handle.write(str(os.getpid()))
    try:
        os.environ.setdefault("MPLCONFIGDIR", str(args.outdir / "matplotlib_cache"))
        if args.action == "export":
            export_integrated(args.outdir)
        else:
            {"prepare": prepare, "verify-annotations": verify_annotations, "train": train}[args.action](args)
    finally:
        lock.unlink()


if __name__ == "__main__":
    main()
