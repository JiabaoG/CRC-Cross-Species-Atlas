"""Verify frozen CRC V2 identities and rebuild the historical-parameter graph."""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
from importlib.metadata import version
import inspect
import json
import os
from pathlib import Path
import resource
import time

import h5py
import numpy as np
import pandas as pd

N_V1, N_V2, LATENT_DIM = 918221, 914305, 30
COUNTS = {"external": 602831, "human": 311474}
MAJOR, DETAIL = "human_major_v3", "human_detailed_harmonized_v1"
LABELS = "Human_final_annotations_V1.tsv.gz"
REMOVE = "Remove_cell_ids.tsv.gz"
PAIRS = "Confirmed_duplicate_pairs.tsv.gz"
NEIGHBORS = {"use_rep": "X_scVI", "n_neighbors": 40, "metric": "cosine", "random_state": 42}
UMAP = {"min_dist": 0.5, "spread": 1.0, "random_state": 42}


def log(message):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
          f"peak_rss_KiB={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}", message, flush=True)


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def id_sha(ids):
    digest = hashlib.sha256()
    for item in ids:
        if not isinstance(item, str) or not item or "\n" in item or "\r" in item:
            raise ValueError("Invalid full cell ID")
        digest.update(item.encode("utf-8") + b"\n")
    return digest.hexdigest()


def h5_vector(node):
    if isinstance(node, h5py.Dataset):
        return node.asstr()[:] if h5py.check_string_dtype(node.dtype) else node[:]
    if "categories" in node and "codes" in node:
        values = h5_vector(node["categories"])
        codes = node["codes"][:]
        return pd.Categorical.from_codes(codes, values).astype(object)
    if "values" in node and "mask" in node:
        values = np.asarray(h5_vector(node["values"]), dtype=object)
        values[node["mask"][:].astype(bool)] = None
        return values
    raise ValueError(f"Unsupported H5AD vector {node.name}")


def read_index(axis):
    return pd.Index(h5_vector(axis[axis.attrs.get("_index", "_index")]), dtype=object)


def table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def ordered_equal(left, right):
    return np.array_equal(np.asarray(left, dtype=object), np.asarray(right, dtype=object))


def read_frozen(inputs):
    digests = dict((name, digest) for digest, name in
                   (line.split(maxsplit=1) for line in (inputs / "SHA256SUMS.txt").read_text().splitlines()))
    for leaf in [LABELS, REMOVE, PAIRS, "Handoff_manifest.json", "README_CN.md"]:
        if sha(inputs / leaf) != digests[leaf]:
            raise ValueError(f"Frozen handoff hash differs: {leaf}")
    manifest = json.loads((inputs / "Handoff_manifest.json").read_text())
    ids_meta = manifest["id_digests"]
    labels = table(inputs / LABELS).set_index("cell_id", verify_integrity=True)
    remove = table(inputs / REMOVE).cell_id
    pairs = table(inputs / PAIRS)
    if len(labels) != N_V1 or len(remove) != 3916 or not remove.is_unique:
        raise ValueError("Frozen roster dimensions differ")
    if id_sha(labels.index) != ids_meta["ordered_V1"] or id_sha(remove) != ids_meta["ordered_removals_in_V1_order"]:
        raise ValueError("Frozen ordered roster SHA differs")
    if len(pairs) != 3916 or set(pairs.remove_cell_id) != set(remove) or not pairs.keep_cell_id.is_unique:
        raise ValueError("Removed record IDs do not agree with frozen pairs")
    if set(pairs.keep_cell_id) & set(remove) or not labels.loc[remove, "source"].eq("external").all():
        raise ValueError("Frozen pair sides or cohort are inconsistent")
    if not pairs.keep_archive_enrichment_label.eq("naive").all() or not pairs.remove_archive_enrichment_label.eq("CD45+").all():
        raise ValueError("Frozen archive enrichment evidence differs")
    retained = labels.drop(remove)
    if id_sha(retained.index) != ids_meta["ordered_V2_in_V1_order"]:
        raise ValueError("Frozen retained ordered axis SHA differs")
    return labels, retained, remove, manifest


def read_latent(node, rows, capture):
    if not isinstance(node, h5py.Dataset) or node.shape != (rows, LATENT_DIM) or node.dtype.kind != "f":
        raise ValueError(f"Expected dense floating latent {rows} x {LATENT_DIM}")
    latent = np.empty(node.shape, dtype=node.dtype) if capture else None
    digest = hashlib.sha256()
    for start in range(0, rows, 16384):
        stop = min(start + 16384, rows)
        chunk = node[start:stop, :]
        if not np.isfinite(chunk).all():
            raise ValueError(f"Non-finite latent values in {start}:{stop}")
        digest.update(chunk.tobytes(order="C"))
        if capture:
            latent[start:stop, :] = chunk
    return latent, {"shape": list(node.shape), "dtype": node.dtype.str, "sha256_c_order_bytes": digest.hexdigest()}


def load_verified(v2_path, inputs, capture=False):
    labels, required, remove, manifest = read_frozen(inputs)
    with h5py.File(v2_path, "r") as file:
        obs = file["obs"]
        ids = read_index(obs)
        if len(ids) != N_V2 or not ids.is_unique or ids.isna().any():
            raise ValueError("V2 expected 914305 unique non-null full V1 IDs")
        unexpected, missing = ids.difference(required.index), required.index.difference(ids)
        leaked = ids.intersection(remove)
        if len(unexpected) or len(missing) or len(leaked):
            raise ValueError(f"V2 roster mismatch: {len(unexpected)} unexpected, {len(missing)} missing, {len(leaked)} removed still present")
        metadata = required.loc[ids].copy()
        metadata.index.name = "cell_id"
        if metadata.source.value_counts().to_dict() != COUNTS or metadata.dataset.nunique() != 25:
            raise ValueError("Frozen V2 metadata does not reproduce cohort or dataset counts")
        if metadata[MAJOR].nunique() != 10 or metadata[DETAIL].nunique() != 39:
            raise ValueError("Frozen V2 annotations do not give expected 10 major/39 detailed types")
        if metadata[[MAJOR, DETAIL]].isin(["", "NA"]).any().any():
            raise ValueError("Empty final frozen annotation")
        discovery = metadata.loc[metadata.source.eq("human")].sort_index()
        historical_discovery = labels.loc[labels.source.eq("human")].sort_index()
        if not discovery.equals(historical_discovery):
            raise ValueError("Discovery identities or inherited labels differ")
        batch_check = {}
        if "dataset" in obs:
            dataset = h5_vector(obs["dataset"])
            if not ordered_equal(dataset, metadata.dataset):
                raise ValueError("Uploaded V2 dataset labels differ from frozen V1 table by cell ID")
            batch_check["uploaded_dataset_observed_25"] = True
        else:
            batch_check["uploaded_dataset_observed_25"] = "UNVERIFIED_MISSING_OBS_DATASET_VIEW"
        if "_scvi_batch" in obs:
            encoded = h5_vector(obs["_scvi_batch"])
            assoc = pd.DataFrame({"dataset": metadata.dataset.to_numpy(), "code": encoded}).drop_duplicates()
            if assoc.code.isna().any() or len(assoc) != 25 or not assoc.dataset.is_unique or not assoc.code.is_unique:
                raise ValueError("V2 observed scVI batch codes are not in one-to-one correspondence with dataset")
            batch_check["scvi_batch_to_dataset"] = assoc.astype(str).sort_values("dataset").to_dict("records")
        else:
            batch_check["scvi_batch_to_dataset"] = "UNVERIFIED_NO_REGISTERED_BATCH_CODES_IN_UPLOAD"
        if "source" in obs:
            source = pd.Series(h5_vector(obs["source"])).astype(str).str.lower().replace({"discovery": "human"})
            if not ordered_equal(source, metadata.source):
                raise ValueError("Uploaded cohort labels differ from frozen source")
            batch_check["uploaded_cohort_matches"] = True
        legacy_label_mismatches = {}
        for column in [MAJOR, DETAIL]:
            if column in obs:
                observed = np.asarray(h5_vector(obs[column]), dtype=object)
                legacy_label_mismatches[column] = int(np.count_nonzero(observed != metadata[column].to_numpy()))
        if "var" not in file:
            raise ValueError("Missing H5AD var axis")
        features = read_index(file["var"])
        if len(features) not in (0, 5000) or not features.is_unique or features.isna().any():
            raise ValueError(f"Unexpected uploaded feature axis with {len(features)} entries")
        matrix = file.get("X")
        x_shape = tuple(map(int, matrix.shape if isinstance(matrix, h5py.Dataset)
                            else matrix.attrs["shape"])) if matrix is not None else None
        if x_shape is not None and x_shape != (N_V2, len(features)):
            raise ValueError("Uploaded X/var/obs shapes differ")
        latent, latent_receipt = read_latent(file["obsm/X_scVI"], N_V2, capture)
        result = {
            "status": "PASS_V2_IDENTITY_AND_LATENT",
            "upload": str(v2_path), "n_obs": N_V2, "n_vars": len(features),
            "feature_axis_role": "SAVED_5000_FEATURES_CHECK_FIT_PROVENANCE" if len(features) else "LATENT_METADATA_ONLY",
            "uploaded_var_names_ordered_sha256": id_sha(features) if len(features) else None,
            "source_X_shape_header_only": x_shape,
            "cohorts": {"Discovery": 311474, "External": 602831},
            "latent": latent_receipt, "all_latent_finite": True,
            "all_3916_removed_absent": True, "missing_or_unexpected_ids": 0,
            "discovery_identity_and_frozen_labels_match": True,
            "uploaded_id_order_matches_original_V1_subset": ordered_equal(ids, required.index),
            "uploaded_cell_ids_ordered_sha256": id_sha(ids),
            "retained_cells_count": len(required), "frozen_annotation_coverage": 1.0,
            "frozen_major_labels": 10, "frozen_detailed_labels": 39,
            "frozen_source_Cancer_cells": int(metadata.epithelial_source_identity.eq("external_source_annotated_cancer").sum()),
            "final_labels_source": str(inputs / LABELS), "frozen_pair_table": str(inputs / PAIRS),
            "dataset_counts": metadata.dataset.value_counts().sort_index().to_dict(),
            "batch_checks": batch_check,
            "uploaded_frozen_label_disagreements": legacy_label_mismatches,
            "discovery_external_count_duplicate_scope": manifest["screening_scope"],
        }
    return result, metadata, latent


def atomic_json(path, data):
    staging = path.with_suffix(path.suffix + ".part")
    staging.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    staging.replace(path)


def save_graph(v2, metadata, latent, receipt, out):
    import anndata as ad
    import scanpy as sc
    if "threads" in receipt["resources"]:
        sc.settings.n_jobs = receipt["resources"]["threads"]
    sc.settings.verbosity = 3
    sc.settings.figdir = out
    sc.settings.cachedir = out / "run_cache"
    versions = {name: version(name) for name in
                ["anndata", "scanpy", "umap-learn", "pynndescent", "numpy", "scipy", "numba", "scikit-learn"]}
    adata = ad.AnnData(obs=metadata)
    adata.obsm["X_scVI"] = latent
    before = time.monotonic()
    log(f"Neighbors START: {NEIGHBORS}")
    sc.pp.neighbors(adata, **NEIGHBORS)
    graph_seconds = time.monotonic() - before
    log(f"Neighbors DONE seconds={graph_seconds:.1f}")
    graph = {}
    for key in ["distances", "connectivities"]:
        sparse = adata.obsp[key]
        if not np.isfinite(sparse.data).all():
            raise ValueError(f"Nonfinite values in {key}")
        graph[key] = {"shape": list(sparse.shape), "stored_entries": int(sparse.nnz)}
    try:
        from scanpy.neighbors import Neighbors
        code = inspect.getsource(Neighbors._handle_transformer)
        (out / "scanpy_neighbors_backend_source.txt").write_text(code)
    except (AttributeError, TypeError, OSError):
        log("Installed Scanpy backend dispatch source not captured")
    before = time.monotonic()
    log(f"UMAP START: {UMAP}")
    sc.tl.umap(adata, **UMAP)
    xy = adata.obsm["X_umap"]
    if xy.shape != (N_V2, 2) or not np.isfinite(xy).all():
        raise ValueError("Nonfinite or malformed UMAP")
    umap_seconds = time.monotonic() - before
    log(f"UMAP DONE seconds={umap_seconds:.1f}")
    graph_config = {
        "versions": versions, "nearest_neighbors_call": NEIGHBORS,
        "umap_call": UMAP, "stored_neighbors_params": adata.uns["neighbors"].get("params", {}),
        "stored_umap_params": adata.uns["umap"].get("params", {}),
        "graph_dimensions": graph, "neighbors_seconds": graph_seconds, "umap_seconds": umap_seconds,
        "historical_runtime_note": "V1 interg.ipynb C003 uses default neighbor transformer and default UMAP initialisation. Exact V1 package versions were not captured.",
        "output_orientation": "raw V2 UMAP, no rotation or embedding alignment applied",
    }
    graph_config = json.loads(json.dumps(graph_config, default=lambda obj: obj.item()))
    atomic_json(out / "Graph_and_UMAP_run.json", graph_config)
    for key in list(adata.obsp.keys()):
        del adata.obsp[key]
    del adata.uns["neighbors"]
    adata.uns["crc_v2_graph_parameters_json"] = json.dumps(graph_config)
    adata.uns["crc_v2_uploaded_source_path"] = str(v2)
    adata.uns["crc_v2_annotation_source"] = receipt["final_labels_source"]

    final = out / "human_scvi_914305_dataset25_v2_latent_umap.h5ad"
    temp = out / ".human_scvi_914305.partial.h5ad"
    if final.exists() or temp.exists():
        raise FileExistsError(final)
    adata.write_h5ad(temp, compression="gzip", compression_opts=4)
    with h5py.File(temp, "r") as check:
        readback_ids = read_index(check["obs"])
        if id_sha(readback_ids) != receipt["uploaded_cell_ids_ordered_sha256"]:
            raise ValueError("Output H5AD changed cell identity/order")
        _, readback = read_latent(check["obsm/X_scVI"], N_V2, capture=False)
        if readback != receipt["latent"]:
            raise ValueError("Output latent differs from Windows input")
        for column in [MAJOR, DETAIL]:
            if not ordered_equal(h5_vector(check["obs"][column]), metadata[column]):
                raise ValueError(f"Output H5AD altered frozen {column}")
        if not np.array_equal(check["obsm/X_umap"][:], xy):
            raise ValueError("Output H5AD differs from computed UMAP")
    temp.replace(final)
    adata.obs.to_csv(out / "Human_final_annotations_V2.tsv.gz", sep="\t", compression="gzip",
                     index_label="cell_id")
    pd.DataFrame(xy, index=metadata.index, columns=["UMAP1", "UMAP2"]).to_csv(
        out / "Human_UMAP_V2.tsv.gz", sep="\t", compression="gzip", index_label="cell_id")
    log(f"Output H5AD readback PASS: {final}")


def resources(path):
    limit = os.environ.get("NUMBA_NUM_THREADS", "8")
    mem_info = Path("/proc/meminfo")
    available = int(next(line for line in mem_info.read_text().splitlines()
                         if line.startswith("MemAvailable:")).split()[1]) * 1024
    filesystem = os.statvfs(path)
    free = filesystem.f_frsize * filesystem.f_bavail
    soft_as, _ = resource.getrlimit(resource.RLIMIT_AS)
    cgroup = Path("/sys/fs/cgroup")
    cgroup_avail = []
    cgroup_path = Path("/proc/self/cgroup").read_text().splitlines()
    for row in cgroup_path:
        if row.startswith("0::"):
            leaf = cgroup / row.split(":", 2)[2].lstrip("/")
            for group in [leaf, *leaf.parents]:
                if group != cgroup and cgroup not in group.parents:
                    break
                try:
                    maximum = (group / "memory.max").read_text().strip()
                    if maximum != "max":
                        cgroup_avail.append(int(maximum) - int((group / "memory.current").read_text().strip()))
                except FileNotFoundError:
                    continue
    effective = min([available, *cgroup_avail] + ([soft_as] if soft_as >= 0 else []))
    return {"available_physical_bytes": available, "effective_available_memory_bytes": effective,
            "filesystem_available_bytes": free, "cpu_affinity_count": len(os.sched_getaffinity(0)),
            "threads": int(limit), "address_space_soft_limit": soft_as}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--v2", type=Path, required=True)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--validate-only", action="store_true")
    args = p.parse_args()
    out = args.outdir
    if not out.is_dir():
        raise FileNotFoundError(f"Use the independent allocated output directory: {out}")
    if not args.validate_only and (out / "Graph_and_UMAP_run.json").exists():
        raise FileExistsError("This directory already contains graph results")
    log("V2 validation START")
    upload_stat = args.v2.stat()
    receipt, metadata, latent = load_verified(args.v2, args.inputs, capture=not args.validate_only)
    receipt["resources"] = resources(out)
    receipt["upload_bytes"] = upload_stat.st_size
    receipt["upload_sha256"] = sha(args.v2)
    after = args.v2.stat()
    if (upload_stat.st_size, upload_stat.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError("Original upload changed during read")
    atomic_json(out / "Stage1_V2_identity_and_latent_QA.json", receipt)
    log(f"V2 validation PASS: var={receipt['n_vars']}; resources={receipt['resources']}")
    if args.validate_only:
        return
    available = receipt["resources"]["effective_available_memory_bytes"]
    if available < 32 * 1024**3 or receipt["resources"]["filesystem_available_bytes"] < 4 * 1024**3:
        raise RuntimeError("Graph HOLD due to current memory or disk capacity")
    if receipt["resources"]["threads"] > receipt["resources"]["cpu_affinity_count"]:
        raise RuntimeError("Requested threads exceed CPU affinity")
    save_graph(args.v2, metadata, latent, receipt, out)


if __name__ == "__main__":
    main()
