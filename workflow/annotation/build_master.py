#!/usr/bin/env python3
"""Build and verify an internal standardised CRC atlas without densifying counts."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import anndata
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem, write_elem


SHAPES = {"human": (914305, 84522), "mouse": (315460, 18796)}
SCOPE = {"human": (25, 464, 10, 39), "mouse": (9, 76, 11, 37)}
ANNOTATIONS = ("cell_type_major", "cell_type_detailed")
SOURCE_OBS_BINDINGS = {
    "human": (("dataset", "dataset_id"), ("source", "cohort"), ("sample_type", "tissue_type"),
              ("human_major_v3", "cell_type_major"), ("human_detailed_harmonized_v1", "cell_type_detailed")),
    "mouse": (("dataset_uid", "dataset_id"), ("sample_group_key", "sample_record_id"),
              ("model_uid", "model_id"), ("tissue_state", "tissue_status")),
}
SOURCE_VAR_BINDINGS = {"human": (("gene_id", "ensembl_gene_id"), ("feature_type", "feature_type")), "mouse": ()}
COMMON_OBS = ("dataset_id", "sample_record_id", *ANNOTATIONS)
OBS_REQUIRED = {
    "human": (*COMMON_OBS, "cohort", "tissue_type"),
    "mouse": (*COMMON_OBS, "model_id", "tissue_status"),
}
OBS_OPTIONAL = {
    "human": ("sample_type", "anatomic_site", "total_counts", "n_genes_by_counts", "pct_counts_mt"),
    "mouse": ("total_counts", "n_genes_by_counts", "pct_counts_mt"),
}
VAR_REQUIRED = {
    "human": ("ensembl_gene_id", "feature_type", "gene_symbol"),
    "mouse": ("gene_symbol",),
}
MATRIX_KEYS = ("data", "indices", "indptr")
H5_SECTIONS = ("X", "obs", "var", "layers", "obsm", "obsp", "varm", "varp", "uns", "raw")
SCHEMA_VERSION = "crc_h5ad_standardised_master_internal_v1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_sha256(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def fingerprint(path):
    info = path.stat()
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns)


def axis_digest(index):
    """Checksum the complete ordered ID axis using length-prefixed UTF-8."""
    digest = hashlib.sha256()
    for value in index:
        encoded = value.encode("utf-8")
        digest.update(len(encoded).to_bytes(8, "little"))
        digest.update(encoded)
    return digest.hexdigest()


def log(message):
    print(message, file=sys.stderr, flush=True)


def open_text(path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open("r", encoding="utf-8-sig", newline="")


def read_table(path, key, selected=None, key_first=True):
    with open_text(path) as fh:
        header = next(csv.reader(fh, delimiter="\t"), [])
    require(len(set(header)) == len(header), f"Duplicate TSV header in {path.name}")
    require(key in header and (not key_first or header[0] == key), f"Missing or misplaced {key} in {path.name}")
    if selected is not None:
        require(set(selected) <= set(header), f"Required comparison columns missing from {path.name}")
    with open_text(path) as fh:
        data = pd.read_csv(
            fh, sep="\t", dtype=str, keep_default_na=False, na_filter=False,
            usecols=[key, *selected] if selected is not None else None,
        )
    index = pd.Index(data.pop(key), name=key, dtype=object)
    require(index.is_unique and not index.isna().any() and "" not in index, f"Invalid ID index in {path.name}")
    data.index = index
    return data


def align_table(data, index, label):
    require(len(data) == len(index), f"{label} has the wrong axis length")
    require(data.index.is_unique and index.is_unique, f"{label} IDs are not unique")
    positions = data.index.get_indexer(index)
    require(not np.any(positions < 0), f"{label} has a missing or different frozen key")
    ordered = np.array_equal(positions, np.arange(len(index)))
    if not ordered:
        data = data.iloc[positions].copy()
    data.index = pd.Index(index, name=data.index.name, dtype=object)
    return data, ordered


def index_of(group, name):
    require("_index" in group.attrs, f"{group.name} lacks its declared H5AD index")
    key = group.attrs["_index"]
    if isinstance(key, bytes):
        key = key.decode()
    require(key in group, f"{group.name} has an invalid declared index")
    values = pd.Index(read_elem(group[key]), name=name, dtype=object)
    require(
        values.is_unique and not values.isna().any() and all(isinstance(v, str) and v != "" for v in values),
        f"Invalid IDs on HDF5 axis {group.name}",
    )
    return values


def dataset_description(dataset):
    result = {
        "kind": "dataset",
        "shape": list(dataset.shape),
        "dtype": str(dataset.dtype),
        "compression": dataset.compression,
        "chunks": list(dataset.chunks) if dataset.chunks else None,
    }
    if dataset.attrs.get("encoding-type"):
        result["encoding"] = str(dataset.attrs["encoding-type"])
    return result


def describe_node(node, depth=0):
    if isinstance(node, h5py.Dataset):
        return dataset_description(node)
    result = {"kind": "group", "encoding": str(node.attrs.get("encoding-type", "")), "keys": list(node)}
    if depth:
        result["children"] = {key: describe_node(node[key], depth - 1) for key in node}
    return result


def inspect_source(handle, expected_shape):
    require(all(key in handle for key in ("X", "obs", "var")), "Missing X, obs or var on source")
    x = handle["X"]
    require(isinstance(x, h5py.Group) and x.attrs.get("encoding-type") == "csr_matrix", "/X is not physical CSR")
    require(set(x) == set(MATRIX_KEYS), "Unexpected physical CSR group member")
    shape = tuple(int(v) for v in x.attrs["shape"])
    require(shape == expected_shape, f"Frozen source shape differs from {expected_shape}")
    require(all(isinstance(x[key], h5py.Dataset) and x[key].ndim == 1 for key in MATRIX_KEYS), "Invalid CSR arrays")
    require(all(x[key].dtype.kind in "iu" for key in MATRIX_KEYS), "Frozen counts and indices must be integers")
    require(x["data"].shape == x["indices"].shape and x["indptr"].shape == (shape[0] + 1,), "Invalid CSR array lengths")
    pointers = x["indptr"][:].astype(np.int64, copy=False)
    require(
        pointers[0] == 0 and pointers[-1] == x["data"].shape[0] and np.all(pointers[1:] >= pointers[:-1]),
        "Invalid CSR pointers",
    )
    obs_axis = index_of(handle["obs"], "cell_id")
    var_axis = index_of(handle["var"], "feature_id")
    require((len(obs_axis), len(var_axis)) == shape, "Physical index lengths disagree with /X")
    receipt = {
        "source_physical_structure": {
            section: describe_node(handle[section], 2 if section in ("obs", "var") else 1)
            if section in handle else {"kind": "absent"} for section in H5_SECTIONS
        },
        "source_root_fields": list(handle),
        "shape": list(shape),
        "csr_stored_entries": x["data"].shape[0],
        "csr_uncompressed_payload_bytes": sum(x[k].size * x[k].dtype.itemsize for k in MATRIX_KEYS),
        "cell_axis_sha256_length_prefixed_utf8": axis_digest(obs_axis),
        "feature_axis_sha256_length_prefixed_utf8": axis_digest(var_axis),
        "axis_hash_method": "SHA256; each UTF-8 ID prefixed by its 8-byte little-endian length",
    }
    return obs_axis, var_axis, pointers, receipt


def physical_preflight(args, source, structure):
    location = args.output.parent
    require(location.is_dir(), "The output parent directory must already exist")
    volume_free = shutil.disk_usage(location).free
    # The output arrays are deliberately stored uncompressed. Leave separate headroom for metadata.
    required = structure["csr_uncompressed_payload_bytes"] + 1024**3
    structure.update(
        source_file=source.name,
        source_file_bytes=source.stat().st_size,
        output_bytes_required_conservative=required,
        output_volume_free_bytes=volume_free,
        sufficient_free_space=volume_free >= required,
        expected_source_file_sha256=args.expected_source_sha256,
    )
    if args.preflight_hash or not args.preflight:
        log("Verifying production file SHA256")
        actual = file_sha256(source)
        require(actual == args.expected_source_sha256, "Actual production source SHA256 differs from manifest")
        structure["verified_source_file_sha256"] = actual
    require(args.verify_only or volume_free >= required, "Insufficient free space for a full independent output")


def get_source_field(handle, axis, name):
    require(name in handle[axis], f"Missing production {axis}.{name}")
    return pd.Series(np.asarray(read_elem(handle[axis][name])), dtype="string")


def validate_source_field_matches(handle, axis, final, maps):
    for left, right in maps:
        require(right in final, f"Missing approved {axis}.{right} for production binding")
        values = get_source_field(handle, axis, left)
        if (axis, left, right) == ("obs", "source", "cohort"):
            require(set(values.unique()) == {"human", "external"}, "Unexpected frozen Human cohort labels")
            values = values.map({"human": "discovery", "external": "external"}).astype("string")
        release = final[right].reset_index(drop=True).astype("string")
        require(values.fillna("").equals(release.fillna("")), f"Production value differs from approved {axis}.{right}")


def verify_human_sample_record_ids(handle, obs, sample_metadata):
    fields = ("source", "dataset", "sample_uid", "patient_uid_harmonized")
    corresponding = ("source_cohort", "dataset_id", "source_sample_uid", "patient_record_id")
    joined_fields = tuple(field for field in ("dataset_id", "cohort", "tissue_type", "anatomic_site") if field in obs)
    selected = sorted(set(corresponding) | set(joined_fields) | {"n_retained_cells"})
    samples = read_table(sample_metadata, "sample_record_id", selected)
    require(len(samples) == SCOPE["human"][1], "Unexpected number of sidecar sample records")
    values = [get_source_field(handle, "obs", name) for name in fields]
    require(all(not s.isna().any() and not s.eq("").any() for s in values),
            "Incomplete production sample–patient composite key")
    pair_to_record = {}
    produced = obs["sample_record_id"].reset_index(drop=True).astype("string").to_numpy()
    for key, record in zip(zip(*(s.to_numpy() for s in values)), produced):
        expected = pair_to_record.get(key)
        if expected is None:
            payload = json.dumps(key, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
            expected = "human_sample_" + hashlib.sha256(payload).hexdigest()[:24]
            pair_to_record[key] = expected
        require(expected == record, "Human sample record does not match the four-column production identity")
    require(len(pair_to_record) == len(set(pair_to_record.values())) == SCOPE["human"][1],
            "Human four-column sample record keys do not match the frozen record count")
    require(set(pair_to_record.values()) == set(samples.index), "Human sample sidecar has different record keys")
    sidecar_keys = {key: record for record, key in zip(samples.index, samples[list(corresponding)].itertuples(index=False, name=None))}
    require(pair_to_record == sidecar_keys, "Human sample sidecar four-column source identities differ from physical obs")
    actual_counts = obs["sample_record_id"].value_counts().reindex(samples.index)
    expected_counts = samples["n_retained_cells"]
    require(expected_counts.str.fullmatch(r"[1-9][0-9]*").all()
            and np.array_equal(actual_counts.to_numpy(), expected_counts.to_numpy(dtype=np.int64)),
            "Human sample sidecar retained cell counts differ from physical obs")
    sample_keys = obs["sample_record_id"].astype("string")
    for field in joined_fields:
        observed = obs[field].astype("string").fillna("")
        expected = sample_keys.map(samples[field]).astype("string").fillna("")
        require(observed.equals(expected), f"Human sample sidecar and physical obs disagree on {field}")
    legacy_sample_label_count = len({key[2] for key in pair_to_record})
    require(legacy_sample_label_count == 433, "Human frozen source sample label count must be 433")
    records_by_cohort = {cohort: sum(key[0] == source for key in pair_to_record)
                         for cohort, source in (("discovery", "human"), ("external", "external"))}
    require(records_by_cohort == {"discovery": 180, "external": 284},
            "Human frozen composite sample records per cohort disagree")
    return {"source_fields": list(fields), "record_count": len(pair_to_record),
            "legacy_sample_label_count": legacy_sample_label_count,
            "record_count_by_cohort": records_by_cohort, "all_rows_match": True,
            "sidecar_file": sample_metadata.name, "sidecar_sha256": file_sha256(sample_metadata),
            "sidecar_joined_obs_fields": list(joined_fields), "sidecar_retained_cells_per_record_exact": True}


def nullable_text(values):
    return values.astype("string").mask(values == "", pd.NA)


def prepare_metadata(obs, var, species):
    require(
        set(OBS_REQUIRED[species]) <= set(obs) <= {*OBS_REQUIRED[species], *OBS_OPTIONAL[species]},
        f"Obs column schema differs from approved required/optional inputs",
    )
    require(set(var) == set(VAR_REQUIRED[species]), f"Unexpected {species} var fields")
    observed = tuple(obs[k].nunique() for k in ("dataset_id", "sample_record_id", *ANNOTATIONS))
    require(observed == SCOPE[species], f"Frozen source/sample/annotation cardinalities disagree: {observed}")
    nullable_obs = {"tissue_type", "sample_type", "anatomic_site", "pct_counts_mt"}
    for key in obs:
        field = obs[key]
        require(key in nullable_obs or not field.eq("").any(), f"Empty value in required obs field {key}")
        if key in ("total_counts", "n_genes_by_counts"):
            require(field.str.fullmatch(r"[0-9]+").all(), f"Noninteger QC field {key}")
            obs[key] = field.astype(np.int64)
        elif key == "pct_counts_mt":
            numeric = pd.to_numeric(field.replace("", np.nan), errors="raise")
            require(numeric.dropna().between(0, 100).all(), "Invalid mitochondrial percentage")
            obs[key] = numeric
        else:
            # AnnData decodes HDF5 string-array categories as object strings.
            obs[key] = pd.Categorical(nullable_text(field).astype(object))
    if species == "mouse":
        require(not var["gene_symbol"].eq("").any(), "Unexpected missing gene symbol on the validated Mouse axis")
    for key in var:
        var[key] = nullable_text(var[key])
    return obs, var


def normalise_for_comparison(values):
    return values.astype("string").fillna("")


def extract_float_coordinates(table, names, dtype):
    require(all(key in table for key in names), "Frozen coordinate columns absent from TSV")
    numeric = table[list(names)].apply(pd.to_numeric, errors="raise").to_numpy(dtype=dtype)
    require(numeric.shape == (len(table), 2) and np.isfinite(numeric).all(), "UMAP coordinates are nonfinite or malformed")
    return numeric


def coordinates(args, table, obs_axis):
    names = tuple(args.umap_columns)
    embedded = [key for key in names if key in table]
    require(len(embedded) in (0, 2), "Incomplete UMAP columns embedded in obs input")
    if args.umap_h5ad:
        if args.expected_umap_sha256:
            require(file_sha256(args.umap_h5ad) == args.expected_umap_sha256,
                    "Authoritative frozen UMAP H5AD SHA256 differs")
        with h5py.File(args.umap_h5ad, "r") as handle:
            other = index_of(handle["obs"], "cell_id")
            positions = other.get_indexer(obs_axis)
            require(len(other) == len(obs_axis) and not np.any(positions < 0), "Frozen UMAP H5AD cell roster does not match")
            require("obsm/X_umap" in handle, "X_umap missing from authoritative frozen UMAP H5AD")
            raw = handle["obsm/X_umap"]
            require(isinstance(raw, h5py.Dataset) and raw.dtype.kind == "f" and raw.shape == (len(obs_axis), 2),
                    "Invalid X_umap in authoritative H5AD")
            result = raw[:]
            in_order = np.array_equal(positions, np.arange(len(obs_axis)))
            if not in_order:
                result = result[positions]
        xy_source = args.umap_h5ad.name
        rule = "bitwise authoritative HDF5 obsm/X_umap on identical cell keys"
    else:
        if args.umap == args.obs:
            umap = table
            in_order = True
        else:
            umap, in_order = align_table(read_table(args.umap, "cell_id", names, key_first=False), obs_axis, "Frozen UMAP TSV")
        result = extract_float_coordinates(umap, names, np.dtype(args.umap_dtype))
        xy_source = args.umap.name
        rule = f"anchored keyed frozen UMAP TSV decoded to documented {result.dtype}"
    require(np.isfinite(result).all(), "Nonfinite frozen UMAP coordinates")
    if embedded:
        decimal = extract_float_coordinates(table, names, result.dtype)
        require(decimal.tobytes() == result.tobytes(), "Approved obs TSV coordinates differ from authoritative UMAP")
        table = table.drop(columns=list(names))
    return table, result, {
        "source": xy_source,
        "rule": rule,
        "source_order_identical": bool(in_order),
        "embedded_tsv_confirmed": bool(embedded),
        "dtype": str(result.dtype),
        "expected_file_sha256_if_verified": args.expected_umap_sha256,
        "bytes_sha256_C_order": hashlib.sha256(result.tobytes(order="C")).hexdigest(),
    }


def parse_pairs(entries):
    result = []
    for value in entries:
        pair = tuple(value.split(":"))
        require(len(pair) == 2 and all(pair), "A field map must be SOURCE:TARGET")
        result.append(pair)
    require(len(set(result)) == len(result), "Duplicate field mapping")
    return result


def check_annotation_table(path, obs, mappings):
    require(set(t for _, t in mappings) == set(ANNOTATIONS), "Frozen annotation map must compare both approved labels")
    reference = read_table(path, "cell_id", [s for s, _ in mappings], key_first=False)
    reference, in_order = align_table(reference, obs.index, "Frozen annotation reference")
    for old, new in mappings:
        require(
            normalise_for_comparison(reference[old]).equals(normalise_for_comparison(obs[new])),
            f"Approved obs label differs from actual frozen reference: {new}",
        )
    return {"source": path.name, "fields_bound": dict(mappings), "source_order_identical": in_order}


def write_metadata(handle, obs, var, xyz, species):
    handle.attrs["encoding-type"] = "anndata"
    handle.attrs["encoding-version"] = "0.1.0"
    with anndata.settings.override(allow_write_nullable_strings=True):
        write_elem(handle, "obs", obs)
        write_elem(handle, "var", var)
        write_elem(handle, "obsm", {"X_umap": xyz})
        for slot in ("layers", "obsp", "varm", "varp"):
            write_elem(handle, slot, {})
        write_elem(handle, "uns", {
            "release_provenance": {
                "schema_version": SCHEMA_VERSION,
                "scope": "internal_standardised_master_only",
                "species": species,
                "expression_kind": "original_frozen_integer_csr_counts",
                "umap_kind": "frozen_untransformed",
                "dataset_metadata": "dataset_metadata.tsv",
                "sample_metadata": f"{species}_sample_metadata.tsv",
                "data_dictionary": "DATA_DICTIONARY.tsv",
                **({
                    "source_feature_coverage": "human_source_feature_coverage.tsv.gz",
                    "gene_symbol_binding": "human_gene_symbol_binding.tsv.gz",
                    "source_feature_coverage_join_keys": ["dataset_id", "feature_id"],
                    "source_feature_coverage_absent_pair": "structural_missingness_in_source",
                } if species == "human" else {}),
            },
        })


def write_csr(source, handle, chunk_elements):
    target = handle.create_group("X")
    for name, value in source.attrs.items():
        target.attrs[name] = value
    for key in MATRIX_KEYS:
        log(f"Copying original /X/{key}: {source[key].size:,} elements")
        original = source[key]
        output = target.create_dataset(key, shape=original.shape, dtype=original.dtype)
        for name, value in original.attrs.items():
            output.attrs[name] = value
        for start in range(0, original.size, chunk_elements):
            stop = min(start + chunk_elements, original.size)
            output[start:stop] = original[start:stop]


def same_int_block(source, candidate, digest, key, start, stop):
    original = source[start:stop]
    observed = candidate[start:stop]
    require(np.array_equal(original, observed), f"/X/{key} values differ within a physical block")
    digest.update(original.tobytes(order="C"))
    return original


def compare_csr(source, candidate, ptr, shape, chunk_elements, total_counts=None):
    require(set(candidate) == set(MATRIX_KEYS), "Output /X group has unexpected physical arrays")
    require(candidate.attrs.get("encoding-type") == "csr_matrix", "Output /X lost CSR encoding")
    require(tuple(candidate.attrs["shape"]) == shape, "Output /X shape changed")
    result = {}
    for key in MATRIX_KEYS:
        left, right = source[key], candidate[key]
        require(left.shape == right.shape and left.dtype == right.dtype, f"/X/{key} shape or dtype changed")
        digest = hashlib.sha256()
        if key == "data" and total_counts is not None:
            # Every block ends at a CSR row boundary, allowing exact integer row-sum checks
            # in the same sequential comparison pass.
            row = 0
            while row < shape[0]:
                start = int(ptr[row])
                end_row = min(shape[0], max(row + 1, int(np.searchsorted(ptr, start + chunk_elements, side="right")) - 1))
                stop = int(ptr[end_row])
                values = same_int_block(left, right, digest, key, start, stop)
                require(not values.size or np.min(values) >= 0, "Negative frozen count")
                require(not values.size or int(np.max(values)) * len(values) <= np.iinfo(np.int64).max,
                        "Integer sum could overflow validation accumulation")
                csum = np.empty(len(values) + 1, dtype=np.int64)
                csum[0] = 0
                np.cumsum(values, dtype=np.int64, out=csum[1:])
                sums = np.diff(csum[ptr[row:end_row + 1] - start])
                require(np.array_equal(sums, total_counts[row:end_row]),
                        "obs.total_counts does not exactly match actual filtered raw CSR row sums")
                row = end_row
        else:
            for start in range(0, left.size, chunk_elements):
                stop = min(start + chunk_elements, left.size)
                values = same_int_block(left, right, digest, key, start, stop)
                if values.size and key == "data":
                    require(np.min(values) >= 0, "Negative frozen count")
                if values.size and key == "indices":
                    require(np.min(values) >= 0 and np.max(values) < shape[1], "Out-of-bounds frozen CSR column index")
        result[key] = {"elements_compared": left.size, "dtype": str(left.dtype), "ordered_array_sha256": digest.hexdigest()}
        log(f"Read back exact /X/{key}: {left.size:,} elements")
    return result


def validate_output(path, source_x, ptr, shape, obs, var, xyz, args):
    with h5py.File(path, "r") as handle:
        require(set(handle) == {"X", "obs", "var", "obsm", "obsp", "uns", "varm", "varp", "layers"},
                "Output contains unexpected root assets or expression layers")
        for slot in ("layers", "obsp", "varm", "varp"):
            require(not list(handle[slot]), f"Output has unapproved contents in {slot}")
        require(list(handle["obsm"]) == ["X_umap"], "Unexpected output embedding")
        require(np.array_equal(index_of(handle["obs"], "cell_id"), obs.index), "Written cell order differs")
        require(np.array_equal(index_of(handle["var"], "feature_id"), var.index), "Written feature order differs")
        observed_obs = read_elem(handle["obs"])
        observed_var = read_elem(handle["var"])
        pd.testing.assert_frame_equal(observed_obs, obs)
        pd.testing.assert_frame_equal(observed_var, var)
        observed_umap = handle["obsm/X_umap"][:]
        require(observed_umap.dtype == xyz.dtype and observed_umap.shape == xyz.shape
                and observed_umap.tobytes() == xyz.tobytes(), "Written X_umap differs from frozen keyed coordinates")
        total = obs["total_counts"].to_numpy(dtype=np.int64) if "total_counts" in obs else None
        check = compare_csr(source_x, handle["X"], ptr, shape, args.chunk_elements, total)
    # Also verify that an ordinary backed AnnData reader recognises the result.
    backed = anndata.read_h5ad(path, backed="r")
    try:
        require(backed.shape == shape and backed.obs_names.equals(obs.index) and backed.var_names.equals(var.index),
                "Output does not conform to backed AnnData readback")
    finally:
        backed.file.close()
    return {"csr_order_positions_and_values_exact": True, "csr_arrays": check,
            "obs_values_and_order_exact": True, "var_values_and_order_exact": True,
            "umap_coordinates_exact": True, "source_total_count_sums_match_all_rows": total is not None}


def publish_without_overwrite(temporary, destination):
    """Reserve a never-before-used output name, then replace only our reserved inode."""
    fd = os.open(destination, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        reserved = os.fstat(fd)
    finally:
        os.close(fd)
    try:
        current = destination.stat()
        require((reserved.st_dev, reserved.st_ino) == (current.st_dev, current.st_ino),
                "Reserved output replaced by a different process")
        os.replace(temporary, destination)
    except BaseException:
        try:
            current = destination.stat()
            if (reserved.st_dev, reserved.st_ino) == (current.st_dev, current.st_ino):
                destination.unlink()
        finally:
            raise


def save_receipt(path, value):
    if path is None:
        return
    with path.open("x", encoding="utf-8") as fd:
        json.dump(value, fd, indent=2, ensure_ascii=False)
        fd.write("\n")
    path.chmod(0o600)


def run(args):
    source_stamp = fingerprint(args.source)
    if not args.verify_only:
        require(not args.output.exists(), "Output already exists; refusing to overwrite")
    if args.receipt:
        require(not args.receipt.exists() and args.receipt.parent.is_dir(), "Use a new receipt path in an existing directory")
    shape = SHAPES[args.species]
    with h5py.File(args.source, "r") as source:
        obs_axis, var_axis, pointers, result = inspect_source(source, shape)
        physical_preflight(args, args.source, result)
        require(fingerprint(args.source) == source_stamp, "Frozen source changed during preflight")
        if args.preflight:
            result["status"] = "STRUCTURE_AND_SPACE_PASS"
            print(json.dumps(result, indent=2, ensure_ascii=False))
            save_receipt(args.receipt, result)
            return
        table_obs, obs_order = align_table(read_table(args.obs, "cell_id"), obs_axis, "Approved obs TSV")
        table_var, var_order = align_table(read_table(args.var, "feature_id"), var_axis, "Approved var TSV")
        umap_stamp = fingerprint(args.umap_h5ad or args.umap)
        table_obs, xyz, xy_check = coordinates(args, table_obs, obs_axis)
        obs, var = prepare_metadata(table_obs, table_var, args.species)
        annotation_reference = check_annotation_table(args.frozen_annotations, obs, parse_pairs(args.annotation_map)) \
            if args.frozen_annotations else None
        obs_maps = tuple(dict.fromkeys((*SOURCE_OBS_BINDINGS[args.species], *parse_pairs(args.source_obs_match))))
        var_maps = SOURCE_VAR_BINDINGS[args.species]
        validate_source_field_matches(source, "obs", obs, obs_maps)
        validate_source_field_matches(source, "var", var, var_maps)
        human_sample_binding = verify_human_sample_record_ids(source, obs, args.sample_metadata) \
            if args.species == "human" else None
        if args.verify_only:
            path = args.output
            validation = validate_output(path, source["X"], pointers, shape, obs, var, xyz, args)
            digest = file_sha256(path)
            byte_count = path.stat().st_size
        else:
            fd, temporary = tempfile.mkstemp(prefix=f".{args.output.name}.", suffix=".partial", dir=args.output.parent)
            os.close(fd)
            path = Path(temporary)
            try:
                with h5py.File(path, "w") as output:
                    write_metadata(output, obs, var, xyz, args.species)
                    write_csr(source["X"], output, args.chunk_elements)
                validation = validate_output(path, source["X"], pointers, shape, obs, var, xyz, args)
                log("Calculating new verified object's SHA256")
                digest = file_sha256(path)
                byte_count = path.stat().st_size
                require(fingerprint(args.source) == source_stamp, "Frozen source changed during construction")
                require(fingerprint(args.umap_h5ad or args.umap) == umap_stamp, "Frozen coordinates changed during construction")
                publish_without_overwrite(path, args.output)
            finally:
                path.unlink(missing_ok=True)
        require(fingerprint(args.source) == source_stamp, "Frozen source changed")
        require(fingerprint(args.umap_h5ad or args.umap) == umap_stamp, "Frozen coordinate source changed")
        result.update(
            status="PASS",
            schema_version=SCHEMA_VERSION,
            scope="INTERNAL_STANDARDISED_MASTER_NOT_PUBLIC",
            species=args.species,
            output_file=args.output.name,
            output_file_sha256=digest,
            output_file_bytes=byte_count,
            utc=datetime.now(timezone.utc).isoformat(),
            obs_index=obs.index.name,
            obs_fields=list(obs),
            var_index=var.index.name,
            var_fields=list(var),
            dataset_strata=int(obs["dataset_id"].nunique()),
            sample_records=int(obs["sample_record_id"].nunique()),
            input_obs_in_frozen_order=obs_order,
            input_var_in_frozen_order=var_order,
            missing_gene_symbol=int(var["gene_symbol"].isna().sum()),
            frozen_annotation_binding=annotation_reference,
            source_obs_field_bindings=dict(obs_maps),
            source_var_field_bindings=dict(var_maps),
            human_sample_record_binding=human_sample_binding,
            frozen_umap_binding=xy_check,
            validation=validation,
        )
    save_receipt(args.receipt, result)
    log(f"PASS {args.species}: {shape[0]:,} x {shape[1]:,}, {byte_count:,} bytes")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--species", required=True, choices=tuple(SHAPES))
    parser.add_argument("--expected-source-sha256", required=True)
    parser.add_argument("--obs", type=Path)
    parser.add_argument("--var", type=Path)
    parser.add_argument("--sample-metadata", type=Path)
    parser.add_argument("--frozen-annotations", type=Path)
    parser.add_argument("--annotation-map", action="append", default=[])
    parser.add_argument("--source-obs-match", action="append", default=[])
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--umap", type=Path)
    group.add_argument("--umap-h5ad", type=Path)
    parser.add_argument("--expected-umap-sha256")
    parser.add_argument("--umap-columns", nargs=2, default=("umap_1", "umap_2"))
    parser.add_argument("--umap-dtype", choices=("float32", "float64"), default="float32")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--preflight", action="store_true")
    group.add_argument("--verify-only", action="store_true")
    parser.add_argument("--preflight-hash", action="store_true")
    parser.add_argument("--chunk-elements", type=int, default=1_048_576)
    args = parser.parse_args()
    require(args.chunk_elements > 0, "Chunk size must be positive")
    require(not args.preflight_hash or args.preflight, "--preflight-hash is only for --preflight")
    require(len(args.expected_source_sha256) == 64
            and all(c in "0123456789abcdef" for c in args.expected_source_sha256), "Need an exact lowercase SHA256")
    if not args.preflight:
        require(args.obs and args.var and (args.umap or args.umap_h5ad), "Build requires --obs, --var and frozen UMAP source")
        require(args.species != "human" or args.sample_metadata,
                "Provide the authoritative Human sample metadata sidecar TSV")
        require(args.receipt, "A verification receipt path is required")
        require(args.species == "human" or args.frozen_annotations,
                "Provide the independent frozen Mouse annotation reference TSV")
        require(not args.expected_umap_sha256 or bool(args.umap_h5ad), "Use expected UMAP SHA256 with --umap-h5ad")
    return args


if __name__ == "__main__":
    run(parse_args())

