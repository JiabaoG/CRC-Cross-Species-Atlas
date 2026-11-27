from pathlib import Path
import gc
import os

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

import argparse

_parser = argparse.ArgumentParser(description="GSE307774 archived 07_BPNA_freeze_final_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
base = _parser.parse_args().working_root.resolve(strict=True)

input_dir = base / "output/numeric_qc_h5ad"
scd_dir = base / "output/scDblFinder_review"
scr_dir = base / "output/scrublet_review"
meta_dir = base / "metadata"
out_dir = base / "output"

# (numericQC cells, scDblFinder doublets,
#  Scrublet doublets, both-positive)
expected = {
    "GSM9231183": (8871, 790, 1, 1),
    "GSM9231184": (10568, 1218, 251, 232),
    "GSM9231185": (1019, 32, 2, 1),
    "GSM9231186": (1707, 72, 6, 4),
    "GSM9231187": (775, 23, 3, 2),
    "GSM9231188": (875, 31, 3, 3),
}

outfile = out_dir / "GSE307774_BPNA_QC_v1_counts.h5ad"
tmpfile = out_dir / "GSE307774_BPNA_QC_v1_counts.tmp.h5ad"

assert not outfile.exists(), (
    f"Final output already exists: {outfile}"
)
assert not tmpfile.exists(), (
    f"Temporary output already exists: {tmpfile}"
)

parts = []
summary_rows = []
group_rows = []

reference_genes = None
reference_var = None


def read_scores(path, index, gsm):
    assert path.exists(), path

    df = pd.read_csv(path, sep="\t")
    df = df.set_index("cell_uid", verify_integrity=True)

    assert len(df) == len(index)
    assert df.index.isin(index).all()
    assert index.isin(df.index).all()

    df = df.loc[index].copy()

    assert df["sample_uid"].astype(str).eq(gsm).all()

    return df


def marker_positive(X, symbols, genes):
    idx = np.flatnonzero(symbols.isin(genes))

    assert len(idx) >= 2, (
        f"Insufficient markers: {genes}"
    )

    detected = np.asarray(
        (X[:, idx] > 0).sum(axis=1)
    ).ravel()

    return detected >= 2


for gsm, (n_expected, n_scd, n_scr, n_both) in expected.items():

    print(f"\n========== {gsm} ==========", flush=True)

    a = ad.read_h5ad(
        input_dir / f"{gsm}_numericQC.h5ad"
    )

    assert a.shape == (n_expected, 31053)
    assert sparse.issparse(a.X)
    assert a.X.dtype.kind in ("i", "u")
    assert a.obs_names.is_unique
    assert a.var_names.is_unique
    assert a.obs["sample_uid"].astype(str).eq(gsm).all()

    if reference_genes is None:
        reference_genes = a.var_names.copy()
        reference_var = a.var.copy()
    else:
        assert a.var_names.equals(reference_genes)

        assert np.array_equal(
            a.var["gene_symbol"].astype(str).to_numpy(),
            reference_var["gene_symbol"].astype(str).to_numpy()
        )

    index = a.obs_names.copy()

    scd = read_scores(
        scd_dir / f"{gsm}_scDblFinder_scores.tsv",
        index,
        gsm
    )

    scr = read_scores(
        scr_dir / f"{gsm}_scrublet_scores.tsv",
        index,
        gsm
    )

    scd_labels = (
        scd["scDblFinder_class"]
        .astype(str)
        .str.lower()
    )

    assert scd_labels.isin(
        ["singlet", "doublet"]
    ).all()

    scr_labels = (
        scr["scrublet_predicted_doublet"]
        .astype(str)
        .str.lower()
    )

    assert scr_labels.isin(
        ["true", "false"]
    ).all()

    scd_call = scd_labels.eq("doublet").to_numpy()
    scr_call = scr_labels.eq("true").to_numpy()

    assert scd_call.sum() == n_scd
    assert scr_call.sum() == n_scr
    assert (scd_call & scr_call).sum() == n_both

    scd_score = pd.to_numeric(
        scd["scDblFinder_score"]
    ).to_numpy(dtype=float)

    scr_score = pd.to_numeric(
        scr["scrublet_score"]
    ).to_numpy(dtype=float)

    assert np.isfinite(scd_score).all()
    assert np.isfinite(scr_score).all()

    # Preserve original doublet evidence.
    a.obs["scDblFinder_score"] = scd_score
    a.obs["scDblFinder_predicted_doublet"] = scd_call

    a.obs["scrublet_score"] = scr_score
    a.obs["scrublet_predicted_doublet"] = scr_call

    a.obs["doublet_evidence_group"] = np.select(
        [
            scd_call & scr_call,
            scd_call & ~scr_call,
            ~scd_call & scr_call
        ],
        [
            "Both",
            "scDblFinder_only",
            "Scrublet_only"
        ],
        default="Neither"
    )

    # Diagnostic epithelial/myeloid coexpression.
    # This is NOT an additional filtering criterion.
    symbols = pd.Index(
        a.var["gene_symbol"].astype(str)
    )

    epi = marker_positive(
        a.X,
        symbols,
        ["Epcam", "Krt8", "Krt18", "Krt19"]
    )

    myeloid = marker_positive(
        a.X,
        symbols,
        ["Lyz2", "Tyrobp", "Csf1r", "Adgre1"]
    )

    overlap = epi & myeloid

    a.obs["epi_myeloid_marker_overlap_flag"] = overlap

    # Review each doublet evidence group.
    for group in [
        "Both",
        "scDblFinder_only",
        "Scrublet_only",
        "Neither"
    ]:
        mask = (
            a.obs["doublet_evidence_group"]
            .to_numpy() == group
        )

        n_group = int(mask.sum())

        group_rows.append({
            "sample_uid": gsm,
            "group": group,
            "n_cells": n_group,
            "median_UMI": (
                float(np.median(
                    a.obs["nCount_RNA"].to_numpy()[mask]
                )) if n_group else np.nan
            ),
            "median_genes": (
                float(np.median(
                    a.obs["nFeature_RNA"].to_numpy()[mask]
                )) if n_group else np.nan
            ),
            "epi_myeloid_overlap_n": int(
                (overlap & mask).sum()
            )
        })

    # Main filter: scDblFinder negatives only.
    keep = ~scd_call

    b = a[keep].copy()

    assert b.n_obs == n_expected - n_scd
    assert b.n_vars == 31053
    assert b.X.dtype.kind in ("i", "u")
    assert b.obs_names.is_unique

    assert not b.obs[
        "scDblFinder_predicted_doublet"
    ].any()

    b.obs["scrublet_only_flag"] = (
        b.obs["scrublet_predicted_doublet"]
        .to_numpy(dtype=bool)
    )

    b.obs["qc_pass"] = True
    b.obs["qc_stage"] = "final_qc_v1"

    b.obs["qc_filter_method"] = (
        "nCount500_nFeature300_MT20_HB50_scDblFinder"
    )

    b.obs["doublet_status"] = (
        "scDblFinder_negative"
    )

    assert b.obs["nCount_RNA"].ge(500).all()
    assert b.obs["nFeature_RNA"].ge(300).all()
    assert b.obs["percent.mt"].le(20).all()
    assert b.obs["percent.hb"].lt(50).all()

    assert int(
        b.obs["scrublet_only_flag"].sum()
    ) == n_scr - n_both

    # Check counts agree with recorded QC metadata.
    actual_umi = np.asarray(
        b.X.sum(axis=1)
    ).ravel()

    assert np.array_equal(
        actual_umi,
        b.obs["nCount_RNA"].to_numpy()
    )

    summary_rows.append({
        "sample_uid": gsm,
        "n_numericQC": n_expected,
        "n_scDblFinder_removed": n_scd,
        "n_final": b.n_obs,
        "scrublet_only_retained": int(
            b.obs["scrublet_only_flag"].sum()
        ),
        "hb20to50_retained": int(
            b.obs["hb_20to50_flag"].sum()
        ),
        "epi_myeloid_overlap_before": int(overlap.sum()),
        "epi_myeloid_overlap_removed": int(
            (overlap & scd_call).sum()
        ),
        "epi_myeloid_overlap_retained": int(
            (overlap & keep).sum()
        )
    })

    parts.append(b)

    print("Numeric QC:", n_expected)
    print("scDblFinder removed:", n_scd)
    print("Final retained:", b.n_obs)
    print(
        "Scrublet-only retained:",
        int(b.obs["scrublet_only_flag"].sum())
    )
    print(
        "HB20-50 retained:",
        int(b.obs["hb_20to50_flag"].sum())
    )

    del a, b, scd, scr
    gc.collect()


# ============================================================
# Save audit tables
# ============================================================

summary = pd.DataFrame(summary_rows)
group_qc = pd.DataFrame(group_rows)

assert len(summary) == 6
assert summary["n_numericQC"].sum() == 23815
assert summary["n_scDblFinder_removed"].sum() == 2166
assert summary["n_final"].sum() == 21649
assert summary["scrublet_only_retained"].sum() == 23

summary.to_csv(
    meta_dir / "GSE307774_BPNA_finalQC_v1_summary.tsv",
    sep="\t",
    index=False
)

group_qc.to_csv(
    meta_dir / "GSE307774_BPNA_doublet_group_QC.tsv",
    sep="\t",
    index=False
)

print("\n===== DOUBLET GROUP QC =====")
print(group_qc.to_string(index=False))

print("\n===== FINAL SAMPLE SUMMARY =====")
print(summary.to_string(index=False))


# ============================================================
# Merge 6 samples
# ============================================================

print("\nMerging 6 samples ...", flush=True)

merged = ad.concat(
    parts,
    axis=0,
    join="inner",
    merge="same",
    index_unique=None
)

merged.var = reference_var.copy()

assert merged.shape == (21649, 31053)
assert merged.obs_names.is_unique
assert merged.var_names.equals(reference_genes)
assert merged.X.dtype.kind in ("i", "u")

assert merged.obs["sample_uid"].nunique() == 6
assert merged.obs["model_uid"].nunique() == 1

assert not merged.obs[
    "scDblFinder_predicted_doublet"
].any()

assert int(
    merged.obs["scrublet_only_flag"].sum()
) == 23

assert (
    merged.obs["nCount_RNA"] >= 500
).all()

assert (
    merged.obs["nFeature_RNA"] >= 300
).all()

assert (
    merged.obs["percent.mt"] <= 20
).all()

assert (
    merged.obs["percent.hb"] < 50
).all()

merged.uns["source_accession"] = "GSE307774"
merged.uns["model"] = "BPNA"
merged.uns["qc_stage"] = "final_qc_v1"
merged.uns["counts_status"] = "raw_integer_UMI"

merged.uns["qc_filter_method"] = (
    "nCount>=500; nFeature>=300; "
    "percent.mt<=20; percent.hb<50; "
    "scDblFinder-negative"
)

merged.uns["primary_doublet_method"] = "scDblFinder"
merged.uns["secondary_doublet_method"] = "Scrublet"

merged.uns["qc_note"] = (
    "All 6 BPNA libraries retained. "
    "Original integer counts and full gene space retained. "
    "Scrublet-only cells retained and flagged. "
    "HB20-50 cells retained and flagged. "
    "Epithelial/myeloid marker overlap is diagnostic only. "
    "Actual 10x loading-derived doublet rates unavailable."
)

merged.uns["sample_independence_status"] = "not_verified"
merged.uns["metastasis_status_verification"] = "pending"
merged.uns["tme_composition_validation"] = "pending"


# ============================================================
# Write and read-back validation
# ============================================================

merged.write_h5ad(
    tmpfile,
    compression="lzf"
)

del merged, parts
gc.collect()

check = ad.read_h5ad(
    tmpfile,
    backed="r"
)

assert check.shape == (21649, 31053)
assert check.obs_names.is_unique
assert check.var_names.is_unique
assert check.X.dtype.kind in ("i", "u")

assert check.obs["sample_uid"].nunique() == 6
assert check.obs["model_uid"].nunique() == 1

assert not check.obs[
    "scDblFinder_predicted_doublet"
].any()

assert int(
    check.obs["scrublet_only_flag"].sum()
) == 23

assert int(
    check.obs["hb_20to50_flag"].sum()
) == int(summary["hb20to50_retained"].sum())

check.file.close()

os.replace(tmpfile, outfile)

print("\n===== FINAL VALIDATION =====")
print("Shape: (21649, 31053)")
print("Samples: 6")
print("Model: BPNA")
print("Doublets removed: 2166")
print("Scrublet-only retained: 23")
print(
    "HB20-50 retained:",
    int(summary["hb20to50_retained"].sum())
)
print("Raw integer counts: PASS")
print("Cell IDs: UNIQUE")
print("Gene IDs: UNIQUE")
print("H5AD read-back: PASS")
print("File:", outfile)
print(
    "Size MiB:",
    round(outfile.stat().st_size / 1024**2, 2)
)
print("FINAL QC V1: PASS")
