from pathlib import Path
import gc
import os

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy import sparse


# ============================================================
# GSE307774 | BPNA | NUMERIC QC V1
#
# nCount_RNA   >= 500
# nFeature_RNA >= 300
# percent.mt   <= 20
# percent.hb   <  50
#
# HB 20-50% retained with risk flag.
# Raw integer counts preserved.
# No normalization, no gene filtering, no doublet removal.
# ============================================================

import argparse

_parser = argparse.ArgumentParser(description="GSE307774 archived 04_apply_BPNA_numeric_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
_parser.add_argument("--reference-h5ad", required=True, type=Path,
                     help="Frozen GSE280631 final QC reference gene axis")
_args = _parser.parse_args()
base = _args.working_root.resolve(strict=True)

raw_dir = base / "raw/BPNA"
out_dir = base / "output/numeric_qc_h5ad"
meta_dir = base / "metadata"

out_dir.mkdir(parents=True, exist_ok=True)

expected = {
    "GSM9231183": 12496,
    "GSM9231184": 11232,
    "GSM9231185": 2015,
    "GSM9231186": 2462,
    "GSM9231187": 1543,
    "GSM9231188": 1820,
}

# Completed GSE280631 gene reference
ref_path = _args.reference_h5ad.resolve(strict=True)

assert ref_path.exists(), ref_path

ref = ad.read_h5ad(ref_path, backed="r")
ref_genes = pd.Index(ref.var_names.astype(str))
ref.file.close()

assert len(ref_genes) == 31053
assert ref_genes.is_unique

# Previous QC threshold audit
audit_path = (
    meta_dir / "GSE307774_BPNA_QC_candidate_summary.tsv"
)

assert audit_path.exists(), audit_path

audit = pd.read_csv(audit_path, sep="\t")
audit = audit.set_index("sample_uid", verify_integrity=True)

assert set(audit.index) == set(expected)

rows = []


for gsm, n_raw_expected in expected.items():

    print(f"\n========== {gsm} ==========", flush=True)

    matches = list(raw_dir.glob(f"{gsm}_*.h5"))
    assert len(matches) == 1, (gsm, matches)

    a = sc.read_10x_h5(
        str(matches[0]),
        gex_only=True
    )

    assert a.shape == (n_raw_expected, 31053)
    assert sparse.issparse(a.X)

    # Preserve raw integer counts
    a.X = a.X.tocsr()
    a.X.sum_duplicates()
    a.X.eliminate_zeros()
    a.X.sort_indices()

    # Scanpy may read integer UMI counts as float32.
    # Verify values before converting back to integer counts.
    print("Input X dtype:", a.X.dtype, flush=True)

    data = a.X.data

    assert np.isfinite(data).all()
    assert np.all(data >= 0)

    if a.X.dtype.kind == "f":
        assert np.all(data == np.rint(data)), (
            f"{gsm}: non-integer expression values detected"
        )

        assert np.all(data < 2**24), (
            f"{gsm}: values exceed float32 exact-integer range"
        )

        a.X.data = data.astype(np.int32)

    assert a.X.dtype.kind in ("i", "u")
    assert np.all(a.X.data >= 0)

    print("Validated X dtype:", a.X.dtype, flush=True)

    # Gene symbols + Ensembl IDs
    symbols = pd.Index(a.var_names.astype(str))
    gene_ids = pd.Index(a.var["gene_ids"].astype(str))

    assert gene_ids.is_unique
    assert gene_ids.equals(ref_genes), (
        f"{gsm}: gene space mismatch"
    )

    a.var["gene_symbol"] = symbols.to_numpy()
    a.var_names = gene_ids.copy()
    a.var_names.name = "gene_id"

    # Unique cell IDs
    barcodes = pd.Index(a.obs_names.astype(str))
    assert barcodes.is_unique

    a.obs["original_cell_id"] = barcodes.to_numpy()
    a.obs_names = [
        f"{gsm}_{bc}" for bc in barcodes
    ]
    a.obs_names.name = "cell_uid"

    a.obs["cell_uid"] = a.obs_names.to_numpy()

    # Raw QC metrics
    X = a.X

    umi = np.asarray(
        X.sum(axis=1)
    ).ravel().astype(np.int64)

    genes = np.diff(
        X.indptr
    ).astype(np.int32)

    def percent(mask):
        values = np.asarray(
            X[:, np.flatnonzero(mask)].sum(axis=1)
        ).ravel()

        return np.divide(
            100.0 * values,
            umi,
            out=np.zeros(len(umi), dtype=float),
            where=umi > 0
        )

    mt_mask = symbols.str.startswith("mt-")

    hb_mask = symbols.str.match(
        r"^Hb(?:a|b|d|e|g|m|q|z)"
    )

    ribo_mask = symbols.str.match(
        r"^Rp[ls]"
    )

    assert mt_mask.sum() >= 10
    assert hb_mask.sum() >= 4

    mt = percent(mt_mask)
    hb = percent(hb_mask)
    ribo = percent(ribo_mask)

    assert np.isfinite(mt).all()
    assert np.isfinite(hb).all()
    assert np.isfinite(ribo).all()

    a.obs["nCount_RNA"] = umi
    a.obs["nFeature_RNA"] = genes
    a.obs["percent.mt"] = mt
    a.obs["percent.hb"] = hb
    a.obs["percent.ribo"] = ribo

    a.obs["hb_20to50_flag"] = (
        (hb >= 20) & (hb < 50)
    )

    # Sample metadata
    a.obs["dataset_uid"] = "GSE307774"
    a.obs["sample_uid"] = gsm
    a.obs["source_sample_uid"] = gsm
    a.obs["batch_uid"] = f"GSE307774_{gsm}"
    a.obs["model_uid"] = "GSE307774_BPNA"
    a.obs["model_group"] = "BPNA"
    a.obs["condition"] = "Tumor"
    a.obs["tumor_site"] = "colon"
    a.obs["treatment_status"] = "no_drug_reported"

    # Do not infer unavailable animal identities
    a.obs["mouse_uid"] = "not_verified"
    a.obs["metastasis_status"] = "not_reported"

    # ========================================================
    # Numeric QC
    # ========================================================

    numeric_keep = (
        (umi >= 500)
        & (genes >= 300)
    )

    mt_keep = (
        numeric_keep
        & (mt <= 20)
    )

    final_keep = (
        mt_keep
        & (hb < 50)
    )

    n_numeric = int(numeric_keep.sum())
    n_mt = int(mt_keep.sum())
    n_final = int(final_keep.sum())

    # Confirm previous Stage 03 counts
    assert n_numeric == int(
        audit.loc[gsm, "after_numeric300"]
    )

    assert n_mt == int(
        audit.loc[gsm, "after_MT20"]
    )

    assert n_final == int(
        audit.loc[gsm, "after_HB50"]
    )

    b = a[final_keep].copy()

    # Retain full gene space and raw integer counts
    assert b.shape == (n_final, 31053)
    assert b.X.dtype.kind in ("i", "u")
    assert b.obs_names.is_unique
    assert b.var_names.equals(ref_genes)

    assert (b.obs["nCount_RNA"] >= 500).all()
    assert (b.obs["nFeature_RNA"] >= 300).all()
    assert (b.obs["percent.mt"] <= 20).all()
    assert (b.obs["percent.hb"] < 50).all()

    b.obs["qc_pass"] = True
    b.obs["qc_stage"] = "numeric_qc_v1"

    b.obs["qc_filter_method"] = (
        "nCount500_nFeature300_MT20_HB50"
    )

    b.uns["source_accession"] = "GSE307774"
    b.uns["qc_stage"] = "numeric_qc_v1"
    b.uns["counts_status"] = "raw_integer_UMI"
    b.uns["doublet_status"] = "not_yet_processed"

    b.uns["qc_filter_method"] = (
        "nCount>=500; nFeature>=300; "
        "percent.mt<=20; percent.hb<50"
    )

    b.uns["sample_independence_status"] = "not_verified"
    b.uns["metastasis_status_verification"] = "pending"

    b.uns["qc_note"] = (
        "Raw integer counts preserved; "
        "all genes retained; "
        "HB20-50 cells retained and flagged; "
        "no doublet filtering performed."
    )

    # Save without overwriting an existing final file
    outfile = out_dir / f"{gsm}_numericQC.h5ad"
    tmpfile = out_dir / f"{gsm}_numericQC.tmp.h5ad"

    assert not outfile.exists(), (
        f"Output already exists: {outfile}"
    )

    b.write_h5ad(tmpfile, compression="lzf")

    # Read-back validation
    check = ad.read_h5ad(tmpfile, backed="r")

    assert check.shape == (n_final, 31053)
    assert check.obs_names.is_unique
    assert check.var_names.equals(ref_genes)
    assert check.X.dtype.kind in ("i", "u")

    check.file.close()
    os.replace(tmpfile, outfile)

    rows.append({
        "sample_uid": gsm,
        "n_raw": n_raw_expected,
        "after_numeric": n_numeric,
        "after_MT20": n_mt,
        "after_HB50": n_final,
        "retained_pct": round(
            100 * n_final / n_raw_expected, 2
        ),
        "HB20to50_retained": int(
            b.obs["hb_20to50_flag"].sum()
        ),
        "median_UMI_after": float(
            b.obs["nCount_RNA"].median()
        ),
        "median_genes_after": float(
            b.obs["nFeature_RNA"].median()
        ),
    })

    print("Raw:", n_raw_expected)
    print("After numeric:", n_numeric)
    print("After MT20:", n_mt)
    print("After HB50:", n_final)
    print("Read-back: PASS")
    print("Saved:", outfile, flush=True)

    del a, b, X, check
    gc.collect()


# ============================================================
# Final audit summary
# ============================================================

summary = pd.DataFrame(rows)

assert len(summary) == 6
assert summary["n_raw"].sum() == 31568

summary.to_csv(
    meta_dir / "GSE307774_BPNA_numericQC_v1_summary.tsv",
    sep="\t",
    index=False
)

print("\n===== BPNA NUMERIC QC SUMMARY =====")
print(summary.to_string(index=False))

print("\n===== TOTALS =====")
print(
    summary[
        ["n_raw", "after_numeric", "after_MT20",
         "after_HB50", "HB20to50_retained"]
    ].sum().to_string()
)

print("\n===== FINAL CHECK =====")
print("Samples: 6 / 6")
print("Gene space: 31053")
print("Raw integer counts: PASS")
print("H5AD read-back: PASS")
print("No doublet filtering performed")
print("NUMERIC QC V1: PASS")
