from pathlib import Path
import gc
import numpy as np
import pandas as pd
import anndata as ad

# ============================================================
# GSE280631 Stage 05
# Numeric QC: nCount >=500, nFeature >=300, MT <=20%, HB <50%
#
# Input:
#   output/raw_h5ad/GSM*_raw_counts_qc.h5ad
#
# Output:
#   output/numeric_qc_h5ad/GSM*_numericQC.h5ad
#   metadata/GSE280631_numericQC_v1_summary.tsv
#
# No doublet detection at this stage.
# Original raw H5AD files are not modified.
# ============================================================

import argparse

_parser = argparse.ArgumentParser(description="GSE280631 archived 05_apply_numeric_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
base = _parser.parse_args().working_root.resolve(strict=True)

src = base / "output/raw_h5ad"
dst = base / "output/numeric_qc_h5ad"
meta = base / "metadata"

dst.mkdir(parents=True, exist_ok=True)
meta.mkdir(parents=True, exist_ok=True)

# Expected counts from the completed threshold sensitivity audit.
# Values:
# (raw, after_numeric, after_MT20, after_HB50)

expected = {
    "GSM8602617": (6873, 4338, 4197, 3847),
    "GSM8602618": (9097, 7084, 6843, 6643),
    "GSM8602619": (7678, 3941, 3743, 3006),
    "GSM8602620": (6792, 6251, 5264, 5260),
    "GSM8602621": (7284, 7064, 6337, 6337),
    "GSM8602622": (9976, 8880, 6293, 6293),
    "GSM8602623": (6817, 6204, 4964, 4964),
    "GSM8602633": (4069, 3692, 3081, 3081),
    "GSM8602634": (4825, 4450, 3772, 3772),
    "GSM8602635": (4465, 4138, 3662, 3662),
}

files = sorted(src.glob("*_raw_counts_qc.h5ad"))

assert len(files) == 10, (
    f"Expected 10 raw H5AD files, found {len(files)}"
)

assert {p.name.split("_")[0] for p in files} == set(expected)

rows = []
reference_genes = None

# ============================================================
# Process each GSM independently
# ============================================================

for p in files:

    gsm = p.name.split("_")[0]

    n_raw, n_numeric, n_mt, n_final = expected[gsm]

    print(f"\n========== {gsm} ==========", flush=True)

    # Read original integer count H5AD
    a = ad.read_h5ad(p)

    assert a.shape == (n_raw, 31053), (
        f"{gsm}: unexpected shape {a.shape}"
    )

    assert a.obs_names.is_unique
    assert a.var_names.is_unique
    assert a.X.dtype.kind in ("i", "u"), (
        f"{gsm}: counts are not integer"
    )

    # Verify consistent Ensembl gene IDs and order
    if reference_genes is None:
        reference_genes = a.var_names.copy()
    else:
        assert a.var_names.equals(reference_genes), (
            f"{gsm}: gene IDs/order mismatch"
        )

    # Read previously calculated QC metrics
    umi = a.obs["nCount_RNA"].to_numpy(dtype=float)

    genes = a.obs["nFeature_RNA"].to_numpy(dtype=float)

    mt = a.obs["percent.mt"].to_numpy(dtype=float)

    hb = a.obs["percent.hb"].to_numpy(dtype=float)

    assert np.isfinite(
        np.column_stack([umi, genes, mt, hb])
    ).all(), f"{gsm}: non-finite QC metrics"

    # ========================================================
    # Step 1: Numeric QC
    # ========================================================

    keep_numeric = (
        (umi >= 500)
        & (genes >= 300)
    )

    # ========================================================
    # Step 2: Mitochondrial QC
    # ========================================================

    keep_mt = (
        keep_numeric
        & (mt <= 20)
    )

    # ========================================================
    # Step 3: Hemoglobin QC
    # ========================================================

    keep_hb = (
        keep_mt
        & (hb < 50)
    )

    # Check against completed sensitivity audit
    assert int(keep_numeric.sum()) == n_numeric, (
        f"{gsm}: numeric QC count mismatch"
    )

    assert int(keep_mt.sum()) == n_mt, (
        f"{gsm}: MT QC count mismatch"
    )

    assert int(keep_hb.sum()) == n_final, (
        f"{gsm}: HB QC count mismatch"
    )

    # ========================================================
    # Subset cells, preserve all genes and integer counts
    # ========================================================

    b = a[keep_hb].copy()

    assert b.n_obs == n_final
    assert b.n_vars == 31053
    assert b.X.dtype.kind in ("i", "u")
    assert b.obs_names.is_unique
    assert b.var_names.equals(reference_genes)

    # ========================================================
    # Metadata
    # ========================================================

    b.obs["qc_pass"] = True

    b.obs["qc_stage"] = "numeric_qc_v1"

    b.obs["qc_filter_method"] = (
        "nCount500_nFeature300_MT20_HB50"
    )

    # Flag retained cells with intermediate HB percentages
    b.obs["hb_20to50_flag"] = (
        b.obs["percent.hb"].to_numpy() >= 20
    )

    b.obs["doublet_status"] = "not_assessed"

    b.uns["qc_stage"] = "numeric_qc_v1"

    b.uns["qc_filter_method"] = (
        "nCount>=500; "
        "nFeature>=300; "
        "percent.mt<=20; "
        "percent.hb<50"
    )

    b.uns["qc_note"] = (
        "Thresholds based on per-sample QC distributions "
        "and sensitivity analysis. "
        "Original integer UMI counts preserved. "
        "Mitochondrial, ribosomal and hemoglobin genes "
        "remain in the expression matrix. "
        "Doublet detection has not been performed."
    )

    b.uns["doublet_primary_method"] = "not_assessed"

    # ========================================================
    # Write per-sample H5AD
    # ========================================================

    outfile = dst / f"{gsm}_numericQC.h5ad"

    b.write_h5ad(outfile, compression="lzf")

    assert outfile.exists()
    assert outfile.stat().st_size > 0

    # ========================================================
    # Record QC statistics
    # ========================================================

    flagged_hb = int(
        b.obs["hb_20to50_flag"].sum()
    )

    rows.append({
        "sample_uid": gsm,
        "model": str(b.obs["model_group"].iloc[0]),
        "n_raw": n_raw,
        "n_after_numeric": n_numeric,
        "n_after_MT20": n_mt,
        "n_after_HB50": n_final,
        "n_removed_total": n_raw - n_final,
        "hb_20to50_retained": flagged_hb,
        "retained_pct": round(
            100 * n_final / n_raw, 2
        ),
    })

    print(
        f"Raw: {n_raw:,} | "
        f"Numeric: {n_numeric:,} | "
        f"MT20: {n_mt:,} | "
        f"HB50: {n_final:,}",
        flush=True
    )

    print(
        f"Removed: {n_raw - n_final:,} | "
        f"HB20-50 flagged: {flagged_hb}",
        flush=True
    )

    print(f"Saved: {outfile.name}", flush=True)

    del a, b
    gc.collect()

# ============================================================
# Final dataset audit
# ============================================================

summary = pd.DataFrame(rows)

assert len(summary) == 10
assert summary["n_raw"].sum() == 67876
assert summary["n_after_numeric"].sum() == 56042
assert summary["n_after_MT20"].sum() == 48156
assert summary["n_after_HB50"].sum() == 46865

output_files = sorted(dst.glob("*_numericQC.h5ad"))

assert len(output_files) == 10, (
    f"Expected 10 output H5AD files, found {len(output_files)}"
)

summary_path = (
    meta / "GSE280631_numericQC_v1_summary.tsv"
)

summary.to_csv(
    summary_path,
    sep="\t",
    index=False
)

print("\n===== NUMERIC QC V1 SUMMARY =====")

print(
    summary.to_string(index=False)
)

print("\n===== MODEL SUMMARY =====")

model_summary = (
    summary.groupby("model", sort=False)[
        [
            "n_raw",
            "n_after_numeric",
            "n_after_MT20",
            "n_after_HB50",
            "n_removed_total",
        ]
    ]
    .sum()
)

print(model_summary.to_string())

print("\n===== FINAL CHECK =====")

print(
    "Original cells:",
    int(summary["n_raw"].sum())
)

print(
    "Final numeric QC cells:",
    int(summary["n_after_HB50"].sum())
)

print(
    "Removed cells:",
    int(summary["n_removed_total"].sum())
)

print(
    "HB20-50 retained:",
    int(summary["hb_20to50_retained"].sum())
)

print(
    "Output H5AD files:",
    len(output_files)
)

print("Gene IDs/order: PASS")
print("Integer counts: PASS")
print("Doublet detection: NOT YET PERFORMED")
print("NUMERIC QC V1: PASS")
