from pathlib import Path
import gc
import os

import anndata as ad
import numpy as np
import pandas as pd

# ============================================================
# GSE280631 Stage 09
# Freeze final QC v1 counts H5AD
#
# Primary doublet filtering: scDblFinder
# Secondary evidence: Scrublet
#
# Expected: 46,865 -> 44,015 cells
#
# Original numeric QC H5AD and score TSV files unchanged.
# ============================================================

import argparse

_parser = argparse.ArgumentParser(description="GSE280631 archived 09_freeze_final_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
base = _parser.parse_args().working_root.resolve(strict=True)

input_dir = base / "output/numeric_qc_h5ad"
scd_dir = base / "output/scDblFinder_review"
scr_dir = base / "output/scrublet_review"
meta_dir = base / "metadata"
output_dir = base / "output"

expected = {
    "GSM8602617": (3847, 195, 3652),
    "GSM8602618": (6643, 508, 6135),
    "GSM8602619": (3006, 137, 2869),
    "GSM8602620": (5260, 334, 4926),
    "GSM8602621": (6337, 450, 5887),
    "GSM8602622": (6293, 413, 5880),
    "GSM8602623": (4964, 291, 4673),
    "GSM8602633": (3081, 136, 2945),
    "GSM8602634": (3772, 190, 3582),
    "GSM8602635": (3662, 196, 3466),
}

assert sum(x[0] for x in expected.values()) == 46865
assert sum(x[1] for x in expected.values()) == 2850
assert sum(x[2] for x in expected.values()) == 44015

parts = []
rows = []

reference_genes = None
reference_var = None


def load_scores(path, cell_index, gsm):
    assert path.exists(), f"Missing scores: {path}"

    d = pd.read_csv(path, sep="\t")
    d = d.set_index("cell_uid", verify_integrity=True)

    assert len(d) == len(cell_index)
    assert d.index.isin(cell_index).all()
    assert cell_index.isin(d.index).all()

    d = d.loc[cell_index]

    assert d["sample_uid"].astype(str).eq(gsm).all()

    return d


for gsm, (n_input, n_doublets, n_final) in expected.items():

    print(f"\n========== {gsm} ==========", flush=True)

    infile = input_dir / f"{gsm}_numericQC.h5ad"
    assert infile.exists()

    a = ad.read_h5ad(infile)

    assert a.shape == (n_input, 31053)
    assert a.obs_names.is_unique
    assert a.var_names.is_unique
    assert a.X.dtype.kind in ("i", "u")
    assert a.obs["sample_uid"].astype(str).eq(gsm).all()

    if reference_genes is None:
        reference_genes = a.var_names.copy()
        reference_var = a.var.copy()
    else:
        assert a.var_names.equals(reference_genes)

        # Verify aligned gene symbols as well as Ensembl IDs.
        symbols1 = (
            reference_var["gene_symbol"]
            .astype("string").fillna("")
            .to_numpy()
        )
        symbols2 = (
            a.var["gene_symbol"]
            .astype("string").fillna("")
            .to_numpy()
        )
        assert np.array_equal(symbols1, symbols2)

    index = a.obs_names.copy()

    scd = load_scores(
        scd_dir / f"{gsm}_scDblFinder_scores.tsv",
        index, gsm
    )

    scr = load_scores(
        scr_dir / f"{gsm}_scrublet_scores.tsv",
        index, gsm
    )

    scd_labels = scd[
        "scDblFinder_class"
    ].astype(str)

    assert scd_labels.isin(["singlet", "doublet"]).all()

    scr_labels = (
        scr["scrublet_predicted_doublet"]
        .astype(str).str.lower()
    )

    assert scr_labels.isin(["true", "false"]).all()

    scd_call = scd_labels.eq("doublet").to_numpy()
    scr_call = scr_labels.eq("true").to_numpy()

    assert int(scd_call.sum()) == n_doublets

    scd_scores = pd.to_numeric(
        scd["scDblFinder_score"]
    ).to_numpy(dtype=float)

    scr_scores = pd.to_numeric(
        scr["scrublet_score"]
    ).to_numpy(dtype=float)

    assert np.isfinite(scd_scores).all()
    assert np.isfinite(scr_scores).all()

    # --------------------------------------------------------
    # Add original prediction scores and labels
    # --------------------------------------------------------

    a.obs["scDblFinder_score"] = scd_scores
    a.obs["scDblFinder_predicted_doublet"] = scd_call

    a.obs["scrublet_score"] = scr_scores
    a.obs["scrublet_predicted_doublet"] = scr_call

    a.obs["doublet_evidence_group"] = np.select(
        [
            scd_call & scr_call,
            scd_call & ~scr_call,
            ~scd_call & scr_call,
        ],
        [
            "Both",
            "scDblFinder_only",
            "Scrublet_only",
        ],
        default="Neither"
    )

    # --------------------------------------------------------
    # Primary filtering: remove scDblFinder positives
    # --------------------------------------------------------

    keep = ~scd_call
    b = a[keep].copy()

    assert b.n_obs == n_final
    assert b.n_vars == 31053
    assert b.X.dtype.kind in ("i", "u")
    assert b.obs_names.is_unique
    assert b.var_names.equals(reference_genes)

    assert not b.obs[
        "scDblFinder_predicted_doublet"
    ].any()

    # --------------------------------------------------------
    # Preserve risk information
    # --------------------------------------------------------

    b.obs["qc_pass"] = True
    b.obs["qc_stage"] = "final_qc_v1"

    b.obs["qc_filter_method"] = (
        "nCount500_nFeature300_MT20_HB50_scDblFinder"
    )

    b.obs["doublet_status"] = (
        "scDblFinder_negative"
    )

    b.obs["scrublet_only_flag"] = (
        b.obs["scrublet_predicted_doublet"]
    )

    b.uns["qc_stage"] = "final_qc_v1"
    b.uns["primary_doublet_method"] = "scDblFinder"
    b.uns["secondary_doublet_method"] = "Scrublet"

    b.uns["qc_filter_method"] = (
        "nCount>=500; nFeature>=300; "
        "percent.mt<=20; percent.hb<50; "
        "remove scDblFinder predicted doublets"
    )

    b.uns["qc_note"] = (
        "Raw integer UMI counts preserved. "
        "MT, ribosomal and HB genes retained. "
        "Scrublet-only cells retained and flagged. "
        "HB20-50 cells retained and flagged. "
        "Doublet rates estimated from post-QC cell counts. "
        "Sample-to-animal correspondence not verified."
    )

    b.uns["metastasis_status_verification"] = "pending"

    rows.append({
        "sample_uid": gsm,
        "model": str(b.obs["model_group"].iloc[0]),
        "n_numericQC": n_input,
        "n_scDblFinder_removed": n_doublets,
        "n_final": n_final,
        "n_scrublet_only_retained": int(
            b.obs["scrublet_only_flag"].sum()
        ),
        "n_HB20to50_retained": int(
            b.obs["hb_20to50_flag"].sum()
        ),
    })

    parts.append(b)

    print(
        f"Numeric QC: {n_input:,} | "
        f"Removed: {n_doublets:,} | "
        f"Retained: {n_final:,}",
        flush=True
    )

    del a, b, scd, scr
    gc.collect()


# ============================================================
# Final summary
# ============================================================

summary = pd.DataFrame(rows)

assert len(summary) == 10
assert summary["n_numericQC"].sum() == 46865
assert summary["n_scDblFinder_removed"].sum() == 2850
assert summary["n_final"].sum() == 44015
assert summary["n_scrublet_only_retained"].sum() == 2
assert summary["n_HB20to50_retained"].sum() == 191

summary_file = (
    meta_dir / "GSE280631_finalQC_v1_summary.tsv"
)

summary.to_csv(
    summary_file,
    sep="\t",
    index=False
)


# ============================================================
# Merge 10 samples
# ============================================================

print("\nMerging 10 samples ...", flush=True)

merged = ad.concat(
    parts,
    axis=0,
    join="inner",
    merge="same",
    index_unique=None
)

assert merged.shape == (44015, 31053)
assert merged.obs_names.is_unique
assert merged.var_names.equals(reference_genes)

# Gene annotation was checked above.
merged.var = reference_var.copy()

assert merged.obs["sample_uid"].nunique() == 10
assert merged.obs["model_uid"].nunique() == 3

assert not merged.obs[
    "scDblFinder_predicted_doublet"
].any()

assert int(
    merged.obs["scrublet_only_flag"].sum()
) == 2

assert int(
    merged.obs["hb_20to50_flag"].sum()
) == 191

assert merged.X.dtype.kind in ("i", "u")

merged.uns["source_accession"] = "GSE280631"
merged.uns["qc_stage"] = "final_qc_v1"
merged.uns["counts_status"] = "raw_integer_UMI"

merged.uns["primary_doublet_method"] = "scDblFinder"
merged.uns["secondary_doublet_method"] = "Scrublet"

merged.uns["qc_filter_method"] = (
    "nCount>=500; nFeature>=300; "
    "percent.mt<=20; percent.hb<50; "
    "scDblFinder-negative"
)

merged.uns["sample_scope"] = (
    "10 colon tumor libraries: Apc=4, AK=3, BA=3"
)

merged.uns["mouse_identity_status"] = "not_verified"
merged.uns["metastasis_status_verification"] = "pending"
merged.uns["tme_composition_validation"] = "pending"

# ============================================================
# Save and validate output before replacing final path
# ============================================================

outfile = output_dir / "GSE280631_QC_v1_counts.h5ad"

tmpfile = output_dir / "GSE280631_QC_v1_counts.tmp.h5ad"

merged.write_h5ad(
    tmpfile,
    compression="lzf"
)

del merged, parts
gc.collect()

check = ad.read_h5ad(tmpfile, backed="r")

assert check.shape == (44015, 31053)
assert check.obs_names.is_unique
assert check.var_names.is_unique
assert check.obs["sample_uid"].nunique() == 10
assert check.obs["model_uid"].nunique() == 3

assert check.X.dtype.kind in ("i", "u")

assert not check.obs[
    "scDblFinder_predicted_doublet"
].any()

assert int(
    check.obs["scrublet_only_flag"].sum()
) == 2

assert int(
    check.obs["hb_20to50_flag"].sum()
) == 191

check.file.close()

os.replace(tmpfile, outfile)

# ============================================================
# Report
# ============================================================

print("\n===== FINAL QC V1 SUMMARY =====")
print(summary.to_string(index=False))

print("\n===== MODEL SUMMARY =====")

print(
    summary.groupby("model")[
        ["n_numericQC", "n_scDblFinder_removed", "n_final"]
    ].sum().to_string()
)

print("\n===== FINAL VALIDATION =====")
print("Shape: (44015, 31053)")
print("Samples: 10")
print("Models: 3")
print("Scrublet-only retained: 2")
print("HB20-50 retained: 191")
print("Integer counts: PASS")
print("Cell IDs: UNIQUE")
print("Gene IDs: UNIQUE")
print("H5AD read-back: PASS")
print("File:", outfile)
print(
    "Size MiB:",
    round(outfile.stat().st_size / 1024**2, 2)
)
print("FINAL QC V1: PASS")
