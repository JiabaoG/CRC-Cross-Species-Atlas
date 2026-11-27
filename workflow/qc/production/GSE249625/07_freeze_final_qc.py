from pathlib import Path
import gc
import numpy as np
import pandas as pd
import anndata as ad

import argparse

_parser = argparse.ArgumentParser(description="GSE249625 archived 07_freeze_final_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
base = _parser.parse_args().working_root.resolve(strict=True)
src = base / "output/numeric_qc_h5ad"
dst = base / "output/final_qc_v1"
dst.mkdir(parents=True, exist_ok=True)

expected = {
    "GSM7951957": (11007, 1015, 9992),
    "GSM7951958": (10941, 1044, 9897),
    "GSM7951959": (6577, 449, 6128),
    "GSM7951960": (8557, 712, 7845),
}

rows = []
parts = []
reference_genes = None

for gsm, (n_input, n_removed, n_final) in expected.items():
    a = ad.read_h5ad(src / f"{gsm}_numericQC.h5ad")

    assert a.n_obs == n_input
    assert a.n_vars == 32285
    assert a.obs_names.is_unique
    assert a.var_names.is_unique
    assert np.issubdtype(a.X.dtype, np.integer)

    if reference_genes is None:
        reference_genes = a.var_names.copy()
    else:
        assert a.var_names.equals(reference_genes)

    def read_scores(path):
        d = pd.read_csv(path, sep="\t")
        d = d.set_index("cell_uid", verify_integrity=True)

        assert len(d) == n_input
        assert d.index.isin(a.obs_names).all()
        assert a.obs_names.isin(d.index).all()

        d = d.loc[a.obs_names]
        assert d["sample_uid"].eq(gsm).all()
        return d

    scd = read_scores(
        base / "output/scDblFinder_review"
        / f"{gsm}_scDblFinder_scores.tsv"
    )

    scr = read_scores(
        base / "output/scrublet_review"
        / f"{gsm}_scrublet_scores.tsv"
    )

    scd_call = scd["scDblFinder_class"].eq("doublet").to_numpy()
    scr_call = (
        scr["scrublet_predicted_doublet"]
        .astype(str).str.lower().eq("true").to_numpy()
    )

    assert int(scd_call.sum()) == n_removed

    a.obs["scDblFinder_score"] = scd[
        "scDblFinder_score"
    ].to_numpy()

    a.obs["scDblFinder_predicted_doublet"] = scd_call

    a.obs["scrublet_score"] = scr[
        "scrublet_score"
    ].to_numpy()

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

    # Convert categorical gene symbols safely.
    symbols = (
        a.var["gene_symbol"]
        .astype("string")
        .fillna("")
        .astype(str)
    )

    ribo = symbols.str.match(
        r"^Rpl(?:[0-9]|p[0-9])|^Rps[0-9]"
    ).to_numpy()

    hb = symbols.str.match(
        r"^Hb(?:a|b|d|e|g|m|q|z)"
    ).to_numpy()

    assert ribo.sum() > 50
    assert hb.sum() >= 4

    total = a.obs["nCount_RNA"].to_numpy()

    def percentage(mask):
        counts = np.asarray(
            a.X[:, mask].sum(axis=1)
        ).ravel()

        return np.divide(
            100 * counts,
            total,
            out=np.zeros(len(total), dtype=float),
            where=total > 0
        )

    a.obs["percent.ribo"] = percentage(ribo)
    a.obs["percent.hb"] = percentage(hb)

    # Only scDblFinder calls determine primary filtering.
    b = a[~scd_call].copy()

    assert b.n_obs == n_final
    assert not b.obs["scDblFinder_predicted_doublet"].any()

    b.obs["qc_pass"] = True
    b.obs["qc_stage"] = "final_qc_v1"
    b.obs["doublet_status"] = "scDblFinder_singlet"

    b.uns["qc_stage"] = "final_qc_v1"
    b.uns["doublet_primary_method"] = "scDblFinder"
    b.uns["doublet_secondary_method"] = "Scrublet"
    b.uns["qc_filter_method"] = (
        "MT20_feature300_UMI500_scDblFinder_v1"
    )
    b.uns["qc_note"] = (
        "MT <=20%; nFeature>=300; nCount>=500; "
        "scDblFinder-positive cells excluded. "
        "Ribosomal and hemoglobin percentages "
        "recorded without additional filtering. "
        "Scrublet-only cells retained and flagged. "
        "Expected doublet rate estimated from "
        "post-numeric-QC cell count."
    )

    outfile = dst / f"{gsm}_finalQC_v1.h5ad"
    b.write_h5ad(outfile, compression="lzf")

    rows.append({
        "sample_uid": gsm,
        "n_numericQC": n_input,
        "n_scDblFinder_removed": n_removed,
        "n_final": n_final,
        "n_scrublet_only_retained": int(
            (scr_call & ~scd_call).sum()
        )
    })

    parts.append(b)

    print(
        f"{gsm}: {n_input:,} -> {n_final:,} "
        f"| removed={n_removed:,}",
        flush=True
    )

    del a, b, scd, scr
    gc.collect()

summary = pd.DataFrame(rows)

assert summary["n_numericQC"].sum() == 37082
assert summary["n_scDblFinder_removed"].sum() == 3220
assert summary["n_final"].sum() == 33862
assert summary["n_scrublet_only_retained"].sum() == 21

summary.to_csv(
    base / "metadata/GSE249625_finalQC_v1_summary.tsv",
    sep="\t",
    index=False
)

merged = ad.concat(
    parts,
    axis=0,
    join="inner",
    merge="same",
    index_unique=None
)

assert merged.shape == (33862, 32285)
assert merged.obs_names.is_unique
assert merged.obs["sample_uid"].nunique() == 4
assert merged.obs["mouse_uid"].nunique() == 4

merged.uns["source_accession"] = "GSE249625"
merged.uns["qc_stage"] = "final_qc_v1"
merged.uns["counts_status"] = "raw_integer_UMI"
merged.uns["primary_doublet_method"] = "scDblFinder"
merged.uns["secondary_doublet_method"] = "Scrublet"
merged.uns["metastasis_verification"] = "pending"

out = base / "output/GSE249625_QC_v1_counts.h5ad"
merged.write_h5ad(out, compression="lzf")

print("\n===== FINAL QC V1 =====")
print(summary.to_string(index=False))
print("Shape:", merged.shape)
print("Output:", out)
print("Size MiB:", round(out.stat().st_size / 1024**2, 2))
print("Scrublet-only retained:",
      summary["n_scrublet_only_retained"].sum())

del merged, parts
gc.collect()
