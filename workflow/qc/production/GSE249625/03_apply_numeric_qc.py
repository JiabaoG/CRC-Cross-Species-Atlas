from pathlib import Path
import anndata as ad
import pandas as pd

import argparse

_parser = argparse.ArgumentParser(description="GSE249625 archived 03_apply_numeric_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
base = _parser.parse_args().working_root.resolve(strict=True)
src = base / "output/mt_qc_h5ad"
dst = base / "output/numeric_qc_h5ad"

dst.mkdir(parents=True, exist_ok=True)

expected = {
    "GSM7951957": 11007,
    "GSM7951958": 10941,
    "GSM7951959": 6577,
    "GSM7951960": 8557,
}

files = sorted(src.glob("GSM*_mtQC.h5ad"))
assert len(files) == 4, f"Found {len(files)} files, expected 4"

results = []

for p in files:
    gsm = p.name.split("_")[0]
    assert gsm in expected

    a = ad.read_h5ad(p)

    # Additional, explicitly documented technical thresholds
    keep = (
        (a.obs["nFeature_RNA"] >= 300)
        & (a.obs["nCount_RNA"] >= 500)
    ).to_numpy()

    b = a[keep].copy()

    assert b.n_obs == expected[gsm]
    assert b.obs_names.is_unique
    assert b.var_names.is_unique
    assert b.n_vars == 32285

    b.obs["qc_pass_count_feature"] = True
    b.obs["qc_pass"] = True
    b.obs["qc_stage"] = "numeric_qc_pre_doublet"

    b.uns["qc_stage"] = "numeric_qc_pre_doublet"
    b.uns["qc_filter_method"] = (
        "author_mt20_plus_feature300_umi500"
    )
    b.uns["qc_note"] = (
        "Author-reported mitochondrial threshold <=20%; "
        "additional reanalysis thresholds: "
        "nFeature_RNA >=300 and nCount_RNA >=500; "
        "doublets not yet removed"
    )

    out = dst / f"{gsm}_numericQC.h5ad"
    b.write_h5ad(out, compression="lzf")

    results.append({
        "sample_uid": gsm,
        "model_group": a.obs["model_group"].iloc[0],
        "n_mtQC": a.n_obs,
        "n_extra_removed": int((~keep).sum()),
        "n_numericQC": b.n_obs
    })

    print(
        f"{gsm}: {a.n_obs:,} -> {b.n_obs:,}",
        flush=True
    )

summary = pd.DataFrame(results)

assert summary["n_numericQC"].sum() == 37082
assert summary["n_extra_removed"].sum() == 262

summary.to_csv(
    base / "metadata/GSE249625_numericQC_summary.tsv",
    sep="\t",
    index=False
)

print("\n===== NUMERIC QC SUMMARY =====")
print(summary.to_string(index=False))
print("\nTotal retained:", summary["n_numericQC"].sum())
print("Extra removed:", summary["n_extra_removed"].sum())
print("Doublets not yet removed.")
