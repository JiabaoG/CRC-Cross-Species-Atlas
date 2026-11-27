from pathlib import Path
import anndata as ad
import pandas as pd
import numpy as np
import gc

import argparse

_parser = argparse.ArgumentParser(description="GSE249625 archived 02_apply_mt_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
base = _parser.parse_args().working_root.resolve(strict=True)
src = base / "output/raw_h5ad"
dst = base / "output/mt_qc_h5ad"
meta = base / "metadata"

dst.mkdir(parents=True, exist_ok=True)

expected = {
    "GSM7951957": (12273, 11075),
    "GSM7951958": (12733, 11022),
    "GSM7951959": (7535, 6611),
    "GSM7951960": (9618, 8636),
}

files = sorted(src.glob("*_raw_counts_qc.h5ad"))
assert len(files) == 4, f"Expected 4 files, found {len(files)}"

summary = []

for path in files:
    gsm = path.name.split("_")[0]
    assert gsm in expected, gsm

    a = ad.read_h5ad(path)

    assert a.n_obs == expected[gsm][0]
    assert a.obs_names.is_unique
    assert a.var_names.is_unique
    assert a.obs["sample_uid"].eq(gsm).all()

    # Use previously calculated QC flags.
    keep = a.obs["qc_pass_author_mt"].astype(bool).to_numpy()

    # Independently verify the recorded QC rule.
    calculated = (
        (a.obs["nCount_RNA"].to_numpy() > 0)
        & (a.obs["percent.mt"].to_numpy() <= 20.0)
    )

    assert np.array_equal(keep, calculated), (
        f"{gsm}: QC flag mismatch"
    )

    b = a[keep].copy()

    assert b.n_obs == expected[gsm][1]
    assert np.issubdtype(b.X.dtype, np.integer)
    assert b.obs_names.is_unique
    assert b.n_vars == 32285

    b.obs["qc_pass_mt"] = True
    b.obs["qc_stage"] = "mt_qc_pre_doublet"

    b.uns["qc_stage"] = "mt_qc_pre_doublet"
    b.uns["qc_filter_method"] = "author_mt_20pct"
    b.uns["doublet_status"] = "not_assessed"
    b.uns["qc_note"] = (
        "Cell Ranger filtered feature matrices; "
        "raw integer UMI counts; "
        "percent.mt <= 20%; "
        "no doublet removal yet"
    )

    output = dst / f"{gsm}_mtQC.h5ad"
    b.write_h5ad(output, compression="lzf")

    summary.append({
        "sample_uid": gsm,
        "model_group": a.obs["model_group"].iloc[0],
        "n_input": a.n_obs,
        "n_mt_removed": int((~keep).sum()),
        "n_mtQC": b.n_obs,
        "median_UMI_postQC": float(b.obs["nCount_RNA"].median()),
        "median_genes_postQC": float(b.obs["nFeature_RNA"].median()),
        "median_mt_postQC": float(b.obs["percent.mt"].median())
    })

    print(
        f"{gsm} | {a.n_obs:,} -> {b.n_obs:,} "
        f"| Removed={(~keep).sum():,}",
        flush=True
    )

    del a, b
    gc.collect()

out = pd.DataFrame(summary)

assert out["n_input"].sum() == 42159
assert out["n_mtQC"].sum() == 37344
assert out["n_mt_removed"].sum() == 4815

out.to_csv(
    meta / "GSE249625_mtQC_summary.tsv",
    sep="\t",
    index=False
)

print("\n===== MT QC SUMMARY =====")
print(out.to_string(index=False))

print("\nTotal input:", out["n_input"].sum())
print("MT removed:", out["n_mt_removed"].sum())
print("MT QC retained:", out["n_mtQC"].sum())
print("Files:", len(list(dst.glob("*_mtQC.h5ad"))))
print("Doublets not yet assessed.")
