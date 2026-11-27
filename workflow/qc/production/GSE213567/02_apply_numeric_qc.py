from pathlib import Path
import anndata as ad
import pandas as pd
import numpy as np

import argparse

_parser = argparse.ArgumentParser(description="GSE213567 archived 02_apply_numeric_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
BASE = _parser.parse_args().working_root.resolve(strict=True)
SRC = BASE / "output/raw_h5ad"
DST = BASE / "output/numeric_qc_h5ad"
DST.mkdir(parents=True, exist_ok=True)

summary = pd.read_csv(
    BASE / "metadata/qc_sample_summary.tsv",
    sep="\t"
).set_index("sample_uid")

files = sorted(SRC.glob("*_raw_counts_qc.h5ad"))
assert len(files) == 15, f"Expected 15, found {len(files)}"

total_input = 0
total_pass = 0

for path in files:
    gsm = path.name.split("_")[0]

    adata = ad.read_h5ad(path)

    mask = adata.obs[
        "qc_pass_author_numeric"
    ].to_numpy(dtype=bool)

    assert int(mask.sum()) == int(
        summary.loc[gsm, "n_pass_author_numeric"]
    ), f"{gsm}: QC mismatch"

    n_input = adata.n_obs
    filtered = adata[mask].copy()

    # Mark processing stage explicitly
    filtered.obs["qc_pass"] = True
    filtered.obs["qc_filter_method"] = (
        "GSE213567_author_numeric_baseline"
    )

    filtered.uns["qc_stage"] = (
        "numeric_qc_pass_doublet_not_evaluated"
    )
    filtered.uns["numeric_qc_rules"] = {
        "min_counts_inclusive": 250,
        "max_counts_inclusive": 30000,
        "min_features_inclusive": 250,
        "max_features_inclusive": 5000,
        "max_percent_mt_exclusive": 5.0,
        "mt_gene_set": "13 mt-prefixed genes"
    }

    assert filtered.obs_names.is_unique
    assert filtered.n_obs == mask.sum()
    assert np.issubdtype(filtered.X.dtype, np.integer)

    out = DST / f"{gsm}_numericQC.h5ad"
    filtered.write_h5ad(out, compression="lzf")

    total_input += n_input
    total_pass += filtered.n_obs

    print(
        f"{gsm}: {n_input:,} -> {filtered.n_obs:,}",
        flush=True
    )

assert total_input == 150039
assert total_pass == 93686

print("\n===== NUMERIC QC COMPLETE =====")
print("Input:", total_input)
print("Retained:", total_pass)
print("Output files:", len(list(DST.glob("*.h5ad"))))
print("Doublet detection: NOT performed")
