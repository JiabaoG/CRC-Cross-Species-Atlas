#!/usr/bin/env python3
"""Apply the recovered Human cell-selection predicates to authorised inputs."""

import argparse
import csv
from pathlib import Path

import pandas as pd


def discovery_mask(obs):
    # 01import_py.ipynb, cell 6 (In[7]); retain strict inequalities.
    return (
        (obs["n_genes_by_counts"] > 200)
        & (obs["n_genes_by_counts"] < 9000)
        & (obs["pct_counts_mt"] < 30)
    )


def external_mask(obs):
    # 06fib_h0903-2.ipynb, In[128]; historical cohort before V2 deduplication.
    sample_tissue = obs["sample_tissue"].astype(str).str.strip().str.lower()
    sample_type = obs["sample_type"].astype(str).str.strip().str.lower()
    treatment = obs["treatment_status_before_resection"].astype(str).str.strip().str.lower()
    dataset = obs["dataset"].astype(str)
    m_stage = obs["tumor_stage_TNM_M"].astype(str).str.strip().str.upper()
    return (
        (sample_tissue == "colon")
        & (sample_type == "primary tumor")
        & (treatment == "naive")
        & (m_stage == "M0")
        & (~dataset.str.startswith("Pelka_2021", na=False))
    )


def discovery_from_counts(counts_path):
    # 01import_py.ipynb, cell 5 (In[6]); compute on the source-processed raw axis.
    import scanpy as sc

    adata = sc.read_h5ad(counts_path)
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    return adata.obs_names[discovery_mask(adata.obs)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("discovery-h5ad", "discovery-tsv", "external-tsv"))
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New UTF-8 TSV roster")
    parser.add_argument("--id-column", default="cell_id", help="Input TSV cell ID column")
    args = parser.parse_args()
    if args.mode == "discovery-h5ad":
        ids = discovery_from_counts(args.input)
    else:
        obs = pd.read_csv(args.input, sep="\t", dtype={args.id_column: str}, keep_default_na=False)
        if args.mode == "discovery-tsv":
            for field in ("n_genes_by_counts", "pct_counts_mt"):
                obs[field] = pd.to_numeric(obs[field], errors="raise")
        ids = obs[args.id_column]
        if ids.isna().any() or not ids.is_unique or ids.eq("").any():
            raise ValueError("Input cell IDs must be nonempty and unique")
        mask = discovery_mask(obs) if args.mode == "discovery-tsv" else external_mask(obs)
        ids = ids.loc[mask]
    if not ids.is_unique:
        raise ValueError("Selected IDs are not unique")
    with args.output.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell_id"])
        writer.writerows((key,) for key in ids)
    print(f"Selected {len(ids)} cell IDs")


if __name__ == "__main__":
    main()
