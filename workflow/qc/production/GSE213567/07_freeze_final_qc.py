from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import gc

import argparse

_parser = argparse.ArgumentParser(description="GSE213567 archived 07_freeze_final_qc production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
BASE = _parser.parse_args().working_root.resolve(strict=True)
SRC = BASE / "output/numeric_qc_h5ad"
DST = BASE / "output/final_qc_v1"
META = BASE / "metadata"

DST.mkdir(parents=True, exist_ok=True)

cross = pd.read_csv(
    META / "doublet_crossmethod_cellwise.tsv.gz",
    sep="\t"
).set_index("cell_uid", verify_integrity=True)

lineage = pd.read_csv(
    META / "doublet_lineage_marker_flags.tsv.gz",
    sep="\t",
    usecols=["cell_uid", "cross_lineage_marker_flag"]
).set_index("cell_uid", verify_integrity=True)

files = sorted(SRC.glob("GSM*_numericQC.h5ad"))
assert len(files) == 15
assert len(cross) == len(lineage) == 93686

summary = []
total_input = 0
total_removed = 0
total_retained = 0

for path in files:
    gsm = path.name.split("_")[0]
    a = ad.read_h5ad(path)

    assert a.obs_names.is_unique
    assert np.issubdtype(a.X.dtype, np.integer)
    assert a.obs["sample_uid"].eq(gsm).all()

    # Strict cell ID matching
    assert a.obs_names.isin(cross.index).all()
    assert a.obs_names.isin(lineage.index).all()

    c = cross.loc[a.obs_names]
    l = lineage.loc[a.obs_names]

    assert c["sample_uid"].eq(gsm).all()

    scrub = (
        c["predicted_doublet"]
        .astype(str).str.lower().eq("true")
        .to_numpy()
    )
    scdbl = c["scDblFinder_class"].eq("doublet").to_numpy()

    a.obs["scrublet_score"] = (
        c["doublet_score"].to_numpy()
    )
    a.obs["scrublet_predicted_doublet"] = scrub

    a.obs["scDblFinder_score"] = (
        c["scDblFinder_score"].to_numpy()
    )
    a.obs["scDblFinder_predicted_doublet"] = scdbl

    a.obs["cross_lineage_marker_flag"] = (
        l["cross_lineage_marker_flag"]
        .astype(str).str.lower().eq("true")
        .to_numpy()
    )

    a.obs["doublet_evidence_group"] = np.select(
        [
            scrub & scdbl,
            ~scrub & scdbl,
            scrub & ~scdbl
        ],
        [
            "Both",
            "scDblFinder_only",
            "Scrublet_only"
        ],
        default="Neither"
    )

    # Main analysis: exclude scDblFinder doublets.
    # Keep Scrublet-only flags for sensitivity analysis.
    keep = ~scdbl

    filtered = a[keep].copy()

    filtered.obs["qc_pass"] = True
    filtered.obs["qc_filter_method"] = (
        "author_numeric_plus_scDblFinder_v1"
    )
    filtered.obs["doublet_status"] = (
        "scDblFinder_singlet"
    )

    filtered.uns["qc_stage"] = "final_qc_v1"
    filtered.uns["doublet_primary_method"] = "scDblFinder"
    filtered.uns["doublet_secondary_method"] = "Scrublet"
    filtered.uns["doublet_filter_version"] = "v1"
    filtered.uns["doublet_filter_note"] = (
        "scDblFinder positives excluded; "
        "Scrublet-only cells retained and flagged; "
        "expected rate estimated from numeric-QC cell counts"
    )

    # Histology and metastasis status remain unverified.
    assert filtered.obs_names.is_unique
    assert np.issubdtype(filtered.X.dtype, np.integer)

    output = DST / f"{gsm}_finalQC_v1.h5ad"
    filtered.write_h5ad(output, compression="lzf")

    n_removed = int(scdbl.sum())
    n_retained = filtered.n_obs

    summary.append({
        "sample_uid": gsm,
        "tissue_type": a.obs["tissue_type"].iloc[0],
        "n_numericQC": a.n_obs,
        "n_doublet_removed": n_removed,
        "n_final": n_retained,
        "n_scrublet_only_retained": int((scrub & ~scdbl).sum())
    })

    total_input += a.n_obs
    total_removed += n_removed
    total_retained += n_retained

    print(
        f"{gsm} | {a.n_obs:,} -> {n_retained:,} "
        f"| Removed={n_removed:,}",
        flush=True
    )

    del a, filtered, c, l
    gc.collect()

assert total_input == 93686
assert total_removed == 7564
assert total_retained == 86122

out = pd.DataFrame(summary)
out.to_csv(
    META / "finalQC_v1_summary.tsv",
    sep="\t",
    index=False
)

print("\n===== FINAL QC V1 =====")
print(out.to_string(index=False))
print("\nInput:", total_input)
print("Removed:", total_removed)
print("Retained:", total_retained)
print("Files:", len(list(DST.glob("*_finalQC_v1.h5ad"))))
