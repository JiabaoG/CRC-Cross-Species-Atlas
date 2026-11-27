from pathlib import Path
import json
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

import argparse

_parser = argparse.ArgumentParser(description="GSE198758 archived freeze_GSE198758_QC production component")
_parser.add_argument("--working-root", required=True, type=Path, help="Authorised dataset working copy with the original input/output layout")
BASE = _parser.parse_args().working_root.resolve(strict=True)
SRC = BASE / "output/scDblFinder_crosscheck_v1/annotations"
OUT = BASE / "output/QC_frozen_scDblFinder_v1"

EXPECTED = {
    "GSM5956398": (5307, 418, 4889),
    "GSM5956399": (3180, 163, 3017),
    "GSM5956400": (5199, 364, 4835),
    "GSM5956401": (2250, 107, 2143),
}

objects = {}
report = []

print("===== STEP 1: VALIDATE INPUTS =====", flush=True)

for gsm, (n_input, n_doublet, n_final) in EXPECTED.items():

    path = SRC / f"{gsm}_QC_basic_counts_doublet_review.h5ad"

    if not path.is_file():
        raise FileNotFoundError(path)

    a = ad.read_h5ad(path)

    assert a.n_obs == n_input, gsm
    assert a.obs_names.is_unique, gsm
    assert a.var_names.is_unique, gsm
    assert "scDblFinder_class" in a.obs, gsm

    labels = a.obs["scDblFinder_class"].astype(str)
    assert set(labels.unique()) <= {"singlet", "doublet"}, gsm

    is_doublet = labels.eq("doublet").to_numpy()

    assert int(is_doublet.sum()) == n_doublet, gsm

    # 只检查整数 counts，不重新做 QC
    x = a.X
    values = x.data if sp.issparse(x) else np.asarray(x).ravel()

    assert np.all(np.isfinite(values)), gsm
    assert np.all(values >= 0), gsm
    assert np.all(values == np.rint(values)), gsm

    # 仅删除 scDblFinder doublet
    b = a[~is_doublet, :].copy()

    assert b.n_obs == n_final, gsm

    # 保留原始细胞身份和双算法分数
    b.obs["source_gsm"] = gsm
    b.obs["dataset_uid"] = "GSE198758"
    b.obs["doublet_filter_method"] = "scDblFinder_v1.16.0"
    b.obs["qc_final_pass"] = True

    if sp.issparse(b.X):
        b.X = b.X.tocsr()

    objects[gsm] = b

    report.append({
        "gsm": gsm,
        "n_basic_QC": n_input,
        "n_scDblFinder_doublet": n_doublet,
        "n_final": n_final,
        "n_genes": b.n_vars,
    })

    print(
        f"{gsm}: {n_input} - {n_doublet} = {n_final}",
        flush=True
    )

# 确认四个 GSM 合并后细胞 ID 不重复
all_ids = pd.Index([
    cell_id
    for a in objects.values()
    for cell_id in a.obs_names
])

assert all_ids.is_unique, "Duplicate cell IDs across GSM"

print("\n===== STEP 2: COMMON MEASURED GENES =====", flush=True)

gsms = list(objects)

common = objects[gsms[0]].var_names

for gsm in gsms[1:]:
    common = common.intersection(
        objects[gsm].var_names,
        sort=False
    )

assert len(common) > 0
print("Genes measured in all four GSM:", len(common))

# 检测同一 Ensembl ID 的 Symbol 冲突
symbol_conflict = []
symbol_values = []

for gene_id in common:

    symbols = []

    for a in objects.values():
        if "gene_symbols" in a.var.columns:
            v = str(a.var.at[gene_id, "gene_symbols"])
            if v and v.lower() not in {"nan", "none"}:
                symbols.append(v)

    unique = sorted(set(symbols))

    conflict = len(unique) > 1

    symbol_conflict.append(conflict)
    symbol_values.append(
        unique[0] if len(unique) == 1 else ""
    )

print(
    "Common Ensembl IDs with symbol conflicts:",
    sum(symbol_conflict)
)

print("\n===== STEP 3: PREPARE OUTPUT =====", flush=True)

OUT.mkdir(parents=True, exist_ok=True)

targets = [
    OUT / f"{gsm}_QC_final_counts.h5ad"
    for gsm in gsms
]

merged_path = OUT / "GSE198758_QC_final_counts_common_genes.h5ad"
targets.append(merged_path)

# 防止意外覆盖已经冻结的对象
existing = [str(p) for p in targets if p.exists()]

if existing:
    raise FileExistsError(
        "Refusing to overwrite existing outputs:\n"
        + "\n".join(existing)
    )

print("\n===== STEP 4: SAVE INDIVIDUAL GSM =====", flush=True)

for gsm, a in objects.items():

    path = OUT / f"{gsm}_QC_final_counts.h5ad"

    a.write_h5ad(
        path,
        compression="gzip",
        compression_opts=4
    )

    print("SAVED", path.name, a.shape, flush=True)

print("\n===== STEP 5: MERGE COMMON GENES =====", flush=True)

parts = [
    objects[gsm][:, common].copy()
    for gsm in gsms
]

merged = ad.concat(
    parts,
    axis=0,
    join="inner",
    merge="same",
    index_unique=None
)

merged.var["gene_symbols"] = symbol_values
merged.var["gene_symbol_conflict"] = symbol_conflict

if sp.issparse(merged.X):
    merged.X = merged.X.tocsr()

assert merged.n_obs == 14884
assert merged.n_vars == len(common)
assert merged.obs_names.is_unique
assert merged.var_names.is_unique

v = (
    merged.X.data
    if sp.issparse(merged.X)
    else np.asarray(merged.X).ravel()
)

assert np.all(np.isfinite(v))
assert np.all(v >= 0)
assert np.all(v == np.rint(v))

merged.write_h5ad(
    merged_path,
    compression="gzip",
    compression_opts=4
)

print("SAVED merged", merged.shape, flush=True)

print("\n===== STEP 6: REOPEN AND VERIFY =====", flush=True)

check = ad.read_h5ad(merged_path, backed="r")

assert check.shape == merged.shape
assert check.obs_names.equals(merged.obs_names)
assert check.var_names.equals(merged.var_names)

check.file.close()

df = pd.DataFrame(report)

df.to_csv(
    OUT / "GSE198758_final_QC_summary.tsv",
    sep="\t",
    index=False
)

audit = {
    "status": "QC_FROZEN_PASS",
    "dataset": "GSE198758",
    "basic_QC": {
        "min_UMI": 1000,
        "min_genes": 500,
        "max_mitochondrial_percent": 20
    },
    "doublet_primary": "scDblFinder 1.16.0",
    "doublet_secondary": "Scrublet",
    "n_basic_QC": 15936,
    "n_removed_doublets": 1052,
    "n_final": 14884,
    "n_common_genes": len(common),
    "note": (
        "Raw integer counts retained. "
        "Only scDblFinder-classified doublets removed. "
        "Gene symbols with conflicting annotations left blank "
        "in merged common-gene object. "
        "Normal and model eligibility require downstream review."
    )
}

with open(OUT / "GSE198758_final_QC_audit.json", "w") as f:
    json.dump(audit, f, indent=2)

print("\n===== FINAL SUMMARY =====")
print(df.to_string(index=False))
print("\nMERGED:", merged.shape)
print("QC_FROZEN_PASS")
print("OUTPUT:", OUT)
