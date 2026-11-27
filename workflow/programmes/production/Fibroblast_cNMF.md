# Fibroblast cNMF historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Patient-keyed sampling and five draws

`06fib_h0903.ipynb`, cell 8, execution 11, source lines 1–80.

```python
import hashlib


def stable_patient_seed(seed, pid):

    token = f"{seed}::{pid}".encode()

    return int(
        hashlib.md5(token).hexdigest()[:8],
        16
    )


balanced_obs_names = {}


for seed in SAMPLING_SEEDS:

    selected = []

    for pid in eligible_pids:

        idx = (
            fib_discovery_pool.obs_names[
                fib_discovery_pool.obs["PID"]
                .astype(str)
                .eq(pid)
            ]
            .tolist()
        )


        n_take = min(
            len(idx),
            CAP_PER_PATIENT
        )


        rng = np.random.default_rng(
            stable_patient_seed(
                seed,
                pid
            )
        )


        chosen = rng.choice(
            idx,
            size=n_take,
            replace=False
        )


        selected.extend(
            chosen.tolist()
        )


    balanced_obs_names[seed] = selected


    seed_meta = (
        fib_discovery_pool.obs
        .loc[selected]
        .copy()
    )


    print(
        f"seed{seed}: "
        f"{len(selected)} cells | "
        f"{seed_meta['PID'].astype(str).nunique()} patients"
    )


    seed_meta.to_csv(
        BALANCE_DIR /
        f"Fibro_discovery_seed{seed}_metadata.tsv",
        sep="\t"
    )
```

## Historical raw counts input

`06fib_h0903.ipynb`, cell 10, execution 13, source lines 1–62.

```python
# ============================================================
# Fibro F3A
# Build patient-balanced raw-count AnnData for cNMF
# ============================================================

import anndata as ad
import pandas as pd
import numpy as np
import scipy.sparse as sp
from pathlib import Path

CNMF_INPUT_DIR = (
    OUTROOT /
    "02_cnmf_input"
)

CNMF_INPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

for seed in SAMPLING_SEEDS:

    cells = balanced_obs_names[seed]

    # use raw counts explicitly
    X_counts = fib_discovery_pool.raw[
        cells,
        :
    ].X.copy()

    var = fib_discovery_pool.raw.var.copy()

    obs = fib_discovery_pool.obs.loc[
        cells
    ].copy()

    adata_seed = ad.AnnData(
        X=X_counts,
        obs=obs,
        var=var
    )

    adata_seed.obs_names_make_unique()
    adata_seed.var_names_make_unique()

    print(
        f"seed{seed}:",
        adata_seed.shape,
        "| patients =",
        adata_seed.obs["PID"].astype(str).nunique()
    )

    out_file = (
        CNMF_INPUT_DIR /
        f"Fibro_tumor_balanced_seed{seed}_counts.h5ad"
    )

    adata_seed.write_h5ad(
        out_file,
        compression="gzip"
    )
```

## Coarse K-screen preparation

`06fib_h0903.ipynb`, cell 19, execution 21, source lines 1–21.

```python
# ============================================================
# cNMF prepare
# ============================================================

cnmf_obj = cNMF(
    output_dir=str(FIB_RUN_ROOT),
    name=run_name
)


cnmf_obj.prepare(
    counts_fn=str(counts_file),

    components=K_VALUES,

    n_iter=COARSE_N_ITER,

    seed=0,

    num_highvar_genes=N_HVG
)
```

## Coarse factorisation

`06fib_h0903.ipynb`, cell 22, execution 24, source lines 1–8.

```python
# ============================================================
# Factorize
# ============================================================

cnmf_obj.factorize(
    worker_i=0,
    total_workers=1
)
```

## Coarse combination

`06fib_h0903.ipynb`, cell 23, execution 25, source lines 1–5.

```python
# ============================================================
# Combine NMF replicates
# ============================================================

cnmf_obj.combine()
```

## Coarse K diagnostic

`06fib_h0903.ipynb`, cell 24, execution 26, source lines 1–7.

```python
# ============================================================
# K selection
# ============================================================

cnmf_obj.k_selection_plot(
    close_fig=False
)
```

## Fine K-screen and factorisation

`06fib_h0903.ipynb`, cell 28, execution 29, source lines 1–41.

```python
# ============================================================
# Fibro F4
# Fine cNMF comparison: K = 5, 7, 12
# 100 replicates per K
# ============================================================

from pathlib import Path
from cnmf import cNMF

FINE_K = [5, 7, 12]
FINE_N_ITER = 100

fine_name = (
    "human_Fibro_tumor_"
    "cap100_seed0_"
    "HVG3000_K5_7_12_fine100"
)

fine_obj = cNMF(
    output_dir=str(FIB_RUN_ROOT),
    name=fine_name
)

fine_obj.prepare(
    counts_fn=str(counts_file),
    components=FINE_K,
    n_iter=FINE_N_ITER,
    seed=0,
    num_highvar_genes=3000
)

fine_obj.factorize(
    worker_i=0,
    total_workers=1
)

fine_obj.combine()

fine_obj.k_selection_plot(
    close_fig=False
)
```

## Fine K consensus

`06fib_h0903.ipynb`, cell 29, execution 30, source lines 1–18.

```python
# ============================================================
# Fibro F4B
# Consensus for K5, K7, K12
# ============================================================

for k in [5, 7, 12]:

    print("\n==============================")
    print("Consensus K =", k)
    print("==============================")

    fine_obj.consensus(
        k=k,
        density_threshold=0.20,
        local_neighborhood_size=0.30,
        show_clustering=True,
        close_clustergram_fig=False
    )
```

## Four reproduction draws at K7

`06fib_h0903.ipynb`, cell 39, execution 41, source lines 1–76.

```python
# ============================================================
# Fibro F9
# K7 sampling robustness: seed1-4
# ============================================================

from pathlib import Path
from cnmf import cNMF

OUTROOT = Path(
# Private locator removed.
    "human_fibroblast_reference"
)

CNMF_INPUT_DIR = OUTROOT / "02_cnmf_input"

FIB_CNMF_ROOT = OUTROOT / "03_cnmf_primary"

ROBUST_ROOT = FIB_CNMF_ROOT / "robustness_seed1to4"
ROBUST_RUN_ROOT = ROBUST_ROOT / "cnmf_runs"

ROBUST_RUN_ROOT.mkdir(parents=True, exist_ok=True)

K_FINAL = 7
N_HVG = 3000
N_REP = 50


for sampling_seed in [1, 2, 3, 4]:

    run_name = (
        f"human_Fibro_K7_robust_"
        f"samplingSeed{sampling_seed}_"
        f"cap100_HVG3000_rep50"
    )

    counts_fn = (
        CNMF_INPUT_DIR /
        f"Fibro_tumor_balanced_seed{sampling_seed}_counts.h5ad"
    )

    run_dir = ROBUST_RUN_ROOT / run_name

    print("\n" + "=" * 75)
    print(run_name)
    print("Input:", counts_fn)
    print("=" * 75)

    obj = cNMF(
        output_dir=str(ROBUST_RUN_ROOT),
        name=run_name
    )

    obj.prepare(
        counts_fn=str(counts_fn),
        components=[K_FINAL],
        n_iter=N_REP,
        seed=0,
        num_highvar_genes=N_HVG
    )

    obj.factorize(
        worker_i=0,
        total_workers=1
    )

    obj.combine()

    obj.consensus(
        k=K_FINAL,
        density_threshold=0.20,
        local_neighborhood_size=0.30,
        show_clustering=True,
        close_clustergram_fig=False
    )

    print(f"Finished sampling seed {sampling_seed}")
```

## One-to-one alignment for usage and gene overlap

`06fib_h0903.ipynb`, cell 41, execution 43, source lines 1–121.

```python
ROBUST_RESULTS = ROBUST_ROOT / "results"
ROBUST_RESULTS.mkdir(parents=True, exist_ok=True)


def load_robust_seed(seed):

    name = (
        f"human_Fibro_K7_robust_"
        f"samplingSeed{seed}_"
        f"cap100_HVG3000_rep50"
    )

    run = ROBUST_RUN_ROOT / name

    spectra = pd.read_csv(
        run /
        f"{name}.gene_spectra_score.k_7.dt_0_2.txt",
        sep="\t",
        index_col=0
    )

    if spectra.shape[0] != 7:
        spectra = spectra.T

    spectra.index = [
        f"raw_GEP{i}"
        for i in range(1, 8)
    ]

    usage = pd.read_csv(
        run /
        f"{name}.usages.k_7.dt_0_2.consensus.txt",
        sep="\t",
        index_col=0
    )

    usage.columns = spectra.index

    return spectra, usage


matching_rows = []
matched_objects = {}


for seed in [1, 2, 3, 4]:

    spectra, usage = load_robust_seed(seed)

    common_genes = (
        seed0_spectra.columns
        .intersection(spectra.columns)
    )

    corr = np.zeros((7, 7))

    for i, ref_gep in enumerate(seed0_spectra.index):

        for j, query_gep in enumerate(spectra.index):

            corr[i, j] = spearmanr(
                seed0_spectra.loc[
                    ref_gep,
                    common_genes
                ],
                spectra.loc[
                    query_gep,
                    common_genes
                ]
            ).statistic

    row_ind, col_ind = linear_sum_assignment(-corr)

    mapping = {}

    for i, j in zip(row_ind, col_ind):

        ref = seed0_spectra.index[i]
        query = spectra.index[j]

        mapping[query] = ref

        matching_rows.append({
            "sampling_seed": seed,
            "reference_GEP": ref,
            "query_GEP": query,
            "spectra_spearman": corr[i, j]
        })

    matched_spectra = (
        spectra
        .rename(index=mapping)
        .loc[seed0_spectra.index]
    )

    matched_usage = (
        usage
        .rename(columns=mapping)
        [seed0_spectra.index]
    )

    matched_objects[seed] = {
        "spectra": matched_spectra,
        "usage": matched_usage
    }


matching_table = pd.DataFrame(matching_rows)

display(
    matching_table.sort_values(
        ["reference_GEP", "sampling_seed"]
    )
)

matching_table.to_csv(
    ROBUST_RESULTS /
    "Fibro_K7_seed0_vs_seed1to4_matching.tsv",
    sep="\t",
    index=False
)
```

## Patient usage and summary

`06fib_h0903.ipynb`, cell 43, execution 45, source lines 1–110.

```python
# ============================================================
# Fibro F12
# Patient-level usage robustness
# ============================================================

import anndata as ad


def get_patient_mean_usage(usage, adata):

    common = usage.index.intersection(
        adata.obs_names
    )

    u = usage.loc[common].copy()

    pid = (
        adata.obs.loc[
            common,
            "PID"
        ]
        .astype(str)
    )

    u["PID"] = pid.values

    return (
        u.groupby("PID")
        .mean()
    )


# seed0
adata0 = ad.read_h5ad(
    CNMF_INPUT_DIR /
    "Fibro_tumor_balanced_seed0_counts.h5ad"
)

pid0 = get_patient_mean_usage(
    seed0_usage,
    adata0
)


usage_rows = []

for seed in [1, 2, 3, 4]:

    adataS = ad.read_h5ad(
        CNMF_INPUT_DIR /
        f"Fibro_tumor_balanced_seed{seed}_counts.h5ad"
    )

    pidS = get_patient_mean_usage(
        matched_objects[seed]["usage"],
        adataS
    )

    common_pids = (
        pid0.index
        .intersection(pidS.index)
    )

    assert len(common_pids) == 38

    for gep in seed0_spectra.index:

        rho = spearmanr(
            pid0.loc[
                common_pids,
                gep
            ],
            pidS.loc[
                common_pids,
                gep
            ]
        ).statistic

        usage_rows.append({
            "GEP": gep,
            "sampling_seed": seed,
            "patient_usage_spearman": rho
        })


usage_robust = pd.DataFrame(usage_rows)

usage_summary = (
    usage_robust
    .groupby("GEP")
    .agg(
        patient_usage_rho_median=(
            "patient_usage_spearman",
            "median"
        ),
        patient_usage_rho_min=(
            "patient_usage_spearman",
            "min"
        )
    )
)

display(usage_summary)

usage_robust.to_csv(
    ROBUST_RESULTS /
    "Fibro_K7_seed1to4_patient_usage_stability.tsv",
    sep="\t",
    index=False
)
```

