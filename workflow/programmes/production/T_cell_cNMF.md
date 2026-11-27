# T cell cNMF historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Draw 0–4 by patient and CD4/CD8 stratum

`07human_t0911.ipynb`, cell 8, execution 10, source lines 638–762.

```python
#   PID × T_lineage
#
# Cap:
#   150 cells per patient per lineage
#
# We deliberately DO NOT balance fine states.
# ============================================================

CAP_PER_PID_LINEAGE = 150

SEEDS = [
    0,
    1,
    2,
    3,
    4,
]


# ensure deterministic group traversal
tmeta = (
    tmeta
    .sort_values(
        [
            "PID",
            "T_lineage",
            "T_fine",
        ]
    )
)


def balanced_sample(
    meta,
    seed,
    cap=150
):

    rng = np.random.default_rng(
        seed
    )

    selected = []


    grouped = (
        meta.groupby(
            [
                "PID",
                "T_lineage",
            ],
            observed=True,
            sort=True
        )
    )


    for (
        pid,
        lineage
    ), group in grouped:

        idx = (
            group.index
            .to_numpy()
        )


        n_take = min(
            len(idx),
            cap
        )


        chosen = (
            rng.choice(
                idx,
                size=n_take,
                replace=False
            )
        )


        selected.extend(
            chosen.tolist()
        )


    return (
        meta.loc[
            selected
        ]
        .copy()
    )


# ============================================================
# 10. Generate seed0-4
# ============================================================

seed_summary_rows = []

fine_seed_rows = []

pid_seed_rows = []


for seed in SEEDS:

    sampled = balanced_sample(
        tmeta,
        seed=seed,
        cap=CAP_PER_PID_LINEAGE
    )


    # --------------------------------------------------------
    # Save selected barcodes
    # --------------------------------------------------------

    cell_file = (
        DIR_SEEDS /
        f"human_Tcell_balanced_seed{seed}_cells.txt"
    )

```

## Anchor fit configuration

`07human_t0911.ipynb`, cell 14, execution 17, source lines 1–92.

```python
# ============================================================
# T3-B1 | cNMF prepare for seed0 K-selection
# ============================================================

from pathlib import Path
import numpy as np

from cnmf import cNMF


T_ROOT = Path(
# Private locator removed.
)

DIR_SEED0 = (
    T_ROOT /
    "03_human_cNMF/seed0_Kselection"
)

COUNTS_H5AD = (
    DIR_SEED0 /
    "human_Tcell_seed0_counts_cNMFinput_v2.h5ad"
)


CNMF_OUTPUT = (
    DIR_SEED0 /
    "cnmf_run"
)

CNMF_NAME = (
    "human_Tcell_seed0_K5to18"
)


K_LIST = np.arange(
    5,
    19
)

N_ITER = 50
N_HVG = 3000
MASTER_SEED = 14


print(
    "Counts:",
    COUNTS_H5AD
)

print(
    "K:",
    K_LIST.tolist()
)

print(
    "Replicates/K:",
    N_ITER
)

print(
    "HVG:",
    N_HVG
)


cnmf_obj = cNMF(
    output_dir=str(CNMF_OUTPUT),
    name=CNMF_NAME
)


cnmf_obj.prepare(
    counts_fn=str(COUNTS_H5AD),
    components=K_LIST,
    n_iter=N_ITER,
    seed=MASTER_SEED,
    num_highvar_genes=N_HVG,
    beta_loss="frobenius",
    densify=False,
    max_NMF_iter=1000
)


print(
    "\nPrepare complete."
)

print(
    "Output:",
    CNMF_OUTPUT / CNMF_NAME
)
```

## Anchor factorisation combination

`07human_t0911.ipynb`, cell 15, execution 20, source lines 1–16.

```python
from cnmf import cNMF

# Private locator removed.
NAME = "human_Tcell_seed0_K5to18"

cnmf_obj = cNMF(
    output_dir=OUTPUT_DIR,
    name=NAME
)

cnmf_obj.combine(
    components=list(range(5, 19)),
    skip_missing_files=False
)

print("Combine complete.")
```

## Anchor K diagnostic

`07human_t0911.ipynb`, cell 16, execution 21, source lines 1–11.

```python
from cnmf import cNMF

# Private locator removed.
NAME = "human_Tcell_seed0_K5to18"

cnmf_obj = cNMF(
    output_dir=OUTPUT_DIR,
    name=NAME
)

cnmf_obj.k_selection_plot()
```

## Consensus for four tested candidate ranks

`07human_t0911.ipynb`, cell 17, execution 22, source lines 1–33.

```python
from cnmf import cNMF
from pathlib import Path

OUTPUT_DIR = (
# Private locator removed.
    "03_human_cNMF/seed0_Kselection/cnmf_run"
)

NAME = "human_Tcell_seed0_K5to18"

cnmf_obj = cNMF(
    output_dir=OUTPUT_DIR,
    name=NAME
)

for k in [11, 12, 13, 14]:

    print("=" * 80)
    print(f"Consensus K={k}")
    print("=" * 80)

    cnmf_obj.consensus(
        k=k,
        density_threshold=0.5,
        local_neighborhood_size=0.3,
        show_clustering=True,
        build_ref=True,
        close_clustergram_fig=True,
        refit_usage=True,
        normalize_tpm_spectra=False,
    )

print("Consensus complete.")
```

## Query draw configuration

`07human_t0911.ipynb`, cell 20, execution 27, source lines 54–85.

```python
)


# ============================================================
# 1. Parameters
# ============================================================

SEEDS = [1, 2, 3, 4]

K = 13

N_ITER = 100

N_HVG = 3000

MASTER_SEEDS = {
    1: 101,
    2: 102,
    3: 103,
    4: 104,
}


# ============================================================
# 2. Correct nuisance filters
# ============================================================

HEMOGLOBIN_GENES = {
    "HBA1",
    "HBA2",
    "HBB",
    "HBD",
```

## Query prepare per-seed NMF

`07human_t0911.ipynb`, cell 20, execution 27, source lines 466–509.

```python
        name=name
    )


    cnmf_obj.prepare(
        counts_fn=str(counts_file),
        components=[K],
        n_iter=N_ITER,
        densify=False,
        seed=MASTER_SEEDS[seed],
        beta_loss="frobenius",
        num_highvar_genes=N_HVG,
        alpha_usage=0.0,
        alpha_spectra=0.0,
        init="random",
        max_NMF_iter=1000,
    )


    summary_rows.append({

        "seed":
            seed,

        "n_cells":
            t.n_obs,

        "genes_before":
            n_before,

        "genes_after_min_cells":
            n_after_min_cells,

        "nuisance_removed":
            int(
                nuisance_mask.sum()
            ),

        "final_genes":
            t.n_vars,

        "integer_fraction":
            integer_fraction,

```

## Top50 Jaccard and safe spectrum correlation

`07human_t0911.ipynb`, cell 21, execution 28, source lines 391–433.

```python
def jaccard(
    a,
    b
):

    a = set(a)
    b = set(b)

    union = (
        a | b
    )

    if len(union) == 0:
        return np.nan

    return (
        len(
            a & b
        )
        /
        len(union)
    )


def safe_spearman(
    x,
    y
):

    rho = spearmanr(
        np.asarray(x),
        np.asarray(y)
    ).statistic

    if not np.isfinite(
        rho
    ):
        return np.nan

    return float(
        rho
    )

```

## Hungarian assignment and patient usage

`07human_t0911.ipynb`, cell 21, execution 28, source lines 826–996.

```python
    # 7D. Hungarian one-to-one matching
    # ========================================================

    row_ind, col_ind = (
        linear_sum_assignment(
            -corr
        )
    )


    # ========================================================
    # 7E. Query patient-level usage
    # ========================================================

    common_cells = (
        query_usage.index
        .intersection(
            query_meta.index
        )
    )


    query_patient = (
        query_usage.loc[
            common_cells
        ]
        .join(
            query_meta.loc[
                common_cells,
                ["PID"]
            ]
        )
        .groupby(
            "PID",
            observed=True
        )
        .mean(
            numeric_only=True
        )
    )


    # ========================================================
    # 7F. Matched-program metrics
    # ========================================================

    for i, j in zip(
        row_ind,
        col_ind
    ):

        rg = (
            ref_geps[
                i
            ]
        )

        qg = (
            query_geps[
                j
            ]
        )


        shared_patients = (
            ref_patient.index
            .intersection(
                query_patient.index
            )
        )


        patient_rho = safe_spearman(

            ref_patient.loc[
                shared_patients,
                rg
            ],

            query_patient.loc[
                shared_patients,
                qg
            ]

        )


        reciprocal = (

            ref_best_query[
                rg
            ]
            ==
            qg

            and

            query_best_ref[
                qg
            ]
            ==
            rg
        )


        info = (
            PROGRAM_INFO.get(
                rg,
                {
                    "class": "Unknown",
                    "provisional_name": "Unknown"
                }
            )
        )


        all_matches.append({

            "query_seed":
                seed,

            "seed0_GEP":
                rg,

            "seed0_class":
                info[
                    "class"
                ],

            "provisional_name":
                info[
                    "provisional_name"
                ],

            "matched_query_GEP":
                qg,

            "spectra_spearman":
                corr[
                    i,
                    j
                ],

            "top50_jaccard":
                jac[
                    i,
                    j
                ],

            "second_best_spearman":
                ref_second_best[
                    rg
                ],

            "match_margin":
                ref_margin[
                    rg
                ],

            "reciprocal_best":
                reciprocal,

            "patient_usage_spearman":
                patient_rho,

            "n_shared_patients":
                len(
                    shared_patients
                ),
        })

```

## Mean repeatability across four comparisons

`07human_t0911.ipynb`, cell 21, execution 28, source lines 1028–1098.

```python
# 9. Summarize each seed0 GEP across seed1-4
# ============================================================

summary = (
    matches
    .groupby(
        [
            "seed0_GEP",
            "seed0_class",
            "provisional_name",
        ],
        observed=True
    )
    .agg(

        mean_spectra_spearman=(
            "spectra_spearman",
            "mean"
        ),

        min_spectra_spearman=(
            "spectra_spearman",
            "min"
        ),

        mean_top50_jaccard=(
            "top50_jaccard",
            "mean"
        ),

        min_top50_jaccard=(
            "top50_jaccard",
            "min"
        ),

        mean_patient_usage_spearman=(
            "patient_usage_spearman",
            "mean"
        ),

        min_patient_usage_spearman=(
            "patient_usage_spearman",
            "min"
        ),

        mean_match_margin=(
            "match_margin",
            "mean"
        ),

        min_match_margin=(
            "match_margin",
            "min"
        ),

        reciprocal_best_n=(
            "reciprocal_best",
            "sum"
        ),
    )
    .reset_index()
)


summary[
    "reciprocal_best_fraction"
] = (
    summary[
        "reciprocal_best_n"
    ]
    /
```

