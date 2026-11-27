# TAM cNMF historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Eligible pool and anchor draw

`04human_tam0825.ipynb`, cell 123, execution 129, source lines 1–32.

```python
import numpy as np
import pandas as pd

CAP_PRIMARY = 300
SEED_PRIMARY = 0

rng = np.random.default_rng(SEED_PRIMARY)

keep_cells = []

for pid, idx in human_tam_primary.obs.groupby(
    "PID",
    observed=True
).groups.items():

    idx = np.asarray(list(idx), dtype=object)

    if len(idx) > CAP_PRIMARY:
        selected = rng.choice(
            idx,
            size=CAP_PRIMARY,
            replace=False
        )
    else:
        selected = idx

    keep_cells.extend(selected.tolist())

print("Selected cells:", len(keep_cells))
print("Unique cells:", len(set(keep_cells)))

assert len(keep_cells) == len(set(keep_cells))
```

## Sparse expressed gene axis

`04human_nmf0826.ipynb`, cell 4, execution 3, source lines 1–20.

```python
if sp.issparse(tam_bal.X):
    gene_ncells = np.asarray(
        (tam_bal.X > 0).sum(axis=0)
    ).ravel()
else:
    gene_ncells = (
        np.asarray(tam_bal.X) > 0
    ).sum(axis=0)

gene_detection = pd.Series(
    gene_ncells,
    index=tam_bal.var_names,
    name="n_cells_detected"
)

print(gene_detection.describe())
print("Genes detected in >=1 cell:",
      (gene_detection >= 1).sum())
print("Genes detected in >=10 cells:",
      (gene_detection >= 10).sum())
```

## Retain expressed genes

`04human_nmf0826.ipynb`, cell 5, execution 4, source lines 1–7.

```python
expressed_genes = gene_detection.index[
    gene_detection >= 1
]

tam_counts_source = tam_bal[:, expressed_genes].copy()

print(tam_counts_source.shape)
```

## Coarse settings

`04human_nmf0826.ipynb`, cell 32, execution 23, source lines 1–19.

```python
K_COARSE = np.arange(4, 21)

N_ITER_COARSE = 20
CNMF_SEED = 0

CNMF_RUN_NAME = (
    "human_TAM_primary_"
    "cap300_seed0_HVG3000_K4to20_coarse"
)

cnmf_obj = cNMF(
    output_dir=str(RUNOUT),
    name=CNMF_RUN_NAME
)

print("K =", K_COARSE)
print("n_iter =", N_ITER_COARSE)
print("Run name =", CNMF_RUN_NAME)
print("Run dir =", RUNOUT / CNMF_RUN_NAME)
```

## Coarse cNMF prepare

`04human_nmf0826.ipynb`, cell 33, execution 24, source lines 1–13.

```python
cnmf_obj.prepare(
    counts_fn=str(COUNTS_OUT),
    components=K_COARSE,
    n_iter=N_ITER_COARSE,
    seed=CNMF_SEED,

    # 使用我们预先固定的3000 HVG
    genes_file=str(HVG_FILE),
    num_highvar_genes=None,

    beta_loss="frobenius",
    max_NMF_iter=1000,
)
```

## Coarse combine

`04human_nmf0826.ipynb`, cell 42, execution 33, source lines 1–1.

```python
cnmf_obj.combine()
```

## Coarse K diagnostic

`04human_nmf0826.ipynb`, cell 44, execution 34, source lines 1–1.

```python
cnmf_obj.k_selection_plot()
```

## Observed K-selection table

`04human_nmf0826.ipynb`, cell 48, execution 40, source lines 1–7.

```python
from cnmf import load_df_from_npz

k_stats_coarse = load_df_from_npz(
    cnmf_obj.paths["k_selection_stats"]
)

display(k_stats_coarse)
```

## Fine K screen prepare

`04human_nmf0826.ipynb`, cell 54, execution 43, source lines 1–18.

```python
cnmf_fine.prepare(
    counts_fn=str(COUNTS_OUT),

    components=K_FINE,

    n_iter=N_ITER_FINE,

    seed=CNMF_FINE_SEED,

    genes_file=str(HVG_FILE),
    num_highvar_genes=None,

    beta_loss="frobenius",

    max_NMF_iter=1000,
)

print("Fine prepare completed.")
```

## Fine factorisation

`04human_nmf0826.ipynb`, cell 58, execution 47, source lines 1–5.

```python
cnmf_fine.factorize(
    worker_i=0,
    total_workers=1,
    skip_completed_runs=False
)
```

## Fine consensus on candidate ranks

`04human_nmf0826.ipynb`, cell 68, execution 56, source lines 1–20.

```python
from pathlib import Path
import shutil
import pandas as pd
import numpy as np
from cnmf import load_df_from_npz

K_MAIN = [9, 16]

for k in K_MAIN:
    print(f"\n===== diagnostic consensus: K={k}, dt=2.0 =====")

    cnmf_fine.consensus(
        k=k,
        density_threshold=2.0,
        local_neighborhood_size=0.30,
        show_clustering=True,
        build_ref=False,
        close_clustergram_fig=True,
        refit_usage=True,
    )
```

## Per-patient cap for robustness draws

`04human_nmf0826.ipynb`, cell 122, execution 99, source lines 1–54.

```python
CAP = 300

def make_patient_balanced(
    adata,
    sampling_seed,
    cap=300
):
    rng = np.random.default_rng(
        sampling_seed
    )

    pid_series = (
        adata.obs["PID"]
        .astype(str)
    )

    keep_cells = []

    # 固定PID遍历顺序，确保可复现
    for pid in sorted(
        pid_series.unique()
    ):

        cells = (
            adata.obs_names[
                pid_series.eq(pid)
            ]
            .to_numpy()
        )

        if len(cells) > cap:
            selected = rng.choice(
                cells,
                size=cap,
                replace=False
            )
        else:
            selected = cells

        keep_cells.extend(
            selected.tolist()
        )

    out = adata[
        keep_cells
    ].copy()

    out.obs["cnmf_patient_cap"] = cap
    out.obs["cnmf_sampling_seed_robustness"] = sampling_seed
    out.obs["cnmf_sampling_scheme_robustness"] = (
        "PID_cap_random"
    )

    return out
```

## Four additional draw IDs

`04human_nmf0826.ipynb`, cell 126, execution 102, source lines 1–55.

```python
ROBUST_SEEDS = [1, 2, 3, 4]

seed_input_paths = {}

for seed in ROBUST_SEEDS:

    print(
        f"\n========== Sampling seed {seed} =========="
    )

    bal = make_patient_balanced(
        tam_primary,
        sampling_seed=seed,
        cap=CAP
    )

    print(
        "Cells:",
        bal.n_obs
    )
    print(
        "PIDs:",
        bal.obs["PID"].nunique()
    )
    print(
        "Max/PID:",
        bal.obs["PID"]
        .value_counts()
        .max()
    )

    assert bal.n_obs == 10754
    assert bal.obs["PID"].nunique() == 62
    assert (
        bal.obs["PID"]
        .value_counts()
        .max()
        <= 300
    )

    # 保存抽样cell list
    cell_table = pd.DataFrame({
        "cell_id": bal.obs_names,
        "PID": bal.obs["PID"].values,
        "MMRStatus": bal.obs["MMRStatus"].values,
    })

    cell_table.to_csv(
        ROBUST_TABLES /
        f"seed{seed}_cap300_selected_cells.tsv",
        sep="\t",
        index=False
    )

    # minimal raw count object
```

## Fit and consensus per robustness draw

`04human_nmf0826.ipynb`, cell 129, execution 105, source lines 1–85.

```python
seed_results = {}

for seed in ROBUST_SEEDS:

    print(
        "\n" + "=" * 70
    )
    print(
        f"cNMF ROBUSTNESS: sampling seed {seed}"
    )
    print(
        "=" * 70
    )

    run_name = (
        f"human_TAM_K16_robust_"
        f"samplingSeed{seed}_"
        "cap300_HVG3000_rep50"
    )

    obj = cNMF(
        output_dir=str(
            ROBUST_RUNS
        ),
        name=run_name
    )

    obj.prepare(
        counts_fn=str(
            seed_input_paths[seed]
        ),
        components=np.array([16]),
        n_iter=N_ITER_ROBUST,
        seed=NMF_SEED_FIXED,
        genes_file=str(
            HVG_FILE
        ),
        num_highvar_genes=None,
        beta_loss="frobenius",
        max_NMF_iter=1000,
    )

    print(
        f"Seed {seed}: prepare finished"
    )

    obj.factorize(
        worker_i=0,
        total_workers=1,
        skip_completed_runs=True
    )

    obj.update_nmf_iter_params()

    obj.combine()

    obj.consensus(
        k=16,
        density_threshold=DENSITY_THRESHOLD,
        local_neighborhood_size=LOCAL_NEIGHBORHOOD,
        show_clustering=True,
        build_ref=False,
        close_clustergram_fig=True,
        refit_usage=True,
    )

    usage, scores, tpm, top_genes = (
        obj.load_results(
            K=16,
            density_threshold=DENSITY_THRESHOLD
        )
    )

    print(
        f"Seed {seed}:"
    )
    print(
        "usage:", usage.shape
    )
    print(
        "scores:", scores.shape
    )
    print(
        "TPM:", tpm.shape
    )
```

## Full-spectrum Spearman and top-gene helpers

`04human_nmf0826.ipynb`, cell 136, execution 112, source lines 1–83.

```python
def top_gene_sets(
    score_pg,
    n=50
):
    return {
        gep: set(
            score_pg.loc[gep]
            .sort_values(
                ascending=False
            )
            .head(n)
            .index
        )
        for gep in score_pg.index
    }


def compare_program_sets(
    reference_scores,
    query_scores,
    top_n=50
):
    common_genes = (
        reference_scores.columns
        .intersection(
            query_scores.columns
        )
    )

    ref_top = top_gene_sets(
        reference_scores,
        top_n
    )

    qry_top = top_gene_sets(
        query_scores,
        top_n
    )

    jaccard = pd.DataFrame(
        index=reference_scores.index,
        columns=query_scores.index,
        dtype=float
    )

    spearman = pd.DataFrame(
        index=reference_scores.index,
        columns=query_scores.index,
        dtype=float
    )

    for ref_gep in reference_scores.index:

        for qry_gep in query_scores.index:

            A = ref_top[ref_gep]
            B = qry_top[qry_gep]

            jaccard.loc[
                ref_gep,
                qry_gep
            ] = (
                len(A & B) /
                len(A | B)
            )

            rho, _ = spearmanr(
                reference_scores.loc[
                    ref_gep,
                    common_genes
                ],
                query_scores.loc[
                    qry_gep,
                    common_genes
                ]
            )

            spearman.loc[
                ref_gep,
                qry_gep
            ] = rho

    return jaccard, spearman
```

## One-to-one spectrum assignment

`04human_nmf0826.ipynb`, cell 138, execution 113, source lines 1–68.

```python
def one_to_one_match(
    spearman_matrix,
    jaccard_matrix
):
    score = (
        spearman_matrix
        .fillna(-1)
        .values
    )

    row_ind, col_ind = (
        linear_sum_assignment(
            -score
        )
    )

    rows = []

    for i, j in zip(
        row_ind,
        col_ind
    ):

        ref_gep = (
            spearman_matrix
            .index[i]
        )

        qry_gep = (
            spearman_matrix
            .columns[j]
        )

        # 独立Jaccard最佳匹配，用于检查两种metric是否一致
        best_jaccard_gep = (
            jaccard_matrix
            .loc[ref_gep]
            .idxmax()
        )

        rows.append({
            "reference_GEP":
                ref_gep,

            "matched_GEP":
                qry_gep,

            "spectra_spearman":
                spearman_matrix.loc[
                    ref_gep,
                    qry_gep
                ],

            "top50_jaccard":
                jaccard_matrix.loc[
                    ref_gep,
                    qry_gep
                ],

            "best_by_jaccard":
                best_jaccard_gep,

            "spearman_and_jaccard_agree":
                qry_gep
                == best_jaccard_gep,
        })

    return pd.DataFrame(rows)
```

## Patient-level rank correlation

`04human_nmf0826.ipynb`, cell 143, execution 117, source lines 1–72.

```python
pid_usage_rows = []

for seed in ROBUST_SEEDS:

    usage_seed = (
        seed_results[seed][
            "usage"
        ]
    )

    meta_seed = sc.read_h5ad(
        seed_input_paths[seed]
    ).obs.loc[
        usage_seed.index
    ]

    pid_mean_seed = (
        usage_seed
        .assign(
            PID=meta_seed["PID"]
            .astype(str)
            .values
        )
        .groupby("PID")
        .mean()
    )

    match_seed = all_matches[
        all_matches["sampling_seed"]
        .eq(seed)
    ]

    for _, row in (
        match_seed.iterrows()
    ):

        ref_gep = (
            row["reference_GEP"]
        )

        qry_gep = (
            row["matched_GEP"]
        )

        common_pid = (
            pid_mean0.index
            .intersection(
                pid_mean_seed.index
            )
        )

        rho_pid, p_pid = (
            spearmanr(
                pid_mean0.loc[
                    common_pid,
                    ref_gep
                ],
                pid_mean_seed.loc[
                    common_pid,
                    qry_gep
                ]
            )
        )

        pid_usage_rows.append({
            "sampling_seed": seed,
            "reference_GEP": ref_gep,
            "matched_GEP": qry_gep,
            "PID_usage_spearman": rho_pid,
            "PID_usage_pvalue": p_pid,
            "n_PID": len(common_pid),
        })
```

## Repeatability summary

`04human_nmf0826.ipynb`, cell 147, execution 120, source lines 1–53.

```python
robust_summary = (
    all_matches
    .groupby(
        "reference_GEP"
    )
    .agg(
        median_spectra_rho=(
            "spectra_spearman",
            "median"
        ),

        min_spectra_rho=(
            "spectra_spearman",
            "min"
        ),

        median_top50_jaccard=(
            "top50_jaccard",
            "median"
        ),

        min_top50_jaccard=(
            "top50_jaccard",
            "min"
        ),

        median_PID_usage_rho=(
            "PID_usage_spearman",
            "median"
        ),

        min_PID_usage_rho=(
            "PID_usage_spearman",
            "min"
        ),

        n_strong_seeds=(
            "strong_reproduction",
            "sum"
        ),

        n_moderate_seeds=(
            "moderate_reproduction",
            "sum"
        ),

        n_metric_agreement=(
            "spearman_and_jaccard_agree",
            "sum"
        ),
    )
    .reset_index()
)
```

