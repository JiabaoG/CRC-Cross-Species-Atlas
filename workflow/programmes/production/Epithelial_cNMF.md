# Epithelial cNMF historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Raw tumour selection, seed labels and cap

`09human_epi0917.ipynb`, cell 1, execution 2, source lines 44–118.

```python

EPITHELIAL_H5AD = (
    ROOT /
    "outcome/oc09/"
    "01_human_epithelial_reference/"
    "human_Epithelial_all_v1.h5ad"
)

OUT = (
    ROOT /
    "outcome/oc09/"
    "01_human_epithelial_reference/"
    "02_cNMF_discovery"
)

INPUT_DIR = OUT / "01_patientBalanced_inputs"
TABLE_DIR = OUT / "00_input_audit"

for d in [
    OUT,
    INPUT_DIR,
    TABLE_DIR,
]:
    d.mkdir(
        parents=True,
        exist_ok=True
    )


PATIENT_COL = "PID"
SAMPLE_COL = "PatientTypeID"
SPECIMEN_COL = "SPECIMEN_TYPE"

CAP_PER_PATIENT = 500

SEEDS = [
    0,
    1,
    2,
    3,
    4,
]

MIN_CELLS_PER_GENE_PER_SEED = 10


# ============================================================
# 1. REUSE HUMAN EPITHELIAL OBJECT
# ============================================================

print("=" * 110)
print("P2A | HUMAN EPITHELIAL PATIENT-BALANCED cNMF INPUTS")
print("=" * 110)


if "human_epi" in globals():

    print(
        "Reusing human_epi already in memory."
    )

else:

    assert EPITHELIAL_H5AD.exists()

    print(
        "Loading saved human epithelial object:"
    )

    print(
        EPITHELIAL_H5AD
    )

    human_epi = sc.read_h5ad(
        EPITHELIAL_H5AD
```

## Sample allocation across records within patients

`09human_epi0917.ipynb`, cell 1, execution 2, source lines 752–912.

```python
):

    rng = np.random.default_rng(
        seed
    )


    selected_cells = []

    allocation_rows = []


    # string versions only for grouping
    work = (
        obs[
            [
                PATIENT_COL,
                SAMPLE_COL,
            ]
        ]
        .copy()
    )


    work[
        "_PID"
    ] = (
        work[
            PATIENT_COL
        ]
        .astype(str)
    )


    work[
        "_SAMPLE"
    ] = (
        work[
            SAMPLE_COL
        ]
        .astype(str)
    )


    for pid, d_pid in (
        work.groupby(
            "_PID",
            observed=True,
            sort=True
        )
    ):

        n_available = (
            d_pid.shape[
                0
            ]
        )


        target_n = min(
            cap_per_patient,
            n_available
        )


        sample_sizes = (
            d_pid[
                "_SAMPLE"
            ]
            .value_counts()
            .to_dict()
        )


        allocation = (
            allocate_patient_quota(
                sample_sizes,
                target_n,
                rng
            )
        )


        for sample_id, n_take in (
            allocation.items()
        ):

            candidate_ids = (
                d_pid.index[
                    d_pid[
                        "_SAMPLE"
                    ]
                    .eq(
                        sample_id
                    )
                ]
                .to_numpy()
            )


            if (
                n_take
                ==
                len(
                    candidate_ids
                )
            ):

                chosen = (
                    candidate_ids
                )

            else:

                chosen = (
                    rng.choice(
                        candidate_ids,
                        size=n_take,
                        replace=False
                    )
                )


            selected_cells.extend(
                chosen.tolist()
            )


            allocation_rows.append({

                "seed":
                    seed,

                "PID":
                    pid,

                "PatientTypeID":
                    sample_id,

                "n_available":
                    len(
                        candidate_ids
                    ),

                "n_selected":
                    n_take,
            })


    selected_cells = pd.Index(
        selected_cells
    )


    allocation_df = pd.DataFrame(
        allocation_rows
    )


    return (
        selected_cells,
```

## K6–16 anchor preparation

`09human_epi0917.ipynb`, cell 3, execution 5, source lines 225–324.

```python
    K_VALUES.tolist()
)

print(
    "NMF repeats/K:",
    N_ITER
)


# ============================================================
# 4. INITIALIZE
# ============================================================

cnmf_obj = cNMF(
    output_dir=str(
        CNMF_OUT
    ),
    name=RUN_NAME
)


# ============================================================
# 5. PREPARE
#
# Full 22,492-gene raw counts are supplied.
# Factorization genes are EXACTLY the frozen 5,000 genes.
# ============================================================

cnmf_obj.prepare(

    counts_fn=str(
        COUNTS_H5AD
    ),

    components=K_VALUES,

    n_iter=N_ITER,

    seed=MASTER_SEED,

    genes_file=str(
        GENES_FILE
    ),

    beta_loss="frobenius",

    max_NMF_iter=2000
)


print("\n" + "=" * 110)
print("cNMF PREPARE COMPLETE")
print("=" * 110)


# ============================================================
# 6. VERIFY cNMF ACTUALLY USED EXACT 5000 GENES
# ============================================================

CNMF_GENE_FILE = (
    CNMF_OUT /
    RUN_NAME /
    f"{RUN_NAME}.overdispersed_genes.txt"
)


assert CNMF_GENE_FILE.exists()


with open(
    CNMF_GENE_FILE
) as f:

    cnmf_genes = [
        x.strip()
        for x in f
        if x.strip()
    ]


print(
    "cNMF overdispersed genes:",
    len(
        cnmf_genes
    )
)


assert cnmf_genes == hvg_genes


print(
    "Exact frozen HVG match: TRUE"
)


print("\nNext step:")
print(
    "factorize -> combine -> K-selection"
)
```

## Anchor factorisation output combination

`09human_epi0917.ipynb`, cell 6, execution 10, source lines 1–7.

```python
# ============================================================
# P2B-2C | COMBINE ALL NMF REPLICATES
# ============================================================

cnmf_obj.combine()

print("Combine complete.")
```

## Extension K17–20 preparation

`09human_epi0917.ipynb`, cell 9, execution 13, source lines 88–145.

```python
        f.write(gene + "\n")


# ------------------------------------------------------------
# 2. Initialize extension run
# ------------------------------------------------------------

cnmf_ext = cNMF(
    output_dir=str(CNMF_OUT),
    name=RUN_NAME_EXT
)


# ------------------------------------------------------------
# 3. Prepare
# ------------------------------------------------------------

cnmf_ext.prepare(

    counts_fn=str(COUNTS_H5AD),

    components=K_VALUES_EXT,

    n_iter=N_ITER,

    seed=MASTER_SEED,

    genes_file=str(GENES_FILE_EXT),

    beta_loss="frobenius",

    max_NMF_iter=2000
)


print("=" * 100)
print("K17-K20 PREPARE COMPLETE")
print("=" * 100)

print(
    "Run:",
    RUN_NAME_EXT
)

print(
    "K:",
    K_VALUES_EXT.tolist()
)

print(
    "Total NMF runs:",
    len(K_VALUES_EXT) * N_ITER
)

print(
    "Output:",
    CNMF_OUT / RUN_NAME_EXT
)
```

## Extended K diagnostics

`09human_epi0917.ipynb`, cell 12, execution 17, source lines 1–27.

```python
# ============================================================
# P2B-3B | COMBINE + K-SELECTION K17-K20
# ============================================================

cnmf_ext.combine()

print(
    "Combine K17-K20 complete."
)

cnmf_ext.k_selection_plot(
    close_fig=False
)

print(
    "K17-K20 selection complete."
)

print(
    "Plot:",
    cnmf_ext.paths["k_selection_plot"]
)

print(
    "Stats:",
    cnmf_ext.paths["k_selection_stats"]
)
```

## K15 and K16 consensus

`09human_epi0917.ipynb`, cell 18, execution 22, source lines 1–22.

```python
# ============================================================
# P2C-2 | FINAL K15 / K16 CONSENSUS
# ============================================================

FINAL_DT = 0.20

for k in [15, 16]:

    print("\n" + "=" * 100)
    print(f"FINAL CONSENSUS | K={k} | density threshold={FINAL_DT}")
    print("=" * 100)

    cnmf_obj.consensus(
        k=k,
        density_threshold=FINAL_DT,
        local_neighborhood_size=0.30,
        show_clustering=True,
        close_clustergram_fig=False,
        refit_usage=True
    )

    print(f"K={k} complete.")
```

## K16 robustness input preparation

`09human_epi0917.ipynb`, cell 24, execution 27, source lines 90–149.

```python

    counts_file = (
        INPUT_DIR /
        f"human_Epithelial_tumor_patientBalanced_cap500_seed{seed}_commonGenes_v1.h5ad"
    )

    assert counts_file.exists()


    run_name = (
        f"Epithelial_K16_seed{seed}"
    )


    print("\n" + "=" * 100)
    print(
        f"PREPARE {run_name}"
    )
    print("=" * 100)


    obj = cNMF(
        output_dir=str(
            ROBUST_ROOT
        ),
        name=run_name
    )


    obj.prepare(

        counts_fn=str(
            counts_file
        ),

        components=[
            16
        ],

        n_iter=100,

        seed=14,

        genes_file=str(
            GENE_FILE
        ),

        beta_loss="frobenius",

        max_NMF_iter=2000
    )


    print(
        run_name,
        "prepared."
    )


print("\nAll seed1-4 robustness runs prepared.")
```

## K16 robustness consensus

`09human_epi0917.ipynb`, cell 27, execution 30, source lines 1–20.

```python
# ============================================================
# FINAL CONSENSUS
# ============================================================

for seed in [1, 2, 3, 4]:

    print("\n" + "=" * 100)
    print(f"SEED {seed} | K16 FINAL CONSENSUS | dt={FINAL_DT}")
    print("=" * 100)

    objs[seed].consensus(
        k=16,
        density_threshold=FINAL_DT,
        local_neighborhood_size=0.30,
        show_clustering=True,
        close_clustergram_fig=True,
        refit_usage=True
    )

    print(f"Seed {seed} consensus complete.")
```

## Full-spectrum, usage and assignment

`09human_epi0917.ipynb`, cell 30, execution 33, source lines 50–296.

```python
all_match_rows = []


for seed in [1, 2, 3, 4]:

    Q = seed_results[seed]

    Q_GEPS = [
        f"GEP{i}"
        for i in range(1, 17)
    ]


    # --------------------------------------------------------
    # spectra Spearman
    # --------------------------------------------------------

    common_genes = (
        REF["spectra_scores"]
        .columns
        .intersection(
            Q["spectra_scores"].columns
        )
    )


    spectra_rho = pd.DataFrame(
        index=REF_GEPS,
        columns=Q_GEPS,
        dtype=float
    )


    for r in REF_GEPS:

        x = (
            REF["spectra_scores"]
            .loc[
                r,
                common_genes
            ]
            .astype(float)
            .to_numpy()
        )


        for q in Q_GEPS:

            y = (
                Q["spectra_scores"]
                .loc[
                    q,
                    common_genes
                ]
                .astype(float)
                .to_numpy()
            )


            spectra_rho.loc[
                r,
                q
            ] = spearmanr(
                x,
                y
            ).statistic


    # --------------------------------------------------------
    # Top50 Jaccard
    # --------------------------------------------------------

    q_top50 = make_top_sets(
        Q["top100"],
        n=50
    )


    jaccard = pd.DataFrame(
        index=REF_GEPS,
        columns=Q_GEPS,
        dtype=float
    )


    for r in REF_GEPS:

        A = ref_top50[r]

        for q in Q_GEPS:

            B = q_top50[q]

            jaccard.loc[
                r,
                q
            ] = (
                len(A & B)
                /
                len(A | B)
            )


    # --------------------------------------------------------
    # Patient usage Spearman
    # --------------------------------------------------------

    common_patients = (
        REF["patient_usage"]
        .index
        .intersection(
            Q["patient_usage"].index
        )
    )


    assert len(
        common_patients
    ) == 62


    usage_rho = pd.DataFrame(
        index=REF_GEPS,
        columns=Q_GEPS,
        dtype=float
    )


    for r in REF_GEPS:

        x = (
            REF["patient_usage"]
            .loc[
                common_patients,
                r
            ]
            .astype(float)
            .to_numpy()
        )


        for q in Q_GEPS:

            y = (
                Q["patient_usage"]
                .loc[
                    common_patients,
                    q
                ]
                .astype(float)
                .to_numpy()
            )


            usage_rho.loc[
                r,
                q
            ] = spearmanr(
                x,
                y
            ).statistic


    # --------------------------------------------------------
    # reciprocal best
    # --------------------------------------------------------

    best_q_for_ref = (
        spectra_rho
        .idxmax(axis=1)
    )

    best_ref_for_q = (
        spectra_rho
        .idxmax(axis=0)
    )


    reciprocal = {}

    for r in REF_GEPS:

        q = best_q_for_ref[r]

        reciprocal[r] = (
            best_ref_for_q[q]
            ==
            r
        )


    # --------------------------------------------------------
    # Hungarian 1:1 matching
    # --------------------------------------------------------

    row_ind, col_ind = linear_sum_assignment(
        -spectra_rho.to_numpy()
    )


    match_map = {
        REF_GEPS[i]:
            Q_GEPS[j]
        for i, j in zip(
            row_ind,
            col_ind
        )
    }


    for r in REF_GEPS:

        q = match_map[r]

        all_match_rows.append({

            "reference_GEP":
                r,

            "seed":
                seed,

            "matched_GEP":
                q,

            "reciprocal_best":
                reciprocal[r],

            "spectra_spearman":
                spectra_rho.loc[
                    r,
                    q
                ],

            "top50_jaccard":
                jaccard.loc[
                    r,
                    q
                ],

            "patient_usage_spearman":
                usage_rho.loc[
                    r,
                    q
                ],
        })

```

## Aggregate four seed comparisons

`09human_epi0917.ipynb`, cell 31, execution 36, source lines 1–129.

```python
# ============================================================
# P2D-6 | PROGRAM-LEVEL ROBUSTNESS SUMMARY
# ============================================================

summary_rows = []


for gep, d in (
    crossseed_matches
    .groupby(
        "reference_GEP",
        observed=True
    )
):

    summary_rows.append({

        "GEP":
            gep,

        "n_seed_matches":
            len(d),

        "reciprocal_best_n":
            int(
                d["reciprocal_best"]
                .sum()
            ),

        "median_spectra_spearman":
            d[
                "spectra_spearman"
            ].median(),

        "min_spectra_spearman":
            d[
                "spectra_spearman"
            ].min(),

        "median_top50_jaccard":
            d[
                "top50_jaccard"
            ].median(),

        "min_top50_jaccard":
            d[
                "top50_jaccard"
            ].min(),

        "median_patient_usage_spearman":
            d[
                "patient_usage_spearman"
            ].median(),

        "min_patient_usage_spearman":
            d[
                "patient_usage_spearman"
            ].min(),
    })


robustness_summary = (
    pd.DataFrame(
        summary_rows
    )
)


robustness_summary[
    "_num"
] = (
    robustness_summary[
        "GEP"
    ]
    .str.replace(
        "GEP",
        "",
        regex=False
    )
    .astype(int)
)


robustness_summary = (
    robustness_summary
    .sort_values(
        "_num"
    )
    .drop(
        columns="_num"
    )
)


print("\n" + "=" * 110)
print("K16 CROSS-SEED ROBUSTNESS SUMMARY")
print("=" * 110)

print(
    robustness_summary
    .round(3)
    .to_string(index=False)
)


robustness_summary.to_csv(
    ROBUST_ROOT /
    "Epithelial_K16_crossSeed_robustnessSummary_v1.tsv",
    sep="\t",
    index=False
)


print("\nGEP14 specifically:")

print(
    robustness_summary.loc[
        robustness_summary[
            "GEP"
        ]
        .eq(
            "GEP14"
        )
    ]
    .round(3)
    .to_string(
        index=False
    )
)
```

