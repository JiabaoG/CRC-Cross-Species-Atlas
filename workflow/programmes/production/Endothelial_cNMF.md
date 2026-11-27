# Endothelial cNMF historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Five patient-balanced draw constants

`08human_endo.ipynb`, cell 1, execution 2, source lines 81–109.

```python

QA_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# 2. Frozen parameters
# ============================================================

PATIENT_COL = "endo_patient_uid"

MIN_CELLS_PER_PATIENT = 10

PATIENT_CAP = 75

BALANCE_SEEDS = [
    0, 1, 2, 3, 4
]

MIN_CELLS_PER_GENE = 10

N_HVG = 3000

K_VALUES = list(
    range(
        3,
        13
```

## Within-patient sampling on eligible pool

`08human_endo.ipynb`, cell 1, execution 2, source lines 698–754.

```python

for seed in BALANCE_SEEDS:

    rng = np.random.default_rng(
        seed
    )

    chosen_global = []


    for patient in eligible_patients:

        idx = (
            patient_to_global_indices[
                patient
            ]
        )

        n_take = min(
            len(idx),
            PATIENT_CAP
        )


        if len(
            idx
        ) <= PATIENT_CAP:

            sampled = (
                idx.copy()
            )

        else:

            sampled = rng.choice(
                idx,
                size=n_take,
                replace=False
            )


        chosen_global.extend(
            sampled.tolist()
        )


    chosen_global = np.array(
        chosen_global,
        dtype=int
    )


    # Shuffle cell order independently
    rng.shuffle(
        chosen_global
    )

```

## K3–12 anchor screen

`08human_endo.ipynb`, cell 2, execution 3, source lines 80–183.

```python
        K_VALUES
    )
)

print(
    "N iterations / K:",
    N_ITER
)

print(
    "HVG:",
    N_HVG
)


# ============================================================
# 2. Initialize cNMF
# ============================================================

cnmf_seed0 = cNMF(
    output_dir=str(
        CNMF_OUTPUT
    ),
    name=CNMF_NAME
)


# ============================================================
# 3. Prepare
# ============================================================

print("\nPreparing cNMF ...")


cnmf_seed0.prepare(
    counts_fn=str(
        SEED0_COUNTS
    ),
    components=K_VALUES,
    n_iter=N_ITER,
    seed=CNMF_RANDOM_SEED,
    num_highvar_genes=N_HVG
)


print(
    "Preparation complete."
)


# ============================================================
# 4. Factorize
#
# Single worker here for maximal compatibility.
#
# This is the computationally expensive step.
# ============================================================

print("\nStarting factorization ...")


cnmf_seed0.factorize(
    worker_i=0,
    total_workers=1
)


print(
    "Factorization complete."
)


# ============================================================
# 5. Combine replicates
# ============================================================

print("\nCombining NMF replicates ...")


cnmf_seed0.combine()


print(
    "Combine complete."
)


# ============================================================
# 6. K-selection plot
# ============================================================

print("\nGenerating K-selection plot ...")


cnmf_seed0.k_selection_plot(
    close_fig=False
)


fig = plt.gcf()


KFIG_BASE = (
    CNMF_OUTPUT /
```

## K5/K6/K7 anchor consensus

`08human_endo.ipynb`, cell 3, execution 5, source lines 169–216.

```python
        kwargs[
            "local_neighborhood_size"
        ] = LOCAL_NEIGHBORHOOD_SIZE


    if (
        "show_clustering"
        in
        sig.parameters
    ):

        kwargs[
            "show_clustering"
        ] = False


    if (
        "close_clustergram_fig"
        in
        sig.parameters
    ):

        kwargs[
            "close_clustergram_fig"
        ] = True


    cnmf_seed0.consensus(
        **kwargs
    )


print(
    "\nConsensus generation complete."
)


# ============================================================
# 4. LOCATE cNMF OUTPUT FILES ROBUSTLY
# ============================================================

def format_template_path(
    template,
    k,
    dt
):

    dt_string = (
```

## K6/K7 fits and consensus on query draws

`08human_endo.ipynb`, cell 4, execution 6, source lines 197–335.

```python

        print(
            "K6/K7 consensus outputs already exist — "
            "SKIPPING factorization."
        )

        run_manifest.append({
            "balance_seed":
                balance_seed,

            "status":
                "existing_complete",

            "counts_file":
                str(
                    counts_file
                ),

            "cnmf_name":
                name,
        })

        continue


    # --------------------------------------------------------
    # initialize
    # --------------------------------------------------------

    cnmf_obj = cNMF(
        output_dir=str(
            output_dir
        ),
        name=name
    )


    cnmf_cross_seed[
        balance_seed
    ] = cnmf_obj


    # --------------------------------------------------------
    # prepare
    # --------------------------------------------------------

    print(
        "\nPreparing cNMF ..."
    )

    cnmf_obj.prepare(
        counts_fn=str(
            counts_file
        ),
        components=np.array(
            K_FIXED
        ),
        n_iter=N_ITER,
        seed=1000 + balance_seed,
        num_highvar_genes=N_HVG
    )


    print(
        "Preparation complete."
    )


    # --------------------------------------------------------
    # factorize
    # --------------------------------------------------------

    print(
        "\nFactorizing K6/K7 ..."
    )

    cnmf_obj.factorize(
        worker_i=0,
        total_workers=1
    )


    print(
        "Factorization complete."
    )


    # --------------------------------------------------------
    # combine
    # --------------------------------------------------------

    print(
        "\nCombining replicates ..."
    )

    cnmf_obj.combine()


    print(
        "Combine complete."
    )


    # --------------------------------------------------------
    # consensus
    # --------------------------------------------------------

    for k in K_FIXED:

        print(
            f"\nConsensus K={k} ..."
        )

        cnmf_obj.consensus(
            k=k,
            density_threshold=DENSITY_THRESHOLD,
            local_neighborhood_size=LOCAL_NEIGHBORHOOD_SIZE,
            show_clustering=False,
            close_clustergram_fig=True
        )


        print(
            f"K={k} consensus complete."
        )


    # --------------------------------------------------------
    # verify
    # --------------------------------------------------------

    expected_after = []

    for k in K_FIXED:

        usage_file, spectra_file = (
            expected_consensus_files(
                output_dir,
                name,
```

## Patient median normalized usage

`08human_endo.ipynb`, cell 5, execution 7, source lines 464–498.

```python

        tmp = (
            u.copy()
        )


        tmp[
            PATIENT_COL
        ] = (
            meta.loc[
                u.index,
                PATIENT_COL
            ]
            .astype(str)
            .values
        )


        p = (
            tmp
            .groupby(
                PATIENT_COL,
                observed=True
            )
            [
                u.columns
            ]
            .median()
        )


        patient_usage[
            k
        ][
            seed
```

## Reciprocal best, gene overlap, usage

`08human_endo.ipynb`, cell 5, execution 7, source lines 622–850.

```python
# 10. MATCH EACH SEED TO SEED0
#
# Exact logic:
#   reference program -> best spectrum-correlated program
#   and check whether the match is reciprocal.
# ============================================================

match_rows = []

similarity_matrices = {}


for k in K_VALUES:

    similarity_matrices[
        k
    ] = {}


    ref_s = (
        spectra[
            k
        ][
            0
        ]
    )


    ref_p = (
        patient_usage[
            k
        ][
            0
        ]
    )


    for seed in [
        1,
        2,
        3,
        4,
    ]:

        qry_s = (
            spectra[
                k
            ][
                seed
            ]
        )


        qry_p = (
            patient_usage[
                k
            ][
                seed
            ]
        )


        rho_mat = (
            spectra_similarity_matrix(
                ref_s,
                qry_s
            )
        )


        similarity_matrices[
            k
        ][
            seed
        ] = rho_mat


        # query -> best reference
        reverse_best = (
            rho_mat.idxmax(
                axis=0
            )
        )


        for ref_gep in ref_s.index:

            # ------------------------------------------------
            # best program in query seed
            # ------------------------------------------------

            matched_gep = (
                rho_mat.loc[
                    ref_gep
                ]
                .idxmax()
            )


            spectra_rho = float(
                rho_mat.loc[
                    ref_gep,
                    matched_gep
                ]
            )


            reciprocal = (
                reverse_best[
                    matched_gep
                ]
                ==
                ref_gep
            )


            # ------------------------------------------------
            # Top50 Jaccard
            # ------------------------------------------------

            A = (
                top50[
                    k
                ][
                    0
                ][
                    ref_gep
                ]
            )


            B = (
                top50[
                    k
                ][
                    seed
                ][
                    matched_gep
                ]
            )


            jac = (
                len(
                    A & B
                )
                /
                len(
                    A | B
                )
            )


            # ------------------------------------------------
            # patient-level usage Spearman
            # ------------------------------------------------

            common_patients = (
                ref_p.index
                .intersection(
                    qry_p.index
                )
            )


            x = (
                ref_p.loc[
                    common_patients,
                    ref_gep
                ]
                .to_numpy(
                    dtype=float
                )
            )


            y = (
                qry_p.loc[
                    common_patients,
                    matched_gep
                ]
                .to_numpy(
                    dtype=float
                )
            )


            patient_rho = (
                spearmanr(
                    x,
                    y
                ).statistic
            )


            match_rows.append({

                "K":
                    k,

                "reference_seed":
                    0,

                "query_seed":
                    seed,

                "reference_GEP":
                    ref_gep,

                "matched_GEP":
                    matched_gep,

                "spectra_spearman":
                    spectra_rho,

                "Top50_Jaccard":
                    jac,

                "patient_usage_spearman":
                    patient_rho,

                "reciprocal_best_match":
                    bool(
                        reciprocal
                    ),

                "n_common_patients":
                    len(
                        common_patients
```

## Mean and median repeatability summary

`08human_endo.ipynb`, cell 5, execution 7, source lines 873–955.

```python
    matches
    .groupby(
        [
            "K",
            "reference_GEP",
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

        median_spectra_spearman=(
            "spectra_spearman",
            "median"
        ),

        mean_Top50_Jaccard=(
            "Top50_Jaccard",
            "mean"
        ),

        min_Top50_Jaccard=(
            "Top50_Jaccard",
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

        reciprocal_matches=(
            "reciprocal_best_match",
            "sum"
        ),
    )
    .reset_index()
)


summary[
    "reciprocal_matches"
] = (
    summary[
        "reciprocal_matches"
    ]
    .astype(int)
)


summary.to_csv(
    OUT /
    "Endothelial_K6K7_crossSeed_programRobustness_summary_v1.tsv",
    sep="\t",
    index=False
)


print("\n" + "=" * 110)
print("CROSS-SEED PROGRAM ROBUSTNESS")
print("=" * 110)


for k in K_VALUES:

    print(
        f"\n--- K={k} ---"
    )

    print(
```

