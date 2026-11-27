# B cell cNMF historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Five patient-balanced draws

`10human_b0922.ipynb`, cell 5, execution 7, source lines 95–235.

```python
    "Patients:",
    tumor_b[
        PID_COL
    ].nunique()
)


print("\nState fractions:")

print(
    full_state_fraction
    .round(4)
    .to_string()
)


print("\nMMR fractions:")

print(
    full_mmr_fraction
    .round(4)
    .to_string()
)


# ============================================================
# 3. FUNCTION | PID-CAPPED SUBSAMPLING
# ============================================================

def pid_cap_sample(
    obs,
    cap,
    seed,
):

    rng = np.random.default_rng(
        seed
    )

    selected_indices = []


    for pid, sub in obs.groupby(
        PID_COL,
        observed=True,
        sort=True,
    ):

        idx = (
            sub.index
            .to_numpy()
        )


        n_take = min(
            len(idx),
            cap
        )


        if len(idx) <= cap:

            chosen = idx

        else:

            chosen = rng.choice(
                idx,
                size=n_take,
                replace=False,
            )


        selected_indices.extend(
            chosen.tolist()
        )


    selected = (
        obs.loc[
            selected_indices
        ]
        .copy()
    )


    return selected


# ============================================================
# 4. RUN CAP × SEED AUDIT
# ============================================================

summary_rows = []

state_rows = []

mmr_rows = []


for cap in CAPS:

    for seed_i in range(
        N_SEEDS
    ):

        seed = (
            MASTER_SEED
            +
            seed_i
        )


        selected = pid_cap_sample(
            obs=tumor_b,
            cap=cap,
            seed=seed,
        )


        # ----------------------------------------------------
        # contribution statistics
        # ----------------------------------------------------

        pid_counts = (
            selected[
                PID_COL
            ]
            .value_counts()
        )


        summary_rows.append(
            {
                "cap":
                    cap,

                "seed":
                    seed_i,

                "random_seed":
```

## HVG-aligned five draw inputs

`10human_b0922.ipynb`, cell 20, execution 23, source lines 1–59.

```python
# ============================================================
# P2C-1 | CREATE EXACT 5000-GENE cNMF FILE
# ============================================================

HVG_FREEZE_FILE = (
    HVG_DIR /
    "Human_Bcell_HVG5000_geneList_FREEZE_v1.tsv"
)

hvg_table = pd.read_csv(
    HVG_FREEZE_FILE,
    sep="\t"
)


frozen_hvg = (
    hvg_table[
        "gene"
    ]
    .astype(str)
    .to_numpy()
)


assert len(frozen_hvg) == 5000
assert len(np.unique(frozen_hvg)) == 5000


CNMF_GENES_FILE = (
    HVG_DIR /
    "Human_Bcell_HVG5000_cNMF_genes_FREEZE_v1.txt"
)


with open(
    CNMF_GENES_FILE,
    "w"
) as f:

    for gene in frozen_hvg:

        f.write(
            gene + "\n"
        )


print("=" * 120)
print("cNMF FROZEN GENE FILE")
print("=" * 120)

print(
    "Genes:",
    len(frozen_hvg)
)

print(
    "File:",
    CNMF_GENES_FILE
)
```

## All five K-screen fits

`10human_b0922.ipynb`, cell 22, execution 26, source lines 119–236.

```python
input_files = []


for seed_i in range(5):

    counts_file = (
        CNMF_INPUT_DIR /
        (
            "human_Bcell_tumor_"
            "cap300_HVG5000_"
            f"seed{seed_i}_v1.h5ad"
        )
    )

    print(
        f"seed{seed_i}:",
        counts_file.exists(),
        counts_file
    )


    if not counts_file.exists():

        raise FileNotFoundError(
            counts_file
        )


    input_files.append(
        counts_file
    )


# ============================================================
# 3. PREPARE FIVE cNMF PROJECTS
# ============================================================

project_rows = []


for seed_i, counts_file in enumerate(
    input_files
):

    project_name = (
        f"Bcell_seed{seed_i}_"
        "K4to12_n30"
    )


    print("\n" + "=" * 120)
    print(
        f"PREPARE {project_name}"
    )
    print("=" * 120)


    cnmf_obj = cNMF(
        output_dir=str(
            KSCREEN_DIR
        ),

        name=project_name,
    )


    cnmf_obj.prepare(
        counts_fn=str(
            counts_file
        ),

        components=K_VALUES,

        n_iter=N_ITER_SCREEN,

        seed=NMF_RANDOM_SEED,

        genes_file=str(
            CNMF_GENES_FILE
        ),

        num_highvar_genes=None,

        beta_loss="frobenius",

        densify=False,

        max_NMF_iter=1000,
    )


    project_rows.append({

        "discovery_seed":
            seed_i,

        "project_name":
            project_name,

        "counts_file":
            str(
                counts_file
            ),

        "genes_file":
            str(
                CNMF_GENES_FILE
            ),

        "K_values":
            ",".join(
                map(
                    str,
                    K_VALUES
                )
            ),

        "K_min":
```

## Diagnostic plots

`10human_b0922.ipynb`, cell 26, execution 35, source lines 70–96.

```python


    if (
        "close_fig"
        in ksig.parameters
    ):

        kwargs[
            "close_fig"
        ] = True


    print(
        "Using kwargs:",
        kwargs
    )


    obj.k_selection_plot(
        **kwargs
    )


    print(
        "PASS:",
        project_name
    )
```

## All K by draw initial consensus

`10human_b0922.ipynb`, cell 27, execution 36, source lines 82–164.

```python


        if (
            "show_clustering"
            in csig.parameters
        ):

            kwargs[
                "show_clustering"
            ] = False


        if (
            "close_clustergram_fig"
            in csig.parameters
        ):

            kwargs[
                "close_clustergram_fig"
            ] = True


        t0 = time.time()


        try:

            result = obj.consensus(
                **kwargs
            )


            status = "PASS"
            error = ""


        except Exception as e:

            status = "FAIL"
            error = repr(e)


        elapsed = (
            time.time()
            -
            t0
        ) / 60


        print(
            "Status:",
            status,
            "|",
            f"{elapsed:.2f} min"
        )


        if error:

            print(
                error
            )


        consensus_rows.append({

            "discovery_seed":
                seed_i,

            "project_name":
                project_name,

            "K":
                k,

            "density_threshold":
                DENSITY_THRESHOLD,

            "local_neighborhood_size":
                LOCAL_NEIGHBORHOOD_SIZE,

            "status":
                status,
```

## K6/K7 fine preparation

`10human_b0922.ipynb`, cell 40, execution 50, source lines 60–135.

```python
for seed_i in range(5):

    counts_file = (
        CNMF_INPUT_DIR /
        (
            "human_Bcell_tumor_"
            "cap300_HVG5000_"
            f"seed{seed_i}_v1.h5ad"
        )
    )


    project_name = (
        f"Bcell_seed{seed_i}_"
        "K6K7_n100"
    )


    print("\n" + "=" * 120)
    print(
        "PREPARE",
        project_name
    )
    print("=" * 120)


    obj = cNMF(
        output_dir=str(
            FINAL_DIR
        ),
        name=project_name,
    )


    obj.prepare(
        counts_fn=str(
            counts_file
        ),

        components=FINAL_K,

        n_iter=N_ITER_FINAL,

        seed=NMF_SEED,

        genes_file=str(
            CNMF_GENES_FILE
        ),

        num_highvar_genes=None,

        beta_loss="frobenius",

        densify=False,

        max_NMF_iter=1000,
    )


    rows.append({
        "seed":
            seed_i,

        "project":
            project_name,

        "K":
            "6,7",

        "n_iter":
            N_ITER_FINAL,

        "counts":
            str(
                counts_file
            ),
```

## K6/K7 fine consensus

`10human_b0922.ipynb`, cell 42, execution 53, source lines 190–270.

```python
            "k": k,
        }


        if "density_threshold" in csig.parameters:

            kwargs[
                "density_threshold"
            ] = DENSITY_THRESHOLD


        if "local_neighborhood_size" in csig.parameters:

            kwargs[
                "local_neighborhood_size"
            ] = LOCAL_NEIGHBORHOOD_SIZE


        if "show_clustering" in csig.parameters:

            kwargs[
                "show_clustering"
            ] = False


        if "close_clustergram_fig" in csig.parameters:

            kwargs[
                "close_clustergram_fig"
            ] = True


        try:

            obj.consensus(
                **kwargs
            )

            status = "PASS"
            error = ""

        except Exception as e:

            status = "FAIL"
            error = repr(e)


        print(
            "Status:",
            status
        )


        consensus_rows.append({

            "seed":
                seed_i,

            "K":
                k,

            "status":
                status,

            "error":
                error,
        })


consensus_summary = pd.DataFrame(
    consensus_rows
)


consensus_summary.to_csv(
    FINAL_DIR /
    "Human_Bcell_K6K7_n100_consensusSummary_dt020_v1.tsv",
    sep="\t",
    index=False
)

```

## Fine Pearson/Spearman/Jaccard and assignments

`10human_b0922.ipynb`, cell 43, execution 54, source lines 272–444.

```python

def top50_jaccard(
    A_df,
    B_df,
):

    A_sets = [
        set(
            row.nlargest(50).index
        )
        for _, row in (
            A_df.iterrows()
        )
    ]


    B_sets = [
        set(
            row.nlargest(50).index
        )
        for _, row in (
            B_df.iterrows()
        )
    ]


    J = np.zeros(
        (
            len(A_sets),
            len(B_sets)
        )
    )


    for i, a in enumerate(
        A_sets
    ):

        for j, b in enumerate(
            B_sets
        ):

            J[
                i,
                j
            ] = (
                len(
                    a & b
                )
                /
                len(
                    a | b
                )
            )


    return J


def optimal_match_final(
    A_df,
    B_df,
):

    common = sorted(
        set(A_df.columns)
        &
        set(B_df.columns)
    )


    A = (
        A_df[
            common
        ]
        .to_numpy(
            dtype=float
        )
    )


    B = (
        B_df[
            common
        ]
        .to_numpy(
            dtype=float
        )
    )


    P = pearson_matrix(
        A,
        B
    )


    S = spearman_matrix(
        A,
        B
    )


    C = cosine_similarity(
        A,
        B
    )


    J = top50_jaccard(
        A_df[
            common
        ],
        B_df[
            common
        ]
    )


    row_ind, col_ind = (
        linear_sum_assignment(
            -P
        )
    )


    best_B = np.argmax(
        P,
        axis=1
    )

    best_A = np.argmax(
        P,
        axis=0
    )


    return pd.DataFrame({

        "A_program":
            [
                A_df.index[i]
                for i in row_ind
            ],

        "B_program":
            [
                B_df.index[j]
                for j in col_ind
            ],

        "Pearson":
            [
                P[i, j]
                for i, j in zip(
                    row_ind,
                    col_ind
                )
            ],

        "Spearman":
            [
                S[i, j]
                for i, j in zip(
                    row_ind,
                    col_ind
                )
            ],

        "Cosine":
            [
                C[i, j]
                for i, j in zip(
```

## Freeze K7 and set run constants

`10human_b0922.ipynb`, cell 46, execution 57, source lines 48–73.

```python
CONS_DIR.mkdir(
    parents=True,
    exist_ok=True
)


K_FINAL = 7
N_SEEDS = 5
DENSITY_THRESHOLD = 0.20


# ============================================================
# 1. FIND + LOAD K7 SPECTRA
# ============================================================

def find_spectra_file(seed_i):

    project_name = (
        f"Bcell_seed{seed_i}_K6K7_n100"
    )

    project_dir = (
        FINAL_CNMFDIR /
        project_name
    )

```

## Pearson one-to-one final consensus matching

`10human_b0922.ipynb`, cell 46, execution 57, source lines 188–370.

```python

def pearson_matrix(
    A_df,
    B_df,
):

    A = (
        A_df[
            common_genes
        ]
        .to_numpy(
            dtype=float
        )
    )

    B = (
        B_df[
            common_genes
        ]
        .to_numpy(
            dtype=float
        )
    )

    A = (
        A
        -
        A.mean(
            axis=1,
            keepdims=True
        )
    )

    B = (
        B
        -
        B.mean(
            axis=1,
            keepdims=True
        )
    )

    A /= np.maximum(
        np.linalg.norm(
            A,
            axis=1,
            keepdims=True
        ),
        1e-12
    )

    B /= np.maximum(
        np.linalg.norm(
            B,
            axis=1,
            keepdims=True
        ),
        1e-12
    )

    return (
        A @ B.T
    )


# ============================================================
# 3. ALIGN ALL SEEDS TO SEED0
# ============================================================

anchor = spectra[0]

mapping_rows = []

program_map = {
    0: {
        f"GEP{i}":
            f"GEP{i}"
        for i in range(
            1,
            8
        )
    }
}


for gep in anchor.index:

    mapping_rows.append({
        "anchor_seed":
            0,

        "anchor_program":
            gep,

        "target_seed":
            0,

        "target_program":
            gep,

        "Pearson":
            1.0,
    })


for seed_i in range(
    1,
    N_SEEDS
):

    P = pearson_matrix(
        anchor,
        spectra[
            seed_i
        ]
    )

    row_ind, col_ind = (
        linear_sum_assignment(
            -P
        )
    )

    program_map[
        seed_i
    ] = {}


    for i, j in zip(
        row_ind,
        col_ind
    ):

        anchor_gep = (
            anchor.index[i]
        )

        target_gep = (
            spectra[
                seed_i
            ]
            .index[j]
        )


        program_map[
            seed_i
        ][
            anchor_gep
        ] = target_gep


        mapping_rows.append({

            "anchor_seed":
                0,

            "anchor_program":
                anchor_gep,

            "target_seed":
                seed_i,

            "target_program":
                target_gep,

            "Pearson":
                float(
                    P[
                        i,
                        j
                    ]
                ),
        })


mapping_df = pd.DataFrame(
    mapping_rows
)


mapping_df.to_csv(
    CONS_DIR /
```

## Median/mean ranks and scores across the five draws

`10human_b0922.ipynb`, cell 46, execution 57, source lines 406–548.

```python

    rank_table = {}
    score_table = {}


    for seed_i in range(
        N_SEEDS
    ):

        matched_gep = (
            program_map[
                seed_i
            ][
                anchor_gep
            ]
        )


        s = (
            spectra[
                seed_i
            ]
            .loc[
                matched_gep,
                common_genes
            ]
            .astype(float)
        )


        ranks = (
            s.rank(
                ascending=False,
                method="average"
            )
        )


        rank_table[
            f"seed{seed_i}_rank"
        ] = ranks


        score_table[
            f"seed{seed_i}_score"
        ] = s


    rank_df = pd.DataFrame(
        rank_table
    )

    score_df = pd.DataFrame(
        score_table
    )


    consensus = pd.DataFrame(
        index=common_genes
    )


    consensus[
        "median_rank"
    ] = rank_df.median(
        axis=1
    )


    consensus[
        "mean_rank"
    ] = rank_df.mean(
        axis=1
    )


    consensus[
        "median_score"
    ] = score_df.median(
        axis=1
    )


    consensus[
        "mean_score"
    ] = score_df.mean(
        axis=1
    )


    consensus[
        "support_top50"
    ] = (
        rank_df
        <=
        50
    ).sum(
        axis=1
    )


    consensus[
        "support_top100"
    ] = (
        rank_df
        <=
        100
    ).sum(
        axis=1
    )


    consensus[
        "support_top200"
    ] = (
        rank_df
        <=
        200
    ).sum(
        axis=1
    )


    # ------------------------------------------
    # robust consensus ordering
    #
    # median rank is primary;
    # mean rank resolves ties;
    # recurrent support and score resolve
    # remaining ties.
    # ------------------------------------------

    consensus = (
        consensus
        .reset_index(
            names="gene"
        )
        .sort_values(
            by=[
                "median_rank",
                "mean_rank",
                "support_top100",
                "support_top50",
```

