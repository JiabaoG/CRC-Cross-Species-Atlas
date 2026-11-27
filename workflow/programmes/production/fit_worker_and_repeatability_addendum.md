# fit worker and repeatability addendum historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## TAM coarse parallel factorisation

`04human_nmf0826.ipynb`, cell 40, execution 31, source lines 1–3.

```python
cnmf_obj.factorize_multi_process(
    total_workers=N_WORKERS
)
```

## Fibroblast unconstrained spectra matching

`06fib_h0903.ipynb`, cell 46, execution 48, source lines 1–55.

```python
# ============================================================
# Fibro F15
# Full seed0-vs-seed correlation matrices
# ============================================================

corr_long = []

for seed in [1, 2, 3, 4]:

    spectra, _ = load_robust_seed(seed)

    common_genes = (
        seed0_spectra.columns
        .intersection(spectra.columns)
    )

    for ref in seed0_spectra.index:

        for query in spectra.index:

            rho = spearmanr(
                seed0_spectra.loc[
                    ref,
                    common_genes
                ],
                spectra.loc[
                    query,
                    common_genes
                ]
            ).statistic

            corr_long.append({
                "sampling_seed": seed,
                "reference_GEP": ref,
                "query_GEP": query,
                "spectra_spearman": rho
            })


corr_long = pd.DataFrame(corr_long)

for gep in ["GEP3", "GEP5", "GEP6"]:

    print("\n===================")
    print(gep)
    print("===================")

    display(
        corr_long.loc[
            corr_long["reference_GEP"] == gep
        ].sort_values(
            ["sampling_seed", "spectra_spearman"],
            ascending=[True, False]
        )
    )
```

## Fibroblast best matches and collisions

`06fib_h0903.ipynb`, cell 47, execution 49, source lines 1–75.

```python
# ============================================================
# Fibro F16
# Distinguish program existence from program separability
# ============================================================

import pandas as pd


# ------------------------------------------------------------
# Unrestricted best match for every reference GEP in each seed
# ------------------------------------------------------------

best_unrestricted = (
    corr_long
    .sort_values(
        "spectra_spearman",
        ascending=False
    )
    .groupby(
        ["sampling_seed", "reference_GEP"],
        as_index=False
    )
    .first()
    .rename(
        columns={
            "query_GEP": "best_query_GEP",
            "spectra_spearman": "best_match_spectra_rho"
        }
    )
)


# ------------------------------------------------------------
# How many reference programs select the same query factor?
# ------------------------------------------------------------

collision_count = (
    best_unrestricted
    .groupby(
        ["sampling_seed", "best_query_GEP"]
    )
    .size()
    .reset_index(
        name="n_reference_GEPs_claiming_query"
    )
)


best_unrestricted = (
    best_unrestricted
    .merge(
        collision_count,
        on=[
            "sampling_seed",
            "best_query_GEP"
        ],
        how="left"
    )
)


best_unrestricted[
    "unique_best_match"
] = (
    best_unrestricted[
        "n_reference_GEPs_claiming_query"
    ] == 1
)


display(
    best_unrestricted.sort_values(
        ["reference_GEP", "sampling_seed"]
    )
)
```

## B-cell exact patient usage and overlap metrics

`10human_b0922.ipynb`, cell 74, execution 86, source lines 403–452.

```python
    # proportional usage
    # ----------------------------

    row_sum = (
        usage.sum(
            axis=1
        )
    )


    if np.any(
        row_sum <= 0
    ):

        raise RuntimeError(
            f"seed{seed}: non-positive usage row sum"
        )


    usage_prop = (
        usage.div(
            row_sum,
            axis=0
        )
    )


    usage_prop[
        "PID"
    ] = (
        pid.to_numpy()
    )


    # cell -> patient median
    patient_usage = (
        usage_prop
        .groupby(
            "PID",
            observed=True
        )[
            [
                f"GEP{i}"
                for i in range(
                    1,
                    K + 1
                )
            ]
        ]
        .median()
```

## B-cell published repeatability summary

`10human_b0922.ipynb`, cell 74, execution 86, source lines 533–609.

```python
        spectra_rho = float(
            spearmanr(
                x_spec,
                y_spec
            ).statistic
        )


        # ----------------------------------------------------
        # Top50 Jaccard
        # ----------------------------------------------------

        top0 = set(
            spectra[0]
            .loc[
                anchor_gep
            ]
            .sort_values(
                ascending=False
            )
            .head(50)
            .index
        )


        top1 = set(
            spectra[seed]
            .loc[
                target_gep
            ]
            .sort_values(
                ascending=False
            )
            .head(50)
            .index
        )


        top50_jaccard = (
            len(
                top0 & top1
            )
            /
            len(
                top0 | top1
            )
        )


        # ----------------------------------------------------
        # patient-usage Spearman
        # ----------------------------------------------------

        p0 = (
            patient_usage[0][
                anchor_gep
            ]
        )

        p1 = (
            patient_usage[seed][
                target_gep
            ]
        )


        common_pid = (
            p0.index
            .intersection(
                p1.index
            )
        )


        usage_rho = float(
            spearmanr(
                p0.loc[
```

