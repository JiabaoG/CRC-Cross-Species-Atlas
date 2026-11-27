# enrichment producers historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Historical TAM nine-primary rank and prerank engine

`05pathway0902.ipynb`, cell 8, execution 9, source lines 93–160.

```python
    assert rnk["gene"].is_unique


    rnk.to_csv(
        RESULTDIR /
        f"{gep}__cNMF_spectra_rank.tsv",
        sep="\t",
        index=False
    )


    for source in [
        "Hallmark",
        "Reactome",
        "GO_BP"
    ]:

        gene_sets = (
            GENESET_DICT[source]
        )

        print(
            f"  {source:10s}",
            end=" ... ",
            flush=True
        )

        t0 = time.time()


        with warnings.catch_warnings():

            warnings.simplefilter(
                "ignore"
            )

            pre = gp.prerank(
                rnk=rnk[
                    ["gene", "score"]
                ],

                gene_sets=gene_sets,

                permutation_num=N_PERM,

                min_size=MIN_SIZE,
                max_size=MAX_SIZE,

                seed=GSEA_SEED,

                threads=THREADS,

                outdir=None,

                no_plot=True,

                verbose=False
            )


        elapsed = (
            time.time() - t0
        )


        res = (
            pre.res2d
            .copy()
```

## Historical Fibroblast descending spectra and prerank

`06fib_h0903.ipynb`, cell 80, execution 83, source lines 10–103.

```python
GSEA_PARAMS = {
    "permutation_num": 1000,
    "min_size": 10,
    "max_size": 500,
    "seed": 0,
    "threads": 4
}


gsea_results = []
runtime_rows = []


for gep in CANDIDATE_GEPS:

    print(
        "\n" + "=" * 70
    )

    print(
        f"{gep} | Fibro full cNMF spectra"
    )

    print(
        "=" * 70
    )


    rank_series = (
        fib_spectra.loc[gep]
        .astype(float)
        .sort_values(
            ascending=False
        )
    )


    rnk = pd.DataFrame({
        "gene":
            rank_series.index.astype(str),

        "score":
            rank_series.values
    })


    for source, gmt_file in GMT_FILES.items():

        print(
            f"  {source:<10} ..."
        )

        t0 = time.time()


        pre = gp.prerank(

            rnk=rnk,

            gene_sets=str(
                gmt_file
            ),

            permutation_num=
                GSEA_PARAMS[
                    "permutation_num"
                ],

            min_size=
                GSEA_PARAMS[
                    "min_size"
                ],

            max_size=
                GSEA_PARAMS[
                    "max_size"
                ],

            seed=
                GSEA_PARAMS[
                    "seed"
                ],

            threads=
                GSEA_PARAMS[
                    "threads"
                ],

            outdir=None,

            no_plot=True,

            verbose=False
        )
```

## Epithelial ranking and prerank on full spectra

`09human_epi0917.ipynb`, cell 44, execution 53, source lines 193–307.

```python
assert spectra.columns.is_unique


# ============================================================
# 2. GSEA PARAMETERS
# ============================================================

PERMUTATION_NUM = 1000
MIN_SIZE = 10
MAX_SIZE = 500
THREADS = 4
SEED = 0


# ============================================================
# 3. RUN GSEA
# ============================================================

all_results = []

run_log = []


for gep in GEP_ORDER:

    print("\n" + "=" * 110)
    print(f"{gep}")
    print("=" * 110)


    ranking = (
        spectra
        .loc[
            gep
        ]
        .astype(float)
        .dropna()
        .sort_values(
            ascending=False
        )
    )


    print(
        "Full ranked genes:",
        ranking.shape[0]
    )

    print(
        "score min/median/max:",
        round(
            ranking.min(),
            4
        ),
        "/",
        round(
            ranking.median(),
            4
        ),
        "/",
        round(
            ranking.max(),
            4
        )
    )


    assert ranking.shape[0] == 22492


    rnk = pd.DataFrame({

        "gene":
            ranking.index,

        "score":
            ranking.values,
    })


    for library, gmt_file in GMT_FILES.items():

        print(
            f"  -> {library}"
        )


        start = time.time()


        pre = gp.prerank(

            rnk=rnk,

            gene_sets=str(
                gmt_file
            ),

            outdir=None,

            permutation_num=PERMUTATION_NUM,

            min_size=MIN_SIZE,

            max_size=MAX_SIZE,

            weight=1.0,

            ascending=False,

            threads=THREADS,

            seed=SEED,

            verbose=False,
```

## T-cell full-spectrum preparation and GSEA calls

`07human_t0911.ipynb`, cell 33, execution 42, source lines 941–1033.

```python
        "=" * 110
    )


    ranked = (
        spectra.loc[
            gep
        ]
        .astype(float)
        .sort_values(
            ascending=False,
            kind="stable"
        )
    )


    # remove non-finite only
    ranked = ranked.loc[
        np.isfinite(
            ranked.to_numpy()
        )
    ]


    rnk = pd.DataFrame({

        "gene":
            ranked.index.astype(str),

        "score":
            ranked.to_numpy(
                dtype=float
            ),
    })


    assert (
        rnk["gene"]
        .is_unique
    )


    for lib, gmt_path in GMT_FILES.items():

        print(
            f"  {lib}"
        )


        pre = gp.prerank(

            rnk=rnk,

            gene_sets=str(
                gmt_path
            ),

            min_size=int(
                GSEA_PARAMS[
                    "min_size"
                ]
            ),

            max_size=int(
                GSEA_PARAMS[
                    "max_size"
                ]
            ),

            permutation_num=int(
                GSEA_PARAMS[
                    "permutation_num"
                ]
            ),

            seed=int(
                GSEA_PARAMS[
                    "seed"
                ]
            ),

            threads=int(
                GSEA_PARAMS[
                    "threads"
                ]
            ),

            outdir=None,

            verbose=False,
        )


```

## Endothelial full-spectrum rank function

`08human_endo.ipynb`, cell 6, execution 8, source lines 480–510.

```python

ranking_dict = {}


for gep in GEP_ORDER:

    rnk = (
        spectra_k6
        .loc[
            gep
        ]
        .astype(float)
        .replace(
            [
                np.inf,
                -np.inf,
            ],
            np.nan
        )
        .dropna()
        .sort_values(
            ascending=False
        )
    )


    ranking_df = pd.DataFrame({

        "gene":
            rnk.index.astype(str),

```

## Endothelial prerank call

`08human_endo.ipynb`, cell 6, execution 8, source lines 745–805.

```python
        kwargs = {

            "rnk":
                ranking_df[
                    [
                        "gene",
                        "score"
                    ]
                ],

            "gene_sets":
                str(
                    gene_set_file
                ),

            "permutation_num":
                PERMUTATION_NUM,

            "min_size":
                MIN_SIZE,

            "max_size":
                MAX_SIZE,

            "seed":
                RANDOM_SEED,

            "outdir":
                None,

            "verbose":
                False,
        }


        # current gseapy
        if (
            "threads"
            in
            prerank_signature.parameters
        ):

            kwargs[
                "threads"
            ] = THREADS


        # older gseapy
        elif (
            "processes"
            in
            prerank_signature.parameters
        ):

            kwargs[
                "processes"
            ] = THREADS


        pre = gp.prerank(
            **kwargs
```

## B-cell ORA call with exact supplied gene background

`10human_b0922.ipynb`, cell 57, execution 69, source lines 161–208.

```python
        f"{k}: {v}"
    )


# ============================================================
# 2. ENRICHMENT FUNCTION
# ============================================================

def run_enrichment(
    gene_list,
    background,
    library_name,
    program,
    signature_size,
    database_label,
):

    enr = gp.enrichr(

        gene_list=list(
            gene_list
        ),

        gene_sets=library_name,

        organism=ORGANISM,

        background=list(
            background
        ),

        outdir=None,

        no_plot=True,

        verbose=False,
    )


    res = (
        enr.results
        .copy()
    )


    if res.empty:

        return pd.DataFrame()
```

## B-cell native adjusted P mapping

`10human_b0922.ipynb`, cell 57, execution 69, source lines 503–531.

```python
if len(all_results) == 0:

    raise RuntimeError(
        "No enrichment result was returned."
    )


enrich_all = pd.concat(
    all_results,
    ignore_index=True
)


# ============================================================
# 6. STANDARDIZE COLUMN NAMES
# ============================================================

rename_map = {

    "Adjusted P-value":
        "FDR",

    "P-value":
        "P_value",

    "Odds Ratio":
        "Odds_Ratio",

    "Combined Score":
```

