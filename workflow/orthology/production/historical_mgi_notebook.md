# historical mgi notebook historical producer excerpts

These code-only excerpts document saved executed notebook cells. Cell indexes begin at zero. Line numbers begin at one within each cell. The enclosing notebook state and authorised inputs are required to run the historical workflow. Private path or identifier lines are removed. Notebook outputs, results, study data and third-party library source code are excluded.

## Human and mouse homolog classes

`05mus_tam0830.ipynb`, cell 52, execution 53, source lines 5–39.

```python
CLASS_COL = "DB Class Key"
ORG_COL   = "Common Organism Name"
SYMBOL_COL = "Symbol"

human_mgi = (
    mgi_raw.loc[
        mgi_raw[ORG_COL].eq("human"),
        [CLASS_COL, SYMBOL_COL]
    ]
    .dropna()
    .drop_duplicates()
    .rename(
        columns={
            SYMBOL_COL:
                "human_gene_mgi"
        }
    )
)

mouse_mgi = (
    mgi_raw.loc[
        mgi_raw[ORG_COL].eq(
            "mouse, laboratory"
        ),
        [CLASS_COL, SYMBOL_COL]
    ]
    .dropna()
    .drop_duplicates()
    .rename(
        columns={
            SYMBOL_COL:
                "mouse_gene"
        }
    )
)
```

## Resolve class pair memberships

`05mus_tam0830.ipynb`, cell 53, execution 54, source lines 1–36.

```python
class_human_n = (
    human_mgi.groupby(
        CLASS_COL
    )["human_gene_mgi"]
    .nunique()
)

class_mouse_n = (
    mouse_mgi.groupby(
        CLASS_COL
    )["mouse_gene"]
    .nunique()
)

mgi_pairs = (
    human_mgi
    .merge(
        mouse_mgi,
        on=CLASS_COL,
        how="inner"
    )
)

mgi_pairs[
    "n_human_in_class"
] = (
    mgi_pairs[CLASS_COL]
    .map(class_human_n)
)

mgi_pairs[
    "n_mouse_in_class"
] = (
    mgi_pairs[CLASS_COL]
    .map(class_mouse_n)
)
```

## Count global rather than feature-local multiplicity

`05mus_tam0830.ipynb`, cell 72, execution 75, source lines 6–68.

```python
mgi_global = (
    mgi_pairs[
        [
            "human_gene_mgi",
            "mouse_gene"
        ]
    ]
    .dropna()
    .drop_duplicates()
    .copy()
)

# How many unique mouse genes does each human gene map to?
global_n_mouse_per_human = (
    mgi_global
    .groupby(
        "human_gene_mgi"
    )["mouse_gene"]
    .nunique()
)

# How many unique human genes map to each mouse gene?
global_n_human_per_mouse = (
    mgi_global
    .groupby(
        "mouse_gene"
    )["human_gene_mgi"]
    .nunique()
)

mgi_global[
    "global_n_mouse_per_human"
] = (
    mgi_global[
        "human_gene_mgi"
    ]
    .map(
        global_n_mouse_per_human
    )
)

mgi_global[
    "global_n_human_per_mouse"
] = (
    mgi_global[
        "mouse_gene"
    ]
    .map(
        global_n_human_per_mouse
    )
)

mgi_global[
    "global_unique_one2one"
] = (
    mgi_global[
        "global_n_mouse_per_human"
    ].eq(1)
    &
    mgi_global[
        "global_n_human_per_mouse"
    ].eq(1)
)
```

## Prefer curated human aliases

`05mus_tam0830.ipynb`, cell 74, execution 77, source lines 5–47.

```python
global_lookup = {
    gene: sub.copy()
    for gene, sub in mgi_global.groupby(
        "human_gene_mgi",
        observed=True
    )
}

final_records = []

for _, row in tier1_top50.iterrows():

    gep = row["GEP"]

    original = row[
        "human_gene_original"
    ]

    harmonized = row[
        "human_gene_harmonized"
    ]

    hits = None
    lookup_symbol = None

    # Prefer current nomenclature
    if harmonized in global_lookup:

        hits = global_lookup[
            harmonized
        ].copy()

        lookup_symbol = harmonized

    # fallback to frozen historical symbol
    elif original in global_lookup:

        hits = global_lookup[
            original
        ].copy()

        lookup_symbol = original

```

## Then restrict to the available strict signature

`05mus_tam0830.ipynb`, cell 75, execution 78, source lines 6–21.

```python
cross_species_candidate_v2 = (
    mapping_global.loc[
        mapping_global[
            "global_unique_one2one"
        ]
        &
        mapping_global[
            "mouse_in_exact_intersection"
        ]
    ]
    .copy()
    .sort_values(
        ["GEP", "rank"]
    )
    .reset_index(drop=True)
)
```

## Human alias resolution before feature filtering

`05mus_tam0830.ipynb`, cell 111, execution 114, source lines 13–54.

```python
# Reverse alias:
# current HGNC symbol -> historical symbol(s)
reverse_alias = {}

for old_symbol, current_symbol in HUMAN_ALIAS.items():

    reverse_alias.setdefault(
        current_symbol,
        []
    ).append(
        old_symbol
    )


def resolve_human_object_symbol(
    current_symbol
):
    """
    Resolve current MGI human symbol to the actual symbol
    stored in the human cNMF object.

    Priority:
      1. current symbol itself
      2. known historical aliases
      3. unavailable
    """

    current_symbol = str(
        current_symbol
    )

    if current_symbol in human_gene_set:
        return current_symbol

    for old in reverse_alias.get(
        current_symbol,
        []
    ):
        if old in human_gene_set:
            return old

    return None
```

## Restrict strict background to actual objects

`05mus_tam0830.ipynb`, cell 112, execution 115, source lines 5–47.

```python
cross_bg = (
    mgi_global.loc[
        mgi_global[
            "global_unique_one2one"
        ]
        &
        mgi_global[
            "mouse_gene"
        ].isin(
            exact_intersection_gene_set
        )
    ]
    .copy()
)

cross_bg[
    "human_gene_in_object"
] = (
    cross_bg[
        "human_gene_mgi"
    ]
    .map(
        resolve_human_object_symbol
    )
)

cross_bg[
    "human_in_object"
] = (
    cross_bg[
        "human_gene_in_object"
    ].notna()
)

cross_bg[
    "mouse_in_mouse_object"
] = (
    cross_bg[
        "mouse_gene"
    ].isin(
        mouse_gene_set_current
    )
)
```

## Preserve exact historical sorted background order

`05mus_tam0830.ipynb`, cell 113, execution 116, source lines 1–29.

```python
matched_bg = (
    cross_bg.loc[
        cross_bg[
            "human_in_object"
        ]
        &
        cross_bg[
            "mouse_in_mouse_object"
        ]
    ]
    .copy()
)

matched_bg = (
    matched_bg
    .drop_duplicates(
        subset=[
            "human_gene_in_object",
            "mouse_gene"
        ]
    )
    .sort_values(
        [
            "human_gene_in_object",
            "mouse_gene"
        ]
    )
    .reset_index(drop=True)
)
```

## Check both gene axes are bijective

`05mus_tam0830.ipynb`, cell 114, execution 117, source lines 5–19.

```python
assert (
    matched_bg[
        "human_gene_in_object"
    ].nunique()
    ==
    matched_bg.shape[0]
)

assert (
    matched_bg[
        "mouse_gene"
    ].nunique()
    ==
    matched_bg.shape[0]
)
```

## Validate signature pairs against background

`05mus_tam0830.ipynb`, cell 116, execution 119, source lines 6–36.

```python
final_pair_background_audit = (
    final_gene_pairs
    .merge(
        matched_bg[
            [
                "human_gene_mgi",
                "human_gene_in_object",
                "mouse_gene"
            ]
        ],
        left_on=[
            "lookup_symbol",
            "mouse_gene"
        ],
        right_on=[
            "human_gene_mgi",
            "mouse_gene"
        ],
        how="left",
        indicator=True,
        validate="many_to_one"
    )
)

missing_final_pairs = (
    final_pair_background_audit.loc[
        final_pair_background_audit["_merge"]
        .ne("both")
    ]
    .copy()
)
```

