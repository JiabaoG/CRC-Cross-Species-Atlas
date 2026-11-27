# Human annotation provenance

- The local interg.ipynb restores earlier source labels by exact ordered cell ID in cell 2, In[7]. Cell 14, In[28], checks the integrated atlas for granulocyte and mast annotations.
- The retrieved and execution-history-bound producer for the 43-to-39 detailed label conversion is the server copy of interg.ipynb, cell 40, In[56]. The physical local download has fewer cells.
- The portable harmonisation script transcribes the eight label assignments and the source-epithelial identity conditions in that executed cell. Its input is already labelled pre-map metadata.

The upstream conversion into every 43-label input and the full major-v3 compilation have no recovered unified executable workflow. Marker and cluster review relied on intermediate states and investigator decisions. V2 restores the approved frozen labels by cell ID when joining to the surviving roster. An independent pre-harmonisation per-cell 43-label snapshot was not found. Major, detailed, and source-identity export products are distinct from display changes.

## Local executed intermediate v2 source transfer

interg.ipynb cell 2, In[7], lines 1–146. The source_files mapping and previously established IDs are required. This intermediate is followed by the reviewed major-v3 compilation.

~~~python
# ===== Human Atlas | Restore major annotation by exact cell IDs =====

assert human_ann.obs_names.is_unique

major = pd.Series(
    pd.NA,
    index=human_ann.obs_names,
    dtype="string"
)

source_label = pd.Series(
    pd.NA,
    index=human_ann.obs_names,
    dtype="string"
)

# =====================================================
# 1. Discovery: 311,474 cells
# =====================================================

mask_h = human_ann.obs["source"].astype(str).eq("human")
idx_h = human_ann.obs_names[mask_h]

src_h = sc.read_h5ad(source_files["human"], backed="r")

try:
    assert src_h.obs_names.is_unique
    assert idx_h.isin(src_h.obs_names).all()

    h_major = (
        src_h.obs["major_harmonized"]
        .astype("string")
        .reindex(idx_h)
    )

    assert h_major.notna().all()

    major.loc[idx_h] = h_major.to_numpy()
    source_label.loc[idx_h] = h_major.to_numpy()

finally:
    src_h.file.close()

print("Discovery labels restored:", len(idx_h))


# =====================================================
# 2. External: 606,747 cells
# =====================================================

external_map = {
    "Cancer cell": "Epithelial",
    "Tuft": "Epithelial",
    "Enteroendocrine": "Epithelial",

    "T cell CD8": "T_NK",
    "T cell CD4": "T_NK",
    "T cell regulatory": "T_NK",
    "T cell γδ": "T_NK",
    "NK cell": "T_NK",
    "NKT": "T_NK",
    "ILC": "T_NK",

    "Macrophage": "Myeloid",
    "Monocyte": "Myeloid",
    "Dendritic cell": "Myeloid",

    "Neutrophil": "Granulocyte",
    "Eosinophil": "Granulocyte",

    "B cell": "B_cell",
    "Plasma cell": "Plasma_cell",

    "Fibroblast": "Stromal",
    "Pericyte": "Stromal",

    "Endothelial cell": "Endothelial",
    "Mast cell": "Mast_cell",

    # 独立保留神经胶质谱系
    "Schwann cell": "Neural",
}

mask_e = human_ann.obs["source"].astype(str).eq("external")
idx_e = human_ann.obs_names[mask_e]

src_e = sc.read_h5ad(source_files["external"], backed="r")

try:
    assert src_e.obs_names.is_unique
    assert idx_e.isin(src_e.obs_names).all()

    e_label = (
        src_e.obs["atlas_cell_type_middle"]
        .astype("string")
        .reindex(idx_e)
    )

    e_major = e_label.map(external_map).astype("string")

    if e_major.isna().any():
        print(
            "Unmapped external labels:",
            e_label[e_major.isna()].value_counts(dropna=False)
        )
        raise ValueError("External annotation mapping incomplete")

    major.loc[idx_e] = e_major.to_numpy()
    source_label.loc[idx_e] = e_label.to_numpy()

finally:
    src_e.file.close()

print("External labels restored:", len(idx_e))


# =====================================================
# 3. Final validation
# =====================================================

human_major_order = [
    "Epithelial",
    "T_NK",
    "Myeloid",
    "Granulocyte",
    "B_cell",
    "Plasma_cell",
    "Stromal",
    "Endothelial",
    "Mast_cell",
    "Neural"
]

assert len(major) == 918221
assert major.notna().all()
assert major.isin(human_major_order).all()

human_ann.obs["human_major_v2"] = pd.Categorical(
    major,
    categories=human_major_order
)

# 保留旧标签来源，用于审计
human_ann.obs["human_source_annotation"] = (
    source_label.astype("category")
)
~~~
