# Mouse notebook code excerpts

These are executed code fragments from the local notebook snapshot. Cell IDs below refer to zero-based physical locations. The excerpted notebook expressions depend on reviewed inputs, intermediate work fields and manual marker review. They are provenance fragments.

## First global lineage map

muscvi_1104.ipynb cell 19 (In[21]), source lines 1–31.

~~~python
# ===== Mouse atlas: Major annotation v3 candidate =====

cluster_to_major = {
    "0": "Myeloid",
    "1": "Stromal",
    "2": "T_NK",
    "3": "Epithelial",
    "4": "Granulocyte",
    "5": "B_cell",
    "6": "Epithelial",
    "7": "Epithelial",
    "8": "Epithelial",
    "10": "Plasma_cell",
    "11": "Epithelial",
    "12": "Epithelial",
    "13": "Stromal",
    "14": "Endothelial",
    "15": "Mast_cell",
    "16": "Epithelial",
    "17": "B_cell",
    "19": "Myeloid"
}

cluster = mouse_ann.obs["leiden_r0.6"].astype(str)

mouse_ann.obs["mouse_major_v3_candidate"] = (
    cluster.map(cluster_to_major)
    .fillna("Unresolved")
)

print("===== MOUSE MAJOR V3 CANDIDATE =====")
~~~

## Revised global candidate

muscvi_1104.ipynb cell 22 (In[24]), source lines 1–39.

~~~python
# ===== Mouse major annotation v3: update candidate =====

cluster_to_major.update({
    "9": "Myeloid",
    "18": "Myeloid",
    "19": "Myeloid",
    "17": "B_cell"
})

cluster = mouse_ann.obs["leiden_r0.6"].astype(str)

mouse_ann.obs["mouse_major_v3_candidate"] = (
    cluster.map(cluster_to_major)
    .fillna("Unresolved")
)

# 固定类别顺序
major_order = [
    "Epithelial",
    "T_NK",
    "Myeloid",
    "Granulocyte",
    "B_cell",
    "Plasma_cell",
    "Stromal",
    "Endothelial",
    "Mast_cell",
    "Unresolved"
]

mouse_ann.obs["mouse_major_v3_candidate"] = pd.Categorical(
    mouse_ann.obs["mouse_major_v3_candidate"],
    categories=major_order,
    ordered=True
)

print("===== MOUSE MAJOR V3 =====")

print(
~~~

## Final v3 transplant and other cluster assignments

muscvi_1104.ipynb cell 42 (In[44]), source lines 1–54.

~~~python
# ===== Mouse annotation: Tumor_like lineage =====

cl = mouse_ann.obs["leiden_r0.6"].astype(str)
ds = mouse_ann.obs["dataset_uid"].astype(str)

# 保留原有注释，建立工作版本
major = (
    mouse_ann.obs["mouse_major_v3_candidate"]
    .astype("string")
    .copy()
)

# Cluster 13: Fibroblast / Stromal
major.loc[cl.eq("13")] = "Stromal"

# Cluster 1: 移植瘤来源的候选肿瘤细胞
transplant_c1 = (
    cl.eq("1")
    & ds.isin(["CT26", "MC38_Sham"])
)

major.loc[transplant_c1] = "Tumor_like"

# Cluster 1 中其他模型的194个细胞暂按既有上皮候选处理
other_c1 = cl.eq("1") & ~transplant_c1
major.loc[other_c1] = "Epithelial"

mouse_ann.obs["mouse_major_v3_work"] = major.astype("category")

# 用于跨物种大类对应的上位分析标签
compartment = major.copy()
compartment.loc[compartment.eq("Tumor_like")] = "Epithelial_Tumor"
compartment.loc[compartment.eq("Epithelial")] = "Epithelial_Tumor"

mouse_ann.obs["mouse_compartment_v3"] = compartment.astype("category")

# 单独记录证据限制
mouse_ann.obs["tumor_identity_status"] = "Not_applicable"

mouse_ann.obs.loc[
    transplant_c1, "tumor_identity_status"
] = "Putative_transplant_tumor_CNV_inconclusive"

print("===== MOUSE MAJOR =====")
print(mouse_ann.obs["mouse_major_v3_work"].value_counts())

print("\n===== TUMOR_LIKE =====")
print(
    pd.crosstab(
        mouse_ann.obs["dataset_uid"],
        mouse_ann.obs["mouse_major_v3_work"]
    )[["Tumor_like"]].to_string()
)

~~~

## Stromal-to-epithelial correction

muscvi_1104.ipynb cell 102 (In[134]), source lines 1–40.

~~~python
# ===== Mouse Atlas | Correct Stromal cluster 9 to Epithelial =====
# No QC, no re-clustering, no scVI retraining

# 1. 精确定位 32 个细胞
epi_ids = mouse_str.obs_names[
    mouse_str.obs["stromal_leiden_r04"]
    .astype(str).eq("9")
]

assert len(epi_ids) == 32
assert epi_ids.is_unique
assert epi_ids.isin(mouse_ann.obs_names).all()

# 2. 确认它们原本全部属于 Stromal
assert (
    mouse_ann.obs.loc[
        epi_ids, "mouse_major_v3_work"
    ].astype(str) == "Stromal"
).all()

# 3. 保留 v3，创建修订后的 v4
mouse_ann.obs["mouse_major_v4_work"] = (
    mouse_ann.obs["mouse_major_v3_work"]
    .astype("string")
    .copy()
)

# 4. 仅修改这 32 个细胞
mouse_ann.obs.loc[
    epi_ids, "mouse_major_v4_work"
] = "Epithelial"

# 5. 验证没有其他细胞被修改
changed = (
    mouse_ann.obs["mouse_major_v4_work"].astype(str)
    != mouse_ann.obs["mouse_major_v3_work"].astype(str)
)

assert changed.sum() == 32
assert mouse_ann.obs.index[changed].isin(epi_ids).all()
~~~

## Merge pre-reviewed detailed lineages

muscvi_1104.ipynb cell 155 (In[191]), source lines 1–90.

~~~python
# ===== Mouse Atlas | Unified celltype v1 =====
# Metadata only; no expression or clustering

major_col = "mouse_major_v4_work"

major = mouse_ann.obs[major_col].astype("string")

source_fields = {
    "Epithelial": "mouse_epi_subtype_v1",
    "Myeloid": "mouse_myeloid_identity_v1",
    "T_NK": "mouse_TNK_major_identity_v1",
    "B_cell": "mouse_BPlasma_subtype_v1",
    "Plasma_cell": "mouse_BPlasma_subtype_v1",
    "Stromal": "mouse_stromal_identity_v1",
    "Endothelial": "mouse_endo_subtype_v1",
    "Granulocyte": "mouse_gm_identity_v1",
    "Mast_cell": "mouse_gm_identity_v1"
}

# Check all required annotations are available
missing_fields = {
    k: v for k, v in source_fields.items()
    if v not in mouse_ann.obs.columns
}

assert not missing_fields, missing_fields

# Start with original major labels.
# Tumor_like and Unresolved remain unchanged.

celltype = major.copy()

label_source = pd.Series(
    "major_label_only",
    index=mouse_ann.obs_names,
    dtype="string"
)

rows = []

for major_name, field in source_fields.items():

    ids = mouse_ann.obs_names[
        major.eq(major_name)
    ]

    values = mouse_ann.obs.loc[
        ids, field
    ].astype("string")

    assert values.notna().all(), (
        major_name,
        field,
        int(values.isna().sum())
    )

    celltype.loc[ids] = values.to_numpy()

    label_source.loc[ids] = field

    rows.append({
        "major": major_name,
        "n_cells": len(ids),
        "source_field": field,
        "n_subtypes": values.nunique()
    })

mouse_ann.obs["mouse_celltype_v1"] = celltype
mouse_ann.obs["mouse_celltype_source_v1"] = label_source

# ===== Validation =====

assert mouse_ann.n_obs == 315460
assert mouse_ann.obs["mouse_celltype_v1"].notna().all()

# Tumor_like must remain separate
assert (
    mouse_ann.obs.loc[
        major.eq("Tumor_like"),
        "mouse_celltype_v1"
    ].eq("Tumor_like")
).all()

# Unresolved must be preserved
assert (
    mouse_ann.obs.loc[
        major.eq("Unresolved"),
        "mouse_celltype_v1"
    ].eq("Unresolved")
).all()
~~~

## Intermediate display grouping

muscvi_1104.ipynb cell 162 (In[199]), source lines 1–25.

~~~python
# ===== Figure 2D | Publication display labels v2 =====
# Only change plotting labels; preserve frozen annotation
# Reuse mouse_ann, fine_palette, fine_groups, pd, np

assert "mouse_celltype_v1" in mouse_ann.obs
assert "X_umap" in mouse_ann.obsm

# 1. Display-only label mapping
display_map = {
    "MonoMac_boundary": "Monocyte–macrophage-like",
    "Migratory_DC_like": "DC-like",

    "Myeloid_unclassified": "Other myeloid",
    "Macrophage_candidate": "Other myeloid",
    "Osteoclast_like_myeloid": "Other myeloid",

    "Epithelial_unclassified": "Other epithelial",
    "Unresolved_lymphoid": "Other lymphoid",
}

raw = mouse_ann.obs["mouse_celltype_v1"].astype(str)

mouse_ann.obs["mouse_celltype_fig2_v2"] = (
    raw.replace(display_map)
)
~~~

## Reviewed T/NK display refinement

muscvi_1104.ipynb cell 163 (In[201]), source lines 1–44.

~~~python
# ===== Figure 2D | Include reviewed T/NK fine annotations =====
# Run after the previous Fig2D v2 preparation
# No reclustering, no rescoring, no new UMAP

major = mouse_ann.obs["mouse_major_v4_work"].astype(str)
tnk_mask = major.eq("T_NK")

assert tnk_mask.sum() == 35715
assert "mouse_T_fine_identity_v1" in mouse_ann.obs

tnk_fine = (
    mouse_ann.obs.loc[
        tnk_mask, "mouse_T_fine_identity_v1"
    ]
    .astype(str)
)

# Exact existing annotations -> publication display labels
tnk_display_map = {
    "TCF7_memory_like_CD8_T": "TCF7+ CD8-like T",
    "Cytotoxic_CD8_T": "Cytotoxic CD8-like T",
    "Activated_CD4_T": "Activated CD4 T",
    "Treg": "Treg",
    "Gamma_delta_T": "Gamma-delta T",
    "Cycling_CD8_T": "Cycling CD8 T",
    "T_unresolved": "Other T cells",
    "NK_cell": "NK cell",
    "IL7R_lymphoid_unresolved": "Other lymphoid",
}

assert set(tnk_fine.unique()) == set(tnk_display_map)

# Preserve all prior v2 display decisions
base_col = "mouse_celltype_fig2_v2"

assert base_col in mouse_ann.obs

mouse_ann.obs["mouse_celltype_fig2_v3"] = (
    mouse_ann.obs[base_col].astype("string").copy()
)

mouse_ann.obs.loc[
    tnk_mask, "mouse_celltype_fig2_v3"
] = tnk_fine.map(tnk_display_map).to_numpy()
~~~

## Final notebook display aliases

muscvi_1104.ipynb cell 174 (In[214]), source lines 1–93.

~~~python
# ===== Mouse Figure 2 | Harmonized display labels v4 =====
# Metadata only; preserve existing biological annotations

assert mouse_ann.n_obs == 315460

# 优先使用之前完成的详细展示字段
if "mouse_celltype_fig2_v3" in mouse_ann.obs.columns:
    source_col = "mouse_celltype_fig2_v3"
else:
    source_col = "mouse_celltype_v1"
    assert source_col in mouse_ann.obs.columns

mouse_display = mouse_ann.obs[source_col].astype("string").copy()

print("Source annotation:", source_col)

# 如使用基础v1，恢复已审核的T/NK精细身份
if source_col == "mouse_celltype_v1":
    assert "mouse_T_fine_identity_v1" in mouse_ann.obs

    t_mask = (
        mouse_ann.obs["mouse_major_v4_work"]
        .astype(str).eq("T_NK")
    )

    t_fine = mouse_ann.obs.loc[
        t_mask, "mouse_T_fine_identity_v1"
    ].astype("string")

    assert t_fine.notna().all()
    mouse_display.loc[t_mask] = t_fine.to_numpy()

# 只修改显示名称
mouse_rename = {
    # Endothelial
    "Arterial endothelial": "Arterial",
    "Venous endothelial": "Venous",
    "Capillary endothelial": "Capillary",
    "Lymphatic endothelial": "Lymphatic",
    "Endothelial arterial": "Arterial",
    "Endothelial venous": "Venous",
    "Endothelial capillary": "Capillary",
    "Endothelial lymphatic": "Lymphatic",

    # B / Plasma
    "B GC-like": "GC-like B",
    "B IGD+IgM+": "Naive/IgD B",
    "Plasma_cell": "Plasma cell",

    # Stromal
    "Smooth_muscle": "Smooth muscle",

    # T / NK
    "Gamma_delta_T": "Gamma-delta T",
    "Cycling_CD8_T": "Cycling CD8 T",
    "Activated_CD4_T": "Activated CD4 T",
    "TCF7_memory_like_CD8_T": "TCF7+ CD8 T",
    "Cytotoxic_CD8_T": "Cytotoxic CD8 T",
    "NK_cell": "NK cell",

    # Myeloid
    "MonoMac_boundary": "Monocyte–macrophage-like",
    "Migratory_DC_like": "DC-like",
    "Myeloid_unclassified": "Other myeloid",
    "Macrophage_candidate": "Macrophage-like",
    "Osteoclast_like_myeloid": "Osteoclast-like myeloid",

    # Epithelial
    "Epithelial_unclassified": "Other epithelial",

    # Mast / tumor
    "Mast_cell": "Mast cell",
    "Tumor_like": "Tumor-like",

    # Internal unresolved labels
    "T_unresolved": "Other lymphoid",
    "IL7R_lymphoid_unresolved": "Other lymphoid",
    "Unresolved_lymphoid": "Other lymphoid",
}

mouse_display_v4 = (
    mouse_display
    .replace(mouse_rename)
    .astype("string")
)

assert mouse_display_v4.notna().all()
assert len(mouse_display_v4) == mouse_ann.n_obs

# 新建展示字段，不覆盖原始注释
mouse_ann.obs["mouse_detailed_fig2_v4"] = (
    mouse_display_v4.astype("category")
)
~~~
