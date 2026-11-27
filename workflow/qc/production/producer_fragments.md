# Recovered producer fragments

These code fragments document earlier inputs and parameters. They require the preceding objects and authorised data from the original workflow. Paths, record-level summaries and notebook outputs are omitted.

## GSE198758 — reQC_GSE198758.py

Verified archive source, lines 103–125.

~~~python
def qc_metrics(a, gsm):
    # Calculate on original RNA-only feature space, not on any intersection of genes.
    x = a.X.tocsr()
    n_counts = np.asarray(x.sum(axis=1), dtype=np.int64).ravel()
    n_genes = np.diff(x.indptr).astype(np.int32, copy=False)
    symbols = a.var["gene_symbols"].astype(str)
    mito = symbols.str.match(r"(?i)^mt-").to_numpy()
    if int(mito.sum()) == 0:
        raise ValueError(f"{gsm}: no mt- genes detected; inspect gene symbols")
    n_mt = np.asarray(x[:, mito].sum(axis=1), dtype=np.int64).ravel()
    percent_mt = np.divide(n_mt, n_counts, out=np.zeros(len(n_counts), dtype=float), where=n_counts > 0) * 100
    a.obs["nCount_RNA"] = n_counts
    a.obs["nFeature_RNA"] = n_genes
    a.obs["percent.mt"] = percent_mt
    a.obs["qc_pass_umi"] = n_counts >= 1000
    a.obs["qc_pass_genes"] = n_genes >= 500
    a.obs["qc_pass_mt"] = percent_mt <= 20.0
    a.obs["qc_pass_author"] = (
        a.obs["qc_pass_umi"] & a.obs["qc_pass_genes"] & a.obs["qc_pass_mt"]
    )
    return int(mito.sum())


~~~

## GSE213567 — 01_build_raw_h5ad_qc.py

Verified archive source, lines 101–107.

~~~python
qc_pass_author_numeric = (
    (n_counts >= 250)
    & (n_counts <= 30000)
    & (n_features >= 250)
    & (n_features <= 5000)
    & (pct_mt < 5)
)
~~~

## GSE213567 — 04_scDblFinder_review.R

Verified archive source, lines 94–99.

~~~r
sce <- scDblFinder::scDblFinder(
  sce,
  clusters=FALSE,
  dbr=0.008 * (ncol(sce) / 1000),
  BPPARAM=BiocParallel::SerialParam()
)
~~~

## GSE249625 — 04_scDblFinder_review.R

Verified archive source, lines 89–94.

~~~r
sce <- scDblFinder::scDblFinder(
  sce,
  clusters=FALSE,
  dbr=expected_dbr,
  BPPARAM=BiocParallel::SerialParam()
)
~~~

## GSE280631 — 06_scDblFinder_review.R

Verified archive source, lines 178–183.

~~~r
sce <- scDblFinder::scDblFinder(
    sce,
    clusters = FALSE,
    dbr = dbr_value,
    BPPARAM = BiocParallel::SerialParam()
)
~~~

## GSE307774 — 05_BPNA_scDblFinder_review.R

Verified archive source, lines 92–97.

~~~r
sce <- scDblFinder::scDblFinder(
  sce,
  clusters = FALSE,
  dbr = dbr,
  BPPARAM = BiocParallel::SerialParam()
)
~~~

## CT26 — DoubletFinder call

01qc_r.ipynb, cell 67 (zero-based), In[69], an example preparation of the three authorised shNC inputs.

~~~r
set.seed(1234)

nc1_df <- DoubletFinder::doubletFinder(
  seu = nc1,
  PCs = pcs_use,
  pN = 0.25,
  pK = best_pK_nc1,
  nExp = nExp_poi_nc1,
  reuse.pANN = NULL,
  sct = FALSE
)
~~~

## MC38 — Selection of the archived sham stratum

04seurat_interg.ipynb, cell 7 (zero-based), In[9]. This source used a previously processed Seurat object. Original raw QC and doublet decisions for that exact object are unbound.

~~~r
mc38_sham <- subset(mc38_sham, group == "Sham")
~~~

## GSE253907 — Flox numeric selection

QC_GSE253907_Flox.py, lines 106–110, on the selected Flox preparation. Final freeze validation separately requires saved scDblFinder singlet calls.

~~~python
keep_genes = genes > 200
keep_mt = a.obs["percent.mt"].to_numpy() < 25
keep_umi = umi > 0

keep = keep_genes & keep_mt & keep_umi
~~~
