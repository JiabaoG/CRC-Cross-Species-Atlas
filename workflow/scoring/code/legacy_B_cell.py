import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import sparse
from scipy.stats import rankdata
from tqdm.auto import tqdm

def rank1500_and_detection(X_csr, membership, denominator, top=1500):
    """Exactly mirror the mouse P6B average-tie, nonzero-only rank1500 formula."""
    assert sparse.isspmatrix_csr(X_csr)
    X_csr.sum_duplicates()
    X_csr.eliminate_zeros()
    X_csr.sort_indices()

    if X_csr.nnz and np.min(X_csr.data) < 0:
        raise RuntimeError('Negative raw expression values')
    if X_csr.nnz:
        frac_integer = np.mean(np.abs(X_csr.data.astype(np.float64) - np.rint(X_csr.data)) < 1e-6)
        if frac_integer < .999:
            raise RuntimeError(f'Not counts-like: integer fraction={frac_integer:.5f}')

    nnz_per_cell = np.diff(X_csr.indptr).astype(int)
    w = np.zeros(X_csr.nnz, dtype=np.float32)
    n_weighted = np.zeros(X_csr.shape[0], dtype=int)
    for i in range(X_csr.shape[0]):
        a, b = X_csr.indptr[i], X_csr.indptr[i + 1]
        values = X_csr.data[a:b].astype(np.float64)
        if values.size == 0:
            continue
        ranks = rankdata(-values, method='average')
        weights = np.maximum((top - ranks + 1.0) / top, 0.0)
        w[a:b] = weights.astype(np.float32)
        n_weighted[i] = int((weights > 0).sum())

    R = sparse.csr_matrix((w, X_csr.indices.copy(), X_csr.indptr.copy()),
                          shape=X_csr.shape, dtype=np.float32)
    scores = (R @ membership).toarray() / denominator[None, :]

    D = X_csr.copy()
    D.data = np.ones(D.nnz, dtype=np.float32)
    n_detected = (D @ membership).toarray()
    return scores, n_detected, nnz_per_cell, n_weighted
