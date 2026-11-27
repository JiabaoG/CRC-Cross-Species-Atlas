"""Mouse RC2 rank scoring for four lineages and 18 Primary GEPs.

Source producers: deterministic_candidate.py:14–56, projection_core.py:224–258,
and legacy_Fibroblast.py, legacy_Epithelial.py and legacy_T_cell.py. This port
keeps the individual Mouse numerical kernels and their float32 output.
"""

import numpy as np
from scipy import sparse

RANK_CUTOFF = 1500
LINEAGES = ('Fibroblast', 'Epithelial', 'T_cell', 'Endothelial')


def canonical_counts(matrix):
    """Copy integer counts into sorted positive CSR on the frozen background axis."""
    if not sparse.issparse(matrix) or matrix.format not in {'csr', 'csc', 'coo'}:
        raise ValueError('RC2 expects sparse CSR, CSC or COO counts')
    entries = np.asarray(matrix.data)
    if not (np.isfinite(entries).all() and (entries >= 0).all() and
            np.equal(entries, np.rint(entries)).all()):
        raise ValueError('RC2 counts must be finite, nonnegative integers')
    # The producer checks the block total before summing duplicate coordinates.
    if sum(int(entry) for entry in entries) > np.iinfo(np.int64).max:
        raise ValueError('RC2 block exceeds the exact int64 count bound')
    counts = matrix.astype(np.int64, copy=True).tocsr(copy=True)
    counts.sum_duplicates()
    counts.eliminate_zeros()
    counts.sort_indices()
    if not counts.has_canonical_format or not (counts.data > 0).all():
        raise ValueError('RC2 could not canonicalize sparse counts')
    return counts


def score_cells(lineage, matrix_csr, signatures):
    """Return float32 cell × GEP scores in signature mapping insertion order.

    ``matrix_csr`` columns must already follow the full ordered positive-rank
    background of this lineage. ``signatures`` maps a GEP ID to its unique,
    zero-based effective signature positions on that background. The caller
    validates these identifiers and positions against the frozen manifests.
    """
    if lineage not in LINEAGES:
        raise ValueError(f'Not a Mouse RC2 lineage: {lineage}')
    if not signatures:
        raise ValueError('No RC2 frozen signatures supplied')
    counts = canonical_counts(matrix_csr)
    member_by_gene = {}
    den = np.empty(len(signatures), dtype=np.float32)
    for program, (name, positions) in enumerate(signatures.items()):
        idx = np.asarray(positions)
        if (idx.ndim != 1 or idx.dtype.kind not in 'iu' or len(idx) == 0 or
                len(np.unique(idx)) != len(idx) or (idx < 0).any() or
                (idx >= counts.shape[1]).any()):
            raise ValueError(f'Invalid effective signature positions for {name}')
        for col in idx:
            member_by_gene.setdefault(int(col), []).append(program)
        den[program] = len(idx)

    result = np.zeros((counts.shape[0], len(signatures)), dtype=np.float32)
    dot_product = lineage in {'Fibroblast', 'Epithelial'}
    if dot_product:
        membership = np.zeros((counts.shape[1], len(signatures)), dtype=np.float32)
        for col, programmes in member_by_gene.items():
            membership[col, programmes] = 1
        fibro_den = den.astype(np.int32)

    for row in range(counts.shape[0]):
        start, end = counts.indptr[row:row + 2]
        if start == end:
            continue
        cols = counts.indices[start:end]
        values = counts.data[start:end]
        if lineage == 'Endothelial':
            # Select only after ranking the entire boundary-tied group.
            order = np.lexsort((cols, -values))[:RANK_CUTOFF]
        else:
            order = np.argsort(-values, kind='stable')[:RANK_CUTOFF]
        top_cols = cols[order]
        n = len(top_cols)
        if lineage == 'Fibroblast':
            weights = ((RANK_CUTOFF - np.arange(n)) / RANK_CUTOFF).astype(np.float32)
            result[row] = weights @ membership[top_cols]
            result[row] /= fibro_den
        elif lineage == 'Epithelial':
            weights = (RANK_CUTOFF - np.arange(n, dtype=np.float32)) / float(RANK_CUTOFF)
            result[row] = (weights @ membership[top_cols]) / den
        else:
            if lineage == 'T_cell':
                ranks = np.arange(1, n + 1, dtype=np.float32)
                weights = (RANK_CUTOFF - ranks + 1) / RANK_CUTOFF
            else:
                weights = (RANK_CUTOFF - np.arange(1, n + 1) + 1) / RANK_CUTOFF
            # Preserve producer accumulation order and weight precision.
            for col, weight in zip(top_cols, weights):
                for program in member_by_gene.get(int(col), ()):
                    result[row, program] += weight
    if not dot_product:
        result = result / den[None, :]
    return result
