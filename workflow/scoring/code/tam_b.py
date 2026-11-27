"""Adapters for the two original production kernels on an ordered background."""

from collections.abc import Mapping

import numpy as np
from scipy import sparse

from legacy_B_cell import rank1500_and_detection
from legacy_TAM_tieaware import score_tam_tieaware


TOP_RANK = 1500


def score_tam(matrix_csr: sparse.csr_matrix, signatures: Mapping[str, np.ndarray]) -> np.ndarray:
    """Return cell × programme float32 raw scores in signature mapping order."""
    return score_tam_tieaware(matrix_csr, signatures, max_rank=TOP_RANK)


def score_b(matrix_csr: sparse.csr_matrix, signatures: Mapping[str, np.ndarray]) -> np.ndarray:
    """Return cell × programme float32 raw scores, preserving the P6B rank kernel."""
    if not signatures:
        raise ValueError("B-cell signature catalogue is empty")

    # Original projection uses float32 membership and a fixed float32 denominator.
    membership = np.zeros((matrix_csr.shape[1], len(signatures)), dtype=np.float32)
    denominator = np.empty(len(signatures), dtype=np.float32)
    for column, (programme, values) in enumerate(signatures.items()):
        indices = np.asarray(values)
        if (
            indices.ndim != 1
            or indices.dtype.kind not in "iu"
            or not indices.size
            or np.any(indices < 0)
            or np.any(indices >= matrix_csr.shape[1])
            or np.unique(indices).size != indices.size
        ):
            raise ValueError(f"Invalid fixed signature indices for B-cell {programme}")
        membership[indices, column] = 1
        denominator[column] = indices.size

    # The producer coalesces, eliminates explicit zeros and sorts this private copy.
    counts = sparse.csr_matrix(matrix_csr, copy=True)
    scores, _, _, _ = rank1500_and_detection(
        counts, sparse.csr_matrix(membership), denominator, top=TOP_RANK
    )
    if not np.all(np.isfinite(scores)) or np.any((scores < 0) | (scores > 1 + 1e-6)):
        raise ArithmeticError("Invalid B-cell score output")
    return scores
