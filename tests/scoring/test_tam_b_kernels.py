"""Small deterministic checks of cutoff ties, native output dtype and mutation safety."""

import math
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scoring" / "code"))
from tam_b import score_b, score_tam


class TestFrozenTieHandling(unittest.TestCase):
    def setUp(self):
        # 1,498 positive counts of 3, four tied counts of 2 at ranks 1499–1502,
        # one positive count outside the window, and one absent signature member.
        self.counts = sparse.csr_matrix(np.r_[np.full(1498, 3), [2] * 4, 1, 0][None, :])
        self.signatures = {"GEP3": np.array([1498, 1503]), "GEP1": np.array([1501])}

    def test_boundary_tie_and_fixed_denominator(self):
        # TAM includes two zero rank contributions in the tied-group mean.
        tam_gene = math.fsum([2 / 1500, 1 / 1500, 0, 0]) / 4
        # B-cell applies the cutoff function after calculating the average rank.
        b_gene = (1501 - 1500.5) / 1500
        expected_tam = np.array([[tam_gene / 2, tam_gene]], dtype=np.float32)
        expected_b = np.array([[b_gene / 2, b_gene]], dtype=np.float32)
        observed_tam = score_tam(self.counts, self.signatures)
        observed_b = score_b(self.counts, self.signatures)
        np.testing.assert_array_equal(observed_tam, expected_tam)
        np.testing.assert_array_equal(observed_b, expected_b)
        self.assertEqual(observed_tam.dtype, np.dtype("float32"))
        self.assertEqual(observed_b.dtype, np.dtype("float32"))
        self.assertTrue(np.all(observed_tam > observed_b))

    def test_noncanonical_input_and_zero_are_preserved(self):
        x = sparse.csr_matrix(
            (
                np.array([1.0, 1.0, 0.0, 2.0], dtype=np.float32),
                np.array([1, 1, 2, 0]),
                np.array([0, 4, 4]),
            ),
            shape=(2, 3),
        )
        reference = sparse.csr_matrix([[2, 2, 0], [0, 0, 0]])
        raw = (x.data.copy(), x.indices.copy(), x.indptr.copy())
        for scorer in (score_tam, score_b):
            sig = {"GEP1": [1, 2]}
            actual = scorer(x, sig)
            np.testing.assert_array_equal(actual, scorer(reference, sig))
            self.assertEqual(actual[1, 0], 0)
            for observed, expected in zip((x.data, x.indices, x.indptr), raw):
                np.testing.assert_array_equal(observed, expected)


if __name__ == "__main__":
    unittest.main(verbosity=2)
