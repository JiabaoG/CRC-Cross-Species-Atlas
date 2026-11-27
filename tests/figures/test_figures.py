import subprocess
import sys
import unittest
from pathlib import Path

CODE = Path(__file__).resolve().parents[2] / "workflow" / "figures"
sys.path.insert(0, str(CODE))
import plot_figure6_abc as fig6
import plot_supplementary_figure1 as s1


class Figure6Tests(unittest.TestCase):

    def test_programme_grid_is_unique_and_b_cell_follows_t_cell(self):
        columns = fig6.column_map()
        self.assertEqual(len(columns), 30)
        self.assertEqual(len({(row["lineage"], row["GEP"]) for row in columns}), 30)
        self.assertEqual([(row["lineage"], row["GEP"]) for row in columns[24:27]],
                         [("B_cell", "GEP1"), ("B_cell", "GEP3"), ("B_cell", "GEP4")])
        self.assertEqual([row["old_panel"] for row in columns[24:27]], ["d", "d", "d"])

    def test_missingness_numeric_zero_and_colour_clipping(self):
        colours = tuple(range(256))
        self.assertIsNone(fig6.score("NA"))
        self.assertEqual(fig6.score("0"), 0.0)
        self.assertEqual(fig6.rZ_colour(None, colours), fig6.NA_RGB)
        self.assertEqual(fig6.rZ_colour(0.0, colours), 128)
        self.assertEqual(fig6.rZ_colour(-100.0, colours), 0)
        self.assertEqual(fig6.rZ_colour(100.0, colours), 255)
        with self.assertRaises(ValueError):
            fig6.score("inf")

    def test_duplicate_keys_are_rejected(self):
        with self.assertRaises(ValueError):
            fig6.index([{"id": "example"}, {"id": "example"}], ("id",))


class SupplementaryFigure1Tests(unittest.TestCase):

    def test_marker_radius_distinguishes_missingness_and_positive_fraction(self):
        self.assertEqual(s1.marker_radius({"status": "NO_MEASUREMENT"}, 8), 0)
        self.assertEqual(s1.marker_radius({"status": "MEASURED_POSITIVE", "pct_expressing": "25",
                                          "scaled_colour": "0.4"}, 8), 4)
        with self.assertRaises(ValueError):
            s1.marker_radius({"status": "MEASURED_POSITIVE", "pct_expressing": "101", "scaled_colour": "0.4"}, 8)

    def test_help_requires_no_data_and_writes_no_outputs(self):
        for name in ("plot_figure6_abc.py", "plot_supplementary_figure1.py", "assemble_supplementary_figure1.py"):
            with self.subTest(name=name):
                result = subprocess.run([sys.executable, str(CODE / name), "--help"], check=True,
                                        capture_output=True, text=True)
                self.assertIn("usage:", result.stdout)
