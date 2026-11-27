"""Test the orthologue CLI with invented symbols and homology classes."""
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


METHOD = (Path(__file__).resolve().parents[2] /
          "workflow/orthology/production/build_strict_mgi_background.py")


class TestSyntheticStrictHomology(unittest.TestCase):
    def test_ambiguity_is_checked_before_feature_filtering(self):
        with tempfile.TemporaryDirectory(prefix="crc_synthetic_orthology_") as work:
            root = Path(work)
            # Unique A, F and E. D has two partners. U and V share a mouse partner.
            cases = [("C1", "A", "a"), ("C2", "D", "d"), ("C3", "D", "d_extra"),
                     ("C4", "U", "u"), ("C5", "V", "u"), ("C6", "F", "f"),
                     ("C7", "E", "e"), ("C8", "A", "a")]
            rows = ["DB Class Key\tCommon Organism Name\tSymbol"]
            for group, human, mouse in cases:
                rows.extend([f"{group}\thuman\t{human}", f"{group}\tmouse, laboratory\t{mouse}"])
            (root / "homology.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
            (root / "h.tsv").write_text("gene_symbol\nA\nD\nU\nHIST_F\nE\n", encoding="utf-8")
            (root / "m.tsv").write_text("gene_symbol\na\nd\nu\nf\n", encoding="utf-8")
            (root / "i.tsv").write_text("gene_symbol\na\nd\nu\nf\ne\n", encoding="utf-8")
            (root / "alias.tsv").write_text("historical_human_symbol\tcurrent_human_symbol\nHIST_F\tF\n")
            digest = hashlib.sha256((root / "homology.tsv").read_bytes()).hexdigest()
            command = [sys.executable, str(METHOD), "--mgi-report", "homology.tsv",
                       "--human-features", "h.tsv", "--mouse-features", "m.tsv", "--mouse-intersection", "i.tsv",
                       "--approved-human-aliases", "alias.tsv"]
            run = subprocess.run([*command, "--out", "results", "--mgi-report-sha256", digest],
                                 cwd=root, capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            report = json.loads((root / "results/receipt.json").read_text())
            self.assertEqual(report["all_unique_symbol_pairs"], 7)
            self.assertEqual(report["global_unique_one2one_pairs"], 3)
            self.assertEqual(report["exact_feature_filtered_pairs"], 2)
            with (root / "results/matched_ranking_background.tsv").open(newline="") as handle:
                pairs = [(row["human_gene_in_object"], row["mouse_gene"])
                         for row in csv.DictReader(handle, delimiter="\t")]
            self.assertEqual(pairs, [("A", "a"), ("HIST_F", "f")])

            bad = subprocess.run([*command, "--out", "rejected", "--mgi-report-sha256", "0" * 64],
                                 cwd=root, capture_output=True, text=True)
            self.assertNotEqual(bad.returncode, 0)
            self.assertIn("Supplied MGI report SHA256 does not match", bad.stderr)
            self.assertFalse((root / "rejected").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
