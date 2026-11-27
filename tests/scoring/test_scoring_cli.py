"""Exercise the bundled scoring contracts and roster binding with synthetic inputs."""
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse

MODULE = Path(__file__).resolve().parents[2] / "workflow" / "scoring"
sys.path.insert(0, str(MODULE / "code"))
from recompute_gep import digest_sequence, fixed_rz, table


LABELS = {
    "TAM": ("Myeloid", "Macrophage"),
    "Fibroblast": ("Stromal", "Fibroblast"),
    "Epithelial": ("Epithelial", "Synthetic epithelial"),
    "T_cell": ("T_NK", "Treg"),
    "B_cell": ("B_cell", "GC-like B"),
    "Endothelial": ("Endothelial", "Synthetic endothelial"),
}


ROSTER_FIELDS = (
    "atlas_row_0based", "cell_id", "dataset_uid", "sample_uid", "model_uid",
    "tissue_status", "major_cell_type", "detailed_cell_type",
)


def roster_digest(rows):
    content = b"".join(
        json.dumps(
            [str(row[field]) for field in ROSTER_FIELDS],
            ensure_ascii=False, separators=(",", ":"),
        ).encode("utf-8") + b"\n"
        for row in rows
    )
    return hashlib.sha256(content).hexdigest()


def write_synthetic_fixture(root, *, equal_sample_sizes=False):
    lock = json.loads((MODULE / "config/frozen_contract.json").read_text())
    lock["validation_expected_sha256"] = {}
    resource = root / "resource"
    file_catalogue = {}

    def write_resource(key, rows):
        path = resource / key
        path.parent.mkdir(parents=True, exist_ok=True)
        table(path, rows)
        file_catalogue[key] = hashlib.sha256(path.read_bytes()).hexdigest()

    mouse_genes = [f"SYNTH_MOUSE_GENE_{i:02d}" for i in range(50)]
    human_genes = [f"SYNTH_HUMAN_GENE_{i:02d}" for i in range(50)]
    feature_ids = [f"SYNTH_FEATURE_{i:02d}" for i in range(50)]
    write_resource(lock["feature_axis"], [
        dict(feature_index_0based=i, gene_id=feature, gene_symbol=gene)
        for i, (feature, gene) in enumerate(zip(feature_ids, mouse_genes))
    ])

    background = [dict(mouse_gene=m, human_gene=h, pair_id=f"SYNTH_PAIR_{i:02d}")
                  for i, (m, h) in enumerate(zip(mouse_genes, human_genes))]
    index_hash = hashlib.sha256(json.dumps(list(range(50)), separators=(",", ":")).encode()).hexdigest()
    membership, references, sizes = [], [], {}
    for lineage, details in lock["lineages"].items():
        details["background_size"] = len(background)
        details["background_feature_indices_SHA256"] = index_hash
        details["score_version"] = "SYNTHETIC"
        write_resource(details["background"], background)
        effective = []
        for gep in details["programmes"]:
            # Twenty-three synthetic programmes use 39 effective members and
            # seven use 38, satisfying the scoring driver's frozen grid check.
            n_members = 39 if len(sizes) < 23 else 38
            sizes[(lineage, gep)] = n_members
            references.append(dict(lineage=lineage, GEP=gep, raw_version="SYNTHETIC",
                                   human_reference_median=0, robust_scale=2))
            for i, pair in enumerate(background):
                included = i < n_members
                membership.append(dict(lineage=lineage, GEP=gep, rank=i+1,
                                       human_gene=pair["human_gene"], mouse_gene=pair["mouse_gene"],
                                       in_current_effective_signature=included,
                                       not_retained_reason="" if included else "SYNTHETIC_EXCLUDED"))
                if included:
                    effective.append(dict(GEP=gep, rank=i+1, signature_gene_weight="EQUAL",
                                          max_rank=lock["rank_cutoff"], **pair))
        write_resource(details["signatures"], effective)

    write_resource(lock["references"], references)
    write_resource(lock["top50_membership"], membership)
    write_resource(lock["model_mapping"], [
        dict(model_uid="SYNTH_MODEL", dataset_uid="SYNTH_DATASET", sample_records=2),
    ])

    sample_defs = {
        "SYNTH_SAMPLE_A": {lineage: 10 for lineage in LABELS},
        "SYNTH_SAMPLE_B": {"TAM": 1, "Epithelial": 1},
    }
    if equal_sample_sizes:
        sample_defs["SYNTH_SAMPLE_B"] = sample_defs["SYNTH_SAMPLE_A"].copy()
    cells, samples, unfiltered_cells, expression = [], [], [], []
    for sample, cell_counts in sample_defs.items():
        sample_keys = dict(sample_uid=sample, dataset_uid="SYNTH_DATASET", model_uid="SYNTH_MODEL",
                           tissue_status="Tumor")
        samples.append(dict(n_retained_cells=sum(cell_counts.values()), **sample_keys))
        for lineage, n_cells in cell_counts.items():
            for _ in range(n_cells):
                major, detailed = LABELS[lineage]
                cell_index = len(cells)
                cells.append(f"SYNTH_CELL_{cell_index:03d}")
                unfiltered_cells.append(dict(atlas_row_0based=cell_index, cell_id=cells[-1],
                                             major_cell_type=major, detailed_cell_type=detailed,
                                             **sample_keys))
                counts = np.zeros(len(background), dtype=np.int32)
                if sample == "SYNTH_SAMPLE_A" or lineage == "TAM":
                    counts[0] = 5  # One detected member at rank 1.
                expression.append(counts)

    write_resource(lock["sample_metadata"], samples)
    table(root / "unfiltered_cells.tsv", unfiltered_cells)
    matrix = sparse.csr_matrix(expression)
    with h5py.File(root / "counts.h5ad", "w") as handle:
        for label, axis in [("obs", cells), ("var", feature_ids)]:
            group = handle.create_group(label)
            group.attrs["_index"] = "axis_id"
            group.create_dataset("axis_id", data=axis, dtype=h5py.string_dtype())
        raw = handle.create_group("X")
        raw.attrs["encoding-type"] = "csr_matrix"
        raw.attrs["shape"] = matrix.shape
        for array in ("data", "indices", "indptr"):
            raw.create_dataset(array, data=getattr(matrix, array))

    lock["frozen_files_sha256"] = file_catalogue
    lock["matrix_shape"] = list(matrix.shape)
    lock["matrix_file_bytes"] = (root / "counts.h5ad").stat().st_size
    lock["matrix_SHA256_historical"] = hashlib.sha256((root / "counts.h5ad").read_bytes()).hexdigest()
    lock["ordered_obs_SHA256_historical"] = digest_sequence(cells)
    lock["ordered_var_SHA256_historical"] = digest_sequence(feature_ids)
    lock["authoritative_roster_sha256"] = roster_digest(unfiltered_cells)
    contract = root / "contract.json"
    contract.write_text(json.dumps(lock), encoding="utf-8")

    # Run the real CLI from a temporary installation whose bundled lock
    # is generated from synthetic data. Production locks remain untouched.
    installed = root / "scoring_package"
    shutil.copytree(MODULE / "code", installed / "code",
                    ignore=shutil.ignore_patterns("__pycache__", ".DS_Store"))
    config = installed / "config"
    config.mkdir()
    shutil.copyfile(contract, config / "frozen_contract.json")
    alternate = contract.read_bytes() + b"\n"
    (root / "fixture_master_contract.json").write_bytes(alternate)
    (config / "standardised_master_contract.json").write_bytes(alternate)
    return sizes


def read_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def invoke(script, directory, arguments, *, package=None):
    package = package if package is not None else directory / "scoring_package"
    return subprocess.run(
        [sys.executable, str(package / "code" / script), *arguments],
        cwd=directory, text=True, capture_output=True, check=False,
    )


def prepare_arguments(output="input", *, atlas_roster="unfiltered_cells.tsv", lock="contract.json"):
    return [
        "--resource", "resource", "--atlas-roster", atlas_roster,
        "--lock", lock, "--model-uid", "SYNTH_MODEL", "--out", output,
    ]


def score_arguments(output="scores", *, cells="input/mouse_cells.tsv.gz",
                    samples="input/mouse_samples.tsv",
                    atlas_roster="unfiltered_cells.tsv", lock="contract.json",
                    verify_counts=True):
    args = [
        "--resource", "resource", "--lock", lock, "--atlas-roster", atlas_roster,
        "--counts", "counts.h5ad", "--cells", cells,
        "--samples", samples, "--out", output,
        "--chunk-rows", "3",
    ]
    if verify_counts:
        args.append("--verify-counts-sha")
    return args


class SyntheticScoringTest(unittest.TestCase):
    def test_complete_records_to_gep_models(self):
        with tempfile.TemporaryDirectory(prefix="synthetic_scoring_") as work:
            root = Path(work)
            programme_sizes = write_synthetic_fixture(root)
            prepare = invoke("prepare_mouse_inputs.py", root, prepare_arguments())
            self.assertEqual(prepare.returncode, 0, prepare.stderr)
            scored = invoke("recompute_gep.py", root, score_arguments())
            self.assertEqual(scored.returncode, 0, scored.stderr)

            receipt = json.loads((root / "scores/run_receipt.json").read_text())
            self.assertEqual(receipt["counts_validation"], "FULL_SHA256_VERIFIED")
            self.assertEqual(receipt["full_counts_SHA256_checked"],
                             hashlib.sha256((root / "counts.h5ad").read_bytes()).hexdigest())
            self.assertEqual(receipt["sample_records"], 2)
            self.assertEqual(receipt["roster_cells"], 62)
            self.assertEqual(receipt["sample_gep_positions"], 60)
            self.assertEqual(receipt["finite_sample_scores"], 34)
            self.assertEqual(receipt["finite_model_scores"], 30)
            self.assertEqual(receipt["scored_cells_by_lineage"],
                             {name: 11 if name in {"Epithelial", "TAM"} else 10 for name in LABELS})
            sample_rows = read_rows(root / "scores/sample_scores.tsv")
            for row in sample_rows:
                lineage = row["lineage"]
                expected_raw = 1 / programme_sizes[lineage, row["GEP"]]
                if row["sample_uid"] == "SYNTH_SAMPLE_A":
                    self.assertEqual(row["calibration_status"], "AVAILABLE")
                    self.assertTrue(math.isclose(float(row["raw_score"]), expected_raw, abs_tol=1e-8))
                    self.assertTrue(math.isclose(float(row["calibrated_score"]), expected_raw/2, abs_tol=1e-8))
                elif lineage == "Epithelial":
                    self.assertEqual(row["calibrated_true_zero"], "True")
                    self.assertEqual(float(row["calibrated_score"]), 0.0)
                elif lineage == "TAM":
                    self.assertEqual(row["calibration_status"], "BELOW_TECHNICAL_COUNT_GATE")
                    self.assertTrue(math.isclose(float(row["raw_score"]), expected_raw, abs_tol=1e-8))
                    self.assertEqual(row["calibrated_score"], "NA")
                else:
                    self.assertEqual(row["calibration_status"], "NO_SCORED_LINEAGE_RECORD")
                    self.assertEqual(row["raw_score"], "NA")

            for row in read_rows(root / "scores/model_summary.tsv"):
                lineage = row["lineage"]
                n_members = programme_sizes[lineage, row["GEP"]]
                self.assertEqual(row["complete_model_scope"], "True")
                self.assertEqual(int(row["n_sample_records_available"]), 2 if lineage == "Epithelial" else 1)
                expected = 1 / (n_members * (4 if lineage == "Epithelial" else 2))
                self.assertTrue(math.isclose(float(row["model_median_all_available_samples"]),
                                             expected, abs_tol=1e-8))
            coverage = read_rows(root / "scores/signature_feature_matching.tsv")
            self.assertEqual(len(coverage), 1500)
            self.assertEqual(sum(r["in_effective_signature"] == "True" for r in coverage), 1163)

            structure_only = invoke("recompute_gep.py", root, score_arguments(
                "structure_only", lock="fixture_master_contract.json", verify_counts=False,
            ))
            self.assertEqual(structure_only.returncode, 0, structure_only.stderr)
            structure_receipt = json.loads((root / "structure_only/run_receipt.json").read_text())
            self.assertEqual(structure_receipt["counts_validation"], "STRUCTURE_ONLY")
            self.assertIsNone(structure_receipt["full_counts_SHA256_checked"])
            for filename in ("cell_scores.tsv.gz", "sample_scores.tsv", "model_summary.tsv"):
                self.assertEqual(read_rows(root / "scores" / filename),
                                 read_rows(root / "structure_only" / filename))

            # Alter a generated reference after the lock has been established.
            lock = json.loads((root / "contract.json").read_text())
            path = root / "resource" / lock["references"]
            with path.open("a", encoding="utf-8") as handle:
                handle.write("\n")
            rejected = invoke("recompute_gep.py", root, score_arguments("must_not_exist"))
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn("Frozen input checksum mismatch", rejected.stderr)
            self.assertFalse((root / "must_not_exist").exists())


class SyntheticRosterBindingTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = tempfile.TemporaryDirectory(prefix="synthetic_roster_binding_")
        cls.addClassCleanup(work.cleanup)
        cls.root = Path(work.name)
        write_synthetic_fixture(cls.root, equal_sample_sizes=True)
        prepare = invoke("prepare_mouse_inputs.py", cls.root, prepare_arguments())
        if prepare.returncode:
            raise RuntimeError(prepare.stderr)

    def setUp(self):
        self.cells = read_rows(self.root / "input/mouse_cells.tsv.gz")
        self.samples = read_rows(self.root / "input/mouse_samples.tsv")

    def assert_rejected(self, result, output, error):
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(error, result.stderr)
        self.assertFalse((self.root / output / "run_receipt.json").exists())

    def assert_roster_rejected(self, error):
        input_name = f"{self._testMethodName}.tsv"
        output = f"{self._testMethodName}_scores"
        table(self.root / input_name, self.cells)
        scored = invoke("recompute_gep.py", self.root, score_arguments(output, cells=input_name))
        self.assert_rejected(scored, output, error)

    def test_valid_selected_sample_excludes_unselected_sample(self):
        prepared = invoke("prepare_mouse_inputs.py", self.root, [
            "--resource", "resource", "--atlas-roster", "unfiltered_cells.tsv",
            "--lock", "contract.json", "--sample-uid", "SYNTH_SAMPLE_B", "--out", "one_sample",
        ])
        self.assertEqual(prepared.returncode, 0, prepared.stderr)
        scored = invoke("recompute_gep.py", self.root, score_arguments(
            "one_sample_scores", cells="one_sample/mouse_cells.tsv.gz",
            samples="one_sample/mouse_samples.tsv",
        ))
        self.assertEqual(scored.returncode, 0, scored.stderr)
        receipt = json.loads((self.root / "one_sample_scores/run_receipt.json").read_text())
        self.assertEqual(receipt["sample_records"], 1)
        self.assertEqual(receipt["roster_cells"], 60)
        self.assertEqual(receipt["sample_gep_positions"], 30)

    def test_release_commands_reject_caller_generated_fixture_lock(self):
        prepare = invoke("prepare_mouse_inputs.py", self.root, prepare_arguments(
            "fixture_lock_release_prepare",
        ), package=MODULE)
        self.assert_rejected(prepare, "fixture_lock_release_prepare",
                             "Input contract is not an approved bundled lock")
        self.assertFalse((self.root / "fixture_lock_release_prepare" / "mouse_cells.tsv.gz").exists())
        scored = invoke("recompute_gep.py", self.root, score_arguments(
            "fixture_lock_release_scores",
        ), package=MODULE)
        self.assert_rejected(scored, "fixture_lock_release_scores",
                             "Input contract is not an approved bundled lock")

    def test_equal_sized_sample_swap_with_matching_group_keys_is_rejected(self):
        self.assertEqual(len({sample["n_retained_cells"] for sample in self.samples}), 1)
        a, b = self.samples
        swapped = {a["sample_uid"]: b, b["sample_uid"]: a}
        for cell in self.cells:
            new_sample = swapped[cell["sample_uid"]]
            cell["sample_uid"] = new_sample["sample_uid"]
            cell["sample_group_key"] = new_sample["sample_group_key"]
        self.assert_roster_rejected("Scoring roster differs from authoritative cell fields")

    def test_coherently_forged_annotation_and_lineage_is_rejected(self):
        cell = next(row for row in self.cells if row["projection_cell_lineage"] == "TAM")
        cell["major_cell_type"], cell["detailed_cell_type"] = LABELS["B_cell"]
        cell["projection_cell_lineage"] = "B_cell"
        self.assert_roster_rejected("Scoring roster differs from authoritative cell fields")

    def test_missing_cell_is_rejected(self):
        self.cells.pop()
        self.assert_roster_rejected("Incomplete cell roster")

    def test_duplicate_cell_is_rejected(self):
        self.cells[-1] = self.cells[-2].copy()
        self.assert_roster_rejected("Duplicate roster cell ID")

    def test_wrong_cell_row_is_rejected(self):
        rows = self.cells[:2]
        rows[0]["atlas_row_0based"], rows[1]["atlas_row_0based"] = (
            rows[1]["atlas_row_0based"], rows[0]["atlas_row_0based"],
        )
        self.assert_roster_rejected("Scoring roster differs from authoritative cell fields")

    def test_replaced_cell_id_with_same_sample_count_is_rejected(self):
        self.cells[0]["cell_id"] = "SYNTH_CELL_FORGED"
        self.assert_roster_rejected("Scoring roster does not contain the exact authoritative cell set")

    def test_tampered_authority_is_rejected_by_both_commands(self):
        authority = read_rows(self.root / "unfiltered_cells.tsv")
        authority[0]["major_cell_type"], authority[0]["detailed_cell_type"] = LABELS["B_cell"]
        table(self.root / "altered_authority.tsv", authority)
        prepare = invoke("prepare_mouse_inputs.py", self.root, prepare_arguments(
            "bad_authority_prepare", atlas_roster="altered_authority.tsv",
        ))
        self.assert_rejected(prepare, "bad_authority_prepare", "Authoritative roster SHA256 mismatch")
        self.assertFalse((self.root / "bad_authority_prepare" / "mouse_cells.tsv.gz").exists())
        scored = invoke("recompute_gep.py", self.root, score_arguments(
            "bad_authority_scores", atlas_roster="altered_authority.tsv",
        ))
        self.assert_rejected(scored, "bad_authority_scores", "Authoritative roster SHA256 mismatch")

    def test_attacker_lock_with_recomputed_authority_digest_is_rejected(self):
        authority = read_rows(self.root / "unfiltered_cells.tsv")
        authority[0]["major_cell_type"], authority[0]["detailed_cell_type"] = LABELS["B_cell"]
        table(self.root / "self_locked_authority.tsv", authority)
        lock = json.loads((self.root / "contract.json").read_text(encoding="utf-8"))
        lock["authoritative_roster_sha256"] = roster_digest(authority)
        (self.root / "self_lock.json").write_text(json.dumps(lock), encoding="utf-8")
        prepare = invoke("prepare_mouse_inputs.py", self.root, prepare_arguments(
            "bad_self_lock_prepare", atlas_roster="self_locked_authority.tsv", lock="self_lock.json",
        ))
        self.assert_rejected(prepare, "bad_self_lock_prepare", "Input contract is not an approved bundled lock")
        self.assertFalse((self.root / "bad_self_lock_prepare" / "mouse_cells.tsv.gz").exists())
        scored = invoke("recompute_gep.py", self.root, score_arguments(
            "bad_self_lock_scores", atlas_roster="self_locked_authority.tsv", lock="self_lock.json",
        ))
        self.assert_rejected(scored, "bad_self_lock_scores", "Input contract is not an approved bundled lock")


class FixedRzTest(unittest.TestCase):
    def test_nonfinite_calibrated_score_is_not_available(self):
        for raw, center, scale in (
            (1.0, 0.0, math.ulp(0.0)),
            (sys.float_info.max, -sys.float_info.max, 1.0),
        ):
            with self.subTest(raw=raw, center=center, scale=scale):
                reference = dict(human_reference_median=center, robust_scale=scale)
                self.assertEqual(fixed_rz(raw, 10, 10, reference),
                                 (None, "NONFINITE_CALIBRATED_SCORE"))

    def test_finite_score_zero_and_existing_reasons_are_preserved(self):
        reference = dict(human_reference_median=0.5, robust_scale=0.25)
        self.assertEqual(fixed_rz(1.0, 10, 10, reference), (2.0, "AVAILABLE"))
        self.assertEqual(fixed_rz(0.5, 10, 10, reference), (0.0, "AVAILABLE"))
        self.assertEqual(fixed_rz(None, 0, 10, reference), (None, "NO_SCORED_LINEAGE_RECORD"))
        self.assertEqual(fixed_rz(1.0, 9, 10, reference), (None, "BELOW_TECHNICAL_COUNT_GATE"))
        self.assertEqual(fixed_rz(float("inf"), 10, 10, reference), (None, "NONFINITE_RAW_SCORE"))
        reference["robust_scale"] = 0.0
        self.assertEqual(fixed_rz(1.0, 10, 10, reference), (None, "INVALID_HUMAN_REFERENCE_SCALE"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
