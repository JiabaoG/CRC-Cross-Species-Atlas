"""Synthetic regression for the recovered predicates, mapping and graph."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[2]


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


qc = load("qc", "workflow/qc/production/select_human_qc.py")
anno = load("anno", "workflow/annotation/production/apply_human_epithelial_harmonisation.py")
graph = load("graph", "workflow/integration/mouse_57batch/graph_from_latent.py")


class MetadataAndGraph(unittest.TestCase):
    def test_discovery_numeric_strict_boundaries(self):
        obs = pd.DataFrame({
            "n_genes_by_counts": [200, 201, 8999, 9000, 400],
            "pct_counts_mt": [0, 29.9, 0, 0, 30],
        })
        self.assertEqual(qc.discovery_mask(obs).tolist(), [False, True, True, False, False])

    def test_external_five_original_conditions(self):
        obs = pd.DataFrame({
            "sample_tissue": [" COLON ", "Rectum", "Colon", "Colon", "Colon", "Colon"],
            "sample_type": [" Primary Tumor ", "primary tumor", "normal", "primary tumor", "primary tumor", "primary tumor"],
            "treatment_status_before_resection": ["NAIVE", "naive", "naive", "pre-treated", "naive", "naive"],
            "dataset": ["Toy"] * 5 + ["Pelka_2021_fixture"],
            "tumor_stage_TNM_M": [" m0 ", "M0", "M0", "M0", "Mx", "M0"],
        })
        self.assertEqual(qc.external_mask(obs).tolist(), [True, False, False, False, False, False])

    def test_executed_harmonisation_keeps_source_identity_separate(self):
        obs = pd.DataFrame({
            "human_detailed_fig2_v2": ["Stem/TA-like", "Goblet-like", "BEST4+ epithelial", "T cells"],
            "human_major_v3": ["Epithelial", "Epithelial", "Epithelial", "T"],
            "source": ["human", "external", "external", "external"],
            "human_detail_source_raw": ["Other", "Cancer cell", "Normal", "Cancer cell"],
        })
        labels, identities = anno.harmonise(obs)
        self.assertEqual(labels.tolist(), ["Progenitor/TA-like", "Goblet-associated", "BEST4-like", "T cells"])
        self.assertEqual(identities.tolist(), [
            "discovery_epithelial_identity_not_assessed", "external_source_annotated_cancer",
            "external_other_epithelial_annotation", "not_applicable",
        ])
        invalid = obs.copy()
        invalid.loc[0, "human_major_v3"] = "T"
        with self.assertRaises(ValueError):
            anno.harmonise(invalid)

    def test_mouse_downstream_graph_equivalent_to_literal_calls(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            ids = [f"fixture-{i}" for i in range(60)]
            x = np.random.default_rng(19).normal(size=(60, 30)).astype(np.float32)
            adata = ad.AnnData(obs=pd.DataFrame(index=ids))
            adata.obsm["X_scVI"] = x
            adata.write_h5ad(tmp / "latent.h5ad")
            (tmp / "ordered.tsv").write_text("cell_id\n" + "\n".join(ids) + "\n")
            (tmp / "invalid.tsv").write_text("cell_id\n" + "\n".join(reversed(ids)) + "\n")
            with self.assertRaises(ValueError):
                graph.downstream_graph(tmp / "latent.h5ad", tmp / "invalid.tsv", tmp / "never.h5ad", expected_cells=60)
            graph.downstream_graph(tmp / "latent.h5ad", tmp / "ordered.tsv", tmp / "graph.h5ad", expected_cells=60)
            sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=40, metric="cosine", random_state=0)
            sc.tl.umap(adata, min_dist=0.5, spread=1.0, init_pos="spectral", random_state=0)
            observed = ad.read_h5ad(tmp / "graph.h5ad")
            self.assertEqual(list(observed.obs_names), ids)
            np.testing.assert_array_equal(observed.obsm["X_scVI"], x)
            np.testing.assert_allclose(observed.obsm["X_umap"], adata.obsm["X_umap"])
            for name in ("distances", "connectivities"):
                self.assertEqual((observed.obsp[name] != adata.obsp[name]).nnz, 0)


if __name__ == "__main__":
    unittest.main()
