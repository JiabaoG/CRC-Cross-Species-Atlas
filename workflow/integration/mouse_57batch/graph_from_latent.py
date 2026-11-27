#!/usr/bin/env python3
"""Build the documented full-mouse neighbour graph/UMAP from an existing latent."""

import argparse
import csv
from pathlib import Path


def downstream_graph(latent_path, cell_ids_path, output, *, expected_cells=315460):
    import anndata as ad
    import numpy as np
    import scanpy as sc

    with cell_ids_path.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "cell_id" not in (reader.fieldnames or []):
            raise ValueError("Expected a cell_id column in the ordered roster")
        expected_ids = [row["cell_id"] for row in reader]
    if len(expected_ids) != expected_cells or len(set(expected_ids)) != expected_cells:
        raise ValueError("Roster count or uniqueness does not match input contract")
    if output.exists():
        raise FileExistsError(output)
    latent_file = sc.read_h5ad(latent_path, backed="r")
    try:
        if list(latent_file.obs_names) != expected_ids:
            raise ValueError("Latent rows do not match the ordered frozen roster")
        latent = np.asarray(latent_file.obsm["X_scVI"], dtype=np.float32).copy()
        if latent.shape != (expected_cells, 30) or not np.isfinite(latent).all():
            raise ValueError("Unexpected X_scVI shape or nonfinite representation")
        # Copy only the ordered index. The graph uses no source labels or raw counts.
        mouse_ann = ad.AnnData(obs=latent_file.obs.iloc[:, :0].copy())
    finally:
        latent_file.file.close()
    mouse_ann.obsm["X_scVI"] = latent

    # muscvi_1104.ipynb C10/In[11] and C45/In[46].
    sc.pp.neighbors(
        mouse_ann, use_rep="X_scVI", n_neighbors=40, metric="cosine", random_state=0
    )
    sc.tl.umap(
        mouse_ann, min_dist=0.5, spread=1.0, init_pos="spectral", random_state=0
    )
    xy = np.asarray(mouse_ann.obsm["X_umap"])
    if xy.shape != (expected_cells, 2) or not np.isfinite(xy).all():
        raise ValueError("Unexpected or nonfinite UMAP coordinates")
    mouse_ann.write_h5ad(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--latent-h5ad", type=Path, required=True)
    parser.add_argument("--ordered-cells", type=Path, required=True, help="Approved TSV with cell_id")
    parser.add_argument("--output", type=Path, required=True, help="New graph-only H5AD")
    args = parser.parse_args()
    downstream_graph(args.latent_h5ad, args.ordered_cells, args.output)


if __name__ == "__main__":
    main()
