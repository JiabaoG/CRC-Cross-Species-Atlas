#!/usr/bin/env python3
"""Compare Human CRC atlas V1 and V2 on the same retained cell identities."""

import argparse
import hashlib
import json
from pathlib import Path
from textwrap import fill

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


MAJOR = "human_major_v3"
DETAIL = "human_detailed_harmonized_v1"
SOURCE = "source"
DATASET = "dataset"
KUL5 = {"Borras_2023_KUL5_CD45Pos", "Joanito_2022_KUL5"}
DATASET_COLORS = (
    "#4477AA", "#CC6677", "#228833", "#AA3377", "#DDAA33",
    "#66CCEE", "#332288", "#BB5566", "#117733", "#999933",
    "#882255", "#DDCC77", "#44AA99", "#661100", "#6C7DA6",
    "#E5875B", "#40826D", "#AE80B7", "#9A6339", "#275E8D",
    "#BE557A", "#58A5C8", "#777777", "#BD8EBD", "#739F45",
)
N_QUERY = 3000
N_REFERENCE = 12000
K = 30
SEED = 42
METRICS = {
    "major_agreement": "Same major label",
    "detailed_agreement": "Same detailed label",
    "same_dataset": "Same dataset",
    "same_cohort": "Same cohort",
    "same_dataset_within_major": "Same dataset within major label",
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("v1-umap", "v2-umap", "annotations", "remove-ids", "palette",
                 "v2-latent", "outdir"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--v1-latent", type=Path,
                        help="Frozen V1 metadata/latent H5AD. Omit if unavailable.")
    return parser.parse_args()


def read_table(path, usecols):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=usecols)


def unique_ids(values, name):
    idx = pd.Index(values, dtype="object", name="cell_id")
    if idx.empty or idx.has_duplicates or idx.isna().any() or (idx == "").any():
        raise ValueError(f"{name} has empty, duplicate or missing cell IDs")
    return idx


def require_same_ids(observed, expected, name):
    missing = expected.difference(observed)
    excess = observed.difference(expected)
    if len(missing) or len(excess):
        raise ValueError(f"{name} roster mismatch: missing={len(missing)}, excess={len(excess)}")


def read_inputs(args):
    columns = ["cell_id", SOURCE, DATASET, MAJOR, DETAIL]
    annotation = read_table(args.annotations, columns)
    annotation.index = unique_ids(annotation.pop("cell_id"), "V1 annotation")
    if (annotation == "").any().any() or set(annotation[SOURCE]) != {"human", "external"}:
        raise ValueError("V1 annotation is missing source, dataset or frozen labels")
    if annotation[DETAIL].eq("NA").any() or annotation[MAJOR].eq("NA").any():
        raise ValueError("V1 final label is unavailable for a cell")
    removal = unique_ids(read_table(args.remove_ids, ["cell_id"]).cell_id, "removal roster")
    if len(removal.difference(annotation.index)) or not annotation.loc[removal, SOURCE].eq("external").all():
        raise ValueError("Removal roster includes a missing or Discovery cell")
    matched = annotation.loc[~annotation.index.isin(removal)]
    if set(matched[SOURCE]) != {"human", "external"}:
        raise ValueError("A complete cohort would be removed")
    palette = read_table(args.palette, ["field", "label", "hex"])
    if palette.duplicated(["field", "label"]).any():
        raise ValueError("Duplicate label colour for the same field")
    for field in (MAJOR, DETAIL):
        colours = palette.loc[palette.field.eq(field)].set_index("label").hex
        missing = pd.Index(annotation[field].unique()).difference(colours.index)
        if len(missing) or not colours.map(matplotlib.colors.is_color_like).all():
            raise ValueError(f"Incomplete or invalid {field} colours: {missing.tolist()}")
    v1 = load_xy(args.v1_umap, annotation.index, matched.index)
    v2 = load_xy(args.v2_umap, matched.index, matched.index)
    return annotation, matched, v1, v2, palette, len(removal)


def load_xy(path, roster, matched):
    xy = read_table(path, ["cell_id", "UMAP1", "UMAP2"])
    xy.index = unique_ids(xy.pop("cell_id"), str(path))
    require_same_ids(xy.index, roster, str(path))
    coords = xy.loc[:, ["UMAP1", "UMAP2"]].to_numpy(dtype=np.float64)
    if not np.isfinite(coords).all():
        raise ValueError(f"Non-finite UMAP coordinates in {path}")
    return coords[xy.index.get_indexer(matched)]


def h5_index(obs):
    name = obs.attrs.get("_index", "_index")
    if isinstance(name, bytes):
        name = name.decode("utf8")
    node = obs[name]
    if isinstance(node, h5py.Dataset):
        return node.asstr()[:]
    if "values" in node and "mask" in node:
        if node["mask"][:].any():
            raise ValueError("Missing cell ID in H5AD obs")
        return node["values"].asstr()[:]
    if "categories" in node and "codes" in node:
        codes = node["codes"][:]
        if np.any(codes < 0):
            raise ValueError("Missing cell ID in H5AD obs")
        return node["categories"].asstr()[:][codes]
    raise ValueError(f"Unsupported H5AD obs index encoding: {node.name}")


def read_latent(path, expected, ids):
    """Read H5AD metadata and its 30D representation only, ignoring expression counts."""
    with h5py.File(path, "r") as f:
        idx = unique_ids(h5_index(f["obs"]), str(path))
        require_same_ids(idx, expected, str(path))
        latent = f["obsm/X_scVI"]
        if not isinstance(latent, h5py.Dataset) or latent.shape != (len(idx), 30):
            raise ValueError(f"{path}: expected dense obsm/X_scVI with shape ({len(idx)}, 30)")
        # Check the whole embedding in bounded blocks. Save only the fixed sample.
        positions = idx.get_indexer(ids)
        rounded = np.empty((len(ids), 30), dtype=np.float64)
        order = np.argsort(positions)
        positions = positions[order]
        for lo in range(0, len(idx), 8192):
            hi = min(lo + 8192, len(idx))
            block = latent[lo:hi]
            if not np.isfinite(block).all():
                raise ValueError(f"{path}: non-finite latent at rows {lo} to {hi-1}")
            start, stop = np.searchsorted(positions, [lo, hi])
            rounded[order[start:stop]] = block[positions[start:stop] - lo]
    return rounded


def neighbours(points, nq, k):
    norm = np.linalg.norm(points, axis=1, keepdims=True)
    if not np.isfinite(norm).all() or (norm == 0).any():
        raise ValueError("A sampled latent cell has zero or non-finite norm for cosine distance")
    unit = points / norm
    ref = unit[nq:]
    out = np.empty((nq, k), dtype=np.int64)
    for start in range(0, nq, 128):
        stop = min(start + 128, nq)
        scores = np.einsum("ij,kj->ik", unit[start:stop], ref, optimize=False)
        if not np.isfinite(scores).all():
            raise ValueError("Non-finite cosine similarities")
        # Reference IDs are lexically ordered, which resolves exact cosine ties.
        out[start:stop] = np.argsort(-scores, axis=1, kind="stable")[:, :k]
    return out


def fractions(sample, nn, nq):
    ref = sample.iloc[nq:]
    query = sample.iloc[:nq]
    agreement = {
        field: ref[field].to_numpy()[nn] == query[field].to_numpy()[:, None]
        for field in (MAJOR, DETAIL, DATASET, SOURCE)
    }
    same_major = agreement[MAJOR]
    n_major = same_major.sum(axis=1)
    same_dataset_within_major = np.divide(
        (agreement[DATASET] & same_major).sum(axis=1),
        n_major,
        out=np.full(nq, np.nan),
        where=n_major > 0,
    )
    return {
        "major_agreement": same_major.mean(axis=1),
        "detailed_agreement": agreement[DETAIL].mean(axis=1),
        "same_dataset": agreement[DATASET].mean(axis=1),
        "same_cohort": agreement[SOURCE].mean(axis=1),
        "same_dataset_within_major": same_dataset_within_major,
    }


def summarise_neighbors(rows, status):
    report = []
    groupings = [("Overall", "All retained queries", rows)]
    for field in (SOURCE, MAJOR, DETAIL, DATASET):
        groupings.extend((field, label, group) for label, group in rows.groupby(field, sort=True))
    groupings.append(("region", "Borràs and Joanito KUL5", rows.loc[rows[DATASET].isin(KUL5)]))
    for level, group, subset in groupings:
        for metric in (*METRICS, "neighbor_jaccard"):
            for version, prefix in (("V1", "v1_"), ("V2", "v2_"), ("V2−V1", "delta_")):
                col = prefix + metric
                if metric == "neighbor_jaccard":
                    if version != "V2−V1":
                        continue
                    col, version = metric, "V1/V2"
                values = subset[col].dropna()
                report.append({
                    "stratum": level, "group": group, "metric": metric, "version": version,
                    "n_queries": len(subset), "n_evaluable": len(values),
                    "mean": values.mean(), "q25": values.quantile(.25), "median": values.median(),
                    "q75": values.quantile(.75), "v1_latent_status": status,
                })
    return pd.DataFrame(report)


def compare_latent(args, annotation, matched):
    if len(matched) < 4:
        raise ValueError("At least four matched cells are needed for diagnostics")
    rng = np.random.default_rng(SEED)
    sorted_ids = matched.index.sort_values()
    nq = min(N_QUERY, len(matched) // 3)
    nref = min(N_REFERENCE, len(matched) - nq)
    order = rng.choice(len(matched), size=nq + nref, replace=False)
    query = sorted_ids[order[:nq]]
    reference = sorted_ids[order[nq:]].sort_values()
    ids = query.append(reference)
    sample = matched.loc[ids]
    k = min(K, nref)
    nn2 = neighbours(read_latent(args.v2_latent, matched.index, ids), nq, k)
    rows = sample.iloc[:nq].copy()
    score2 = fractions(sample, nn2, nq)
    status = "AVAILABLE"
    if args.v1_latent is None or not args.v1_latent.is_file():
        status = "INPUT_NOT_PROVIDED" if args.v1_latent is None else "INPUT_PATH_UNAVAILABLE"
        score1 = {name: np.full(nq, np.nan) for name in score2}
        overlap = np.full(nq, np.nan)
    else:
        nn1 = neighbours(read_latent(args.v1_latent, annotation.index, ids), nq, k)
        score1 = fractions(sample, nn1, nq)
        n_common = np.array([np.intersect1d(a, b, assume_unique=True).size for a, b in zip(nn1, nn2)])
        overlap = n_common / (2*k - n_common)
    for metric in METRICS:
        rows["v1_" + metric] = score1[metric]
        rows["v2_" + metric] = score2[metric]
        rows["delta_" + metric] = score2[metric] - score1[metric]
    rows["neighbor_jaccard"] = overlap
    sample_roster = sample.assign(role=["query"] * nq + ["reference"] * nref)
    return rows, sample_roster, summarise_neighbors(rows, status), nq, nref, k, status


def composition(matched):
    stacks = []
    for level, keys in (("cohort", [SOURCE]), ("dataset", [SOURCE, DATASET]),
                        ("major", [SOURCE, MAJOR]), ("detailed", [SOURCE, MAJOR, DETAIL])):
        block = matched.groupby(keys, sort=True).size().rename("n_cells").reset_index()
        denom = matched.groupby(SOURCE).size().rename("n_cohort")
        block = block.join(denom, on=SOURCE).assign(stratum=level)
        block["fraction_within_cohort"] = block.n_cells / block.n_cohort
        block["v1_matched_cells"] = block.n_cells
        block["v2_matched_cells"] = block.n_cells
        block["delta_cells"] = 0
        stacks.append(block.drop(columns="n_cells"))
    return pd.concat(stacks, ignore_index=True)


def split_palette(palette, field):
    values = palette.loc[palette.field.eq(field)]
    return dict(zip(values.label, values.hex))


def display(label):
    return {"T_NK": "T / NK", "human": "Discovery", "external": "External"}.get(
        label, label.replace("_", " ")
    )


def draw_xy(ax, coords, labels, palette):
    size = max(.25, min(5., 2000 / len(coords)))
    counts = pd.Series(labels, copy=False).value_counts()
    for label, count in counts.items():
        color = palette[label]
        selection = labels == label
        if count:
            ax.scatter(coords[selection, 0], coords[selection, 1], s=size, c=color,
                       linewidths=0, rasterized=True)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    ax.margins(.02)


def note(fig, text, y=.047):
    fig.text(.06, y, fill(text, 140), va="bottom", fontsize=9, color="#333333", linespacing=1.35)


def plot_embedding_page(pdf, matched, xy1, xy2, field, palette, heading, ncol):
    fig, axes = plt.subplots(1, 2, figsize=(12, 9))
    fig.subplots_adjust(left=.05, right=.95, top=.87, bottom=.23 if field in (DETAIL, DATASET) else .17, wspace=.05)
    fig.text(.06, .945, heading, weight="bold", size=17)
    fig.text(.06, .909, f"{len(matched):,} retained cells in each panel, matched by exact cell ID",
             fontsize=11)
    labels = matched[field].to_numpy()
    for ax, xy, title in zip(axes, (xy1, xy2), ("V1 frozen UMAP", "V2 candidate UMAP")):
        ax.set_title(title, fontsize=13, pad=5)
        draw_xy(ax, xy, labels, palette)
    icons = [Line2D([0], [0], marker="o", linewidth=0, markersize=5, color=color,
                    label=label if field == DATASET else display(label)) for label, color in palette.items() if (labels == label).any()]
    fig.legend(handles=icons, ncol=ncol, loc="lower center", bbox_to_anchor=(.5, .082),
               frameon=False, fontsize=8.7 if field in (DETAIL, DATASET) else 9.2,
               handletextpad=.25, columnspacing=1.15)
    note(fig, "V1 is shown in the frozen Figure 2 orientation. V2 uses its raw orientation. "
              "The same frozen labels are applied by cell ID in both versions; apparent rotation or "
              "movement in UMAP is a display diagnostic.")
    pdf.savefig(fig, dpi=260)
    plt.close(fig)


def plot_diagnostics(pdf, summary, nq, nref, k, status):
    fig, ax = plt.subplots(figsize=(12, 8))
    fig.subplots_adjust(left=.06, right=.94, top=.77, bottom=.26)
    ax.set_axis_off()
    fig.text(.06, .93, "Latent-space neighbourhood diagnostics", size=17, weight="bold")
    fig.text(.06, .888, f"Same {nq:,} query IDs and {nref:,} disjoint reference IDs per version. "
             f"Exact cosine k-nearest neighbours, k={k} and seed {SEED}.", size=10)
    global_values = summary.loc[summary.stratum.eq("Overall")].set_index(["metric", "version"])
    data = []
    for metric, display_name in METRICS.items():
        vals = [global_values.loc[(metric, label), "mean"] for label in ("V1", "V2", "V2−V1")]
        data.append([display_name, *(f"{v:.3f}" if np.isfinite(v) else "Unavailable" for v in vals)])
    shared = global_values.loc[("neighbor_jaccard", "V1/V2"), "mean"]
    tab = ax.table(cellText=data, colLabels=["Mean across retained queries", "V1", "V2", "V2 minus V1"],
                   colWidths=[.48, .16, .16, .20], cellLoc="center", bbox=[0, 0, 1, 1])
    tab.auto_set_font_size(False)
    tab.set_fontsize(10.5)
    for (r, c), cell in tab.get_celld().items():
        cell.set_edgecolor("#e4e8eb")
        cell.set_linewidth(.6)
        cell.set_facecolor("#e9eff2" if not r else ("#f7f9fa" if r % 2 else "white"))
        if not r:
            cell.set_text_props(weight="bold")
        if c == 0:
            cell.get_text().set_ha("left")
            cell.PAD = .025
    paired_overlap = f"{shared:.3f}" if np.isfinite(shared) else "Unavailable"
    fig.text(.06, .211, f"Mean shared-neighbour Jaccard across versions: {paired_overlap}",
             size=11, weight="bold")
    paragraphs = []
    if status != "AVAILABLE":
        paragraphs.append("The frozen V1 latent is unavailable. V2 within-version diagnostics are shown. "
                          "V1, paired deltas and shared-neighbour Jaccard remain unavailable.")
    paragraphs.append("Composition uses the identical retained ID set and inherited labels for both versions. "
                      "A match therefore verifies roster and label carryover. "
                      "Neighbourhood diagnostics depend on the sampled population, its label composition "
                      "and differences in both HVG selection and model fitting. They are descriptive; "
                      "no release threshold or annotation validity follows from these values.")
    note(fig, " ".join(paragraphs), .062)
    pdf.savefig(fig)
    plt.close(fig)


def sha256(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def main():
    args = parse_args()
    if args.outdir.exists():
        raise FileExistsError(f"Choose a new comparison directory: {args.outdir}")
    annotations, matched, v1, v2, palette, n_removed = read_inputs(args)
    queries, sample, metrics, nq, nref, k, status = compare_latent(args, annotations, matched)
    args.outdir.mkdir(exist_ok=False)
    composition(matched).to_csv(args.outdir / "V1_V2_matched_composition.tsv",
                                sep="\t", index=False, na_rep="NA")
    queries.to_csv(args.outdir / "V1_V2_neighbourhood_per_query.tsv", sep="\t", na_rep="NA")
    sample.to_csv(args.outdir / "V1_V2_neighbourhood_sample.tsv", sep="\t", na_rep="NA")
    metrics.to_csv(args.outdir / "V1_V2_neighbourhood_summary.tsv",
                   sep="\t", index=False, na_rep="NA")
    matplotlib.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
    pdf_path = args.outdir / "Human_scVI_V1_V2_comparison.pdf"
    datasets = sorted(matched[DATASET].unique())
    if len(datasets) > len(DATASET_COLORS):
        raise ValueError("The number of datasets exceeds the comparison palette")
    dataset_palette = dict(zip(datasets, DATASET_COLORS))
    pd.DataFrame(dataset_palette.items(), columns=[DATASET, "hex"]).to_csv(
        args.outdir / "V1_V2_dataset_palette.tsv", sep="\t", index=False
    )
    with PdfPages(pdf_path, metadata={"Title": "Human scVI V1 and V2 comparison"}) as pdf:
        plot_embedding_page(pdf, matched, v1, v2, MAJOR, split_palette(palette, MAJOR),
                            "Major cell types", 5)
        plot_embedding_page(pdf, matched, v1, v2, DETAIL, split_palette(palette, DETAIL),
                            "Detailed cell types", 5)
        plot_embedding_page(pdf, matched, v1, v2, SOURCE,
                            {"human": "#4F7894", "external": "#D58141"}, "Cohort distribution", 2)
        plot_embedding_page(pdf, matched, v1, v2, DATASET, dataset_palette,
                            "Dataset distribution", 4)
        plot_diagnostics(pdf, metrics, nq, nref, k, status)
    manifest = {
        "scope": "candidate comparison of common retained identities",
        "n_v1": len(annotations), "n_removed": n_removed, "n_matched": len(matched),
        "matched_per_cohort": matched[SOURCE].value_counts().to_dict(),
        "label_fields": [MAJOR, DETAIL], "labels_inherited_from": "V1 annotations per cell ID",
        "n_v1_major_labels": annotations[MAJOR].nunique(), "n_v2_major_labels": matched[MAJOR].nunique(),
        "n_v1_detailed_labels": annotations[DETAIL].nunique(),
        "n_v2_detailed_labels": matched[DETAIL].nunique(), "n_matched_datasets": matched[DATASET].nunique(),
        "v1_latent": status,
        "knn": {"draw_seed": SEED, "n_query": nq, "n_reference": nref, "k": k,
                "cosine_exact_on_sampled_reference": True, "query_reference_overlap": 0},
        "inputs": {
            name: {"path": str(path.resolve()), "sha256": sha256(path) if path.is_file() else None}
            for name, path in vars(args).items() if name != "outdir" and path is not None
        },
        "outputs": {path.name: sha256(path) for path in sorted(args.outdir.iterdir())},
    }
    (args.outdir / "V1_V2_comparison_QA.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf8"
    )
    print(f"Compared {len(matched):,} matched IDs. V1 latent status {status}. {pdf_path}")


if __name__ == "__main__":
    main()
