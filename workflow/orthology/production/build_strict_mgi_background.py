"""Apply the archived MGI global 1:1 and parent-axis filter to explicit local inputs."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

CLASS = "DB Class Key"
ORGANISM = "Common Organism Name"
SYMBOL = "Symbol"
HUMAN = "human_gene_mgi"
MOUSE = "mouse_gene"
N_MOUSE = "global_n_mouse_per_human"
N_HUMAN = "global_n_human_per_mouse"
IS_STRICT = "global_unique_one2one"


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def strict_pairs(mgi_raw):
    """Preserve global symbol multiplicities before filtering by the assay axes."""
    human = (mgi_raw.loc[mgi_raw[ORGANISM].eq("human"), [CLASS, SYMBOL]]
             .dropna().drop_duplicates().rename(columns={SYMBOL: HUMAN}))
    mouse = (mgi_raw.loc[mgi_raw[ORGANISM].eq("mouse, laboratory"), [CLASS, SYMBOL]]
             .dropna().drop_duplicates().rename(columns={SYMBOL: MOUSE}))
    pairs = human.merge(mouse, on=CLASS, how="inner")[[HUMAN, MOUSE]].drop_duplicates().copy()
    pairs[N_MOUSE] = pairs[HUMAN].map(pairs.groupby(HUMAN)[MOUSE].nunique())
    pairs[N_HUMAN] = pairs[MOUSE].map(pairs.groupby(MOUSE)[HUMAN].nunique())
    pairs[IS_STRICT] = pairs[N_MOUSE].eq(1) & pairs[N_HUMAN].eq(1)
    return pairs


def feature_symbols(path):
    genes = pd.read_csv(path, sep="\t", dtype=str)["gene_symbol"]
    if genes.empty or genes.isna().any() or genes.duplicated().any():
        raise ValueError("Each supplied feature axis must contain unique non-missing gene symbols")
    return set(genes)


def historical_aliases(path):
    reverse = {}
    if path is None:
        return reverse
    frame = pd.read_csv(path, sep="\t", dtype=str)[["historical_human_symbol", "current_human_symbol"]]
    if frame.isna().any().any() or frame["historical_human_symbol"].duplicated().any():
        raise ValueError("Supply each approved historical alias once with a current symbol")
    for original, current in frame.itertuples(index=False, name=None):
        reverse.setdefault(current, []).append(original)
    return reverse


def matched_background(pairs, human_features, mouse_features, mouse_intersection, reverse_alias):
    """Historical TAM parent background, using exact current symbol then curated alias."""
    def human_symbol(current):
        if current in human_features:
            return current
        return next((old for old in reverse_alias.get(current, ()) if old in human_features), None)

    background = pairs.loc[pairs[IS_STRICT] & pairs[MOUSE].isin(mouse_intersection)].copy()
    background["human_gene_in_object"] = background[HUMAN].map(human_symbol)
    background["human_in_object"] = background["human_gene_in_object"].notna()
    background["mouse_in_mouse_object"] = background[MOUSE].isin(mouse_features)
    background = (background.loc[background["human_in_object"] & background["mouse_in_mouse_object"]]
                  .drop_duplicates(["human_gene_in_object", MOUSE])
                  .sort_values(["human_gene_in_object", MOUSE]).reset_index(drop=True))
    if background["human_gene_in_object"].duplicated().any() or background[MOUSE].duplicated().any():
        raise ValueError("Matched ranking background is not one-to-one")
    return background


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("mgi-report", "human-features", "mouse-features", "mouse-intersection", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--mgi-report-sha256", required=True)
    parser.add_argument("--approved-human-aliases", type=Path)
    args = parser.parse_args()

    input_paths = {key: getattr(args, key) for key in ("mgi_report", "human_features", "mouse_features",
                                                        "mouse_intersection", "approved_human_aliases")}
    digests = {key: sha256(path) for key, path in input_paths.items() if path is not None}
    if digests["mgi_report"].lower() != args.mgi_report_sha256.lower():
        raise ValueError("Supplied MGI report SHA256 does not match")
    pairs = strict_pairs(pd.read_csv(args.mgi_report, sep="\t", dtype=str, low_memory=False))
    background = matched_background(pairs, feature_symbols(args.human_features),
                                    feature_symbols(args.mouse_features), feature_symbols(args.mouse_intersection),
                                    historical_aliases(args.approved_human_aliases))

    args.out.mkdir(parents=True, exist_ok=False, mode=0o700)
    pairs.to_csv(args.out / "mgi_global_multiplicity.tsv", sep="\t", index=False)
    background.to_csv(args.out / "matched_ranking_background.tsv", sep="\t", index=False)
    report = {
        "scope": "ARCHIVED_RULE_APPLIED_TO_SUPPLIED_INPUTS",
        "input_SHA256": digests,
        "all_unique_symbol_pairs": len(pairs),
        "global_unique_one2one_pairs": int(pairs[IS_STRICT].sum()),
        "exact_feature_filtered_pairs": len(background),
    }
    (args.out / "receipt.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
