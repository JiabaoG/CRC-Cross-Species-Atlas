#!/usr/bin/env python3
"""Apply the executed Human epithelial display harmonisation to approved metadata."""

import argparse
from pathlib import Path

import pandas as pd


def harmonise(obs):
    old = obs["human_detailed_fig2_v2"].astype("string")
    major = obs["human_major_v3"].astype(str)
    source = obs["source"].astype(str)
    rename_v1 = {
        "Stem/TA-like": "Progenitor/TA-like",
        "TA-like": "Progenitor/TA-like",
        "Enterocyte-like": "Absorptive-like",
        "Colonocyte-like": "Absorptive-like",
        "Goblet-associated": "Goblet-associated",
        "Goblet-like": "Goblet-associated",
        "BEST4+ epithelial": "BEST4-like",
        "BEST4-like": "BEST4-like",
    }
    new = old.replace(rename_v1).astype("string")
    changed = old.ne(new).fillna(False)
    if not major.loc[changed].eq("Epithelial").all() or new.isna().any() or new.eq("").any():
        raise ValueError("Expected non-missing labels with changes restricted to Epithelial")

    epi = major == "Epithelial"
    source_identity = pd.Series("not_applicable", index=obs.index, dtype="string")
    source_identity.loc[epi & (source == "human")] = "discovery_epithelial_identity_not_assessed"
    source_identity.loc[epi & (source == "external")] = "external_other_epithelial_annotation"
    original = obs["human_detail_source_raw"].astype(str)
    cancer_mask = epi & (source == "external") & original.eq("Cancer cell")
    source_identity.loc[cancer_mask] = "external_source_annotated_cancer"
    return new, source_identity


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--observations", type=Path, required=True, help="Approved pre-harmonisation TSV")
    p.add_argument("--output", type=Path, required=True, help="New UTF-8 TSV")
    args = p.parse_args()
    obs = pd.read_csv(args.observations, sep="\t", dtype=str, keep_default_na=False)
    if not obs["cell_id"].is_unique or obs["cell_id"].eq("").any():
        raise ValueError("Input cell IDs must be nonempty and unique")
    new, identity = harmonise(obs)
    with args.output.open("x", encoding="utf-8", newline="") as fh:
        pd.DataFrame({
            "cell_id": obs["cell_id"],
            "human_major_v3": obs["human_major_v3"],
            "human_detailed_harmonized_v1": new,
            "human_epithelial_source_identity_v1": identity,
        }).to_csv(fh, sep="\t", index=False)


if __name__ == "__main__":
    main()
