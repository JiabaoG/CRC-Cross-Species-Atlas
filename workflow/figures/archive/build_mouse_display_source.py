"""Create Figure 2b display labels by frozen parent and subtype, preserving all cells."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HEADING = "display_label"
COLOR = "color_hex"
REPLACEMENT = {"Unresolved": ("Unassigned", 25), "Endothelial": ("Other endothelial", 22)}


def read_tsv(path, **kwargs):
    return pd.read_csv(path, sep="\t", keep_default_na=False, **kwargs)


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--annotations", type=Path, required=True)
    parser.add_argument("--xy-metadata", type=Path, required=True)
    parser.add_argument("--xy-file", type=Path, required=True)
    args = parser.parse_args()
    baseline = args.baseline
    prior_mapping = baseline / "Figure2_display_name_mapping.tsv"
    root = args.out
    data = root/"Source_Data"
    root.mkdir(parents=True, exist_ok=False)
    data.mkdir()
    m = read_tsv(args.annotations, dtype=str)
    meta = read_tsv(args.xy_metadata, dtype=str).rename(columns={"Unnamed: 0":"cell_id"})
    assert len(m)==len(meta)==315460
    assert m.cell_id.is_unique and meta.cell_id.is_unique and set(m.cell_id)==set(meta.cell_id)
    assert m.detailed_cell_type.nunique()==37
    pair_count = len(m[["major_cell_type","detailed_cell_type"]].drop_duplicates())
    assert pair_count==40

    xy = np.load(args.xy_file, mmap_mode="r")
    assert xy.shape==(315460, 2) and np.isfinite(xy).all()
    m = m.merge(meta[["cell_id","dataset_uid","model_uid"]],on="cell_id",validate="one_to_one")
    # Use the original lookup for every unaffected frozen label, including the existing ï spelling.
    old = read_tsv(prior_mapping)
    mouse = old.loc[old.species.eq("Mouse")]
    assert mouse.frozen_label.is_unique and len(mouse)==37
    prior = mouse.set_index("frozen_label")
    m[HEADING] = m.detailed_cell_type.map(prior[HEADING])
    m[COLOR] = m.detailed_cell_type.map(prior[COLOR])
    assert not m[[HEADING,COLOR]].isna().any().any()
    assert set(m.detailed_cell_type)==set(prior.index)
    human_other = old.loc[(old.species=="Human") & old[HEADING].eq("Other endothelial"), COLOR].item()
    neutral = prior.loc["Unresolved", COLOR]
    assert human_other == neutral == "#D0D0D0"

    unres = m.detailed_cell_type.eq("Unresolved")
    assert int(unres.sum())==47
    assert m.loc[unres,"major_cell_type"].value_counts().to_dict()=={"Unresolved":25,"Endothelial":22}
    previous = m[HEADING].copy()
    for major,(label,count) in REPLACEMENT.items():
        selected = unres & m.major_cell_type.eq(major)
        assert int(selected.sum())==count
        m.loc[selected,HEADING] = label
        m.loc[selected,COLOR] = human_other if major=="Endothelial" else neutral
    assert m[HEADING].ne(previous).equals(unres)
    assert not m[HEADING].eq("Unresolved").any()
    assert m[HEADING].nunique()==38 and m[COLOR].eq(m.detailed_cell_type.map(prior[COLOR])).all()
    assert m.loc[m.detailed_cell_type.eq("Tumor-like"),HEADING].eq("Tumor-like").all()
    assert m.loc[m.detailed_cell_type.eq("Naive/IgD B"),HEADING].eq("Naïve/IgD B").all()

    # Two display rows share the original frozen subtype and are distinguished by the frozen parent.
    old_index = old.index[(old.species=="Mouse") & old.frozen_label.eq("Unresolved")].item()
    split_rows = []
    for parent,(label,count) in REPLACEMENT.items():
        row = old.iloc[old_index].copy()
        row["major_cell_types"] = parent
        row[HEADING] = label
        row[COLOR] = human_other if parent=="Endothelial" else neutral
        row["n_cells"] = count
        split_rows.append(row)
    mapping = pd.concat([old.iloc[:old_index],pd.DataFrame(split_rows),old.iloc[old_index+1:]],ignore_index=True)
    for col in old.columns:
        pd.testing.assert_series_equal(
            mapping.loc[mapping.species.eq("Human"),col].reset_index(drop=True),
            old.loc[old.species.eq("Human"),col].reset_index(drop=True))
    assert len(mapping)==87 and int(mapping.loc[mapping.species.eq("Mouse"),"n_cells"].sum())==315460
    mapping.to_csv(root/"Figure2_display_name_mapping.tsv",sep="\t",index=False)

    # Retain every frozen identifier and label independently from the rendering-only field.
    cells = ["cell_id","dataset_uid","model_uid","major_cell_type","detailed_cell_type",HEADING,COLOR]
    m[cells].to_csv(data/"Figure2_Mouse_display_source.tsv.gz",sep="\t",index=False,
                    compression={"method":"gzip","mtime":0},lineterminator="\n")
    counts=m.groupby(["major_cell_type","detailed_cell_type",HEADING,COLOR],sort=False).size().rename("n_cells").reset_index()
    assert len(counts)==40 and int(counts.n_cells.sum())==315460
    counts.to_csv(data/"Figure2_Mouse_display_counts.tsv",sep="\t",index=False)

    affected=m.loc[unres,["cell_id",HEADING,COLOR]]
    cell_audit=read_tsv(baseline/"Source_Data/Mouse_Unresolved_cell_source.tsv",dtype=str)
    assert len(cell_audit)==47 and set(cell_audit.cell_id)==set(affected.cell_id)
    cell_audit=cell_audit.merge(affected,on="cell_id",validate="one_to_one")
    cell_audit.to_csv(data/"Mouse_Unresolved_cell_source.tsv",sep="\t",index=False)
    dist=read_tsv(baseline/"Source_Data/Mouse_Unresolved_source_distribution.tsv")
    dist[HEADING] = dist.major_cell_type.map({k:v[0] for k,v in REPLACEMENT.items()})
    dist[COLOR] = dist[HEADING].map({"Unassigned":neutral,"Other endothelial":human_other})
    assert not dist[[HEADING,COLOR]].isna().any().any()
    pd.testing.assert_series_equal(
        dist.groupby(["major_cell_type","dataset_uid","model_uid"]).n_cells.sum().sort_index(),
        cell_audit.groupby(["major_cell_type","dataset_uid","model_uid"]).size().sort_index().rename("n_cells"))
    dist.to_csv(data/"Mouse_Unresolved_source_distribution.tsv",sep="\t",index=False,float_format="%.9f")

    qa = root/"QA"
    qa.mkdir(exist_ok=True)
    receipt={"mouse_frozen_cells":len(m),"unique_cell_ids":m.cell_id.nunique(),
             "frozen_detailed_label_names":m.detailed_cell_type.nunique(),
             "frozen_major_detailed_pairs":pair_count,"mouse_figure_display_label_names":m[HEADING].nunique(),
             "number_of_changed_display_labels":int(m[HEADING].ne(previous).sum()),
             "adjusted_display_groups":{k:{"display_label":v[0],"n_cells":v[1]} for k,v in REPLACEMENT.items()},
             "Other_endothelial_color_matches_Human":human_other,"Unassigned_neutral_color":neutral,
             "point_level_color_by_cell_unchanged":True,"cell_level_identity_columns_preserved":True,
             "input_sha256":{f.name:digest(f) for f in [args.annotations,args.xy_metadata,args.xy_file,prior_mapping,
                   baseline/"Figure2_V2_final.pdf",baseline/"Source_Data/Mouse_Unresolved_cell_source.tsv"]}}
    (qa/"Figure2_Mouse_display_data_QA.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(receipt,indent=2,ensure_ascii=False))


if __name__ == "__main__":
    main()
