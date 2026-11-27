"""Name delivery artifacts and write individual counts and H5AD structure receipts."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import os

import h5py
import pandas as pd

from validate_rebuild import read_index


def structure(path):
    if not path.is_file():
        return {"status":"UNAVAILABLE", "path":str(path)}
    result = {"path":str(path), "bytes":path.stat().st_size}
    with h5py.File(path,"r") as h:
        obs_n, var_n = len(read_index(h["obs"])), len(read_index(h["var"]))
        x = h.get("X")
        result.update(
            obs_n=obs_n, var_n=var_n, obs_columns=sorted(h["obs"].keys()),
            var_columns=sorted(h["var"].keys()), x=describe_matrix(x),
            obsm={k:describe_matrix(val) for k,val in h.get("obsm",{}).items()},
            obsp={k:describe_matrix(val) for k,val in h.get("obsp",{}).items()},
            layers={k:describe_matrix(val) for k,val in h.get("layers",{}).items()},
            uns_keys=sorted(h.get("uns",{}).keys()),
        )
    return result


def describe_matrix(node):
    if node is None or node.attrs.get("encoding-type")=="null":
        return {"present":False}
    if isinstance(node,h5py.Dataset):
        return {"present":True,"encoding":str(node.attrs.get("encoding-type","array")),
                "shape":list(node.shape),"dtype":node.dtype.str}
    result={"present":True,"encoding":str(node.attrs.get("encoding-type","group"))}
    if "shape" in node.attrs:
        result["shape"]=[int(n) for n in node.attrs["shape"]]
    if "data" in node:
        result.update(stored_entries=len(node["data"]),data_dtype=node["data"].dtype.str)
    return result


def counts(root):
    before_after = pd.read_csv(root/"Human_V1_V2_cell_counts.tsv",sep="\t")
    for name,levels in [("cohort",["cohort"]),("dataset",["dataset"]),("celltype",["major","detailed"])]:
        part = before_after.loc[before_after.stratum.isin(levels)].copy()
        if name == "celltype":
            key = ["stratum","human_major_v3","human_detailed_harmonized_v1"]
            overall = part.groupby(key, dropna=False)[["V1_full","V2_retained"]].sum().reset_index()
            overall["source"] = "all"
            overall["V1_cohort_n"],overall["V2_cohort_n"] = 918221,914305
            overall["delta"] = overall.V2_retained - overall.V1_full
            part = pd.concat([part,overall],ignore_index=True)
        part["cohort"] = part.source.map({"external":"External","human":"Discovery","all":"All"})
        part["fraction_V1"] = part.V1_full / part.V1_cohort_n
        part["fraction_V2"] = part.V2_retained / part.V2_cohort_n
        part["delta_percentage_points"] = 100 * (part.fraction_V2 - part.fraction_V1)
        if name == "cohort":
            part["fraction_V1"] = part.V1_full / 918221
            part["fraction_V2"] = part.V2_retained / 914305
            part["delta_percentage_points"] = 100 * (part.fraction_V2 - part.fraction_V1)
        part = part.rename(columns={"V1_full":"n_cells_V1","V2_retained":"n_cells_V2",
                                    "delta":"delta_n_cells"})
        specific = {"cohort":[],"dataset":["dataset"],
                    "celltype":["stratum","human_major_v3","human_detailed_harmonized_v1"]}[name]
        columns = ["cohort", *specific, "n_cells_V1","n_cells_V2","delta_n_cells",
                   "fraction_V1","fraction_V2","delta_percentage_points"]
        dest = root / f"Human_{name}_counts_V2.tsv"
        if dest.exists():
            raise FileExistsError(dest)
        part[columns].to_csv(dest,sep="\t",index=False,na_rep="NA")
    assert before_after.loc[before_after.stratum.eq("cohort"),"V2_retained"].sum() == 914305


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",required=True,type=Path)
    parser.add_argument("--v2",required=True,type=Path)
    parser.add_argument("--v1-root",required=True,type=Path)
    a=parser.parse_args()
    root = a.root
    aliases = {
        "human_scvi_914305_dataset25_v2_latent_umap.h5ad":"human_scvi_914305_HVG5000_latent30_umap.h5ad",
        "Human_UMAP_V2.tsv.gz":"Human_UMAP_coordinates_V2.tsv.gz",
        "comparison/Human_scVI_V1_V2_comparison.pdf":"Human_V1_V2_UMAP_comparison.pdf",
    }
    for source,name in aliases.items():
        os.link(root/source,root/name)
    output = root/aliases["human_scvi_914305_dataset25_v2_latent_umap.h5ad"]
    structures = {
        "V2_windows_upload":structure(a.v2),
        "V2_final":structure(output),
        "V1_training_features":structure(a.v1_root/"human_scvi_5000hvg_counts.h5ad"),
        "V1_latent":structure(a.v1_root/"human_scvi_latent_metadata.h5ad"),
        "V1_umap":structure(a.v1_root/"human_scvi_918221_full_umap_major_v2.h5ad"),
        "note":"X headers only. Delivery aliases are hardlinks to the package-produced files.",
    }
    v2 = structures["V2_final"]
    assert v2["obs_n"]==914305 and v2["var_n"]==0 and not v2["x"]["present"]
    assert v2["obsm"]["X_scVI"]["shape"]==[914305,30]
    assert v2["obsm"]["X_umap"]["shape"]==[914305,2]
    (root/"H5AD_structure.json").write_text(json.dumps(structures,ensure_ascii=False,indent=2)+"\n")
    counts(root)
    report=root/"Human_scVI_V2_validation_report_CN.md"
    with report.open("a", encoding="utf-8") as f:
        f.write("\n## 交付对象与论文影响\n\n")
        f.write("Windows 上传对象保存 5,000 特征的稀疏 X。正式 UMAP 交付 H5AD 有 0 个表达特征，"
                "包含冻结元数据与 X_scVI、X_umap。实际结构见 H5AD_structure.json。\n\n")
        f.write("对照 PDF 同时提供共同保留名册和全量名册。按细胞大类、细类、数据集、队列提供独立新版 PDF 和 PNG。\n\n")
        f.write("采用 V2 时，Figure 1 的人类数量和图谱视图、Figure 2 的人类 UMAP 与组成、"
                "涉及 External 分母的 Table 1、Supplementary Table 1、Data Records 和 Methods 需同步更新。"
                "Supplementary Fig. 1 若改作 V2 版本，涉及被移除细胞的 marker 汇总须单独更新。"
                "Figure 4 可引用已完成的去重敏感性结果，本轮沿用原冻结文件。\n")
    print("Output names, H5AD structures and separate count tables verified.")


if __name__=="__main__":
    main()
