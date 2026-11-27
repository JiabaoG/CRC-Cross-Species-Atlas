"""Plot the Human V2 Figure 2 raster and standalone panels from saved coordinates."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

XY = ["UMAP1","UMAP2"]
MAJOR = "human_major_v3"
DETAIL = "human_detailed_harmonized_v1"
OTHER = {"Other myeloid","Other lymphoid","Other endothelial"}
DISPLAY = {"T_NK":"T / NK","B_cell":"B cell","Plasma_cell":"Plasma cell","Mast_cell":"Mast cell"}
AUTHOR_RECTS = [
    [.005,.576,.285,.37],
    [.011,.236,.238,.214],
    [.257,.236,.238,.214],
]
MASTER_OUT = "Human_UMAP_V2_author_plot_layers.pdf"

def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def read(path,fields):
    return pd.read_csv(path,sep="\t",dtype={"cell_id":"str"},usecols=["cell_id",*fields]).set_index("cell_id",verify_integrity=True)

def render(xy,colors,ind):
    # Directly reused from Figure_to_Code_20261113_v1/code/plot_atlases.py.
    f=Figure(figsize=(4,3.7),dpi=380)
    c=FigureCanvasAgg(f)
    a=f.add_axes([.005,.005,.99,.99])
    a.set_aspect("equal")
    lo=xy.min(0)
    hi=xy.max(0)
    pad=(hi-lo)*.024
    a.set_xlim(lo[0]-pad[0],hi[0]+pad[0])
    a.set_ylim(lo[1]-pad[1],hi[1]+pad[1])
    a.axis("off")
    collection=a.scatter(xy[ind,0],xy[ind,1],s=.14,c=colors[ind],linewidths=0,alpha=.70)
    assert len(collection.get_offsets())==len(ind)
    assert np.isfinite(xy[ind]).all()
    c.draw()
    return np.asarray(c.buffer_rgba()).copy()

def panel(fig,rect,im):
    a=fig.add_axes(rect)
    a.imshow(im)
    a.axis("off")
    return a

def label(fig,x,y,letter,title):
    fig.text(x,y,letter,weight="bold",size=15,va="top")
    fig.text(x+.027,y-.002,title,weight="bold",size=12,va="top",color="#192F36")

def legend(fig,pal,xy,ncol=2,size=8):
    marks=[Line2D([],[],ls="",marker="o",markersize=5,color=c) for c in pal.values()]
    return fig.legend(marks,[DISPLAY.get(k,k) for k in pal],loc="upper left",bbox_to_anchor=xy,
                      frameon=False,ncol=ncol,fontsize=size,handletextpad=.25,columnspacing=.72,
                      labelspacing=.36,borderpad=0)

def save(fig,p):
    for ext in (".png",".pdf"):
        fig.savefig(p.with_suffix(ext),dpi=320,facecolor="white")
    plt.close(fig)

def make_images(xy,labels,order,major,fine,include_major):
    def color(field,pal):
        cat=pd.Categorical(labels[field],categories=list(pal))
        assert (cat.codes>=0).all()
        return np.array([to_rgba(v) for v in pal.values()])[cat.codes]
    mc=color(MAJOR,major)
    fc=color(DETAIL,fine)
    others=labels[DETAIL].isin(OTHER).to_numpy()
    detail_order=np.r_[order[others[order]],order[~others[order]]]
    assert len(order)==len(detail_order)==len(labels) and np.unique(order).size==len(labels)
    assert np.unique(detail_order).size==len(labels)
    fm=render(xy,fc,detail_order)
    sources=labels.source.to_numpy()
    subsets=[order[sources[order]==cohort] for cohort in ("human","external")]
    assert [len(s) for s in subsets]==[int((sources=="human").sum()),int((sources=="external").sum())]
    co=[render(xy,mc,s) for s in subsets]
    hm=render(xy,mc,order) if include_major else None
    return fm,co,hm

def write_plate(path,fm,co):
    # The author reassembled vector text and legends in Illustrator from this
    # panel layout. Render the source axes at the original PDF device resolution.
    f=plt.figure(figsize=(14,10.5))
    for rect,im in zip(AUTHOR_RECTS,[fm,*co],strict=True):
        panel(f,rect,im)
    f.savefig(path,dpi=320,facecolor="white")
    plt.close(f)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--project-root",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--replay-v1",action="store_true",help="Render baseline-only comparison images for provenance QA.")
    args=ap.parse_args()
    r,out=args.project_root,args.out
    out.mkdir(parents=True,exist_ok=True)
    stage=r/"Human_scVI_V2_validation_20261124"
    sources={
        "V1":r/"Mentor_Draft_20261114/Fig2/inputs/human_frozen_labels_source_and_umap.tsv.gz",
        "V2_coordinates":stage/"Human_UMAP_coordinates_V2.tsv.gz",
        "V2_labels":stage/"Human_final_annotations_V2.tsv.gz",
        "removed":r/"Human_scVI_V2_Windows_handoff_20261124/Remove_cell_ids.tsv.gz",
        "Figure1_display_transform":r/"Figure1_V2_candidate_20261124/Human_major_UMAP_style_transform_QA.json",
        "Figure2_display_palette":r/"Figure_to_Code_20261113_v1/Fig2/inputs/figure2_display_palette.tsv",
        "Figure2_production_plotter":r/"Figure_to_Code_20261113_v1/code/plot_atlases.py",
    }
    if (out/MASTER_OUT).exists():
        raise FileExistsError("Choose a new output directory.")
    fun=[MAJOR,DETAIL,"source"]
    old=read(sources["V1"],[*fun,*XY])
    labels=read(sources["V2_labels"],fun)
    coords=read(sources["V2_coordinates"],XY)
    removed=read(sources["removed"],[]).index
    transform=json.loads(sources["Figure1_display_transform"].read_text())
    assert len(old)==918221 and len(labels)==len(coords)==914305 and len(removed)==3916
    keep=~old.index.isin(removed)
    assert old.index[keep].equals(labels.index) and labels.index.equals(coords.index)
    assert old.loc[labels.index,fun].equals(labels[fun])
    assert labels.source.value_counts().to_dict()=={"human":311474,"external":602831}
    assert old.loc[~keep,"source"].eq("external").all()
    assert sha256(sources["V2_coordinates"])==transform["inputs"]["V2_raw_coordinates"]["sha256"]
    assert sha256(sources["V2_labels"])==transform["inputs"]["V2_frozen_annotations"]["sha256"]
    c=transform["coordinate_transform"]["C"]
    m=np.asarray(c["matrix"])
    assert np.allclose(m.T @ m,np.eye(2),atol=1e-12) and np.isclose(np.linalg.det(m),1)
    raw=coords[XY].to_numpy()
    x,y=(raw-np.asarray(c["centre"])).T
    xy=np.column_stack((m[0,0]*x+m[0,1]*y,m[1,0]*x+m[1,1]*y))
    assert np.isfinite(xy).all()
    # Match every surviving cell to the exact legacy V1 seeded draw sequence.
    legacy_order=np.random.default_rng(42).permutation(len(old))
    pos=labels.index.get_indexer(old.index)
    order=pos[legacy_order]
    order=order[order>=0]
    assert np.array_equal(order,pos[legacy_order[keep[legacy_order]]])
    palette=pd.read_csv(sources["Figure2_display_palette"],sep="\t")
    major=palette.loc[palette.field.eq(MAJOR)].set_index("label").hex.to_dict()
    fine=palette.loc[palette.field.eq(DETAIL)].set_index("label").hex.to_dict()
    assert len(major)==10 and len(fine)==39
    assert set(major)==set(labels[MAJOR]) and set(fine)==set(labels[DETAIL])
    plt.rcParams.update({"font.family":"Arial","font.size":9,"pdf.fonttype":42,
                         "svg.fonttype":"none","axes.linewidth":.5,"figure.facecolor":"white"})
    fm,co,hm=make_images(xy,labels,order,major,fine,include_major=True)
    write_plate(out/MASTER_OUT,fm,co)
    print("Rendered V2 master-source raster plate.",flush=True)

    f=plt.figure(figsize=(9.3,5.2))
    label(f,.025,.97,"A","Human detailed cell types")
    panel(f,[.015,.065,.55,.84],fm)
    legend(f,fine,(.57,.90),2,9.2)
    save(f,out/"Figure2a_Human_detailed_UMAP_V2")

    f=plt.figure(figsize=(8.5,4.6))
    label(f,.025,.98,"C","Human cohorts on the joint embedding")
    for j,(im,txt) in enumerate(zip(co,["Discovery   ·   311,474 cells","External   ·   602,831 cells"],strict=True)):
        f.text(.25+j*.49,.87,txt,ha="center",size=10)
        panel(f,[.02+j*.49,.16,.47,.67],im)
    legend(f,major,(.09,.14),5,8)
    save(f,out/"Figure2c_Human_cohort_UMAPs_V2")

    f=plt.figure(figsize=(7,5.2))
    f.text(.025,.97,"Human major cell types",weight="bold",size=12,va="top",color="#192F36")
    panel(f,[.02,.09,.70,.84],hm)
    legend(f,major,(.72,.90),1,9.2)
    save(f,out/"Figure2_Human_major_UMAP_V2")

    if args.replay_v1:
        replay=out/"replay_v1"
        replay.mkdir(exist_ok=True)
        v1_fine,v1_co,_=make_images(old[XY].to_numpy(),old,legacy_order,major,fine,include_major=False)
        write_plate(replay/"Human_UMAP_V1_replay_plot_layers.pdf",v1_fine,v1_co)

    counts=[]
    for field,pal in [(MAJOR,major),(DETAIL,fine)]:
        for rank,(group,colorhex) in enumerate(pal.items(),1):
            for cohort,scope in [("All",labels),("Discovery",labels[labels.source.eq("human")]),
                                 ("External",labels[labels.source.eq("external")])]:
                counts.append({"palette_order":rank,"annotation":field,"label":group,
                               "fill_hex":colorhex,"cohort":cohort,"n_cells_v2":int(scope[field].eq(group).sum())})
    pd.DataFrame(counts).to_csv(out/"Figure2_Human_UMAP_celltype_counts_V2.tsv",sep="\t",index=False)
    lo=xy.min(0)
    hi=xy.max(0)
    pad=(hi-lo)*.024
    receipt={
        "inputs":{k:{"filename":v.name,"sha256":sha256(v)} for k,v in sources.items()},
        "n_cells":{"V1_full":len(old),"V2_full":len(labels),"Discovery":311474,"External":602831,"removed":len(removed)},
        "n_frozen_types":{"major":len(major),"detailed":len(fine)},
        "view":"Display-only V2 rigid rotation reused exactly from Figure 1. Original coordinate and frozen labels unchanged.",
        "Figure1_display_transform_C":c,
        "coordinate_limits_all_three_V2_panels":{"min":(lo-pad).tolist(),"max":(hi+pad).tolist()},
        "scatter":{"canvas_inches":[4,3.7],"native_dpi":380,"master_panel_pdf_dpi":320,"s_pt_squared":.14,
                   "alpha":.70,"linewidth":0,"aspect":"equal","background":"white","outer_bounding_padding_fraction":.024,
                   "axes_relative_position":[.005,.005,.99,.99],"font_family":"Arial for legacy vector legends"},
        "draw_order":"Original np.random.default_rng(42) permutation on V1 positions, stable subselection by V2 full cell IDs. a Other classes first. c each cohort in its subsequence.",
        "form_rects":AUTHOR_RECTS,
        "versions":{"matplotlib":matplotlib.__version__,"numpy":np.__version__,"pandas":pd.__version__},
    }
    (out/"Figure2_Human_UMAP_style_QA.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n")
    print("Rendered Human V2 39-label, 10-label and cohort panels.",flush=True)

if __name__=="__main__":
    main()
