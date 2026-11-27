"""Render the frozen mentor Figure 3, using the six byte-preserved source tables."""
import argparse
import csv
from collections import Counter
from decimal import Decimal
import hashlib
import itertools
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.text import Text
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--out',required=True,type=Path,help='New output directory')
parser.add_argument('--source-data',required=True,type=Path)
args = parser.parse_args()
out = args.out
out.mkdir(parents=True,exist_ok=False)
data = args.source_data
for receipt in json.loads((data/'input_receipts.json').read_text()):
    source = data/Path(receipt['output']).name
    assert hashlib.sha256(source.read_bytes()).hexdigest()==receipt['sha256'], source

def load(name):
    with (data/name).open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))

catalogue=load('Fig3B_65GEP_repeatability_frozen.tsv')
rep=load('Figure3B_plotted_positions.tsv')
evidence=load('Figure3C_MAIN_FINAL_plotted_positions.tsv')
detail=load('Figure3C_final_evidence_matrix.tsv')
heat=load('Figure3E_heatmap_candidate_plotted_data.tsv')
selected=load('Figure3E_selected_genes_weights_display.tsv')
lineages=['TAM','Fibroblast','Epithelial','T cell','B cell','Endothelial']
ink='#24333A'; grey='#607178'; rule='#CED8D9'; teal='#448C99'
lc=dict(zip(lineages,['#D06F1C','#5E9568','#D98E98','#67B0BF','#7091B9','#8065AD']))
roles={'PRIMARY':teal,'SECONDARY':'#C59D58','CONTEXTUAL':'#A293B5','EXCLUDED':'#D6D9DC'}
metrics={'Spectra Spearman':'spectra_spearman','Usage Spearman':'patient_usage_spearman','Top50 Jaccard':'top50_jaccard'}
key=lambda r:(r['lineage'],r['GEP'])
ckey=lambda r:(*key(r),r['category_id'])
catalog={key(r):r for r in catalogue}
assert len(catalog)==len(catalogue)==65
assert Counter(r['role'] for r in catalogue)==dict(PRIMARY=30,SECONDARY=4,CONTEXTUAL=17,EXCLUDED=14)
assert len(rep)==len({(*key(r),r['metric']) for r in rep})==195
for r in rep:
    assert Decimal(r['value'])==Decimal(r['plotted_x'])==Decimal(catalog[key(r)][metrics[r['metric']]])
    assert r['role']==catalog[key(r)]['role'] and r['aggregation']==catalog[key(r)]['aggregation']
    assert r['missing']=='False' and np.isfinite(float(r['plotted_x']))
dlookup={ckey(r):r for r in detail}
assert len(evidence)==len(dlookup)==len(detail)==300
rowkeys=list(dict.fromkeys(key(r) for r in evidence))
cats=list(dict.fromkeys(r['category_id'] for r in evidence))
assert set(rowkeys)=={k for k,v in catalog.items() if v['role']=='PRIMARY'}
assert list(itertools.product(rowkeys,cats))==[(key(r),r['category_id']) for r in evidence]
for r in evidence:
    q=dlookup[ckey(r)]
    assert (r['evidence_code'],r['method_code'])==(q['evidence_code'],q['method_code'])
    assert rowkeys[int(q['row_order'])-1]==key(r) and cats[int(q['column_order'])-1]==r['category_id']
symbols={'E':('o',25,teal,teal),'G':('o',25,'none',teal),'N':('_',16,'#B9C3C5','#B9C3C5'),'U':('s',17,'none',grey)}
assert Counter(r['evidence_code'] for r in evidence)==dict(E=83,G=6,N=203,U=8)
method_by_key={key(r):r['method_code'] for r in evidence}
assert Counter(method_by_key.values())=={'G':27,'O':3}
assert all((l=='B cell')==(method_by_key[l,g]=='O') for l,g in rowkeys)

# Pin the exact family, including bold and italic, or stop before rendering.
for face in ['Arial.ttf','Arial Bold.ttf','Arial Italic.ttf','Arial Bold Italic.ttf']:
    f=Path('/System/Library/Fonts/Supplemental')/face
    if f.exists(): font_manager.fontManager.addfont(f)
for weight,style in [('normal','normal'),('bold','normal'),('normal','italic')]:
    prop=font_manager.FontProperties(family='Arial',weight=weight,style=style)
    resolved=font_manager.findfont(prop,fallback_to_default=False)
    assert font_manager.FontProperties(fname=resolved).get_name()=='Arial'
plt.rcParams.update({'font.family':'Arial','font.size':8.4,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.55,'axes.edgecolor':grey,'xtick.color':ink,'ytick.color':ink,'text.color':ink,'axes.labelcolor':ink,'xtick.major.width':.5,'ytick.major.width':.5,'savefig.facecolor':'white','svg.hashsalt':'CRC_figure3_layout'})
W,H=183/25.4*72,222/25.4*72
fig=plt.figure(figsize=(W/72,H/72),dpi=144,facecolor='white')
def text(x,y,s,*,size=8.3,ha='left',va='center',gid=None,**kwargs):
    t=fig.text(x/W,1-y/H,s,fontsize=size,ha=ha,va=va,**kwargs)
    if gid: t.set_gid(gid)
    return t
def axis(x,y,w,h):
    return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def heading(x,y,label,title):
    text(x,y,label,size=14,weight='bold',gid=label+'-panel')
    text(x+15.5,y,title,size=9.0,weight='bold',gid=label+'-title')
def rect(x,y,w,h,**kwargs):
    p=Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=fig.transFigure,**kwargs)
    fig.add_artist(p);return p
def line(x0,y0,x1,y1,**kwargs):
    fig.add_artist(Line2D([x0/W,x1/W],[1-y0/H,1-y1/H],transform=fig.transFigure,**kwargs))

heading(5.5,11,'a','Frozen GEP catalogue')
heading(196,11,'b','Within-discovery repeatability')
a=axis(51,26,125,62)
a.set(xlim=(0,16.45),ylim=(5.6,-.6),xticks=[])
a.set_yticks(range(6),lineages,fontsize=8.35);a.tick_params(length=0,pad=3)
a.spines[:].set_visible(False)
count_report={}
for i,l in enumerate(lineages):
    offset=0
    count_report[l]={}
    for role,color in roles.items():
        n=sum(r['lineage']==l and r['role']==role for r in catalogue)
        bar=a.barh(i,n,left=offset,color=color,height=.78,lw=0)[0]
        assert bar.get_width()==n and bar.get_x()==offset and np.allclose(bar.get_facecolor(),to_rgba(color))
        if n:
            a.text(offset+n/2,i,str(n),ha='center',va='center',fontsize=8.05,color='white' if role=='PRIMARY' else ink)
        offset+=n;count_report[l][role]=n
    assert offset==int(next(r['K'] for r in catalogue if r['lineage']==l))
# Shared frozen role palette for a and b.
for x,(role,color) in zip([7,48.5,101,154.5],roles.items()):
    rect(x,94,5.5,5.5,fc=color,ec='none')
    text(x+7.9,96.8,role.title(),size=8.05)
text(7,110.6,'65 candidates   ·   51 retained   ·   30 primary',size=8.7)
b_marks=[]
for j,metric in enumerate(metrics):
    ax=axis(240+j*94.4,34.5,80.1,56.8)
    ax.set_title(metric,fontsize=8.6,pad=4.2)
    ax.set(xlim=(-.03,1.035),ylim=(5.55,-.55),xticks=[0,.5,1])
    ax.set_xticklabels(['0','0.5','1'],fontsize=8.1)
    ax.set_yticks(range(6),lineages if j==0 else ['']*6,fontsize=8.2)
    ax.tick_params(axis='y',length=0,pad=3);ax.tick_params(axis='x',length=2,pad=2)
    ax.spines['left'].set_visible(False);ax.grid(axis='x',lw=.35,color=rule)
    for role in reversed(roles):
        rr=[r for r in rep if r['role']==role and r['metric']==metric]
        xy=np.array([[float(r['plotted_x']),float(r['plotted_y'])] for r in rr])
        points=ax.scatter(*xy.T,s=15.5,c=roles[role],edgecolors='#54676A',linewidths=.31,alpha=.88,zorder=3)
        assert np.array_equal(points.get_offsets(),xy)
        b_marks.append(len(rr))

heading(5.5,129,'c','Functional evidence across 30 primary GEPs')
heading(312,129,'d','Representative human GEP gene patterns')
# Layout in physical points. Group headings above the GEP labels free up space for the ten evidence columns.
colx=np.array([47,73.2,101.2,126.5,151.9,175.8,198.5,220.6,244.4,268.7])
method_x=295
labels=['Lipid /\nlyso.','ECM\nremod.','IFN /\nantiviral','Ag\npres.','Cyto-\ntoxicity','Treg\nreg.','GC-\nassoc.','Epi.\ndiff.','WNT\nstem','Vasc.\nangio.']
for j,label in enumerate(labels):
    text(colx[j],154,label,size=8.05,ha='center',linespacing=1.03)
text(method_x,154,'G/O',size=8.2,ha='center')
cy=172
y_by_key={}
for i,l in enumerate(lineages):
    subset=[k for k in rowkeys if k[0]==l]
    if i: line(7,cy-6.1,302,cy-6.1,color=rule,lw=.5)
    text(11.7,cy,l,size=8.6,weight='bold')
    cy+=11.6
    rect(7,cy-4.9,1.6,len(subset)*10.7,fc=lc[l],ec='none')
    for k in subset:
        y_by_key[k]=cy
        text(12,cy,k[1],size=8.55)
        text(method_x,cy,method_by_key[k],size=8.25,ha='center',color=grey)
        cy+=10.7
    cy+=2.2
# Use collections for the 300 plotted symbols; independent transparent axes with point-space coordinates.
map_height=cy-164
cax=axis(0,164,304,map_height)
cax.set(xlim=(0,304),ylim=(164+map_height,164));cax.axis('off')
catx=dict(zip(cats,colx))
for status,(marker,size,fc,ec) in symbols.items():
    rr=[r for r in evidence if r['evidence_code']==status]
    xy=np.array([[catx[r['category_id']],y_by_key[key(r)]] for r in rr])
    opts={'color':fc,'linewidths':.78} if status=='N' else {'facecolors':fc,'edgecolors':ec,'linewidths':.84}
    art=cax.scatter(*xy.T,s=size,marker=marker,**opts)
    assert np.array_equal(art.get_offsets(),xy)
    art.set_gid('evidence-'+status)
ly=H-42
leg=[('E',8,ly,'Positive enrichment'),('G',146,ly,'Gene support'),('N',8,ly+13,'Tested, no positive support'),('U',146,ly+13,'Unassessed')]
for status,x,y,label in leg:
    m,s,fc,ec=symbols[status]
    fig.add_artist(Line2D([x/W],[1-y/H],ls='',marker=m,ms=np.sqrt(s),mfc=fc,mec=ec,mew=.84,transform=fig.transFigure))
    text(x+7,y,label,size=8.25)
text(7,H-13,'G   Ranked GSEA       O   Top50 ORA',size=8.25,color=grey)
# Each heatmap shows all K columns in the original numerical order, with the same z range.
weight_rows={(r['lineage'],r['GEP'],r['human_gene']):r for r in selected}
assert len(weight_rows)==36 and len(heat)==390
d_report={};max_residual=0;min_col_gap=[];heat_axes=[]
for i,l in enumerate(lineages):
    subset=[r for r in heat if r['lineage']==l]
    target=subset[0]['GEP'];assert {r['GEP'] for r in subset}=={target}
    K=int(catalog[l,target]['K'])
    lookup={(r['gene'],r['context_GEP']):r for r in subset}
    genes=[r['gene'] for r in sorted((r for r in subset if r['context_GEP']=='GEP1'),key=lambda r:int(r['row_index']))]
    assert len(lookup)==len(subset)==6*K and len(set(genes))==6
    z=np.zeros((6,K))
    for gi,g in enumerate(genes):
        ss=weight_rows[l,target,g]
        assert int(ss['within_module_order'])==gi+1
        raw=[]
        for ki in range(K):
            v=lookup[g,'GEP'+str(ki+1)]
            assert v['frozen_rank']==ss['frozen_Human_rank'] and int(v['row_index'])==gi+1
            raw.append(float(v['source_weight']))
            z[gi,ki]=float(v['display_value'])
        raw=np.array(raw)
        check=(raw-raw.mean())/raw.std(ddof=0)
        max_residual=max(max_residual,float(np.max(abs(z[gi]-check))))
        ti=int(target[3:])-1
        assert np.isclose(raw[ti],float(ss['raw_spectra_weight']),rtol=1e-10,atol=1e-14)
        assert np.isclose(z[gi,ti],float(ss['within_lineage_gene_wise_z_if_available']),atol=1e-12)
    y=147+i*74.6
    text(313,y,l+'   '+target,size=9.15,weight='bold')
    ax=axis(344,y+7.6,W-350,51.1);heat_axes.append(ax)
    im=ax.pcolormesh(np.arange(K+1)-.5,np.arange(7)-.5,z,cmap='RdBu_r',vmin=-4,vmax=4,edgecolors='face',linewidth=0,antialiased=False)
    assert np.array_equal(im.get_array().reshape(z.shape),z) and im.get_clim()==(-4,4)
    ax.set_ylim(5.5,-.5);ax.set_yticks(range(6),genes,fontsize=8.05,fontstyle='italic')
    ax.set_xticks(range(K),range(1,K+1),fontsize=8)
    ax.tick_params(length=0,pad=1.6);ax.spines[:].set_visible(False)
    target_ix=int(target[3:])-1
    ax.add_patch(Rectangle((target_ix-.5,-.5),1,6,fill=False,ec='#111111',lw=1,clip_on=False))
    ax.get_xticklabels()[target_ix].set_weight('bold')
    d_report[l]={'target':target,'genes':genes,'K':K,'cells':6*K,'weight_type':ss['raw_weight_type']}
assert max_residual<1e-12
scale=axis(367,H-32,133,3.7)
cb=fig.colorbar(im,cax=scale,orientation='horizontal',ticks=[-4,0,4]);cb.ax.tick_params(labelsize=8,length=2,pad=1)
cb.solids.set_rasterized(False)
text(410,H-10,'Within-gene z across same-group GEPs',size=8.15,ha='center')
# Check the actual renderer bounding boxes, including all categorical and numerical ticks.
fig.canvas.draw()
ren=fig.canvas.get_renderer()
pp=fig.dpi/72
texts=[]
for a in fig.findobj(Text):
    if not a.get_visible() or not a.get_text().strip(): continue
    b=a.get_window_extent(ren)
    if b.width==0 or b.height==0:continue
    texts.append((a,b))
assert len(texts)>100
def info(t):
    return {'text':t.get_text(),'size_pt':t.get_fontsize(),'font':t.get_fontfamily()}
overlap=[]
for (a,aa),(b,bb) in itertools.combinations(texts,2):
    x=min(aa.x1,bb.x1)-max(aa.x0,bb.x0);y=min(aa.y1,bb.y1)-max(aa.y0,bb.y0)
    if min(x,y)>.12*pp:
        overlap.append([a.get_text(),b.get_text(),round(x/pp,2),round(y/pp,2)])
outside=[info(t) for t,b in texts if min(b.x0,b.y0)<-.01 or b.x1>fig.bbox.x1+.01 or b.y1>fig.bbox.y1+.01]
qa={'page_mm':[183,222],'bottom_column_ratio':[.60,.40],'all_data_texts':len(texts),'smallest_text_pt':min(a.get_fontsize() for a,b in texts),'fonts':sorted({x.get_fontfamily()[0] for x,b in texts}),'renderer_text_box_intersections':overlap,'outside_page':outside,'original_roles':count_report,'repeatability_plotted':sum(b_marks),'evidence_codes':dict(Counter(r['evidence_code'] for r in evidence)),'methods_programmes':dict(Counter(method_by_key.values())),'tested_no_positive_with_negative_significant_terms':sum(r['evidence_code']=='N' and int(r['n_negative_significant_GSEA_terms'])>0 for r in detail),'heatmaps':d_report,'heatmap_cells':len(heat),'weight_display_max_abs_replay_error':max_residual}
(out/'render_checks.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2)+'\n')
assert not overlap and not outside and qa['smallest_text_pt']>=8, (overlap,outside)
for ext in ['pdf','svg','png']:
    fig.savefig(out/f'Figure3_layout_revision.{ext}',dpi=450)
plt.close(fig)
print(json.dumps({k:qa[k] for k in ['all_data_texts','smallest_text_pt','renderer_text_box_intersections','outside_page']}))
