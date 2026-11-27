"""Render Supplementary Fig. 2 offline from the archived panel Source Data."""
import argparse
import csv
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.text import Text
import numpy as np

FILES=['a_TAM','b_Fibroblast','c_Epithelial','d_T_cell','e_B_cell','f_Endothelial']
GROUP=['TAM','Fibroblast','Epithelial','T cell','B cell','Endothelial']
FROZEN=[16,7,16,13,7,6]
DESIGN=['20 fits per K · 100 at K9, K15 and K16',
        '50 fits per K · 100 at K5, K7 and K12',
        '100 fits per K · screen extended to K17–20',
        '50 fits per K · consensus reviewed at K11–14',
        '5 balanced draws · 30 fits per K · 100 at K6–7',
        '100 fits per K · consensus reviewed at K5–7']
XTICKS=[[4,8,12,16,20],[4,7,10,12],[6,10,13,16,20],[5,8,10,13,16,18],[4,7,10,12],[3,6,9,12]]
ERROR_AXES=[((26.05,28.42),[26.4,27.2,28]),((4.36,4.71),[4.4,4.5,4.6]),
            ((112.4,124.4),[114,118,122]),((44.14,45.92),[44.4,45,45.6]),
            ((34.1,36.3),[34.4,35.2,36]),((6.64,7.42),[6.8,7,7.2])]
TEAL='#367E8A'; OCHRE='#A66A39'; INK='#1E2C32'; SUB='#53646C'; GRID='#DCE2E3'
W=183/25.4*72
H=192/25.4*72
def read(source_data, name):
    with (source_data/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def render(out, source_data, fontdir):
    out.mkdir(exist_ok=False,parents=True)
    if any((out/('Supplementary_Fig2_K_selection.'+e)).exists() for e in ['svg','pdf','png']):
        raise FileExistsError('This render would replace an existing figure')
    for name in ['Arial.ttf','Arial Bold.ttf']:
        if (fontdir/name).exists():font_manager.fontManager.addfont(fontdir/name)
    for w in ['normal','bold']:font_manager.findfont(font_manager.FontProperties(family='Arial',weight=w),fallback_to_default=False)
    mpl.rcParams.update({'font.family':'Arial','font.size':8.1,'text.color':INK,'axes.labelcolor':INK,'xtick.color':SUB,'ytick.color':SUB,
                         'axes.edgecolor':'#7B898D','axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,
                         'svg.fonttype':'none','pdf.fonttype':42,'svg.hashsalt':'CRC-Supp2-K','savefig.facecolor':'white'})
    fig=plt.figure(figsize=(W/72,H/72),dpi=144)
    def label(x,y,s,size=8,**kwargs):
        return fig.text(x/W,1-y/H,s,fontsize=size,va='center',**kwargs)
    geom={}
    for j,stem in enumerate(FILES):
        panel=stem[0]; x=6+(j%2)*259.2; y=13+(j//2)*160
        label(x,y,panel,size=13.5,weight='bold')
        label(x+16,y,GROUP[j],size=11,weight='bold')
        label(x+238,y,f'Frozen K = {FROZEN[j]}',size=8.5,ha='right',color=SUB)
        label(x+16,y+15,DESIGN[j],size=8.1,color=SUB)
        rows=read(source_data, stem+'.tsv')
        arr=defaultdict(list)
        for r in rows:arr[(r['stage'],int(r['discovery_seed']))].append(r)
        kk=[int(r['K']) for r in rows];xmin,xmax=min(kk),max(kk)
        for m,metric in enumerate(['silhouette','prediction_error']):
            col=(TEAL,OCHRE)[m]; mult=(1,1e6)[m]
            xp=x+49; yp=y+31+m*56; width=189; height=44
            ax=fig.add_axes([xp/W,1-(yp+height)/H,width/W,height/H])
            ax.spines[['top','right']].set_visible(False)
            ax.set_axisbelow(True);ax.grid(axis='y',color=GRID,lw=.45)
            ax.set_xlim(xmin-.34,xmax+.34)
            lim,ticks=((.68,1.025),[.70,.85,1.0]) if m==0 else ERROR_AXES[j]
            ax.set_ylim(lim);ax.set_yticks(ticks)
            ax.set_yticklabels([f'{t:.2f}' if m==0 else f'{t:g}' for t in ticks],fontsize=8.1)
            ax.tick_params(axis='y',length=2,pad=2.2)
            ax.set_ylabel(('Silhouette','Error (millions)')[m],fontsize=8.35,labelpad=2.5,color=col)
            ax.set_xticks(XTICKS[j]);ax.tick_params(axis='x',length=2 if m else 0,labelbottom=bool(m),pad=2.2,labelsize=8.1)
            if m:
                ax.set_xlabel('K',fontsize=8.3,labelpad=.9)
                for lab in ax.get_xticklabels():
                    if lab.get_text()==str(FROZEN[j]):lab.set_weight('bold');lab.set_color(INK)
            line=ax.axvline(FROZEN[j],ls=(0,(2,2)),color='#586569',lw=.78,zorder=1)
            line.set_gid(f'guide-{panel}-{metric}')
            geom[panel+'-'+metric]=dict(box_pt=[xp,yp,width,height],xlim=list(ax.get_xlim()),ylim=list(ax.get_ylim()),scale=mult)
            for stage,seed in sorted(arr,key=lambda key:(key[0]=='fine',key[1])):
                ss=arr[stage,seed];xs=np.array([int(r['K']) for r in ss]);ys=np.array([float(r[metric])/mult for r in ss])
                assert np.all((lim[0]<ys)&(ys<lim[1])) and list(xs)==sorted(xs)
                coarse=stage=='screen';five=j==4
                art,=ax.plot(xs,ys,linestyle='-' if coarse else 'none',marker='o' if coarse else 'D',
                    color=col,linewidth=(.72 if five else 1.05),markersize=(2.65 if five else 3.1) if coarse else 5.6,
                    markerfacecolor=col if coarse else 'none',markeredgecolor=col,markeredgewidth=.42 if coarse else .95,
                    alpha=(.58 if five and coarse else .9 if five else 1),zorder=3 if coarse else 4)
                art.set_gid(f'data-{panel}-{metric}-{stage}-{seed}')
                assert np.array_equal(art.get_xdata(),xs) and np.array_equal(art.get_ydata(),ys)
        if j==4:
            fine=[r for r in read(source_data, 'e_B_cell_cross_seed_recurrence.tsv') if r['stage']=='fine']
            val={int(r['K']):float(r['pairwise_Pearson_median']) for r in fine}
            label(x+15,y+157,f"Median matched Pearson at 100 fits    K6  {val[6]:.4f}     K7  {val[7]:.4f}",size=8.0)
    y=H-19
    for x,mark,s in [(78,'o','Screen'),(165,'D','Fine screen')]:
        obj=Line2D([x/W], [1-y/H],linestyle='none',marker=mark,markersize=4.2 if mark=='o' else 5.6,
                   markeredgecolor=INK,markerfacecolor=INK if mark=='o' else 'none',transform=fig.transFigure)
        fig.add_artist(obj);label(x+7,y,s,size=8.4)
    fig.add_artist(Line2D([267/W,279/W],[1-y/H]*2,ls=(0,(2,2)),lw=.85,color=SUB,transform=fig.transFigure))
    label(283,y,'Frozen K',size=8.4)
    label(367,y,'Error axes vary by cell group',size=8.05,color=SUB)
    fig.canvas.draw(); renderer=fig.canvas.get_renderer(); pp=fig.dpi/72
    texts=[(t,t.get_window_extent(renderer)) for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    texts=[(t,b) for t,b in texts if b.width>0 and b.height>0]
    overlap=[]
    for (a,p),(b,q) in combinations(texts,2):
        dx=min(p.x1,q.x1)-max(p.x0,q.x0);dy=min(p.y1,q.y1)-max(p.y0,q.y0)
        if min(dx,dy)>.15*pp:overlap.append([a.get_text(),b.get_text(),float(dx/pp),float(dy/pp)])
    off=[t.get_text() for t,b in texts if b.x0<0 or b.y0<0 or b.x1>W*pp or b.y1>H*pp]
    check={'panels':geom,'text_boxes':len(texts),'min_text_pt':min(t.get_fontsize() for t,_ in texts),'overlaps':overlap,'out_of_bounds':off}
    (out/'geometry_QA.json').write_text(json.dumps(check,indent=2)+'\n')
    assert not overlap and not off, (overlap,off)
    for ext in ['pdf','svg','png']:
        fig.savefig(out/('Supplementary_Fig2_K_selection.'+ext),dpi=600)
    plt.close(fig)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--source-data',required=True,type=Path)
    ap.add_argument('--font-dir',required=True,type=Path)
    args=ap.parse_args()
    render(args.out,args.source_data,args.font_dir)
