#!/usr/bin/env python3
"""Plot the completed aggregate-level 30-GEP analysis without recalibration."""
from pathlib import Path
from collections import defaultdict
import argparse
import csv

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen.canvas import Canvas

GROUPS = {
    'TAM':('#B85C19','TAM'), 'Fibroblast':('#4A8458','Fibroblast'),
    'Epithelial':('#B85C78','Epithelial'), 'T_cell':('#167D8E','T cell'),
    'B_cell':('#315E8B','B cell'), 'Endothelial':('#755B9C','Endothelial'),
}
INK = '#18292E'
MUTED = '#56676B'
GRID = '#DCE5E6'
TEAL = '#147D83'
AMBER = '#B46022'
PLUM = '#714E8D'
SCOPE = 'figure6_tumor_63'
FIXED = 'fixed_human_reference_robust_z'
CP125 = 'conditional_percentile_1.25'
CP140 = 'conditional_percentile_1.4'
W,H = A4
L = 32

def tsv(root,name):
    with (root/name).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def num(value):
    return None if value in (None,'NA','') else float(value)

def color(code):
    return HexColor(code)

def text(c,x,y,s,size=9,fill=INK,bold=False,align='left'):
    c.setFillColor(color(fill))
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align](x,y,str(s))

def line(c,x1,y1,x2,y2,stroke=GRID,width=.5):
    c.setStrokeColor(color(stroke))
    c.setLineWidth(width)
    c.line(x1,y1,x2,y2)

def dot(c,x,y,marker,fill,size=2.8):
    c.setStrokeColor(color(fill))
    c.setFillColor(color(fill))
    c.setLineWidth(1.0)
    if marker=='filled':
        c.circle(x,y,size,stroke=0,fill=1)
    elif marker=='open':
        c.circle(x,y,size,stroke=1,fill=0)
    else:
        p = c.beginPath()
        p.moveTo(x,y+size+0.4);p.lineTo(x+size+0.4,y);p.lineTo(x,y-size-0.4)
        p.lineTo(x-size-0.4,y);p.close()
        c.drawPath(p,stroke=1,fill=0)

def key(c,x,y,label,marker,fill):
    dot(c,x+4,y+2,marker,fill)
    text(c,x+12,y,label,8)

def frame(c,page,title,subtitle):
    text(c,L,H-34,'HUMAN REFERENCE CALIBRATION',9,TEAL,True)
    text(c,L,H-59,title,18,INK,True)
    text(c,L,H-77,subtitle,9,MUTED)
    line(c,L,32,W-L,32)
    text(c,L,20,'Technical validation candidate  |  Aggregate-level descriptive analysis',7.5,MUTED)
    text(c,W-L,20,f'{page} / 4',7.5,MUTED,align='right')

def tracks(c,programs):
    rows = {}
    y = H-142
    previous = None
    for lineage,gep in programs:
        if previous is not None and lineage!=previous:
            line(c,L,y+8,W-L,y+8)
            y -= 5
        if lineage!=previous:
            group_color,label = GROUPS[lineage]
            text(c,L,y-3,label,8.7,group_color,True)
        text(c,L+87,y-3,gep,8.3)
        rows[lineage,gep] = y
        y -= 18.4
        previous = lineage
    return rows

def axis(c,x0,x1,y0,y1,minimum,maximum,ticks,title):
    def x(value):
        return x0+(value-minimum)/(maximum-minimum)*(x1-x0)
    for tick in ticks:
        xx = x(tick)
        center = tick==0 and minimum<0
        line(c,xx,y0-8,xx,y1+7,stroke='#9BAEAF' if center else GRID,width=.8 if center else .5)
        text(c,xx,y1+11,f'{tick:g}',7.5,MUTED,align='center')
    text(c,(x0+x1)/2,y1+27,title,8.5,MUTED,True,align='center')
    return x

def points(c,x,y,triplets):
    for i,(value,marker,fill) in enumerate(triplets):
        if value is not None:
            dot(c,x(value),y+(len(triplets)-1-2*i)*2.4,marker,fill,2.6)

def rho_points(c,x,y,a,b):
    for i,(v,marker,fill) in enumerate(((a,'filled',MUTED),(b,'open',TEAL))):
        if v is not None:
            dot(c,x(v),y+2.5-5*i,marker,fill,2.8)

def plot(root):
    ranks = tsv(root,'Calibration_rank_summary.tsv')
    coverage = tsv(root,'Calibration_coverage_summary.tsv')
    association = tsv(root,'Detection_complexity_association.tsv')
    windows = tsv(root,'Matching_window_sensitivity.tsv')
    rank125 = {(r['lineage'],r['GEP']):r for r in ranks if r['comparison']=='rz_vs_cp125'}
    programs = list(rank125)
    assert len(programs)==30
    scope_cover = {(r['lineage'],r['GEP'],r['method']):r for r in coverage if r['scope']==SCOPE}
    same_records = {(r['lineage'],r['GEP'],r['score_type']):r for r in association
                    if r['scope']==SCOPE and r['analysis_set']=='common_samples_rz_vs_cp125'}
    width_check = {(r['lineage'],r['GEP']):r for r in windows if r['scope']==SCOPE}
    pdf = root/'Cross_calibration_diagnostic_figures.pdf'
    c = Canvas(str(pdf),pagesize=A4,pageCompression=1,invariant=1)
    c.setTitle('Six-lineage cross-calibration diagnostics')

    frame(c,1,'Model ranks depend on the calibration',
          'Fixed robust Z versus conditional percentile (1.25); 30 primary GEPs.')
    key(c,35,H-98,'Full available records per method','filled',MUTED)
    key(c,252,H-98,'Identical records within each model','open',TEAL)
    p = tracks(c,programs)
    x = axis(c,171,471,min(p.values()),max(p.values()),-1,1,[-1,-.5,0,.5,1],'Model-rank Spearman rho')
    # Legend occupies the top axis-title line on this page; use a separate n-column.
    text(c,557,max(p.values())+11,'Shared models',7.8,MUTED,True,'right')
    for k,y in p.items():
        row=rank125[k]
        rho_points(c,x,y,num(row['rho_model_full_samples_shared_models']),num(row['rho_model_common_samples']))
        text(c,557,y-3,row['n_models_shared_common_samples'],8,align='right')
    text(c,L,60,'Model values are medians across eligible tumour sample records. Rank 1 denotes the highest value.',8,MUTED)
    c.showPage()

    frame(c,2,'Coverage across samples and models',
          'Figure 6 scope: 63 tumour sample records and 17 model labels per GEP.')
    for x0,label,marker,fill in ((35,'Fixed robust Z','filled',MUTED),
                                 (182,'Conditional 1.25','open',TEAL),
                                 (330,'Conditional 1.4','diamond',PLUM)):
        key(c,x0,H-98,label,marker,fill)
    p = tracks(c,programs)
    sx = axis(c,162,350,min(p.values()),max(p.values()),0,63,[0,15,30,45,63],'Available sample records')
    mx = axis(c,385,553,min(p.values()),max(p.values()),0,17,[0,4,8,12,17],'Available models')
    for k,y in p.items():
        for fn,field in [(sx,'n_samples_available'),(mx,'n_models_available_figure6')]:
            points(c,fn,y,[(num(scope_cover[(*k,m)][field]),marker,fill)
                      for m,marker,fill in ((FIXED,'filled',MUTED),(CP125,'open',TEAL),(CP140,'diamond',PLUM))])
    text(c,L,60,'A model is available if its median includes at least one available tumour sample record.',8,MUTED)
    c.showPage()

    frame(c,3,'Detection complexity and score ranks',
          'Mouse records with both fixed robust Z and conditional percentile (1.25).')
    key(c,35,H-98,'Raw score / fixed robust Z','filled',MUTED)
    key(c,250,H-98,'Conditional percentile (1.25)','open',TEAL)
    p = tracks(c,programs)
    x = axis(c,175,480,min(p.values()),max(p.values()),-1,1,[-1,-.5,0,.5,1],'Score-complexity Spearman rho')
    text(c,557,max(p.values())+11,'Records',8,MUTED,True,'right')
    for k,y in p.items():
        raw,rz,cp = (same_records[(*k,m)] for m in ('raw',FIXED,CP125))
        assert raw['spearman_rho']==rz['spearman_rho']
        rho_points(c,x,y,num(raw['spearman_rho']),num(cp['spearman_rho']))
        text(c,557,y-3,raw['n_finite_paired_records'],8,align='right')
    text(c,L,60,'Detection complexity may reflect assay properties, cell composition or biological state.',8,MUTED)
    c.showPage()

    frame(c,4,'Sensitivity to the matching window',
          'Conditional percentiles using factors 1.25 and 1.4 on the original tumour records.')
    key(c,35,H-98,'Paired absolute percentile difference','filled',AMBER)
    key(c,309,H-98,'Model rank concordance','open',TEAL)
    p = tracks(c,programs)
    maximum = max(num(r['median_abs_paired_percentile_change']) for r in width_check.values())
    assert maximum<=.1
    x = axis(c,159,323,min(p.values()),max(p.values()),0,.1,[0,.025,.05,.075,.1],
             'Median absolute percentile change')
    xr = axis(c,348,493,min(p.values()),max(p.values()),-1,1,[-1,-.5,0,.5,1],'Common-sample model rho')
    text(c,557,max(p.values())+11,'New records',7.8,MUTED,True,'right')
    for k,y in p.items():
        row=width_check[k]
        delta=num(row['median_abs_paired_percentile_change'])
        rho=num(row['matching_window_rho_model_common_samples'])
        if delta is not None:
            dot(c,x(delta),y,'filled',AMBER)
        if rho is not None:
            dot(c,xr(rho),y,'open',TEAL)
        text(c,557,y-3,row['n_gained'],8,align='right')
    text(c,L,60,'Both windows require five matched patients and remain inside the observed Human complexity range.',8,MUTED)
    c.showPage()
    c.save()

if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('analysis_directory',type=Path)
    args = p.parse_args()
    plot(args.analysis_directory)

