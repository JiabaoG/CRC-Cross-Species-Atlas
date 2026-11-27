"""Independent release checks on delivered numbers and samples."""
from collections import defaultdict
from pathlib import Path
from statistics import median
import argparse
import csv
import gzip
import math

import numpy as np
from pypdf import PdfReader

PAIRS = {'rz_vs_cp125':('rz','cp125'), 'rz_vs_cp140':('rz','cp140'), 'cp125_vs_cp140':('cp125','cp140')}

def read(p):
    opener = gzip.open if p.suffix=='.gz' else open
    with opener(p,'rt',encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def number(value):
    return None if value in ('NA','') else float(value)

def same(a,b):
    return a==b or (a is not None and b is not None and math.isclose(a,b,abs_tol=1e-12,rel_tol=0))

def rank(seq):
    arr=np.array(seq)
    return 1+(arr[:,None]<arr).sum(axis=1)+.5*((arr[:,None]==arr).sum(axis=1)-1)

def rho(points):
    if len(points)<3:
        return None
    a,b=(rank(q) for q in zip(*points,strict=True))
    return None if np.ptp(a)==0 or np.ptp(b)==0 else float(np.corrcoef(a,b)[0,1])

def check(root):
    samples=read(root/'Cross_calibration_all30_GEP_scores.tsv.gz')
    models=read(root/'Calibration_model_rank_comparison.tsv')
    summaries=read(root/'Calibration_rank_summary.tsv')
    assert (len(samples),len(models),len(summaries))==(2280,1530,90)
    index={}
    roster=defaultdict(list)
    for s in samples:
        prog=(s['lineage'],s['GEP'])
        key=(*prog,s['sample_uid'])
        assert key not in index
        index[key]=s
        if s['figure6_tumor_scope']=='True':
            roster[(*prog,s['model_uid'])].append(s['sample_uid'])
        for f in ('rz','cp125','cp140'):
            x=number(s[f'{f}_score'])
            assert (x is not None)==(s[f'{f}_status']=='AVAILABLE')
            if x is not None:
                assert s['technical_eligible']=='True' and math.isfinite(x)
                if f!='rz':
                    assert 0 <= x <= 1 and int(s[f'{f}_n_matches'])>=5
                    assert float(s['finite_human_complexity_min']) <= float(s['detection_complexity']) <= float(s['finite_human_complexity_max'])
                    expect=(int(s[f'{f}_n_lower_LOO'])+.5*int(s[f'{f}_n_tied_LOO']))/int(s[f'{f}_n_matches'])
                    assert x==expect
        f='cp125' if s['lineage']=='B_cell' else 'rz'
        assert same(number(s[f'{f}_score']),number(s['official_score']))
    all_full=defaultdict(list)
    all_same=defaultdict(list)
    for m in models:
        prog=(m['lineage'],m['GEP'])
        a,b=PAIRS[m['comparison']]
        scope_model=roster[(*prog,m['model_uid'])]
        assert len(scope_model)==int(m['n_figure6_tumor_records'])
        score=lambda uid,method:number(index[(*prog,uid)][f'{method}_score'])
        split=lambda value:set(value.split(';'))-{''}
        aa={uid for uid in scope_model if score(uid,a) is not None}
        bb={uid for uid in scope_model if score(uid,b) is not None}
        cc=aa&bb
        assert split(m['A_available_sample_UIDs'])==aa and split(m['B_available_sample_UIDs'])==bb
        assert split(m['common_sample_UIDs'])==cc and len(cc)==int(m['n_common_samples'])
        values=[]
        for name,method,subset in [('A_full',a,aa),('B_full',b,bb),('A_common_samples',a,cc),('B_common_samples',b,cc)]:
            x=median(score(uid,method) for uid in subset) if subset else None
            assert same(x,number(m[f'median_{name}']))
            values.append(x)
        if aa and bb: all_full[(*prog,m['comparison'])].append(tuple(values[:2]))
        if cc: all_same[(*prog,m['comparison'])].append(tuple(values[2:]))
    for s in summaries:
        k=(s['lineage'],s['GEP'],s['comparison'])
        assert same(rho(all_full[k]),number(s['rho_model_full_samples_shared_models']))
        assert same(rho(all_same[k]),number(s['rho_model_common_samples']))
    assert len(PdfReader(root/'Cross_calibration_diagnostic_figures.pdf').pages)==4
    print('QA PASS: 2,280 sample rows; exact validity/mid-percentile steps; all 1,530 model rows and 180 ranking correlations rechecked; 4 PDF pages.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('analysis_directory',type=Path)
    check(p.parse_args().analysis_directory)

