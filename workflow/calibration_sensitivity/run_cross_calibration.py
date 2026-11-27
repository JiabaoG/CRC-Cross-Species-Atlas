#!/usr/bin/env python3
"""Run aggregate-level cross-calibration after exact formal and pilot checks."""
import argparse
import csv
import gzip
import io
import json
import math
import sys
import traceback
from collections import Counter
from pathlib import Path

import historical_pilot as P
from verify_pilot import replay as replay_pilot
from frozen_input import load_frozen
from conditional_calibration import bcell_fixed_reference, conditional
from comparisons import write_comparison_tables

GROUP_ORDER = ('TAM','Fibroblast','Epithelial','T_cell','B_cell','Endothelial')
RELEASE_ROSTER = {'TAM':9,'Fibroblast':5,'Epithelial':4,'T_cell':6,'B_cell':3,'Endothelial':3}
MISSING_SAMPLE = 'NO_SCORED_LINEAGE_RECORD'
BELOW_GATE = 'BELOW_TECHNICAL_COUNT_GATE'
AVAILABLE = 'AVAILABLE'

def save(path, value):
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

def write_samples(path, rows):
    with path.open('xb') as raw:
        with gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) as zipped:
            with io.TextIOWrapper(zipped, encoding='utf-8', newline='') as text:
                writer = csv.DictWriter(text,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
                writer.writeheader()
                for row in rows:
                    writer.writerow({k:'NA' if v is None else v for k,v in row.items()})

def latest_models(models):
    final = P.BASE/'Figure6_final_20261124'
    local = final/'Figure6_model_order_final.tsv'
    reorder = P.tsv(P.local(local,'Current Figure 6 model labels and sample order'))
    P.local(final/'Modification_summary.md','Figure 6 grouping and score invariance')
    earlier = P.key_index(models,'model_uid')
    P.require(set(P.key_index(reorder,'model_uid'))==set(earlier),'Final model set differs from frozen data')
    P.require([int(r['new_row']) for r in reorder]==list(range(1,18)),'Final display order ambiguous')
    for row in reorder:
        old = earlier[row['model_uid']]
        P.require(old['dataset_uid']==row['dataset_uid'] and
                  int(old['composition_sample_records'])==int(row['sample_records']) and
                  row['frozen_tissue_label']=='Tumor','Final model keys, sources or scope mismatch')
    return [{'model_uid':r['model_uid'],'model_label':r['display_label'],'figure6_order':int(r['new_row']),
             'dataset_uid':r['dataset_uid'],'figure_group_label':r['figure_group_label'],
             'n_figure6_tumor_records':int(r['sample_records'])} for r in reorder]

def alternate_fixed(lin, item):
    if lin=='B_cell':
        center,mad,scale,_ = bcell_fixed_reference([score for _,score,_ in item['patients']])
        return center,mad,scale,1.4826,'MAD_ONLY_INVALID_IF_NONPOSITIVE','computed_from_frozen_eligible_PIDs'
    audit = item['fixed_reference_audit']
    # The history gate verifies native multipliers and production scales,
    # including the originally defined T-cell fallback order.
    return (audit['centre'],audit['unscaled_MAD'],audit['scale'],audit['multiplier'],
            audit['fallback'] if lin=='T_cell' else 'MAD_ONLY','verified_saved_production_constants')

def fields_from_match(match,name):
    mapping={'score':'percentile','n_matches':'n','status':'status','window_low':'window_low',
             'window_high':'window_high','matched_PID_list':'pids','matched_median':'center',
             'mouse_minus_matched_median':'delta','n_lower_LOO':'smaller','n_tied_LOO':'tied'}
    return {f'{name}_{out}':match.get(key) for out,key in mapping.items()}

def score_group(lin, gep, item, models):
    patients = item['conditional_patients']
    center,mad,scale,mult,rule,fixed_origin = alternate_fixed(lin,item)
    depths = [d for _,_,d in patients]
    depth_lo,depth_hi = min(depths),max(depths)
    formal_type = item['current_type']
    formal_values = item['cal']
    is_b = lin=='B_cell'
    for uid, meta in item['frame'].items():
        raw = item['raw'].get(uid)
        cal = formal_values.get(uid)
        formal_score = P.num(cal[formal_type]) if cal else None
        raw_score = P.num(raw['sample_median_score']) if raw else None
        depth = P.num(raw['median_background_genes_expressed']) if raw else None
        eligible = meta['technical_eligible']=='True'
        rz = None
        a = {}
        b = {}
        if not raw:
            reason = MISSING_SAMPLE
        elif not eligible:
            reason = BELOW_GATE
        elif raw_score is None:
            reason = 'INVALID_RAW_SCORE'
        else:
            reason = AVAILABLE
            if scale is not None and math.isfinite(scale) and scale>0 and (not is_b or mad>0):
                rz = (raw_score-center)/scale
            if depth is not None:
                a = conditional(depth,raw_score,patients,1.25)
                b = conditional(depth,raw_score,patients,1.40)
        rz_status = (AVAILABLE if rz is not None else
                     ('INVALID_FIXED_REFERENCE_MAD' if is_b else 'INVALID_FIXED_REFERENCE_SCALE')
                     if reason==AVAILABLE else reason)
        cp_reason = reason if reason!=AVAILABLE else 'MISSING_DETECTION_COMPLEXITY'
        a.setdefault('status',cp_reason)
        b.setdefault('status',cp_reason)
        if a.get('n') is not None:
            P.require(b['n']>=a['n'],'Wider window excluded a candidate PID')
        if a.get('percentile') is not None:
            P.require(b.get('percentile') is not None,'Coverage regressed with wider window')
        for candidate in (a,b):
            x = candidate.get('percentile')
            P.require(x is None or (0 <= x <= 1),'Invalid percentile')

        reproduced = a.get('percentile') if is_b else rz
        P.require(P.close(formal_score,reproduced),f'Official sample rerender drift at {lin} {gep} {uid}')
        yield dict(lineage=lin,GEP=gep,sample_uid=uid,sample_group_key=meta['sample_group_key'],
                   model_uid=meta['model_uid'],dataset_uid=meta['dataset_uid'],tissue_status=meta['tissue_status'],
                   figure6_tumor_scope=meta['tissue_status']=='Tumor' and meta['model_uid'] in models,
                   n_lineage_cells=P.num(meta['n_cells']),technical_eligible=eligible,
                   raw_version=item['ver'],frozen_calibration_version=meta['calibration_version'],
                   effective_background_pairs=item['spec']['effective_background_pairs'],
                   effective_background_SHA256=item['spec']['background_SHA256'],
                   effective_signature_SHA256=item['signature_sha256'],
                   raw_score=raw_score,detection_complexity=depth,
                   eligible_human_PIDs=len(patients),finite_human_complexity_min=depth_lo,
                   finite_human_complexity_max=depth_hi,official_type=formal_type,
                   official_score=formal_score,official_status=meta['NA_reason'],
                   fixed_median=center,fixed_unscaled_MAD=mad,fixed_robust_scale=scale,
                   fixed_MAD_multiplier=mult,fixed_scale_rule=rule,fixed_constants_source=fixed_origin,
                   fixed_fallback_triggered=False,rz_score=rz,rz_status=rz_status,
                   **fields_from_match(a,'cp125'),**fields_from_match(b,'cp140'))

def run(out, gate_only):
    qa = out/'QA'
    qa.mkdir(exist_ok=True)
    stage = 'formal_replay'
    try:
        models, items, replay = load_frozen(P)
        P.require(Counter(l for l,g in items)==RELEASE_ROSTER,'Incorrect frozen Primary GEP roster')
        P.write_tsv(qa/'Historical_calibration_replay.tsv',replay)
        print('PASS 30 formal programmes; frozen sample, model, and NA identities validated',flush=True)
        stage = 'pilot_replay'
        pilot = replay_pilot()
        save(qa/'Historical_pilot_replay.json',pilot)
        print('PASS three pilot programmes; 228 sample rows, 51 model rows, and diagnostic dictionary',flush=True)
        stage = 'final_scope'
        models = latest_models(models)
        P.require(sum(m['n_figure6_tumor_records'] for m in models)==63,'Incorrect current Figure 6 scope')
        P.write_tsv(qa/'Input_binding_and_checks.tsv',P.PREFLIGHT)
        if gate_only:
            return
        stage = 'cross_calibration'
        order = sorted(items,key=lambda g:(GROUP_ORDER.index(g[0]),int(g[1][3:])))
        model_set = {m['model_uid'] for m in models}
        samples = [r for lin,gep in order for r in score_group(lin,gep,items[lin,gep],model_set)]
        P.require(len(samples)==2280 and all(key['figure6_tumor_scope'] in (True,False) for key in samples),
                  'Unexpected scored universe')
        write_samples(out/'Cross_calibration_all30_GEP_scores.tsv.gz',samples)
        print('PASS 2,280 frozen record-GEP positions; both windows and fixed robust Z',flush=True)
        stage = 'descriptive_comparisons'
        summary = write_comparison_tables(samples,models,out,
                     human_refs={key:items[key]['patients'] for key in items})
        save(qa/'Cross_calibration_summary.json',{
            'output_table_row_counts':{name:len(rows) for name,rows in summary.items()},
            'historical_formal_finite_samples':sum(m['sample_formal_finite'] for m in replay),
            'historical_formal_finite_models':sum(m['figure6_models_finite'] for m in replay),
            'fixed_sample_gep_positions':sum(r['rz_score'] is not None for r in samples),
            'cp125_sample_gep_positions':sum(r['cp125_score'] is not None for r in samples),
            'cp140_sample_gep_positions':sum(r['cp140_score'] is not None for r in samples),
        })
        print('PASS ranking, matching-window, coverage, and detection-complexity diagnostics',flush=True)
    except Exception as e:
        if P.PREFLIGHT and not (qa/'Input_binding_and_checks.tsv').exists():
            P.write_tsv(qa/'Input_binding_and_checks.tsv',P.PREFLIGHT)
        save(qa/'BLOCKED.json',dict(stage=stage,exception_type=type(e).__name__,reason=str(e)))
        print(f'BLOCKED at {stage}: {e}',file=sys.stderr,flush=True)
        traceback.print_exc()
        raise

if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--gate-only',action='store_true')
    args = cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if any(args.out.glob('Cross_calibration_all30_GEP_scores*')):
        raise FileExistsError('Use a fresh output directory for each run')
    print(f'Python {sys.version.split()[0]} | reference aggregate tables only | output {args.out.resolve()}',flush=True)
    run(args.out,args.gate_only)

