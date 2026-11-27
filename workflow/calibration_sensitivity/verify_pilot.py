"""Replay the archived pilot unchanged and compare its sample, model and diagnostic outputs."""
from collections.abc import Mapping
from pathlib import Path
import json
import math

import historical_pilot as P

def verify_value(actual, expected, where):
    if isinstance(actual, Mapping):
        actual = {str(k):v for k,v in actual.items()}
        P.require(isinstance(expected, Mapping) and actual.keys()==expected.keys(), f"{where}: mismatched key sets")
        for key, value in actual.items():
            verify_value(value, expected[key], f'{where}.{key}')
    elif isinstance(actual, list):
        P.require(isinstance(expected,list) and len(actual)==len(expected), f'{where}: mismatched list size')
        for i,(a,b) in enumerate(zip(actual,expected,strict=True)):
            verify_value(a,b,f'{where}[{i}]')
    elif isinstance(actual, bool):
        P.require(str(actual)==str(expected), f'{where}: {actual!r} versus {expected!r}')
    elif isinstance(actual, (float,int)):
        P.require(math.isclose(float(actual),float(expected),rel_tol=0,abs_tol=1e-12),f'{where}: {actual!r} versus {expected!r}')
    else:
        P.require(actual==expected or (actual is None and expected=='NA'), f'{where}: {actual!r} versus {expected!r}')

def replay():
    model_rows, info = P.load_and_validate()
    samples, model_data = [], []
    for lineage, _ in P.PROGRAMS:
        subset = P.pilot_samples(lineage,info[lineage],[row['model_uid'] for row in model_rows])
        samples.extend(subset)
        model_data.extend(P.model_comparison(lineage,info[lineage],subset,model_rows))
    root = P.BASE/'Calibration_sensitivity_pilot_20261123'
    for rows, name in ((samples,'03_pilot_sample_scores.tsv'), (model_data,'04_pilot_model_comparison.tsv')):
        archive = P.tsv((root/name).read_bytes())
        verify_value(rows, archive, name)
    diag = P.diagnostics(samples,model_data)
    archive = json.loads((root/'pilot_summary.json').read_text())
    verify_value(diag,archive,'pilot_summary.json')
    return {
        'status':'PASS',
        'script_sha256':P.digest(Path(P.__file__).read_bytes()),
        'archived_files':{name:P.digest((root/name).read_bytes()) for name in (
            '03_pilot_sample_scores.tsv','04_pilot_model_comparison.tsv','pilot_summary.json')},
        'sample_rows':len(samples),'model_rows':len(model_data),'program_count':len(P.PROGRAMS),
        'tolerance':1e-12,'rank_diagnostics':{lin:{
            'common_sample_model_rho':data['common_samples_model_ranks']['rho'],
            'full_available_model_rho':data['available_model_ranks']['rho'],
        } for lin,data in diag.items()}
    }

