#!/usr/bin/env python3
"""Run the three-GEP pilot using the frozen patient/sample tables only."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
from collections import Counter
from pathlib import Path
from statistics import median
from zipfile import ZipFile

BASE = Path(os.environ.get('CRC_HISTORICAL_PROJECT_ROOT', '.'))
ARCHIVE = Path(os.environ.get('CRC_RC2_HANDOFF', 'rc2_handoff.zip'))
PREFIX = 'CRC_four_lineage_full_rescore_results_20261110/'
FIG6 = BASE / 'Figure6_submission_layout_20261117/Source_Data'
FIG5 = BASE / 'Figure5_depth30_review_20261117'
AUDIT = BASE / 'Six_lineage_scoring_method_audit_20261123'
LEGENDS = BASE / 'Figure_legends_bilingual_20261118_v2'
METHODS4 = BASE / 'Methods4_producer_evidence_20261117'
PROGRAMS = [('B_cell', 'GEP1'), ('TAM', 'GEP3'), ('T_cell', 'GEP4')]
BOOK = {}
PREFLIGHT = []


def require(ok, message):
    if not ok:
        raise ValueError(message)


def tsv(data):
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')), delimiter='\t'))


def num(value):
    if value in (None, '', 'NA', 'NaN', 'nan'):
        return None
    value = float(value)
    require(math.isfinite(value), 'Unexpected non-finite input')
    return value


def key_index(rows, key):
    index = {row[key]: row for row in rows}
    require(len(index) == len(rows) and '' not in index, f'Duplicate or empty {key}')
    return index


def close(a, b):
    return a == b or (a is not None and b is not None and abs(a - b) < 1e-12)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def record(lineage, item, source, status, details, sha=''):
    PREFLIGHT.append(dict(lineage=lineage, input_or_check=item, source=source, sha256=sha,
                          status=status, details=details))


def local(path, item, expected=None, lineage='all'):
    data = path.read_bytes()
    sha = digest(data)
    require(not expected or sha == expected, f'Hash mismatch at {path}')
    record(lineage, item, str(path), 'PASS', 'Hash matched saved provenance' if expected else 'Read and hashed', sha)
    return data


def member(zip_file, name, lineage, manifest=None, prior=None):
    locator = f'{ARCHIVE}!{PREFIX}{name}'
    data = zip_file.read(PREFIX + name)
    sha = digest(data)
    if manifest is not None:
        require(sha == manifest[name], f'RC2 manifest mismatch: {locator}')
    if prior is not None:
        require(sha == prior, f'Frozen receipt mismatch: {locator}')
    record(lineage, name, locator, 'PASS', 'Member hash matched RC2 manifest' if manifest else 'Read and hashed', sha)
    BOOK[name] = sha
    return data


def write_tsv(path, rows):
    with path.open('x', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key: 'NA' if value is None else value for key, value in row.items()})


def fixed_reference(values):
    center = median(values)
    mad = median(abs(value - center) for value in values)
    return center, mad, 1.4826 * mad


def conditional(depth, value, patients):
    low, high = depth / 1.25, depth * 1.25
    subset = [(pid, score) for pid, score, observed in patients if low <= observed <= high]
    depths = [observed for _, _, observed in patients]
    result = dict(window_low=low, window_high=high, n=len(subset), pids=';'.join(pid for pid, _ in subset),
                  center=None, delta=None, smaller=None, tied=None, percentile=None)
    if not min(depths) <= depth <= max(depths):
        return result | {'status': 'OUTSIDE_FINITE_HUMAN_COMPLEXITY_RANGE'}
    if len(subset) < 5:
        return result | {'status': 'INSUFFICIENT_MATCHED_PATIENTS'}
    values = [score for _, score in subset]
    center = median(values)
    delta = value - center
    loo = [score - median(values[:i] + values[i + 1:]) for i, score in enumerate(values)]
    smaller = sum(residual < delta for residual in loo)
    tied = sum(residual == delta for residual in loo)
    return result | dict(status='AVAILABLE', center=center, delta=delta, smaller=smaller, tied=tied,
                         percentile=(smaller + 0.5 * tied) / len(values))


def load_and_validate():
    evidence_path = METHODS4 / 'evidence_SHA256.tsv'
    receipts = {r['path']: r['SHA256'] for r in tsv(local(evidence_path, 'Methods 4 verification receipts'))}
    audit = {(r['cell_group'].replace(' ', '_'), r['GEP']): r
             for r in tsv(local(AUDIT / '02_all30_GEP_depth_association.tsv', 'Audited Figure 5c definitions'))}
    model_rows = tsv(local(FIG6 / 'model_label_crosswalk.tsv', 'Final Figure 6 model labels and sample counts'))
    models = [row['model_uid'] for row in model_rows]
    require(len(set(models)) == len(models) == 17, 'Expected 17 frozen model labels')
    legend = local(LEGENDS / 'Figure_legend_check.tsv', 'Final Figure 6 panel binding')
    local(LEGENDS / 'figures/Figure6.pdf', 'Final displayed Figure 6')
    for panel in ('Panel_c_human_reference_rZ.tsv', 'Panel_d_B_cell_percentiles.tsv'):
        require(panel in legend.decode(), f'Cannot bind final PDF to {panel}')

    result = {}
    with ZipFile(ARCHIVE) as zip_file:
        manifest = json.loads(member(zip_file, 'full_run_manifest.json', 'all'))['output_file_SHA256']
        current = tsv(local(FIG6 / 'Figure6_panel_data.tsv', 'Actual Figure 6 medians and contributing IDs',
                            manifest['Figure6/Figure6_panel_data.tsv']))
        avail = tsv(local(FIG6 / 'score_availability_76UID_30GEP.tsv', 'Frozen 76-UID roster and calibration values',
                          manifest['Figure6/score_availability_76UID_30GEP.tsv']))
        all_panels = {(r['model_uid'], r['lineage'], r['GEP']): r for r in current}
        require(len(all_panels) == len(current) == 510, 'Invalid frozen panel grids')
        require(len(avail) == 2280 and len({r['sample_uid'] for r in avail}) == 76, 'Invalid sample universe')
        depth_hash = next(line.split()[0] for line in (FIG5 / 'SHA256SUMS').read_text().splitlines()
                          if line.endswith('Source_Data/TAM_depth_unit_inputs.tsv'))
        depth_rows = tsv(local(FIG5 / 'Source_Data/TAM_depth_unit_inputs.tsv',
                               'Audited TAM direct-patient/background-depth and sample link', depth_hash, 'TAM'))
        for lin, gep in PROGRAMS:
            spec = audit[lin, gep]
            ver = spec['score_version']
            is_t = lin == 'T_cell'
            is_b = lin == 'B_cell'
            prefix = f'lineages/{lin}/' if is_t else f'reused_components/{lin}/'
            manifest_name = 'acceptance_manifest.json' if is_t else 'reuse_manifest.json'
            receipt = json.loads(member(zip_file, prefix + manifest_name, lin, manifest))
            require(receipt.get('raw_score_version', receipt.get('score_version')) == ver, f'{lin} release version')
            original_file = 'conditional_percentile' if is_b else 'human_reference_rZ'
            baselines = {model: all_panels[model, lin, gep] for model in models}

            def read_input(name, category=None):
                full = prefix + name
                prior = receipts.get(f'{ARCHIVE}!{PREFIX}{full}')
                if not is_t and category:
                    prior = receipt['source_files'][category]['SHA256']
                return tsv(member(zip_file, full, lin, manifest, prior))

            bg = read_input('effective_shared_background.tsv')
            read_input('effective_program_definitions.tsv')
            require(len(bg) == int(spec['effective_background_pairs']) and
                    BOOK[prefix + 'effective_shared_background.tsv'] == spec['background_SHA256'], f'{lin} background')
            hname = 'human/human_patient_scores.tsv' if is_t else 'patient_human_patient_scores.tsv'
            rname = 'mouse/sample_scores.tsv' if is_t else 'raw_sample_scores.tsv'
            cname = 'mouse/sample_calibrated.tsv' if is_t else 'cal_sample_calibrated.tsv'
            refname = 'human/human_reference_summary.tsv' if is_t else 'reference_human_reference_summary.tsv'
            human = key_index(read_input(hname, 'patient'), 'PID')
            raw = key_index([r for r in read_input(rname, 'raw') if r['GEP'] == gep], 'sample_uid')
            cal = key_index([r for r in read_input(cname, 'cal') if r['GEP'] == gep], 'sample_uid')
            reference = key_index(read_input(refname, 'reference'), 'GEP')[gep]
            require(set(raw) == set(cal), f'{lin} calibration linkage')
            require({p['input_SHA256'] for p in baselines.values()} == {BOOK[prefix + cname]}, f'{lin} Figure6 source hash')
            require(all(p['score_type'] == original_file for p in baselines.values()), f'{lin} Figure6 scale')
            eligible = key_index([r for r in avail if r['lineage'] == lin and r['GEP'] == gep], 'sample_uid')
            require(len(eligible) == 76 and set(raw) <= set(eligible), f'{lin} sample frame')
            for model in model_rows:
                rr = [r for r in eligible.values() if r['tissue_status'] == 'Tumor' and r['model_uid'] == model['model_uid']]
                require(len(rr) == int(model['composition_sample_records']) and
                        {r['dataset_uid'] for r in rr} == {model['dataset_uid']}, 'Model/tissue source-label mismatch')
            require(sum(r['tissue_status'] == 'Tumor' and r['model_uid'] in models for r in eligible.values()) == 63,
                    'Expected original 63 Tumor records')

            hd, md = {}, {}
            if lin == 'TAM':
                hd = key_index([r for r in depth_rows if r['GEP'] == gep and r['species'] == 'human'], 'unit_id')
                md = key_index([r for r in depth_rows if r['GEP'] == gep and r['species'] == 'mouse'], 'unit_id')
                require(set(hd) == set(human) and set(md) == set(raw), 'TAM joins do not match')
            patients = []
            for pid, row in human.items():
                require(row['score_version'] == ver, f'{lin} human version')
                score = num(row[gep])
                if hd:
                    d = hd[pid]
                    require(d['score_version'] == ver and d['included_in_panel'] == 'True'
                            and close(num(d['raw_score']), score), 'TAM human PID score/depth mismatch')
                    depth = num(d['detected_background_genes'])
                else:
                    depth = num(row['n_background_genes_expressed'])
                if score is None:
                    require(is_b and depth is None and int(row['n_cells']) == 0, f'{lin} unsupported patient')
                    continue
                require(depth is not None and 0 <= depth <= len(bg), f'{lin} human depth')
                if is_t or is_b:
                    require(int(row['n_cells']) >= 10, f'{lin} human minimum cell count')
                patients.append((pid, score, depth))
            require(len(patients) == int(spec['human_n']), f'{lin} eligible PID count')

            for uid, attested in eligible.items():
                require(attested['raw_score_version'] == ver, f'{lin} Figure6 raw version')
                if uid not in raw:
                    require(attested['raw_available'] == 'False' and attested['calibrated_available'] == 'False',
                            f'{lin} unexplained missing raw row at {uid}')
                    continue
                r, c = raw[uid], cal[uid]
                for field in ('sample_group_key', 'dataset_uid', 'model_uid', 'tissue_status', 'n_cells', 'technical_eligible'):
                    require(r[field] == c[field] == attested[field], f'{lin} {uid} mismatch for {field}')
                require(r['score_version'] == c['score_version'] == ver, f'{lin} mouse score version')
                cver = c.get('calibration_version', ver)
                require(cver == attested['calibration_version'], f'{lin} calibration version')
                require(num(r['sample_median_score']) is not None
                        and close(num(r['sample_median_score']), num(c['sample_median_score']))
                        and close(num(r['sample_median_score']), num(attested['raw_score'])), f'{lin} mouse score value')
                require((r['technical_eligible'] == 'True') == (int(r['n_cells']) >= 10), f'{lin} mouse MIN10')
                depth = num(r['median_background_genes_expressed'])
                require(depth is not None and 0 <= depth <= len(bg)
                        and close(depth, num(c['median_background_genes_expressed'])), f'{lin} mouse depth')
                require(close(num(c[original_file]), num(attested['calibrated_score'])), f'{lin} archived calibration')
                if md:
                    d = md[uid]
                    require(d['score_version'] == ver and close(depth, num(d['detected_background_genes']))
                            and close(num(d['raw_score']), num(r['sample_median_score']))
                            and d['included_in_panel'] == r['technical_eligible'], 'TAM mouse score/depth mismatch')
            for model, baseline in baselines.items():
                subset = [r for r in raw.values() if r['model_uid'] == model and r['tissue_status'] == 'Tumor']
                frozen_uids = [r['sample_uid'] for r in subset if num(cal[r['sample_uid']][original_file]) is not None]
                require(set(filter(None, baseline['source_sample_UIDs'].split(';'))) - {'NA'} ==
                        {r['sample_uid'] for r in subset}, f'{lin} Figure6 source UIDs differ at {model}')
                require(set(filter(None, baseline['finite_score_sample_UIDs'].split(';'))) - {'NA'} ==
                        set(frozen_uids), f'{lin} Figure6 finite UIDs differ at {model}')
                values = [num(cal[uid][original_file]) for uid in frozen_uids]
                require(close(num(baseline['display_median']), median(values) if values else None),
                        f'{lin} Figure6 median differs at {model}')
            frozen_counts = (len(raw), sum(r['technical_eligible'] == 'True' for r in raw.values()),
                             sum(num(c[original_file]) is not None for c in cal.values()))
            require(frozen_counts == {'B_cell': (71, 57, 55), 'TAM': (62, 59, 59), 'T_cell': (76, 73, 73)}[lin],
                    f'{lin} frozen sample counts differ')
            record(lin, f'{gep} binding and eligibility', str(evidence_path), 'PASS',
                   f'{ver} | background {len(bg)} / {spec["background_SHA256"]} | Human eligible PID {len(patients)} / rows {len(human)} '
                   f'| Mouse raw/MIN10/frozen finite {frozen_counts} of 76 | 63 original Tumor records verified, '
                   'all 17 Figure 6 source UID sets, finite UID sets and untruncated medians reproduced | no cell score recomputation')
            result[lin] = dict(gep=gep, ver=ver, spec=spec, patients=patients, raw=raw, cal=cal, reference=reference,
                               frame=eligible, baselines=baselines, current_type=original_file)
    return model_rows, result


def rank(values, higher_first=True):
    order = sorted(values, key=values.get, reverse=higher_first)
    result = {}
    first = 0
    while first < len(order):
        stop = first + 1
        while stop < len(order) and values[order[stop]] == values[order[first]]:
            stop += 1
        for key in order[first:stop]:
            result[key] = (first + 1 + stop) / 2
        first = stop
    return result


def spearman(x, y):
    require(set(x) == set(y), 'Spearman keys differ')
    if len(x) < 3:
        return None
    a, b = rank(x), rank(y)
    mean = (len(x) + 1) / 2
    aa = sum((a[key] - mean) ** 2 for key in x)
    bb = sum((b[key] - mean) ** 2 for key in x)
    return sum((a[key] - mean) * (b[key] - mean) for key in x) / math.sqrt(aa * bb) if aa and bb else None


def pilot_samples(lin, item, models):
    gep, patients = item['gep'], item['patients']
    is_b = lin == 'B_cell'
    fixed = fixed_reference([score for _, score, _ in patients])
    if is_b:
        center, mad, scale = fixed
    else:
        ref = item['reference']
        center, mad, scale = (num(ref[field]) for field in ('median', 'MAD', 'robust_scale'))
        # The producer parsed float32 patient aggregates via text; the Methods 4
        # verification used 2e-7 for exported center/MAD, with the frozen scale.
        center_error = abs(center - fixed[0])
        mad_error = abs(mad - fixed[1])
        require(max(center_error, mad_error) < 2e-7 and mad > 0
                and abs(scale - 1.4826 * mad) < 1e-12, f'{lin} fixed human constants')
        record(lin, f'{gep} fixed reference with saved export precision', str(METHODS4 / 'verify_saved_tables.py'),
               'PASS', f'Absolute differences against frozen constants: median {center_error:.10g}, '
               f'MAD {mad_error:.10g} (tolerance 2e-7). Frozen reference constants used for baseline rZ; '
               'pilot applies LOO to original archived patient score strings.')
    result = []
    for uid, meta in item['frame'].items():
        r, c = item['raw'].get(uid), item['cal'].get(uid)
        original = num(c[item['current_type']]) if c else None
        raw, depth = (num(r['sample_median_score']), num(r['median_background_genes_expressed'])) if r else (None, None)
        alt, match, alt_status = None, {}, 'NO_SCORED_LINEAGE_RECORD'
        if r:
            alt_status = 'BELOW_TECHNICAL_COUNT_GATE'
            if r['technical_eligible'] == 'True':
                match = conditional(depth, raw, patients)
                if is_b:
                    require(close(original, match['percentile'])
                            and num(c['n_matched_human_patients']) == match['n'], f'B frozen calculation disagrees for {uid}')
                    if scale and mad > 0:
                        alt, alt_status = (raw - center) / scale, 'AVAILABLE'
                    else:
                        alt_status = 'INVALID_FIXED_REFERENCE_MAD'
                else:
                    require(scale > 0 and close(original, (raw - center) / scale), f'{lin} frozen calibration for {uid}')
                    alt, alt_status = match['percentile'], match['status']
        result.append(dict(lineage=lin, GEP=gep, sample_uid=uid, sample_group_key=meta['sample_group_key'],
                           dataset_uid=meta['dataset_uid'], model_uid=meta['model_uid'], tissue_status=meta['tissue_status'],
                           figure6_tumor_scope=meta['tissue_status'] == 'Tumor' and meta['model_uid'] in models,
                           n_lineage_cells=num(meta['n_cells']), technical_eligible=meta['technical_eligible'],
                           raw_version=item['ver'], frozen_calibration_version=meta['calibration_version'],
                           background_pairs=item['spec']['effective_background_pairs'],
                           background_SHA256=item['spec']['background_SHA256'], raw_score=raw, detection_complexity=depth,
                           frozen_type=item['current_type'], frozen_score=original, frozen_status=meta['NA_reason'],
                           pilot_type='fixed_human_MAD_rZ' if is_b else 'matched_human_LOO_percentile',
                           pilot_score=alt, pilot_status=alt_status, common_valid=original is not None and alt is not None,
                           eligible_human_PIDs=len(patients), finite_human_complexity_min=min(d for _, _, d in patients),
                           finite_human_complexity_max=max(d for _, _, d in patients), fixed_human_median=center,
                           fixed_unscaled_MAD=mad, fixed_robust_scale=scale, matching_factor=1.25 if match else None,
                           match_role='frozen_B_replay' if is_b else 'pilot_TAM_T', match_low=match.get('window_low'),
                           match_high=match.get('window_high'), n_candidate_matched_PID=match.get('n'),
                           matched_PID_list=match.get('pids'), matched_reference_status=match.get('status'),
                           matched_median=match.get('center'), mouse_minus_matched_median=match.get('delta'),
                           n_lower_LOO=match.get('smaller'), n_tied_LOO=match.get('tied')))
    return result


def model_comparison(lin, item, rows, frozen_models):
    outputs = []
    for m in frozen_models:
        model = m['model_uid']
        s = [r for r in rows if r['figure6_tumor_scope'] and r['model_uid'] == model]
        f = [r for r in s if r['frozen_score'] is not None]
        p = [r for r in s if r['pilot_score'] is not None]
        c = [r for r in s if r['common_valid']]
        fs = median([r['frozen_score'] for r in f]) if f else None
        ps = median([r['pilot_score'] for r in p]) if p else None
        require(close(fs, num(item['baselines'][model]['display_median'])), 'Frozen model median drift')
        outputs.append(dict(lineage=lin, GEP=item['gep'], model_uid=model, model_label=m['display_label'],
                            dataset_uid=m['dataset_uid'], figure6_order=m['figure6_order'],
                            n_figure6_tumor_records=len(s), n_lineage_raw=sum(r['raw_score'] is not None for r in s),
                            n_technical_eligible=sum(r['technical_eligible'] == 'True' for r in s),
                            n_frozen=len(f), n_pilot=len(p), n_common=len(c), frozen_type=rows[0]['frozen_type'],
                            pilot_type=rows[0]['pilot_type'], frozen_median=fs, pilot_median=ps,
                            frozen_median_common_samples=median([r['frozen_score'] for r in c]) if c else None,
                            pilot_median_common_samples=median([r['pilot_score'] for r in c]) if c else None,
                            frozen_sample_UIDs=';'.join(r['sample_uid'] for r in f),
                            pilot_sample_UIDs=';'.join(r['sample_uid'] for r in p),
                            common_sample_UIDs=';'.join(r['sample_uid'] for r in c),
                            changed_availability_sample_UIDs=';'.join(r['sample_uid'] for r in s
                                if (r['frozen_score'] is None) != (r['pilot_score'] is None)),
                            pilot_unavailable_reasons=json.dumps(Counter(r['pilot_status'] for r in s
                                if r['pilot_score'] is None), sort_keys=True)))
    for label, fcol, pcol in [
        ('available', 'frozen_median', 'pilot_median'),
        ('common_samples', 'frozen_median_common_samples', 'pilot_median_common_samples')]:
        shared = [r for r in outputs if r[fcol] is not None and r[pcol] is not None]
        fr = rank({r['model_uid']: r[fcol] for r in shared})
        pr = rank({r['model_uid']: r[pcol] for r in shared})
        for r in outputs:
            uid = r['model_uid']
            r[f'{label}_frozen_rank_within_joint_models'] = fr.get(uid)
            r[f'{label}_pilot_rank_within_joint_models'] = pr.get(uid)
            r[f'{label}_rank_shift_toward_higher_score'] = fr[uid] - pr[uid] if uid in fr else None
    return outputs


def pair_changes(x, y):
    count = Counter()
    for a, b in itertools.combinations(x, 2):
        f = (x[a] > x[b]) - (x[a] < x[b])
        p = (y[a] > y[b]) - (y[a] < y[b])
        if f == p:
            count['same_strict_order' if f else 'tied_in_both'] += 1
        elif not f:
            count['old_tie_resolved'] += 1
        elif not p:
            count['new_tie'] += 1
        else:
            count['strict_reversal'] += 1
    return dict(count)


def diagnostics(samples, models):
    output = {}
    for lin, _ in PROGRAMS:
        ss = [r for r in samples if r['lineage'] == lin]
        mm = [r for r in models if r['lineage'] == lin]
        out = {}
        for scope, rr in [('resource_76', ss), ('figure6_tumor_63', [r for r in ss if r['figure6_tumor_scope']])]:
            frozen = {r['sample_uid']: r['frozen_score'] for r in rr if r['frozen_score'] is not None}
            pilot = {r['sample_uid']: r['pilot_score'] for r in rr if r['pilot_score'] is not None}
            common = {r['sample_uid'] for r in rr if r['common_valid']}
            a = {uid: v for uid, v in frozen.items() if uid in common}
            b = {uid: v for uid, v in pilot.items() if uid in common}
            depth = {r['sample_uid']: r['detection_complexity'] for r in rr if r['common_valid']}
            counts = Counter(r['n_candidate_matched_PID'] for r in rr if r['common_valid'])
            pct = frozen if lin == 'B_cell' else pilot
            out[scope] = dict(frozen_n=len(frozen), pilot_n=len(pilot), common_n=len(common),
                              sample_rank_rho=spearman(a, b), pairwise_rank=pair_changes(a, b),
                              depth_rho_frozen_common=spearman(a, depth), depth_rho_pilot_common=spearman(b, depth),
                              new_available=sorted(pilot.keys() - frozen.keys()),
                              lost=sorted(frozen.keys() - pilot.keys()),
                              reasons=dict(Counter(r['pilot_status'] for r in rr if r['pilot_score'] is None)),
                              pct_distinct=len(set(pct.values())), pct_exact_zero=sum(v == 0 for v in pct.values()),
                              pct_exact_one=sum(v == 1 for v in pct.values()), common_matching_n_distribution=counts)
        for label, fcol, pcol in [('available', 'frozen_median', 'pilot_median'),
                                   ('common_samples','frozen_median_common_samples','pilot_median_common_samples')]:
            both = [r for r in mm if r[fcol] is not None and r[pcol] is not None]
            a = {r['model_uid']: r[fcol] for r in both}
            b = {r['model_uid']: r[pcol] for r in both}
            out[label + '_model_ranks'] = dict(n=len(both), rho=spearman(a, b), pairs=pair_changes(a, b),
                shifts={r['model_uid']: r[label + '_rank_shift_toward_higher_score'] for r in both})
        out['model_coverage'] = dict(frozen=sum(r['n_frozen'] > 0 for r in mm), pilot=sum(r['n_pilot'] > 0 for r in mm),
                                     lost_models=[r['model_uid'] for r in mm if r['n_frozen'] and not r['n_pilot']],
                                     gained_models=[r['model_uid'] for r in mm if r['n_pilot'] and not r['n_frozen']])
        exemplar = next(r for r in ss if r['common_valid'])
        out['reference'] = {k: exemplar[k] for k in ('eligible_human_PIDs', 'fixed_human_median', 'fixed_unscaled_MAD',
                                                    'fixed_robust_scale', 'finite_human_complexity_min', 'finite_human_complexity_max')}
        output[lin] = out
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parents[1])
    opts = parser.parse_args()
    out = opts.out.resolve()
    require(out.is_dir() and out.is_relative_to(BASE), 'Output must be a distinct existing project directory.')
    files = ['02_input_preflight.tsv', '03_pilot_sample_scores.tsv', '04_pilot_model_comparison.tsv', 'pilot_summary.json']
    require(all(not (out / name).exists() for name in files), 'Refusing to overwrite a previous audit.')
    try:
        models, inputs = load_and_validate()
    except (ValueError, KeyError, OSError) as exc:
        record('all', 'preflight_failure', '', 'BLOCKED', str(exc))
        write_tsv(out / files[0], PREFLIGHT)
        raise

    sample_rows, model_rows = [], []
    for lin, _ in PROGRAMS:
        item = inputs[lin]
        scores = pilot_samples(lin, item, [m['model_uid'] for m in models])
        sample_rows.extend(scores)
        model_rows.extend(model_comparison(lin, item, scores, models))
    require(len(sample_rows) == 228 and len(model_rows) == 51, 'Unexpected result grids')
    require(all(r['pilot_score'] is None or math.isfinite(r['pilot_score']) for r in sample_rows),
            'Non-finite pilot output')
    write_tsv(out / files[0], PREFLIGHT)
    write_tsv(out / files[1], sample_rows)
    write_tsv(out / files[2], model_rows)
    summary = diagnostics(sample_rows, model_rows)
    with (out / files[3]).open('x', encoding='utf-8') as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write('\n')
    print(json.dumps({lin: {k: v for k, v in res.items() if k != 'reference'} for lin, res in summary.items()},
                     ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
