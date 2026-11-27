#!/usr/bin/env python3
"""Frozen-input 3-programme GSEA completion. No network; no cNMF or scoring."""
import argparse, csv, hashlib, importlib.metadata, inspect, json, math, os
import platform, socket, sys, time, traceback, warnings, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGETS = ['GEP12', 'GEP13', 'GEP14']
LIBRARIES = ['Hallmark', 'Reactome', 'GO_BP']

def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for b in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()

def read_matrix(path, n_genes=24546, expected_columns=None):
    if expected_columns is None:
        expected_columns = [str(i) for i in range(1, 17)]
    with open(path, newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        header = next(reader)
        if header[1:] != expected_columns:
            raise ValueError(f'{path}: unexpected GEP column order: {header}')
        genes, values, seen = [], [], set()
        for line, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f'{path}:{line}: incorrect width')
            gene = row[0]
            if not gene or gene in seen or gene.strip() != gene:
                raise ValueError(f'{path}:{line}: empty/duplicate/whitespace gene {gene!r}')
            x = [float(v) for v in row[1:]]
            if not all(math.isfinite(v) for v in x):
                raise ValueError(f'{path}:{line}: nonfinite spectra score')
            genes.append(gene); values.append(x); seen.add(gene)
    if len(genes) != n_genes:
        raise ValueError(f'{path}: expected {n_genes} genes, found {len(genes)}')
    return genes, values

def read_gmt(path):
    out = {}
    with open(path) as handle:
        for line, s in enumerate(handle, 1):
            fields = s.rstrip('\r\n').split('\t')
            if len(fields) < 3 or not fields[0] or fields[0] in out or any(not v for v in fields[2:]):
                raise ValueError(f'{path}:{line}: malformed/duplicate GMT term')
            out[fields[0]] = fields[2:]  # exact snapshot gene order, no uppercasing
    return out

def validate_term_identity(terms, leading_genes, genes, gene_sets, expected_count):
    universe = set(genes)
    eligible = {term for term, members in gene_sets.items()
                if 10 <= len(set(members) & universe) <= 500}
    if (len(terms) != expected_count or len(terms) != len(set(terms))
            or set(terms) != eligible):
        raise ValueError('Tested pathway identity/count mismatch')
    if len(leading_genes) != len(terms):
        raise ValueError('Missing leading-gene records')
    for term, hit_string in zip(terms, leading_genes):
        hits = set() if hit_string is None else {x for x in str(hit_string).split(';') if x}
        if not hits <= (set(gene_sets[term]) & universe):
            raise ValueError(f'{term}: leading genes outside ranked axis/GMT')

def validate_inputs(root):
    config = json.loads((root/'config.json').read_text())
    if config['GEPs'] != TARGETS or config['K'] != 16:
        raise ValueError('Only frozen contextual TAM GEP12/13/14 at K16 are allowed')
    expected = dict(permutation_num=1000, min_size=10, max_size=500, seed=0,
                    threads=4, outdir=None, no_plot=True, verbose=False)
    if config['parameters'] != expected or config['required_gseapy_version'] != '1.3.1':
        raise ValueError('Historical parameter/version contract changed')
    receipts = []
    for key, entry in config['inputs'].items():
        path = root/entry['path']
        if path.resolve().parent != (root/'inputs').resolve():
            raise ValueError('Input path escapes packaged inputs')
        h = sha256(path)
        if h != entry['sha256'] or path.stat().st_size != entry['bytes']:
            raise ValueError(f'SHA256/size mismatch: {path}')
        receipts.append(dict(key=key, path=str(path), sha256=h, bytes=path.stat().st_size))
    genes, values = read_matrix(root/config['inputs']['spectra']['path'],
                               config['expected_n_genes'], config['expected_columns'])
    universe = set(genes)
    gs, gmt_counts = {}, {}
    for source in LIBRARIES:
        gs[source] = read_gmt(root/config['inputs'][source]['path'])
        eligible = sum(10 <= len(set(v) & universe) <= 500 for v in gs[source].values())
        if eligible != config['expected_eligible_terms'][source]:
            raise ValueError(f'{source}: eligible pathway count {eligible} differs from historical contract')
        gmt_counts[source] = dict(snapshot_terms=len(gs[source]), eligible_terms=eligible)
    qa = dict(n_genes=len(genes), K=16, GEPs=TARGETS, branches=9,
              GMT=gmt_counts, input_receipts=receipts,
              all_matrix_values_finite=True, all_gene_ids_unique=True)
    return config, genes, values, gs, qa

def verify_package():
    files = json.loads((ROOT/'package_manifest.json').read_text())['files']
    for relative, expected in files.items():
        if sha256(ROOT/relative) != expected:
            raise ValueError('Package content SHA mismatch: '+relative)

def prevent_network():
    def blocked(*args, **kwargs):
        raise RuntimeError('Network access disabled: use only packaged frozen GMT')
    socket.create_connection = blocked
    socket.socket.connect = blocked
    socket.socket.connect_ex = blocked

def write_tsv(path, rows):
    if not rows:
        raise ValueError('Refuse ambiguous empty table: '+str(path))
    with open(path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(rows)

def environment():
    out = dict(python=sys.version, executable=sys.executable, platform=platform.platform())
    for p in ['gseapy', 'numpy', 'pandas', 'scipy', 'matplotlib']:
        try: out[p] = importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError: out[p] = 'MISSING'
    return out

def run(out, dry_run):
    verify_package()
    config, genes, values, gs, qa = validate_inputs(ROOT)
    (out/'input_validation.json').write_text(json.dumps(qa, indent=2)+'\n')
    env = environment()
    (out/'environment.json').write_text(json.dumps(env, indent=2)+'\n')
    if dry_run:
        return {'status':'DRY_RUN_INPUTS_PASS_NO_ENRICHMENT_EXECUTED',
                'environment_ready':env['gseapy']=='1.3.1', 'n_branches_executed':0,
                'input_validation':qa}
    if env['gseapy'] != '1.3.1':
        raise RuntimeError('Required gseapy==1.3.1; found '+env['gseapy']+'. No automatic install or fallback.')
    prevent_network()
    import pandas as pd
    import numpy as np
    import gseapy as gp
    if str(importlib.metadata.version('gseapy')) != '1.3.1':
        raise RuntimeError('Imported GSEApy version mismatch')
    signature = inspect.signature(gp.prerank)
    defaults = {k:repr(v.default) for k,v in signature.parameters.items()
                if v.default is not inspect.Parameter.empty}
    (out/'prerank_defaults.json').write_text(json.dumps(defaults, indent=2)+'\n')
    # Preserve the historical pandas file parser, not the stdlib audit parser, for scores.
    score_raw = pd.read_csv(ROOT/config['inputs']['spectra']['path'], sep='\t', index_col=0)
    score16 = score_raw.T.apply(pd.to_numeric, errors='raise')
    score16.index = ['GEP'+str(int(float(x))) for x in score16.index]
    if list(score16.columns.astype(str)) != genes or not np.isfinite(score16.to_numpy()).all():
        raise ValueError('Runtime pandas parser differs in gene identity or finite input')
    records, summaries = [], []
    for gep in TARGETS:
        scores = score16.loc[gep].astype(float)
        # Exact original cell8 sort_values call; no jitter, clipping or reranking transform.
        rnk = pd.DataFrame({'gene':scores.index.astype(str), 'score':scores.values})
        rnk = rnk.sort_values(['score','gene'], ascending=[False,True]).reset_index(drop=True)
        if len(rnk)!=24546 or not rnk['gene'].is_unique or not np.isfinite(rnk['score']).all():
            raise ValueError('Rank input identity/finite check failed')
        rnk.to_csv(out/f'{gep}__cNMF_spectra_rank.tsv', sep='\t', index=False)
        for source in LIBRARIES:
            print(f'START {gep} {source}', flush=True)
            start = time.monotonic()
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                pre = gp.prerank(rnk=rnk[['gene','score']], gene_sets=gs[source],
                                 permutation_num=1000, min_size=10, max_size=500,
                                 seed=0, threads=4, outdir=None, no_plot=True, verbose=False)
            result = pre.res2d.copy().reset_index(drop=True)
            if 'Lead_genes' not in result.columns:
                raise ValueError(f'{gep}/{source}: missing Lead_genes output')
            validate_term_identity(result['Term'].astype(str).tolist(),
                                   [None if pd.isna(x) else str(x) for x in result['Lead_genes']],
                                   genes, gs[source], config['expected_eligible_terms'][source])
            for col in ['ES','NES','NOM p-val','FDR q-val','FWER p-val']:
                numeric = pd.to_numeric(result[col], errors='raise')
                if not np.isfinite(numeric).all():
                    raise ValueError(f'{gep}/{source}/{col}: nonfinite results')
                if col in ['NOM p-val','FDR q-val','FWER p-val'] and not numeric.between(0,1).all():
                    raise ValueError(f'{gep}/{source}/{col}: probability outside [0,1]')
            result['GEP']=gep; result['source']=source
            result['library_name']=config['libraries'][source]
            result['role']='Contextual'; result['analysis_version']=config['package_version']
            result.to_csv(out/f'{gep}__{source}__prerankGSEA.tsv', sep='\t', index=False)
            records.append(result)
            significant=(pd.to_numeric(result['NES'])>0)&(pd.to_numeric(result['FDR q-val'])<.05)
            summaries.append(dict(GEP=gep,role='Contextual',source=source,
                                  library_name=config['libraries'][source],n_ranked_genes=len(rnk),
                                  n_pathways=len(result),n_significant_positive=int(significant.sum()),
                                  min_native_fdr=float(pd.to_numeric(result['FDR q-val']).min()),
                                  runtime_seconds=time.monotonic()-start,
                                  warnings=' | '.join(str(w.message) for w in caught)))
            write_tsv(out/'run_log.tsv', summaries)
            print(f'PASS {gep} {source} {len(result)} pathways', flush=True)
    combined = pd.concat(records, ignore_index=True)
    if len(summaries)!=9 or set(combined.GEP)!=set(TARGETS):
        raise ValueError('Incomplete 9-branch output')
    combined.to_csv(out/'TAM_contextual3_all_rankedGSEA_results.tsv.gz', sep='\t', index=False)
    positive=(pd.to_numeric(combined['NES'])>0)&(pd.to_numeric(combined['FDR q-val'])<.05)
    combined.loc[positive].to_csv(out/'TAM_contextual3_significant_positive.tsv', sep='\t', index=False)
    return dict(status='PASS_COMPLETE_9_BRANCHES',n_branches_executed=9,n_result_rows=len(combined),
                n_significant_positive=int(positive.sum()),input_validation=qa)

def main():
    global ROOT
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle', required=True, type=Path,
                        help='Verified frozen TAM GSEA input bundle')
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--dry-run', action='store_true')
    args=parser.parse_args()
    ROOT=args.bundle.resolve()
    if not (ROOT/'package_manifest.json').is_file() or not (ROOT/'config.json').is_file():
        parser.error('The authorised frozen bundle must contain package_manifest.json and config.json.')
    out=args.output.resolve()
    if out.exists():
        parser.error('Output already exists; choose a new path. No overwrite/resume allowed.')
    out.mkdir(parents=True,exist_ok=False)
    manifest={'package_version':'TAM_retained3_GSEA_completion_v1', 'output':str(out),
              'dry_run':args.dry_run,'started_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())}
    code=0
    # Capture full Python stdout/stderr and traceback in the unique result directory.
    with open(out/'run.log','w',buffering=1) as logfile:
        oldout,olderr=sys.stdout,sys.stderr
        class Tee:
            def __init__(self,screen): self.screen=screen
            def write(self,s): self.screen.write(s); logfile.write(s)
            def flush(self): self.screen.flush(); logfile.flush()
        sys.stdout=Tee(oldout);sys.stderr=Tee(olderr)
        try:
            print('INPUT VALIDATION / '+('DRY RUN' if args.dry_run else '3x3 GSEA'))
            manifest.update(run(out,args.dry_run))
        except Exception as e:
            traceback.print_exc()
            manifest.update(status='BLOCKED_FAILED',error_type=type(e).__name__,error=str(e))
            code=1
        finally:
            sys.stdout,sys.stderr=oldout,olderr
    manifest['finished_utc']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
    (out/'config_used.json').write_bytes((ROOT/'config.json').read_bytes())
    (out/'package_manifest.json').write_bytes((ROOT/'package_manifest.json').read_bytes())
    manifest['output_sha256']={str(f.relative_to(out)):sha256(f) for f in sorted(out.rglob('*')) if f.is_file()}
    (out/'run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    archive=out.with_name(out.name+'_handoff.zip')
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.rglob('*')):
            if f.is_file(): z.write(f,str(Path(out.name)/f.relative_to(out)))
    archive.with_suffix('.zip.sha256').write_text(sha256(archive)+'  '+archive.name+'\n')
    print('RETURN THIS FILE: '+str(archive))
    print('STATUS: '+manifest['status'])
    return code

if __name__=='__main__':
    raise SystemExit(main())
