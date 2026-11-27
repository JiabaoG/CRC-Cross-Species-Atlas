# Effective orthologue feature-axis producer excerpts

Code-only excerpts. Source line numbers refer to the original projection modules. Historical inputs, runtime configurations and the reviewed exclusion decisions remain external. The current score replay binds to the exact archived effective tables rather than altering them.

## Bind exact feature IDs and resolve symbols

projection_core.py, lines 116–163.

```python
def features(reader,gene_map=None,id_col=None,symbol_col=None):
    if gene_map:
        m=read_table(gene_map)
        options=[c for c in m if len(m)==reader.shape[1] and m[c].astype(str).tolist()==reader.var.index.tolist()]
        if id_col:
            if id_col not in options:raise Blocked('gene-map ID column is not identical to H5AD var order')
        elif options:id_col=options[0]
        else:raise Blocked('No gene-map column exactly matches full var axis/order; columns='+str(list(m)))
        if not symbol_col:
            choices=[c for c in ['gene_symbol','GeneSymbol','gene_name','symbol','Symbol','gene_symbols'] if c in m]
            if not choices:raise Blocked('Set gene_map_symbol_column explicitly; columns='+str(list(m)))
            symbol_col=choices[0]
        if symbol_col not in m:raise Blocked('Missing symbol column: '+symbol_col)
        out=m.copy();out['feature_id']=m[id_col].astype(str);out['gene_symbol']=m[symbol_col].astype(str)
        # Preserve every existing var annotation as diagnostic evidence for symbol-version gaps.
        for c in reader.var:
            out['h5ad_var_'+str(c)]=reader.var[c].astype(str).to_numpy()
    else:
        out=reader.var.copy().reset_index(drop=True);out['feature_id']=reader.var.index
        if symbol_col and symbol_col in out:out['gene_symbol']=out[symbol_col].astype(str)
        else:out['gene_symbol']=reader.var.index
    out['var_index']=np.arange(len(out));return out

def resolve_genes(genes,feat,override=None,lineage=None,species=None):
    exact={};fold={}
    for i,g in enumerate(feat['gene_symbol'].astype(str)):
        if not g or g.lower() in ['nan','none','na']:continue
        exact.setdefault(g,[]).append(i);fold.setdefault(g.casefold(),[]).append(i)
    overrides={}
    if override and Path(override).exists():
        o=read_table(override)
        for r in o.to_dict('records'):
            if r['decision']!='APPROVED' or r['species']!=species or r['lineage'] not in [lineage,'all']:continue
            if not r.get('evidence_source','').strip():raise Blocked('Override requires evidence_source')
            if r['frozen_gene'] in overrides:raise Blocked('Duplicate gene override')
            ix=np.flatnonzero(feat.feature_id.eq(r['target_feature_id']))
            if len(ix)!=1:raise Blocked('Override feature ID is absent/ambiguous')
            overrides[r['frozen_gene']]=int(ix[0])
    records=[];positions=[]
    for gene in genes:
        hits=exact.get(gene,[]);method='EXACT'
        if gene in overrides:hits=[overrides[gene]];method='REVIEWED_FEATURE_ID_OVERRIDE'
        elif not hits:hits=fold.get(gene.casefold(),[]);method='UNIQUE_CASEFOLD'
        pos=hits[0] if len(hits)==1 else -1
        if pos<0:method='AMBIGUOUS' if hits else 'UNRESOLVED_ANNOTATION_OR_FEATURE'
        positions.append(pos);records.append({'frozen_gene':gene,'status':method,'feature_id':feat.iloc[pos].feature_id if pos>=0 else '',
            'resolved_symbol':feat.iloc[pos].gene_symbol if pos>=0 else '', 'var_index':pos,'candidate_n':len(hits)})
    return np.array(positions),pd.DataFrame(records)
```

## Bind the strict parent, frozen background and signature

projection_core.py, lines 177–222.

```python
def load_reference(root,lin,cfg,readers,program_set):
    catalogue=read_table(fullpath(root,cfg['catalogue']))
    if len(catalogue)!=cfg['K'] or not catalogue.K.astype(int).eq(cfg['K']).all():raise Blocked('Frozen K/catalogue mismatch')
    if set(catalogue.loc[catalogue.role.eq('PRIMARY'),'GEP'])!=set(cfg['primary']):raise Blocked('Primary roles differ from frozen catalogue')
    if set(catalogue.loc[catalogue.projection_listed.str.lower().eq('true'),'GEP'])!=set(cfg['projection43']):raise Blocked('Projection list differs from frozen catalogue')
    b=read_table(fullpath(root,cfg['background']));hc=cfg['background_human_column'];mc=cfg['background_mouse_column']
    if 'global_unique_one2one' in b and not b.global_unique_one2one.str.lower().eq('true').all():raise Blocked('Non-strict ortholog record')
    if cfg.get('historical_axis_recovery'):
        old=cfg['historical_axis_recovery'];path=old['mouse_h5ad']
        if path not in readers:readers[path]=CountFile(path)
        if old.get('expected_mouse_shape') and list(readers[path].shape)!=old['expected_mouse_shape']:
            raise Blocked('Archived mouse axes have changed; cannot reconstruct historical T background from this file')
        h=readers[cfg['human']['h5ad']]
        # Exact recovery of archived T-cell C010 filtering, never substitute another lineage's 13583 table.
        b=b.loc[b[hc].isin(h.var.index)&b[mc].isin(readers[path].var.index)].copy()
    if len(b)!=cfg['historical_background_n']:raise Blocked(f'Frozen background expected {cfg["historical_background_n"]}, observed {len(b)}')
    if b[hc].eq('').any() or b[mc].eq('').any() or b[hc].duplicated().any() or b[mc].duplicated().any():raise Blocked('Non-bijective/missing background genes')
    parent_path=fullpath(root,cfg.get('strict_parent'))
    if not parent_path:raise Blocked('Explicit frozen strict parent table required')
    parent=read_table(parent_path)
    if 'global_unique_one2one' not in parent or not parent.global_unique_one2one.str.lower().eq('true').all():raise Blocked('Strict-parent flags unverified')
    if parent.mouse_gene.duplicated().any():raise Blocked('Strict parent is not bijective')
    parent=parent.set_index('mouse_gene')
    for _,row in b.iterrows():
        if row[mc] not in parent.index:raise Blocked('Lineage background pair absent from frozen global strict parent')
        pr=parent.loc[row[mc]]
        if row[hc] not in {pr.get('human_gene_mgi'),pr.get('human_gene_in_object')}:
            raise Blocked('Background human identity inconsistent with frozen strict pair')
    b=b.reset_index(drop=True);b['human_gene']=b[hc];b['mouse_gene']=b[mc];b['pair_id']=np.arange(len(b)).astype(str)
    sig=read_table(fullpath(root,cfg['signatures']));programs=cfg[program_set];sig=sig.loc[sig.GEP.isin(programs)].copy()
    if set(sig.GEP)!=set(programs):raise Blocked('Incomplete frozen programme definitions')
    # Match an already frozen strict pair; no new homology inference.
    lookup=b.set_index('mouse_gene');canon=[]
    for r in sig.to_dict('records'):
        if r['mouse_gene'] not in lookup.index:raise Blocked('Frozen signature is outside named lineage background: '+str(r))
        row=lookup.loc[r['mouse_gene']];allowed={str(row['human_gene'])}
        for alias in ['human_gene_mgi','human_gene_in_object']:
            if alias in row:allowed.add(str(row[alias]))
        if r['human_gene'] not in allowed and r['human_gene_original'] not in allowed:raise Blocked('Signature/background human identity conflict')
        cat=catalogue.set_index('GEP').loc[r['GEP']]
        r.update(human_gene=str(row['human_gene']),pair_id=str(row['pair_id']),K=cfg['K'],
            frozen_role=cat['role'],frozen_label=cat['label'],signature_TopN=50,signature_gene_weight='EQUAL',max_rank=1500)
        canon.append(r)
    sig=pd.DataFrame(canon)
    if sig.duplicated(['GEP','mouse_gene']).any() or sig.duplicated(['GEP','human_gene']).any():raise Blocked('Duplicate programme gene')
    return b,sig,programs
```

## Require reviewed feature exclusions

run_tme_projection.py, lines 24–38.

```python
def approve_background(cfg,b,missing,sig,root):
    if not len(missing):return b,sig
    if cfg.get('background_policy')!='reviewed_common':raise Blocked(f'BACKGROUND_INCOMPLETE: {len(missing)} pairs require annotation review; no silent intersection')
    p=fullpath(root,cfg.get('review_file'))
    if not p or not p.exists():raise Blocked('reviewed_common requires reviewed pair exclusion table')
    r=read_table(p);keys=['pair_id','human_gene','mouse_gene']
    if r.duplicated(keys).any():raise Blocked('Duplicate background review records')
    for _,pair in missing.iterrows():
        hit=r.loc[np.logical_and.reduce([r[k].astype(str).eq(str(pair[k])).to_numpy() for k in keys])]
        if len(hit)!=1:raise Blocked('Missing/unmatched explicit pair decision: '+str(pair.to_dict()))
        a=hit.iloc[0]
        if a['decision']!='EXCLUDE_UNAVAILABLE_FEATURE' or not a.get('evidence_source','').strip():raise Blocked('Incomplete annotation investigation/decision')
        if sig.pair_id.eq(str(pair.pair_id)).any() and a.get('approve_signature_loss','').lower()!='true':raise Blocked('Signature loss requires explicit approval: '+pair.mouse_gene)
    keep=~b.pair_id.isin(missing.pair_id);b=b.loc[keep].copy();sig=sig.loc[sig.pair_id.isin(b.pair_id)].copy()
    return b,sig
```

## Recover frozen background and validate ordered feature axes

run_tme_projection.py, lines 73–83.

```python
            b,sig,programs=load_reference(root,lin,cfg,readers,args.program_set)
            write_table(b,dest/'historical_background_recovered.tsv')
            original_sig=sig.copy();write_table(sig,dest/'frozen_program_definitions.tsv')
            mi,ma=resolve_genes(b.mouse_gene,mf,fullpath(root,cfg.get('feature_override_file') or mousecfg.get('feature_override_file')),lin,'mouse')
            hi,ha=resolve_genes(b.human_gene,hf,fullpath(root,cfg.get('feature_override_file')),lin,'human')
            ma.insert(0,'pair_id',b.pair_id.to_numpy());ha.insert(0,'pair_id',b.pair_id.to_numpy())
            write_table(ma,dest/'mouse_background_coverage.tsv');write_table(ha,dest/'human_background_coverage.tsv')
            write_table(gap_candidates(b.mouse_gene[mi<0].tolist(),mf),dest/'mouse_gap_annotation_candidates.tsv')
            missing=b.loc[(mi<0)|(hi<0)].copy();write_table(missing,dest/'pairs_requiring_review.tsv')
            entry.update(mouse_background_present=int((mi>=0).sum()),human_background_present=int((hi>=0).sum()),
                signature_records_before=len(sig),signature_records_present_mouse=int(sig.mouse_gene.isin(b.mouse_gene[mi>=0]).sum()))
```

## Apply reviewed restriction and retain ordered positions

run_tme_projection.py, lines 108–116.

```python
            try:b,sig=approve_background(cfg,b,missing,sig,root)
            except Exception as e:errors.append(str(e))
            if errors:raise Blocked('; '.join(errors))
            if set(sig.GEP)!=set(programs):raise Blocked('An entire frozen programme becomes unmeasurable')
            ma2=ma.set_index('pair_id').loc[b.pair_id];ha2=ha.set_index('pair_id').loc[b.pair_id]
            mi=ma2.var_index.astype(int).to_numpy();hi=ha2.var_index.astype(int).to_numpy()
            if (mi<0).any() or (hi<0).any() or len(np.unique(mi))!=len(mi) or len(np.unique(hi))!=len(hi):raise Blocked('Ambiguous/non-bijective runtime feature indexing')
            bgpositions={str(pair):i for i,pair in enumerate(b.pair_id)}
            indices={p:np.array([bgpositions[str(x)] for x in sig.loc[sig.GEP.eq(p)].pair_id],dtype=int) for p in programs}
```

