"""Recompute Figure 4a using the original annotation and eligibility rules."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

ANN = ['atlas_cell_type_coarse','atlas_cell_type_middle','atlas_cell_type_fine']
KEY = ['dataset','study_id','patient_uid','sample_uid',*ANN]
FIELDS = ['patients','study_patient_memberships','sample_records','cells']
FIBRO_EXCLUDE = ['Ji_2024_CD14Pos','Zhang_2018_CD3Pos','Wu_2024_CD66bPos']


def tab(path):
    return pd.read_csv(path, sep='\t', keep_default_na=False)


def lineage_groups(frame):
    middle = frame['atlas_cell_type_middle']
    mask_by_lineage = {
        'TAM': middle.eq('Macrophage'),
        'Fibroblast': middle.eq('Fibroblast') & ~frame['dataset'].isin(FIBRO_EXCLUDE),
        'Epithelial': middle.isin(['Cancer cell','Tuft','Enteroendocrine']),
        'T cell': middle.isin(['T cell CD4','T cell CD8','T cell regulatory']),
        'B cell': frame['atlas_cell_type_coarse'].eq('B cell'),
        'Endothelial': middle.eq('Endothelial cell'),
    }
    for lineage, mask in mask_by_lineage.items():
        subset = frame.loc[mask & frame.n_cells.gt(0)]
        if lineage == 'Fibroblast':
            subset = subset[subset.groupby('patient_uid').n_cells.transform('sum').ge(10)]
        per_sample = subset.groupby(KEY[:4], as_index=False)['n_cells'].sum()
        eligible = per_sample[per_sample.n_cells.ge(10)].copy()
        yield lineage, per_sample, eligible


def is_true(values):
    return values.astype(str).str.lower().isin(['true','1'])


def counts(rows):
    return (rows.patient_uid.nunique(),
            rows[['study_id','patient_uid']].drop_duplicates().shape[0],
            rows.sample_uid.nunique(), int(rows.n_cells.sum()))


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--input',type=Path,required=True)
    a.add_argument('--historical-obs',type=Path,required=True)
    a.add_argument('--output',type=Path,required=True)
    a.add_argument('--work',type=Path,required=True)
    a.add_argument('--historical-grouped-obs',type=Path,required=True)
    a.add_argument('--source-data',type=Path,required=True)
    args=a.parse_args()
    args.work.mkdir(parents=True,exist_ok=False)
    manifest = pd.read_csv(
        args.input,sep='\t',usecols=['cell_id','keep_v2_main','keep_v2_reciprocal'],
        keep_default_na=False,
    )
    assert len(manifest)==606747 and manifest.cell_id.is_unique
    historical=tab(args.historical_grouped_obs).groupby(KEY,as_index=False)['n_cells'].sum()
    assert historical.n_cells.sum()==606747
    observed=tab(args.historical_obs)
    assert observed.cell_id.is_unique
    lost = manifest[~is_true(manifest.keep_v2_main) | ~is_true(manifest.keep_v2_reciprocal)]
    extract = observed.merge(lost, on='cell_id', how='inner', validate='one_to_one')
    assert len(extract)==len(lost), 'Missing exact historical labels for an affected External cell'
    observed_studies = set(observed.dataset)
    assert set(extract.dataset) <= observed_studies
    direct_old = observed.groupby(KEY).size().sort_index()
    expected_old = historical.loc[historical.dataset.isin(observed_studies)].set_index(KEY).n_cells.sort_index()
    pd.testing.assert_series_equal(direct_old,expected_old,check_names=False)
    options = {'v1':historical}
    for version in ('v2_main','v2_reciprocal'):
        removed = extract[~is_true(extract['keep_'+version])].groupby(KEY).size()
        revised = historical.set_index(KEY)
        assert removed.index.isin(revised.index).all()
        revised['n_cells'] -= removed.reindex(revised.index, fill_value=0)
        assert revised.n_cells.min()>=0 and revised.n_cells.sum()==606747-removed.sum()
        options[version]=revised.reset_index()
    mapped = {v:{lin:(counts0,eligible) for lin,counts0,eligible in lineage_groups(t)}
              for v,t in options.items()}
    reference = tab(args.source_data/'Figure4_eligible_sample_support_verified.tsv')
    for lin,(_,eligible) in mapped['v1'].items():
        current=eligible.set_index('sample_uid').n_cells.sort_index()
        expected=reference.loc[reference.lineage.eq(lin)].set_index('sample_uid').n_lineage_cells.sort_index()
        pd.testing.assert_series_equal(current,expected,check_names=False)
    plot_ref=tab(args.source_data/'Figure4A_study_lineage_counts_verified.tsv')
    allrows=[]
    sample_details=[]
    for lin, versions in mapped['v1'].items():
        for study in ['ALL',*plot_ref[plot_ref.lineage.eq(lin)].study_id.unique()]:
            row = {'lineage':lin,'scope':'cohort' if study=='ALL' else 'study','study_id':study}
            for v,indexed in mapped.items():
                subset=indexed[lin][1]
                if study!='ALL':
                    subset=subset.loc[subset.study_id.eq(study)]
                row.update({v+'_'+key:n for key,n in zip(FIELDS,counts(subset))})
            if study!='ALL':
                old=plot_ref.loc[plot_ref.lineage.eq(lin)&plot_ref.study_id.eq(study)].iloc[0]
                assert (row['v1_patients'],row['v1_sample_records'],row['v1_cells'])==(old.unique_patient_ids,old.samples,old.cells)
            for v in ('v2_main','v2_reciprocal'):
                row.update({v+'_delta_'+key:row[v+'_'+key]-row['v1_'+key] for key in FIELDS})
            allrows.append(row)
        before=mapped['v1'][lin][0].set_index(KEY[:4])['n_cells']
        vals=pd.DataFrame({'v1_cells':before})
        for v in ('v2_main','v2_reciprocal'):
            vals[v+'_cells']=mapped[v][lin][0].set_index(KEY[:4])['n_cells'].reindex(vals.index,fill_value=0)
        if lin=='Fibroblast':
            for v, aux in mapped.items():
                vals[v+'_eligible']=vals.index.isin(aux[lin][1].set_index(KEY[:4]).index)
        else:
            for v in mapped:
                vals[v+'_eligible']=vals[v+'_cells'].ge(10)
        vals=vals[vals.v1_cells.ne(vals.v2_main_cells)|vals.v1_cells.ne(vals.v2_reciprocal_cells)]
        sample_details.append(vals.assign(lineage=lin).reset_index())
    table=pd.DataFrame(allrows)
    table['basis']='Historical atlas labels; original eligibility; V1 exact sample-count replay'
    table.to_csv(args.output,sep='\t',index=False,mode='x')
    changes=pd.concat(sample_details,ignore_index=True)
    changes.to_csv(args.work/'Figure4a_touched_sample_cells.tsv',sep='\t',index=False,mode='x')
    with args.input.open('rb') as f:
        receipt={'roster_sha256':hashlib.file_digest(f,'sha256').hexdigest(),
                 'historical_overlap_annotations_verified':len(observed),'affected_rows_joined':len(extract),
                 'matched_v1_eligible_sample_lineage_rows':len(reference),
                 'n_output_rows':len(table)}
    (args.work/'Figure4a_qa.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(receipt)


if __name__=='__main__':
    main()
