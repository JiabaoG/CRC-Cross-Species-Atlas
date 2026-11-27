"""Audit the frozen Figure 4 V2 candidate and update only the three Holm P labels."""
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from io import BytesIO
from pathlib import Path
from statistics import median
from zipfile import ZipFile
import argparse
import csv
import hashlib
import math
import json

import numpy as np
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ContentStream, ByteStringObject, NameObject
import pypdfium2 as pdfium
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

T_KEYS = [1460,1487,1514,1541,1568,1595]
PROGRAMS = ('GEP1','GEP3','GEP4')

def getrows(file):
    with file.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def write(path,records):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,records[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(records)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def operations(pdf):
    r=PdfReader(pdf)
    return ContentStream(r.pages[0].get_contents(),r).operations

def audit_a(source, census_path):
    census = getrows(source/'Figure4_external_cohort_counts_verified.tsv')
    historical = {r['lineage']:r for r in getrows(census_path) if r['scope']=='cohort'}
    assert len(census)==len(historical)==6
    a=[]
    for r in census:
        group = r['lineage']
        found = historical[group]
        assert (r['samples'],r['cells'],r['unique_patient_ids'])==tuple(found[f'v2_main_{k}'] for k in ('sample_records','cells','patients'))
        a.append(dict(lineage=group,v1_samples=found['v1_sample_records'],v2_main_samples=r['samples'],
                      v1_patients=found['v1_patients'],v2_main_patients=r['unique_patient_ids'],
                      v1_eligible_cells=found['v1_cells'],v2_main_eligible_cells=r['cells']))
    assert [r['lineage'] for r in a if r['v1_samples']!=r['v2_main_samples']]==['B cell']
    assert sum(int(r['v1_samples']) for r in a)==1213
    assert sum(int(r['v2_main_samples']) for r in a)==1212
    assert all(r['v1_patients']==r['v2_main_patients'] for r in a)
    return a

def audit_b(origin, source, older, verified_return):
    with ZipFile(verified_return) as z:
        member='results/figure4b_tcell/Figure4b_Tcell_pooled_replay.tsv'
        official = {r['program_id']:r for r in csv.DictReader(z.read(member).decode().splitlines(),delimiter='\t')
                    if r['scenario']=='V2_MAIN' and r['level']=='POOLED'}
    assert len(official)==6
    assert sha(verified_return)=='60d2ceafef96bba9dcd8b7aa21207c59b678ebf11701b55b03bdee177c095537'
    old = {(r['lineage'],r['program_id']):r for r in getrows(older/'Figure4B_plotting_source_with_evidence_scope.tsv')}
    plot = getrows(source/'Figure4B_plotting_source_with_evidence_scope.tsv')
    assert len(plot)==27 and len(old)==27 and set(old)=={(r['lineage'],r['program_id']) for r in plot}
    baseops = operations(origin/'Code/frozen_layout/Figure4_author_layout.pdf')
    v2ops = operations(origin/'Figure4_V2_candidate.pdf')
    changes=[i for i in range(895,1668) if baseops[i]!=v2ops[i+1]]
    assert changes==T_KEYS,changes
    out = []
    for r in plot:
        lineage,program=r['lineage'],r['program_id']
        prior=old[lineage,program]
        for key in ('stratified_median_spearman_rho','n_evaluable_strata','n_unique_patients',
                    'top1_50_n_available','ranks51_100_n_available'):
            assert Decimal(r[key])==Decimal(prior[key]),(lineage,program,key)
        is_t = lineage=='T cell'
        actual_x = ''
        reference = 'Figure4_final_review_20261117 frozen plotting table'
        if is_t:
            f = official[program]
            i = T_KEYS[int(program[3:])-1]
            assert r['pooled_patient_spearman_rho']==f['rho_after']
            assert r['pooled_patient_spearman_p']==f['p_value_after']
            assert int(f['n_patients_after'])==int(r['n_unique_patients'])==147
            args,op=v2ops[i+1]
            assert op==b'cm'
            expect=(Decimal('503.0049')+Decimal('149.802')*Decimal(f['rho_after'])).quantize(Decimal('.0001'),rounding=ROUND_HALF_UP)
            assert Decimal(str(args[4]))==expect
            actual_x=str(args[4])
            reference=member+' V2_MAIN'
        else:
            assert Decimal(r['pooled_patient_spearman_rho'])==Decimal(prior['pooled_patient_spearman_rho'])
        out.append(dict(lineage=lineage,program_id=program,pooled_rho=r['pooled_patient_spearman_rho'],
                        patients=r['n_unique_patients'],stratified_median_rho=r['stratified_median_spearman_rho'],
                        strata=r['n_evaluable_strata'],pdf_tcell_circle_x_pt=actual_x,source=reference,check='PASS'))
    return out

def audit_c(source):
    pooled={r['program_id']:r for r in getrows(source/'Figure4c_pooled_statistics_V2.tsv')}
    paired=defaultdict(list)
    for r in getrows(source/'Figure4c_paired_patient_deltas_V2.tsv'):
        assert r['version']=='V2_main'
        paired[r['program_id']].append(r)
    studies=defaultdict(list)
    for r in getrows(source/'Figure4c_study_statistics_V2.tsv'):
        assert r['version']=='V2_main'
        assert (r['eligible_ge3']=='True')==(int(r['n_paired_patients'])>=3)
        studies[r['program_id']].append(r)
    out=[]
    sign_p={}
    coverage={}
    for g in PROGRAMS:
        expected=pooled[g]
        counts=Counter(r['study_id'] for r in paired[g])
        assert len({r['patient_uid'] for r in paired[g]})==len(paired[g])==int(expected['n_pairs'])
        assert counts=={r['study_id']:int(r['n_paired_patients']) for r in studies[g]}
        right=sum(n for n in counts.values() if n>=3)
        left=sum(counts.values())
        coverage[g]=dict(left=left,right=right,omitted=left-right,visible_studies=sum(n>=3 for n in counts.values()))
        vals=[float(r['paired_delta']) for r in paired[g]]
        plus, zero, minus = sum(x>0 for x in vals),sum(x==0 for x in vals),sum(x<0 for x in vals)
        n=plus+minus
        assert [plus,zero,minus,n]==[int(expected[k]) for k in ('positive','zero','negative','nonzero_sign_n')]
        assert math.isclose(median(vals),float(expected['median_delta']),rel_tol=0,abs_tol=1e-12)
        sign_p[g]=min(1,2*sum(math.comb(n,i) for i in range(min(plus,minus)+1))/2**n)
        assert math.isclose(sign_p[g],float(expected['p_two_sided_exact_sign']),rel_tol=1e-12,abs_tol=0)
        for r in studies[g]:
            show=r['eligible_ge3']=='True'
            out.append(dict(program_id=g,study_id=r['study_id'],n_paired_patients=r['n_paired_patients'],
                            included_in_left_pooled='YES',displayed_in_right='YES' if show else 'NO',
                            right_display_rule='at least 3 paired patients within the study and contrast',
                            reason='SHOWN' if show else 'BELOW_STUDY_DISPLAY_THRESHOLD'))
    assert [(coverage[g]['left'],coverage[g]['right']) for g in PROGRAMS]==[(58,52),(71,66),(71,66)]
    ceiling=0.
    for i,g in enumerate(sorted(sign_p,key=sign_p.get)):
        ceiling=min(1,max(ceiling,(3-i)*sign_p[g]))
        assert math.isclose(ceiling,float(pooled[g]['p_Holm']),rel_tol=1e-12,abs_tol=0)
    return out,coverage,pooled

def patch_pdf(input_pdf, output_pdf, pooled, font):
    w=PdfWriter(clone_from=PdfReader(input_pdf))
    page=w.pages[0]
    assert list(map(float,page.mediabox))==[0,-18,704,750]
    stream=ContentStream(page.get_contents(),w)
    pdfmetrics.registerFont(TTFont('Figure4ArialRegular',str(font)))
    output=BytesIO()
    can=canvas.Canvas(output,pagesize=(704,750),invariant=1,pageCompression=1)
    changes=[]
    for g,idx,x,y in zip(PROGRAMS,(1713,1760,1813),(141.2506,141.2396,141.2396),
                         (314.5997,213.3351,93.2052),strict=True):
        value=pooled[g]['p_Holm']
        old=f'{float(value):.2e}'
        args,op=stream.operations[idx]
        assert op==b'Tj' and str(args[0])==' = '+old
        args[0]=ByteStringObject(b' = ')
        mantissa,raw_exp=old.split('e')
        exponent=str(int(raw_exp)).replace('-','\u2212')
        main=f'{mantissa} × 10'
        can.setFont('Figure4ArialRegular',11)
        can.drawString(x,y,main)
        right=x+pdfmetrics.stringWidth(main,'Figure4ArialRegular',11)+pdfmetrics.stringWidth(exponent,'Figure4ArialRegular',7.5)
        assert right<213
        can.setFont('Figure4ArialRegular',7.5)
        can.drawString(x+pdfmetrics.stringWidth(main,'Figure4ArialRegular',11),y+4.4,exponent)
        sup=str(int(raw_exp)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
        changes.append(dict(program_id=g,Holm_P_exact=value,candidate_label=old,final_label=main+sup,
                            label_operation=idx,x_pt=x,y_baseline_pt=y,right_edge_pt=right))
    can.save()
    page[NameObject('/Contents')]=w._add_object(stream)
    page.merge_page(PdfReader(BytesIO(output.getvalue())).pages[0])
    w.write(output_pdf)
    with pdfium.PdfDocument(input_pdf) as old_pdf,pdfium.PdfDocument(output_pdf) as final_pdf:
        scale=4
        old=np.asarray(old_pdf[0].render(scale=scale).to_pil().convert('RGB'))
        new=np.asarray(final_pdf[0].render(scale=scale).to_pil().convert('RGB'))
        assert old.shape==new.shape==(3072,2816,3)
        change=np.any(old!=new,axis=-1)
        allowed=np.zeros(change.shape,dtype=bool)
        text=final_pdf[0].get_textpage().get_text_range()
        for ch in changes:
            assert ch['candidate_label'] not in text
            assert ch['final_label'].split(' × ')[0]+' × 10' in text
            x,y=ch['x_pt'],ch['y_baseline_pt']
            rectangle=np.s_[int((750-y-15)*scale):int((750-y+3)*scale),int((x-2)*scale):int((ch['right_edge_pt']+3)*scale)]
            assert np.any(change[rectangle])
            allowed[rectangle]=True
        assert not np.any(change & ~allowed)
        assert text.count('n = 71')==2 and 'n = 58' in text
        assert 'Naïve/IgD B' in text and '196,531' in text and '40,193' in text
        return changes,dict(candidate_SHA256=sha(input_pdf),final_SHA256=sha(output_pdf),render_dpi=288,
                            changed_pixels=int(change.sum()),changed_pixels_outside_P_labels=0)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidate',type=Path,required=True)
    p.add_argument('--source-data',type=Path,required=True)
    p.add_argument('--older-source-data',type=Path,required=True)
    p.add_argument('--census',type=Path,required=True)
    p.add_argument('--verified-return',type=Path,required=True)
    p.add_argument('--font',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    input_pdf=args.candidate/'Figure4_V2_candidate.pdf'
    a=audit_a(args.source_data,args.census)
    b=audit_b(args.candidate,args.source_data,args.older_source_data,args.verified_return)
    c,coverage,pooled=audit_c(args.source_data)
    args.out.mkdir(parents=True,exist_ok=False)
    source=args.out/'Figure4_Source_Data_V2'
    source.mkdir()
    (args.out/'QA').mkdir()
    p,qa=patch_pdf(input_pdf,args.out/'Figure4_V2_final.pdf',pooled,args.font)
    write(source/'Figure4a_coverage_denominator_audit.tsv',a)
    write(source/'Figure4b_final_plot_audit.tsv',b)
    write(source/'Figure4c_study_display_audit.tsv',c)
    write(source/'Figure4c_final_Holm_P_labels.tsv',p)
    (args.out/'QA'/'Figure4_final_freeze_QA.json').write_text(json.dumps(dict(
        panel_a_v1=1213,panel_a_main_v2=1212,panel_b_tcell_main=6,panel_b_non_t_invariant=21,
        panel_c=coverage,pdf=qa),ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__':
    main()

