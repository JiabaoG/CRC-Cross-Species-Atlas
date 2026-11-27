#!/usr/bin/env python3
"""Identify the primary calibration in the frozen Supplementary Figure 4."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil

import pdfplumber
import pypdfium2
from PIL import ImageChops, ImageDraw
from pypdf import PdfReader, PdfWriter
from pypdf.generic import DecodedStreamObject
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

MASTER_SHA256 = '72e42f0760fd32463aa0ba3823de922c3bc261583643b9cb531cedca1c2c5408'
FIXED = 'fixed_human_reference_robust_z'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def verify_coverage(source, scores):
    primary = read(scores)
    assert len(primary) == 2280 and all(r['calibration_method'] == FIXED for r in primary)
    tumour_rows = [(r['lineage'], r['GEP'], r['sample_uid'], r['model_uid'],
                    r['calibrated_available'] == 'True') for r in primary
                   if r['figure6_tumor_scope'] == 'True']
    assert len(tumour_rows) == 1890
    assert len({r[2] for r in tumour_rows}) == 63
    assert len({r[3] for r in tumour_rows}) == 17
    checks = 0
    for row in read(source / 'Panel_b_score_coverage.tsv'):
        if row['method'] != FIXED:
            continue
        found = [r for r in tumour_rows if r[:2] == (row['lineage'], row['GEP']) and r[4]]
        assert len(found) == int(row['n_samples_available'])
        assert len({r[3] for r in found}) == int(row['n_models_available_figure6'])
        checks += 1
    assert checks == 30
    return checks


def build(master, out, font):
    assert sha(master) == MASTER_SHA256
    writer = PdfWriter(clone_from=master)
    page = writer.pages[0]
    content = page.get_contents()
    assert content.operations
    stream = content.get_data()
    original_label = b'11 0 0 11 312 799 Tm\n(Fixed rZ) Tj\n'
    assert stream.count(original_label) == 1
    rewritten = DecodedStreamObject()
    rewritten.set_data(stream.replace(original_label, b'11 0 0 11 312 799 Tm\n'))
    page.replace_contents(rewritten)
    pdfmetrics.registerFont(TTFont('Arial', str(font)))
    label = 'Primary rZ'
    assert pdfmetrics.stringWidth(label, 'Arial', 11) < 367 - 312
    overlay_data = io.BytesIO()
    overlay = canvas.Canvas(overlay_data,
                            pagesize=(float(page.mediabox.width), float(page.mediabox.height)),
                            pageCompression=1, invariant=1, initialFontName='Arial')
    overlay.setFont('Arial', 11)
    overlay.setFillColor(HexColor('#233238'))
    overlay.drawString(312, 799, label)
    overlay.save()
    page.merge_page(PdfReader(io.BytesIO(overlay_data.getvalue())).pages[0], over=True)
    writer.write(out)


def verify_render(master, final, png):
    orig = pypdfium2.PdfDocument(master)
    final_doc = pypdfium2.PdfDocument(final)
    scale = 2
    before = orig[0].render(scale=scale).to_pil().convert('RGB')
    after = final_doc[0].render(scale=scale).to_pil().convert('RGB')
    assert before.size == after.size
    diff = ImageChops.difference(before, after)
    height = orig[0].get_height()
    ImageDraw.Draw(diff).rectangle((311 * scale, int((height-809)*scale),
                                   365 * scale, int((height-793)*scale)), fill=(0, 0, 0))
    assert diff.getbbox() is None, diff.getbbox()
    with pdfplumber.open(final) as pdf:
        page = pdf.pages[0]
        assert len(pdf.pages) == 1 and not page.images
        assert all('Arial' in c['fontname'] for c in page.chars)
        assert [c['text'] for c in page.chars if round(c['size'], 2) == 18] == list('abcd')
        assert all(round(c['size'], 2) == 11 or (round(c['size'], 2) == 18 and
                   c['text'] in 'abcd' and 'Bold' in c['fontname']) for c in page.chars)
        assert 'Primary rZ' in page.extract_text()
    raster = final_doc[0].render(scale=600/72).to_pil()
    raster.save(png, dpi=(600, 600))
    return dict(panel_letters_Arial_Bold_pt=18, other_labels_Arial_pt=11,
                unchanged_artwork_outside_panel_b_legend_at_dpi=scale * 72,
                raster_pixels=raster.size, raster_dpi=600, vector_only=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--master', type=Path, required=True)
    ap.add_argument('--source-data', type=Path, required=True)
    ap.add_argument('--primary-scores', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--font', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    source = a.out / 'Source_Data'
    source.mkdir(exist_ok=True)
    n = verify_coverage(a.source_data, a.primary_scores)
    copies = {}
    for f in sorted(a.source_data.glob('*.tsv')):
        shutil.copyfile(f, source / f.name)
        copies[f.name] = sha(source / f.name)
        assert sha(f) == copies[f.name]
    pdf = a.out / 'Supplementary_Figure4_primary_rZ.pdf'
    build(a.master, pdf, a.font)
    qa = verify_render(a.master, pdf, pdf.with_suffix('.png'))
    qa.update(label_change='Fixed rZ to Primary rZ', frozen_source_data_SHA256=copies,
              source_pdf_SHA256=sha(a.master), output_pdf_SHA256=sha(pdf),
              primary_sample_table_SHA256=sha(a.primary_scores),
              panel_b_per_GEP_primary_coverage_checks=n)
    (a.out / 'Supplementary_Figure4_QA.json').write_text(json.dumps(qa, indent=2) + '\n')


if __name__ == '__main__':
    main()
