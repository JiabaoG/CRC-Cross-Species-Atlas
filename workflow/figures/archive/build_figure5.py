#!/usr/bin/env python3
"""Update author Figure 5b using the validated fixed-rZ sample table."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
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

FIGURE_SHA256 = 'bef32dd36672dd880b3baa8f02a1ed741566db48073379340fdb0a05f903ade8'
GROUPS = ('TAM', 'Fibroblast', 'Epithelial', 'T cell', 'B cell', 'Endothelial')
STATUS = ('AVAILABLE', 'BELOW_TECHNICAL_COUNT_GATE', 'NO_SCORED_LINEAGE_RECORD')
COLORS = ((.278, .525, .58), (.694, .769, .784), (.882, .902, .902))
TYPE = 'fixed_human_reference_robust_z'
FROZEN_A_C = ('Figure3D_coverage_30GEP.tsv', 'Figure3D_gene_slots_1500.tsv',
              'Figure5C_depth_30GEP.tsv')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        out = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t',
                             lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def project_coverage(scores, older_counts):
    rows = read(scores)
    assert len(rows) == 2280
    assert len({(r['lineage'], r['GEP'], r['sample_uid']) for r in rows}) == len(rows)
    roster = defaultdict(list)
    for row in rows:
        assert row['calibration_method'] == TYPE
        roster[(row['lineage'].replace('_', ' '), row['sample_uid'])].append(row)
    details = []
    counts = []
    for group in GROUPS:
        keys = [key for key in roster if key[0] == group]
        assert len(keys) == 76
        frequency = Counter()
        for key in keys:
            block = roster[key]
            join_fields = ('sample_group_key', 'dataset_uid', 'model_uid', 'tissue_status',
                           'technical_eligible', 'n_lineage_cells', 'raw_version',
                           'calibrated_available', 'calibration_status')
            assert all(len({r[k] for r in block}) == 1 for k in join_fields), key
            row = block[0]
            status = row['calibration_status']
            assert status in STATUS
            assert (status == 'AVAILABLE') == (row['calibrated_available'] == 'True')
            frequency[status] += 1
            details.append(dict(cell_group=group, sample_uid=key[1],
                                **{k: row[k] for k in join_fields},
                                n_primary_geps=len(block), calibration_method=TYPE))
        counts.append(dict(cell_group=group, **{s: frequency[s] for s in STATUS}))
    old_status = dict(AVAILABLE='NOT_APPLICABLE',
                      BELOW_TECHNICAL_COUNT_GATE='BELOW_TECHNICAL_COUNT_GATE',
                      NO_SCORED_LINEAGE_RECORD='NO_SCORED_LINEAGE_RECORD_NOT_BIOLOGICAL_ABSENCE')
    old = {r['cell_group']:r for r in read(older_counts)}
    for row in counts:
        g = row['cell_group']
        if g != 'B cell':
            for field, old_field in old_status.items():
                assert row[field] == int(old[g][old_field]), (g, field)
        else:
            added = int(old[g]['INSUFFICIENT_MATCHED_PATIENTS'])
            assert added == 2
            assert [row[s] for s in STATUS] == [57, 14, 5]
            assert row['AVAILABLE'] == int(old[g]['NOT_APPLICABLE']) + added
    return counts, details


def substitute(data, start, end, replacement):
    assert data.count(start) == 1 and data.count(end) == 1, (start, end)
    first = data.index(start)
    last = data.index(end, first)
    return data[:first] + replacement + data[last:]


def make_pdf(master, counts, out, font):
    assert digest(master) == FIGURE_SHA256
    writer = PdfWriter(clone_from=master)
    page = writer.pages[0]
    contents = page.get_contents()
    assert contents.operations
    data = contents.get_data()

    # Remove the archived B-cell rectangles, then replace all six count labels
    # so they meet the 11-point typography of the author's other labels.
    data = substitute(data, b'0.278 0.525 0.58 rg\n385.216 566.133',
                      b'0.278 0.525 0.58 rg\n385.216 547.687', b'')
    data = substitute(data, b'BT\n1 g\n9.4352 0 0 9.4352 481.8242 644.0249 Tm',
                      b'18 0 0 18 7.3628 676.6733 Tm', b'BT\n0 0 0 rg\n/TT1 1 Tf\n')
    data = substitute(data, b'0.69 0.62 0.686 rg\n443.9 659.279 9.975 6.982 re',
                      b'q\n0 696.249 658.894 -696.249 re\nW\nn\n0.267 0.549 0.6 rg\nq\n1 0 0 1 398.9912',
                      b'')
    assert data.count(b'(Calibrated) Tj') == 1
    data = data.replace(b'(Calibrated) Tj', b'')

    # Replace the existing outlined axis label with editable Arial 11 pt text.
    axis_begin = b'q\n1 0 0 1 629.3809 4.4079 cm\n'
    assert data.count(axis_begin) == 1
    axis_at = data.index(axis_begin)
    tail = b'EMC\nQ\n'
    assert data.endswith(tail) and data[axis_at:-len(tail)].endswith(b'f\nQ\n')
    data = data[:axis_at] + tail
    new = DecodedStreamObject()
    new.set_data(data)
    page.replace_contents(new)

    svg_overlay = io.BytesIO()
    width, height = float(page.mediabox.width), float(page.mediabox.height)
    pdfmetrics.registerFont(TTFont('Arial', str(font)))
    overlay = canvas.Canvas(svg_overlay, pagesize=(width, height), initialFontName='Arial',
                            pageCompression=1, invariant=1)
    overlay.setFont('Arial', 11)
    x0, wid = 385.216, 262.396
    rows_y = (639.919, 621.472, 603.026, 584.58, 566.133, 547.687)
    for row, y in zip(counts, rows_y):
        x = x0
        for i, (category, color) in enumerate(zip(STATUS, COLORS)):
            count = row[category]
            if count:
                w = wid * count / 76
                if row['cell_group'] == 'B cell':
                    overlay.setFillColorRGB(*color)
                    overlay.rect(x, y, w, 13.098, fill=1, stroke=0)
                assert pdfmetrics.stringWidth(str(count), 'Arial', 11) < w
                overlay.setFillColor(HexColor('#FFFFFF' if i == 0 else '#24333A'))
                overlay.drawCentredString(x + w / 2, y + 3.0, str(count))
                x += w
        assert abs(x - x0 - wid) < 1e-10

    overlay.setFillColor(HexColor('#000000'))
    label = 'Fixed rZ available'
    assert pdfmetrics.stringWidth(label, 'Arial', 11) < 443.9 - 348.7402
    overlay.drawString(348.7402, 673.1226, label)
    overlay.drawCentredString(536, 6.1, 'Spearman ρ (raw score vs. detected genes)')
    overlay.save()
    page.merge_page(PdfReader(io.BytesIO(svg_overlay.getvalue())).pages[0], over=True)
    assert len(writer.pages) == 1
    writer.write(out)


def check_render(master, target, png):
    source = pypdfium2.PdfDocument(master)
    final = pypdfium2.PdfDocument(target)
    scale = 2
    before = source[0].render(scale=scale).to_pil().convert('RGB')
    after = final[0].render(scale=scale).to_pil().convert('RGB')
    assert before.size == after.size
    diff = ImageChops.difference(before, after)
    # Converted from PDF bottom-left to rendered top-left coordinates. Everything
    # away from changed panel B markers and the newly editable x-axis text is exact.
    y_max = source[0].get_height()
    mask_areas = [(384, 545, 649, 655), (329, 657, 579, 686), (404, 0, 650, 17)]
    draw = ImageDraw.Draw(diff)
    for x0, y0, x1, y1 in mask_areas:
        draw.rectangle((int(x0 * scale), int((y_max - y1) * scale),
                        int(x1 * scale) + 1, int((y_max - y0) * scale) + 1), fill=(0,0,0))
    assert diff.getbbox() is None, diff.getbbox()
    with pdfplumber.open(target) as pdf:
        page = pdf.pages[0]
        assert len(pdf.pages) == 1 and not page.images
        chars = page.chars
        assert all('Arial' in c['fontname'] for c in chars)
        assert all(round(c['size'], 2) == 11 or (round(c['size'], 2) == 18 and
                   c['text'] in 'abc' and 'Bold' in c['fontname']) for c in chars)
        panel_letters = [c['text'] for c in chars if round(c['size'], 2) == 18]
        assert panel_letters == list('abc')
        text = page.extract_text()
        assert 'Reference insufficient' not in text
        assert 'B cell 57 14 5' in text
        assert 'Spearman ρ (raw score vs. detected genes)' in text
    raster = final[0].render(scale=600/72).to_pil()
    raster.save(png, dpi=(600, 600))
    return dict(panel_letters_Arial_Bold_pt=18, other_labels_Arial_pt=11,
                no_pixel_changes_outside_edited_regions_at_dpi=scale * 72,
                source_pdf_SHA256=digest(master), output_pdf_SHA256=digest(target),
                raster_pixels=raster.size, raster_dpi=600, vector_only=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--master', type=Path, required=True)
    ap.add_argument('--old-source-data', type=Path, required=True)
    ap.add_argument('--primary-scores', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--font', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    source = a.out / 'Source_Data'
    source.mkdir(exist_ok=True)
    for name in FROZEN_A_C:
        shutil.copyfile(a.old_source_data / name, source / name)
    counts, details = project_coverage(a.primary_scores,
                                      a.old_source_data / 'Figure5B_counts.tsv')
    write(source / 'Figure5B_counts_primary_rZ.tsv', counts)
    write(source / 'Figure5B_76_records_per_lineage_primary_rZ.tsv', details)
    pdf = a.out / 'Figure5_primary_rZ.pdf'
    png = pdf.with_suffix('.png')
    make_pdf(a.master, counts, pdf, a.font)
    qa = check_render(a.master, pdf, png)
    qa.update(primary_sample_table_SHA256=digest(a.primary_scores),
              unchanged_source_a_c={name: digest(source / name) for name in FROZEN_A_C},
              coverage_by_cell_group=counts)
    (a.out / 'Figure5_QA.json').write_text(json.dumps(qa, indent=2) + '\n')


if __name__ == '__main__':
    main()
