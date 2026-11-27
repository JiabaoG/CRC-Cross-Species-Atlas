#!/usr/bin/env python3
"""Assemble refreshed Human V2 panels and the already delivered mouse panel c."""
import argparse
import hashlib
import json
import math
import shutil
from pathlib import Path

import pypdfium2 as pdfium
from PIL import Image, ImageChops
from pypdf import PdfReader, PdfWriter

STEM = 'Supplementary_Figure1_Human_V2'


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def streams(page):
    items = page['/Contents'].get_object()
    if not isinstance(items, list):
        items = [items]
    return tuple(item.get_object().get_data() for item in items)


def ensure_png_matches_page_format(path, page):
    with Image.open(path) as img:
        assert abs(img.info['dpi'][0]-600) < .01 and abs(img.info['dpi'][1]-600) < .01
        expected = tuple(math.ceil(v*600/72) for v in (page.mediabox.width, page.mediabox.height))
        assert img.size == expected, (path, img.size, expected)


def native_pdf_render(pdf_file, page_index):
    doc = pdfium.PdfDocument(pdf_file)
    result = doc[page_index].render(scale=2).to_pil().copy()
    doc.close()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--human-pdf', type=Path, required=True,
                        help='Refreshed PDF with a and b as its first two pages')
    parser.add_argument('--human-png', type=Path, nargs=2, required=True, metavar=('A', 'B'))
    parser.add_argument('--mouse-pdf', type=Path, required=True, help='Previously delivered single-page c')
    parser.add_argument('--mouse-png', type=Path, required=True, help='Previously delivered panel c PNG')
    parser.add_argument('--out', type=Path, required=True, help='Unused output directory')
    parser.add_argument('--preview-v1', action='store_true', help='Explicit layout test only')
    args = parser.parse_args()

    plot_qa = json.loads((args.human_pdf.parent/'layout.json').read_text())
    expected = {'human':311474,'external':606747,'pooled':918221} if args.preview_v1 else {
        'human':311474,'external':602831,'pooled':914305}
    assert all(plot_qa['cell_denominators'][key] == value for key,value in expected.items())
    stem = 'V1_LAYOUT_TEST_FigureS1' if args.preview_v1 else STEM
    assert args.human_pdf.stem == stem

    h_pages = PdfReader(args.human_pdf).pages
    mouse, = PdfReader(args.mouse_pdf).pages
    a, b = h_pages[0], h_pages[1]
    originals = (a, b, mouse)
    pngs = (*args.human_png, args.mouse_png)
    for panel, page, img in zip('abc', originals, pngs):
        assert panel in {line.strip() for line in page.extract_text().splitlines()}
        assert not page.images
        ensure_png_matches_page_format(img, page)

    args.out.mkdir(parents=True, exist_ok=False)
    merged = args.out/f'{stem}.pdf'
    with PdfWriter() as writer:
        for page in originals:
            writer.add_page(page)
        writer.add_metadata({'/Title':'Supplementary Figure 1. Marker expression supporting detailed cell annotations'})
        with merged.open('xb') as stream:
            writer.write(stream)

    final_pages = list(PdfReader(merged).pages)
    original_c_text = mouse.extract_text()
    assert len(final_pages) == 3
    for original, final in zip(originals, final_pages):
        assert tuple(original.mediabox) == tuple(final.mediabox)
        assert tuple(original.cropbox) == tuple(final.cropbox)
        assert original.rotation == final.rotation
        assert not final.images
        assert streams(original) == streams(final)
        assert original.extract_text() == final.extract_text()
    assert all(name in original_c_text for name in ('Naïve/IgD B','Other endothelial','Unassigned','Tumor-like'))
    with native_pdf_render(args.mouse_pdf,0) as original_image, native_pdf_render(merged,2) as final_image:
        assert original_image.size == final_image.size
        assert ImageChops.difference(original_image,final_image).getbbox() is None

    png_sha = {}
    for name, archived in zip('abc',pngs):
        copied = args.out/f'{stem}_{name}.png'
        shutil.copyfile(archived,copied)
        png_sha[name] = sha(copied)
        assert png_sha[name] == sha(archived)
    qa = {
        'pdf_sha256':sha(merged),
        'panels':'abc',
        'mouse_pdf_source_sha256':sha(args.mouse_pdf),
        'mouse_page_vector_content_identical':True,
        'mouse_page_text_and_geometry_identical':True,
        'mouse_pdf_raster_144dpi_identical':True,
        'mouse_png_byte_identical':True,
        'png_sha256':png_sha,
    }
    (args.out/'FigureS1_assembly_QA.json').write_text(json.dumps(qa,indent=2)+'\n')


if __name__ == '__main__':
    main()
