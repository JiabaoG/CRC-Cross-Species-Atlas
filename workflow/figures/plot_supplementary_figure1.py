#!/usr/bin/env python3
"""Render the manuscript Figure S1 from frozen-order marker summaries.

Adapted from Fig2_Supp_Detailed_Markers_A4_3page_Reds_20261117/code/plot_a4_markers.py.
This script preserves the manuscript's pooled Human, separate Human, Mouse ordering.
"""
import argparse
import csv
import json
import math
from itertools import groupby
from pathlib import Path

import pypdfium2 as pdfium
from pypdf import PdfReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from vector_sheet import Sheet, FONT, INK, LINE, SUB, read, overlap

FONT_PT = 11
PANEL_PT = 18
MAJOR = {
    'Epithelial': 'Epithelial', 'Tumor_like': 'Tumor-like', 'Myeloid': 'Myeloid',
    'Granulocyte': 'Granulocytes', 'Mast_cell': 'Mast cells', 'Unresolved': 'Unassigned',
    'T_NK': 'T / NK', 'B_cell': 'B cells', 'Plasma_cell': 'Plasma', 'Stromal': 'Stromal',
    'Endothelial': 'Endothelial', 'Neural': 'Neural',
}
BLOCKS = {
    'epithelial': 'Epithelial', 'innate': 'Myeloid / granulocyte / mast',
    'tnk': 'T / NK', 'bplasma': 'B / plasma', 'stromal': 'Stromal / vascular',
}
HUMAN_SOURCES = ('human', 'external')
PAGES = (
    ('a', 'human_pooled', 'human', ('pooled',), 'Human pooled', (902.091, 1184.97)),
    ('b', 'human_separate', 'human', HUMAN_SOURCES, 'Human by cohort', (902.091, 1184.97)),
    ('c', 'mouse', 'mouse', ('mouse_integrated_counts',), 'Mouse', (1066.27, 677.323)),
)
# Nominal 100% radii measured from the three current manuscript PDF vector keys.
RADIUS = {'human_pooled': 7.5235, 'human_separate': 7.1985, 'mouse': 6.283}
DASH = '—'
BASE_NAME = 'Supplementary_Figure1_Human_V2'


def label(fig, x, y, value, *, style='r', align='start', colour=INK,
          rotation=0, kind='text'):
    pt = PANEL_PT if kind == 'panel' else FONT_PT
    fig.text(x, y, value, pt, style, align, colour, rotation, kind)


def display_labels(path, expected):
    rows = read(path)
    result = {(r['major_cell_type'], r['detailed_cell_type']): r['display_label'] for r in rows}
    assert set(result) == expected and len(result) == len(rows), path
    return result


def legend(fig, x, y, radius, colour):
    fig.line(x, y-19, fig.w-x, y-19, LINE, .55)
    label(fig, x, y, 'Expressing cells', style='b', kind='size_legend')
    for i, pct in enumerate((10, 50, 100)):
        centre = x+119+64*i
        fig.circle(centre, y-4, radius * math.sqrt(pct/100), '#52595B')
        label(fig, centre+10, y, f'{pct}%')
    start = x+354
    label(fig, start, y, 'Relative mean expression', style='b', kind='colour_legend')
    gx = start+164
    for i in range(120):
        fig.rect(gx+i*1.12, y-9, 1.14, 6.9, colour(i/119))
    label(fig, gx-6, y, '0', align='end')
    label(fig, gx+140, y, '1')


def human_group_key(fig, y, groups, palette):
    x = 13
    for group in dict.fromkeys(groups):
        value = MAJOR[group]
        fig.rect(x, y-8, 4.6, 9.3, palette[group])
        label(fig, x+8, y, value, colour=SUB, kind='major_key')
        x += 8 + pdfmetrics.stringWidth(value, FONT['r'], FONT_PT) + 18


def packed_centres(start, end, profiles, minimum, extra_gap, radius):
    """Original neighbour packing rule, scaled to native manuscript-sized panels."""
    gaps = []
    for i, (before, after) in enumerate(zip(profiles, profiles[1:])):
        collision_gap = max(x + y for x, y in zip(before, after)) + .29
        gaps.append(max(minimum, collision_gap) + extra_gap[i])
    spare = (end - start - 2*radius - sum(gaps)) / len(gaps)
    if spare < 0:
        raise ValueError(f'Insufficient printing space: {-spare*len(gaps):.2f} pt')
    centres = [start+radius]
    for gap in gaps:
        centres.append(centres[-1]+gap+spare)
    return centres


def marker_radius(row, radius):
    if row['status'] != 'MEASURED_POSITIVE':
        return 0.
    pct = float(row['pct_expressing'])
    finite = float(row['scaled_colour'])
    if not (0 < pct <= 100 and math.isfinite(finite)):
        raise ValueError(f'Unexpected measured marker: {row}')
    return radius * math.sqrt(pct/100)


def plot_page(page, data, order, display, palette, reds, doc):
    panel, page_key, species, scope, title, (w, h) = page
    human = species == 'human'
    paired = page_key == 'human_separate'

    def colour(value):
        return reds[min(255, int(max(0, min(1, float(value)))*256))]

    fig = Sheet(doc, w, h, title)
    pad = 13 if human else 18
    detail_x = pad+8 if human else 106
    src_x = 157
    count_end = 208 if human else 290
    x0 = 219 if human else 302
    x1 = w-pad
    top = 86
    bottom = h-(57 if human else 48)
    active = [r for r in data if r['species'] == species and r['source'] in scope]
    genes = sorted({(int(r['column_order']), r['marker_group'], r['gene']) for r in active})
    rows = sorted((int(r['row_order']), r['major_cell_type'], r['detailed_cell_type'])
                  for r in order if r['species'] == species)
    assert len(rows) == (39 if human else 40) and len(genes) == (56 if human else 55)
    v = {(r['source'], r['major_cell_type'], r['detailed_cell_type'], r['gene']): r for r in active}
    assert len(v) == len(active) == len(rows)*len(genes)*len(scope)
    radius = RADIUS[page_key]
    rowkeys = [(src,m,d) for _,m,d in rows for src in scope]

    if human:
        all_human = {(r['source'], r['major_cell_type'], r['detailed_cell_type'], r['gene']): r
                     for r in data if r['species'] == 'human'}
        pairs = [(src,m,d) for _,m,d in rows for src in HUMAN_SOURCES]
        pooled = [('pooled',m,d) for _,m,d in rows]
        p_radius = RADIUS['human_pooled']
        s_radius = RADIUS['human_separate']
        profiles = [[marker_radius(all_human[(*key,g)], p_radius if key[0] == 'pooled' else s_radius)
                     for _,_,g in genes] for key in pairs+pooled]
        asc, desc = pdfmetrics.getAscentDescent(FONT['i'], FONT_PT)
        xcentres = packed_centres(x0, x1, list(zip(*profiles)), asc-desc+.2,
                                  [0]*(len(genes)-1), max(p_radius, s_radius))
        extras = [1.6 if a[1] != b[1] else 0 for a,b in zip(pairs,pairs[1:])]
        pair_y = packed_centres(top, bottom, profiles[:len(pairs)], 11.2, extras, max(p_radius,s_radius))
        ycentres = pair_y if paired else [(a+b)/2 for a,b in zip(pair_y[::2],pair_y[1::2])]
    else:
        gap = 2.1
        breaks = sum(m!=n for (_,m,_),(_,n,_) in zip(rows,rows[1:]))
        dx = (x1-x0)/len(genes)
        pitch = (bottom-top-breaks*gap)/len(rows)
        assert min(pitch, dx) > 2*radius
        xcentres = [x0+(i+.5)*dx for i in range(len(genes))]
        ycentres = []
        y = top
        for i,k in enumerate(rowkeys):
            if i and k[1] != rowkeys[i-1][1]:
                y += gap
            ycentres.append(y+pitch/2)
            y += pitch

    yc = dict(zip(rowkeys, ycentres))
    yedges = [top]+[(a+b)/2 for a,b in zip(ycentres,ycentres[1:])]+[bottom]
    xedges = [x0]+[(a+b)/2 for a,b in zip(xcentres,xcentres[1:])]+[x1]
    label(fig, pad, 31, panel, style='b', kind='panel')
    for block,it in groupby(genes, lambda item:item[1]):
        subset = list(it)
        lo = xedges[subset[0][0]-1]
        hi = xedges[subset[-1][0]]
        block_label = 'Stromal / vascular / neural' if block == 'stromal' and human else BLOCKS[block]
        label(fig, (lo+hi)/2, 20, block_label, style='b', align='middle', kind='column_group')
        fig.line(lo+.7, 24, hi-.7, 24, '#B2C5C7', .55)
        if subset[0][0] > 1:
            fig.line(lo, top-2, lo, bottom, '#E0E7E8', .35)
    i_asc, i_desc = pdfmetrics.getAscentDescent(FONT['i'], FONT_PT)
    for j,_,gene in genes:
        xx = xcentres[j-1]
        label(fig, xx+(i_asc+i_desc)/2, top-7, gene, style='i', rotation=90, kind='gene')
    if not human:
        label(fig, pad, top-7, 'Group', style='b')
    label(fig, detail_x, top-7, 'Detailed cell type', style='b')
    if paired:
        label(fig, src_x, top-7, 'D/E', style='b', align='middle')
    label(fig, count_end, top-7, 'Cells', style='b', align='end')
    fig.line(pad, top-2, x1, top-2, '#A9B9BB', .55)

    positions = []
    first = 0
    for group_index, (major, it) in enumerate(groupby(rows, lambda e:e[1])):
        run = list(it)
        y, yend = yedges[first], yedges[first+len(run)*len(scope)]
        first += len(run)*len(scope)
        if group_index:
            fig.line(pad, y, x1, y, LINE, .48)
        fig.rect(pad, y+1.2, 2.4, yend-y-2.4, palette[major])
        if not human:
            label(fig, pad+6, (y+yend)/2+3.8, MAJOR[major], colour=SUB, kind='major')
        for _,maj,detail in run:
            dlabel = display[species][maj,detail]
            ycentre = sum(yc[src,maj,detail] for src in scope)/len(scope)
            label(fig, detail_x, ycentre+3.7, dlabel, kind='detailed')
            for si,src in enumerate(scope):
                cy = yc[src,maj,detail]
                ref = v[src,maj,detail,genes[0][2]]
                if paired:
                    label(fig, src_x, cy+3.7, ('D','E')[si], align='middle', colour=SUB, kind='source')
                shown = DASH if ref['status']=='NO_GROUP_RECORD' else f"{int(float(ref['n_cells'])):,}"
                label(fig, count_end, cy+3.7, shown, align='end', colour=SUB, kind='cells')
                for col,_,gene in genes:
                    r = v[src,maj,detail,gene]
                    xx = xcentres[col-1]
                    status = r['status']
                    rr, dot_colour = 'NA', 'NA'
                    if status == 'MEASURED_POSITIVE':
                        rr = marker_radius(r, radius)
                        dot_colour = colour(r['scaled_colour'])
                        fig.circle(xx,cy,rr,dot_colour,{'data-major':maj,'data-detail':detail,'data-gene':gene,'data-source':src})
                    elif status == 'MEASURED_ZERO':
                        rr = 0.
                    elif status not in {'UNAVAILABLE','NO_GROUP_RECORD'}:
                        raise ValueError(status)
                    pos = {k:r[k] for k in ('species','source','major_cell_type','detailed_cell_type','gene',
                           'status','n_cells','n_evaluable_cells','pct_expressing','scaled_colour')}
                    pos.update(display_label=dlabel, page=page_key, panel=panel, x_pt=round(xx,4),
                               y_pt_from_top=round(cy,4), radius_pt=rr, full_radius_pt=radius,
                               dot_hex=dot_colour)
                    positions.append(pos)

    legend(fig, pad, h-(26 if human else 17), radius, colour)
    if human:
        human_group_key(fig, h-8, [r[1] for r in rows], palette)
    conflicts, off_page = [], []
    rendered = {size for _,_,size,_ in fig.texts}
    assert rendered == {FONT_PT,PANEL_PT}
    for k,(text,kind,_,poly) in enumerate(fig.texts):
        if any(not (0<=x<=w and 0<=u<=h) for x,u in poly):
            off_page.append(text)
        for other,okind,_,b in fig.texts[k+1:]:
            if overlap(poly,b):
                conflicts.append((kind,text,okind,other))
    doc.showPage()
    result = {
        'panel': panel, 'dimensions_pt': [w,h], 'points': sum(r['status']=='MEASURED_POSITIVE' for r in positions),
        'positions':len(positions),'body_font_pt':FONT_PT,'panel_font_pt':PANEL_PT,
        'max_marker_radius_pt':radius,'text_intersections':conflicts,'text_off_page':off_page,
    }
    return positions,result


def check_denominators(data, preview):
    denominators = {}
    unavailable_scope = set()
    for row in data:
        key = (row['source'], row['major_cell_type'], row['detailed_cell_type'])
        if row['status']=='NO_GROUP_RECORD':
            unavailable_scope.add(key)
            continue
        n = int(float(row['n_cells']))
        if key in denominators and denominators[key]!=n:
            raise ValueError(f'Marker group count inconsistency in {key}')
        denominators[key]=n
    assert not (set(denominators)&unavailable_scope)
    sums = {source:sum(n for (s,_,_),n in denominators.items() if s==source)
            for source in ('human','external','pooled','mouse_integrated_counts')}
    expected = (311474,606747,918221,315460) if preview else (311474,602831,914305,315460)
    assert tuple(sums.values()) == expected, (sums,preview)
    return sums


def check_pdf(pdf_path, panels):
    reader = PdfReader(pdf_path)
    assert len(reader.pages) == len(panels)
    output = []
    for panel, pg in zip(panels, reader.pages):
        glyphs = []
        pg.extract_text(visitor_text=lambda text,cm,tm,font,size:
            glyphs.append((text.strip(), font['/BaseFont'], size, cm)) if text.strip() else None)
        observed = [t for t,font,size,cm in glyphs if size == PANEL_PT]
        assert observed == [panel]
        assert all('Arial' in font and size in {PANEL_PT,FONT_PT} for t,font,size,cm in glyphs)
        assert all(math.isclose(math.hypot(cm[0],cm[1]),1,abs_tol=1e-7) and
                   math.isclose(math.hypot(cm[2],cm[3]),1,abs_tol=1e-7) for t,font,size,cm in glyphs)
        assert all('Bold' in font for t,font,size,cm in glyphs if size==PANEL_PT)
        used = {str(font) for t,font,size,cm in glyphs}
        embedded = {}
        for font_ref in pg['/Resources']['/Font'].values():
            font = font_ref.get_object()
            name = str(font['/BaseFont'])
            if name in used:
                descriptor = font['/FontDescriptor'].get_object()
                embedded[name] = '/FontFile2' in descriptor
        assert set(embedded) == used and all(embedded.values())
        assert not pg.images
        output.append({'panel': observed[0], 'font_names': sorted({str(font) for t,font,size,cm in glyphs}),
                       'font_sizes_native_pt': sorted({size for t,font,size,cm in glyphs}),
                       'embedded_true_type_faces': sorted(embedded),
                       'vector_no_image_resources':True})
    return output


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--data',type=Path, required=True,help='Plotting tables with frozen schemas')
    arg.add_argument('--output',type=Path,required=True,help='Unused output directory')
    arg.add_argument('--fonts',type=Path,required=True)
    arg.add_argument('--preview-v1',action='store_true',help='Layout check only, output cannot masquerade as V2')
    arg.add_argument('--no-png',action='store_true',help='Skip rasterisation during layout iteration')
    arg.add_argument('--human-only',action='store_true',help='Render a/b only for assembly with archived panel c')
    a = arg.parse_args()
    d = a.data
    out = a.output
    out.mkdir(parents=True,exist_ok=False)
    for key,file in [('r','Arial.ttf'),('b','Arial Bold.ttf'),('i','Arial Italic.ttf')]:
        pdfmetrics.registerFont(TTFont(FONT[key],str(a.fonts/file)))
    data = [r for r in read(d/'full_marker_matrix.tsv') if r['source']!='pooled']
    pooled = read(d/'human_pooled_marker_values.tsv')
    assert len(pooled)==39*56 and all(r['source']=='pooled' for r in pooled)
    data.extend(pooled)
    denominators = check_denominators(data,a.preview_v1)
    order = read(d/'figure2_row_order.tsv')
    reds = [r['hex'] for r in read(d/'matplotlib_Reds_lut.tsv')]
    assert len(reds)==256
    palette = {r['label']:r['hex'] for r in read(d/'figure2_display_palette.tsv')
               if r['field']=='human_major_v3'}
    palette.update({'Tumor_like':'#A34C79','Unresolved':'#C2C2C2'})
    display = {}
    for species in ['human','mouse']:
        expected = {(r['major_cell_type'],r['detailed_cell_type']) for r in order if r['species']==species}
        mapping_path = d/f'{species}_display_mapping.tsv'
        if mapping_path.is_file():
            display[species] = display_labels(mapping_path,expected)
        elif species=='human' or a.preview_v1:
            display[species] = {key: {'Naive/IgD B':'Naïve/IgD B'}.get(key[1],key[1]) for key in expected}
        else:
            raise FileNotFoundError(mapping_path)
    stem = 'V1_LAYOUT_TEST_FigureS1' if a.preview_v1 else BASE_NAME
    composite = out/f'{stem}.pdf'
    doc = canvas.Canvas(str(composite),pageCompression=1,invariant=1,initialFontName=FONT['r'])
    doc.setTitle('Supplementary Figure 1. Marker expression supporting detailed cell annotations')
    positions, layout = [], []
    pages = PAGES[:2] if a.human_only else PAGES
    for page in pages:
        pos,result = plot_page(page,data,order,display,palette,reds,doc)
        positions.extend(pos)
        layout.append(result)
    doc.save()
    with (out/'rendered_positions.tsv').open('w') as f:
        writer = csv.DictWriter(f,fieldnames=list(positions[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(positions)
    (out/'layout.json').write_text(json.dumps({'layout':layout,'cell_denominators':denominators},indent=2,
                                             ensure_ascii=False)+'\n')
    if any(r['text_intersections'] or r['text_off_page'] for r in layout):
        raise ValueError(f'Native-size text geometry check failed, see {out}/layout.json')
    pdf_receipt = check_pdf(composite, [page[0] for page in pages])
    (out/'pdf_typography_QA.json').write_text(json.dumps(pdf_receipt,indent=2)+'\n')
    if not a.no_png:
        document = pdfium.PdfDocument(composite)
        for i,page in enumerate(document):
            bitmap = page.render(scale=600/72)
            image = bitmap.to_pil()
            image.save(out/f'{stem}_{pages[i][0]}.png',dpi=(600,600))
            image.close()
            bitmap.close()
    print(json.dumps({'cell_denominators':denominators,'layout':layout,'typography':pdf_receipt},
                     ensure_ascii=False,indent=2))


if __name__ == '__main__':
    main()
