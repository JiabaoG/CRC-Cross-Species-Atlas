"""Shared, editable Matplotlib settings for the Figure 3 layout candidates."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent
LINEAGES = ['TAM', 'Fibroblast', 'Epithelial', 'T cell', 'B cell', 'Endothelial']
ROLE_CODES = {'PRIMARY': 'P', 'SECONDARY': 'S', 'CONTEXTUAL': 'C', 'EXCLUDED': 'X'}
ROLE_MARKERS = {'PRIMARY': 'o', 'SECONDARY': 's', 'CONTEXTUAL': 'D', 'EXCLUDED': 'X'}
DEFAULTS = {
    'width_mm': 183, 'dpi': 600, 'font_family': 'Arial',
    'font_pt': 7.5, 'title_pt': 8.5, 'letter_pt': 10,
    'margin_mm': 3, 'panel_gap_mm': 2, 'column_gap_mm': 3.2,
    'line_width': 0.5, 'point_size': 13, 'usage_point_size': 8,
    'repeatability_point_size': 7.0,
    'repeatability_alpha': 0.78, 'repeatability_jitter_seed': 20261105,
    'repeatability_jitter_halfwidth': 0.36,
    'repeatability_edge_alpha': 0.95,
    'repeatability_edge_width': 0.20,
    'usage_alpha': 0.72, 'usage_edge_width': 0.22,
    'fdr_display_cap': 30,
    'rule': '#aab1b5', 'data_color': '#52747F',
    'role_colors': {'PRIMARY': '#397F8F', 'SECONDARY': '#C59D58',
                    'CONTEXTUAL': '#A293B5', 'EXCLUDED': '#D6D9DC'},
    'usage_colors': ['#88aaa5', '#b5a8c4'],
    'heights_mm': {'catalogue': 23, 'repeatability': 94, 'overview': 50,
                   'signatures': 32, 'lower': 89, 'membership': 42, 'usage': 42},
    'enrichment_label_fraction': 0.62,
    'repeatability_label_mm': 10.8,
    'repeatability_role_mm': 1.5,
    'catalogue_width_ratios': [22, 123, 29],
    'usage_y_max': 0.225,
}


def settings(path=None):
    cfg = {**DEFAULTS, 'role_colors': DEFAULTS['role_colors'].copy(),
           'heights_mm': DEFAULTS['heights_mm'].copy()}
    if path:
        custom = json.loads(Path(path).read_text())
        unknown = set(custom) - set(cfg)
        if unknown:
            raise ValueError(f'Unknown style settings: {sorted(unknown)}')
        for key in ('role_colors', 'heights_mm'):
            if key in custom:
                custom[key] = {**cfg[key], **custom[key]}
        cfg.update(custom)
    plt.rcParams.update({
        'font.family': cfg['font_family'], 'font.size': cfg['font_pt'],
        'axes.labelsize': cfg['font_pt'], 'axes.titlesize': cfg['title_pt'],
        'xtick.labelsize': cfg['font_pt'], 'ytick.labelsize': cfg['font_pt'],
        'legend.fontsize': cfg['font_pt'], 'axes.linewidth': cfg['line_width'],
        'text.color': '#000000', 'axes.labelcolor': '#000000',
        'axes.titlecolor': '#000000', 'xtick.color': '#000000',
        'ytick.color': '#000000', 'pdf.fonttype': 42, 'svg.fonttype': 'none',
        'axes.grid': False, 'figure.facecolor': 'white', 'savefig.facecolor': 'white',
    })
    return cfg


def read_table(source, name):
    with (Path(source) / name).open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def grouped(rows, key):
    result = defaultdict(list)
    for row in rows:
        result[row[key]].append(row)
    return result


def size_mm(fig, spec):
    box = spec.get_position(fig)
    return box.width * fig.get_figwidth() * 25.4, box.height * fig.get_figheight() * 25.4


def panel_frame(fig, spec, letter, title, cfg, summary=None):
    width, height = size_mm(fig, spec)
    header = 4
    grid = spec.subgridspec(2, 1, height_ratios=[header, height-header], hspace=0)
    ax = fig.add_subplot(grid[0])
    ax.set_axis_off()
    ax.text(0, .48, letter, va='center', fontsize=cfg['letter_pt'], fontweight='bold')
    ax.text(5/width, .48, title, va='center', fontsize=cfg['title_pt'])
    if summary:
        ax.text(1, .48, summary, ha='right', va='center', fontsize=cfg['font_pt'])
    return grid[1]


def hidden_axis(fig, spec):
    ax = fig.add_subplot(spec)
    ax.set_axis_off()
    return ax


def repeat_cmap():
    return LinearSegmentedColormap.from_list('repeatability', ['#F4F6F8', '#BBCBD4', '#6D92A6', '#2E566F'])


def clean_axis(ax, cfg):
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['left', 'bottom']].set_color(cfg['rule'])
    ax.tick_params(length=2, width=cfg['line_width'], pad=1.5)


def row_grid(spec, heights, gap_mm=1.2):
    return spec.subgridspec(len(heights), 1, height_ratios=heights,
                           hspace=gap_mm/(sum(heights)/len(heights)))


def two_columns(fig, spec, cfg):
    width, _ = size_mm(fig, spec)
    gap = cfg['column_gap_mm']
    return spec.subgridspec(1, 2, wspace=gap/((width-gap)/2))


def scalar_key(ax, cfg):
    ax.set_axis_off()
    cmap = repeat_cmap()
    for i in range(80):
        ax.add_patch(Rectangle((.1+i*.8/80, .6), .8/80+.001, .2,
                               transform=ax.transAxes, facecolor=cmap(i/79), edgecolor='none'))
    for x, label in [(.1, '0'), (.5, '0.5'), (.9, '1')]:
        ax.text(x, .28, label, transform=ax.transAxes, ha='center', va='center')


def negative_note(fig, spec, cfg):
    grid = spec.subgridspec(1, 2, width_ratios=[.78, .22], wspace=.01)
    ax = hidden_axis(fig, grid[0])
    ax.text(0, .55, 'Negative repeat minima (spectra / usage)\n'
            'TAM GEP16 −0.231 / −0.208 · T GEP8 −0.022 / −0.136',
            va='center', linespacing=1.12)
    scalar_key(hidden_axis(fig, grid[1]), cfg)


def cli():
    p = argparse.ArgumentParser()
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--style', type=Path)
    p.add_argument('--overwrite', action='store_true')
    return p


def export(fig, out, stem, cfg, overwrite=False):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = [out/f'{stem}.{ext}' for ext in ('pdf', 'svg', 'png')]
    if not overwrite and any(path.exists() for path in paths):
        raise FileExistsError(f'Choose new output paths or use --overwrite: {stem}')
    for path in paths:
        fig.savefig(path, dpi=cfg['dpi'])


def standalone(draw, name, height_key):
    args = cli().parse_args()
    cfg = settings(args.style)
    width = cfg['width_mm']
    height = cfg['heights_mm'][height_key] + 2*cfg['margin_mm']
    fig = plt.figure(figsize=(width/25.4, height/25.4))
    margin = cfg['margin_mm']
    grid = fig.add_gridspec(1, 1, left=margin/width, right=1-margin/width,
                           bottom=margin/height, top=1-margin/height)
    draw(fig, grid[0], args.source, cfg)
    export(fig, args.out, name, cfg, args.overwrite)
    plt.close(fig)
