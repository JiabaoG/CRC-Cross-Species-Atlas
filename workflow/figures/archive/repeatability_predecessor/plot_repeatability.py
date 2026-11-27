"""Complete archived heatmap and a point-based overview without new aggregation."""
import numpy as np
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle
from figure3_style import (LINEAGES, ROLE_CODES, ROLE_MARKERS, clean_axis, grouped, hidden_axis, scalar_key,
                           panel_frame, read_table, repeat_cmap, size_mm, standalone)

METRICS = [('spectra_rho', 'Spectra'), ('usage_rho', 'Usage'), ('top50_jaccard', 'Jaccard')]


def plot_repeatability(fig, spec, source, cfg, letter='b'):
    body = panel_frame(fig, spec, letter, 'Within-discovery repeatability', cfg)
    # Physical dimensions in mm, shared by all six matrices; no filler cells.
    cell_w, cell_h = 11.5, 2.75
    grid = body.subgridspec(4, 3, height_ratios=[50, 5, 41.75, 10],
                           hspace=0, wspace=3/57)
    rows = read_table(source, 'PanelB_repeatability.tsv')
    by_lineage = grouped(rows, 'lineage')
    geometry, plotted_cells = [], []
    for index, lineage in enumerate(LINEAGES):
        cell = grid[0 if index < 3 else 2, index%3]
        width, height = size_mm(fig, cell)
        values = by_lineage[lineage]
        n = len(values)
        sub = cell.subgridspec(3, 5,
                              height_ratios=[6, n*cell_h, height-6-n*cell_h],
                              width_ratios=[10.8, 3, 1, 3*cell_w, width-14.8-3*cell_w],
                              hspace=0, wspace=0)
        title = hidden_axis(fig, sub[0, :])
        method = values[0]['summary_across_repeats'].lower()
        title.text(0, .76, f'{lineage} · K{n} · {method}', va='center')
        label_ax = hidden_axis(fig, sub[1, 0])
        role_ax = hidden_axis(fig, sub[1, 1])
        ax = fig.add_subplot(sub[1, 3])
        for axis in (label_ax, role_ax):
            axis.set_ylim(n-.5, -.5)
        for i, row in enumerate(values):
            starred = (lineage, row['program_id']) in {('TAM','GEP16'), ('T cell','GEP8')}
            label_ax.text(0, i, row['program_id']+('*' if starred else ''), va='center')
            role = row['priority_tier']
            role_ax.add_patch(Rectangle((.05, i-.36), .90, .72,
                              facecolor=cfg['role_colors'][role], edgecolor='#70777C', linewidth=.25))
            role_ax.text(.50, i, ROLE_CODES[role], va='center', ha='center')
            for key, _ in METRICS:
                plotted_cells.append(dict(lineage=lineage, program_id=row['program_id'],
                    role=role, metric=key, plotted_value=float(row[key]), source_value=row[key]))
        matrix = np.array([[float(row[key]) for key, _ in METRICS] for row in values])
        ax.pcolormesh(np.arange(4)-.5, np.arange(n+1)-.5, matrix,
                      cmap=repeat_cmap(), vmin=0, vmax=1,
                      edgecolors='white', linewidth=.25, antialiased=False)
        ax.set_ylim(n-.5, -.5)
        ax.set_yticks([])
        ax.set_xticks(range(3), [title for _, title in METRICS])
        ax.tick_params(axis='x', top=True, labeltop=True, bottom=False, labelbottom=False, length=0, pad=1.1)
        ax.spines[:].set_visible(False)
        w_mm, h_mm = size_mm(fig, sub[1, 3])
        geometry.append(dict(lineage=lineage, K=n, matrix_width_mm=w_mm, matrix_height_mm=h_mm,
                             cell_width_mm=w_mm/3, cell_height_mm=h_mm/n))
    foot = grid[3, :].subgridspec(1, 2, width_ratios=[.78, .22], wspace=.01)
    note = hidden_axis(fig, foot[0])
    note.text(0, .85, 'Role: P Primary · S Secondary · C Contextual · X Excluded', va='center')
    note.text(0, .53, '* Negative single-repeat minima (spectra / usage):', va='center')
    note.text(0, .21, 'TAM GEP16 -0.231 / -0.208; T GEP8 -0.022 / -0.136', va='center')
    scalar_key(hidden_axis(fig, foot[1]), cfg)
    return {'programmes':65, 'summary_values':195, 'negative_minima_reported':4,
            'shared_color_limits':[0,1], 'matrix_geometry':geometry, 'heatmap_values':plotted_cells}


def plot_repeatability_overview(fig, spec, source, cfg, letter='b'):
    body = panel_frame(fig, spec, letter, 'Within-discovery repeatability · overview', cfg)
    grid = body.subgridspec(4, 4, height_ratios=[3.5, 27, 3, 7.5], width_ratios=[23, 49, 49, 49],
                            hspace=.03, wspace=.12)
    label_ax = hidden_axis(fig, grid[1, 0])
    label_ax.set_ylim(5.55, -.55)
    for y, name in enumerate(LINEAGES):
        label_ax.text(1, y, name, ha='right', va='center')
    by_lineage = grouped(read_table(source, 'PanelB_repeatability.tsv'), 'lineage')
    rng = np.random.default_rng(cfg['repeatability_jitter_seed'])
    offsets = {}
    for lineage in LINEAGES:
        rows = by_lineage[lineage]
        halfwidth = cfg['repeatability_jitter_halfwidth']
        jitter = rng.permutation(np.linspace(-halfwidth, halfwidth, len(rows)))
        for row, dy in zip(rows, jitter):
            offsets[(lineage, row['program_id'])] = float(dy)
    point_positions = []
    for j, (key, title) in enumerate(METRICS):
        heading = hidden_axis(fig, grid[0, j+1])
        heading.text(.5, .45, title, ha='center', va='center')
        ax = fig.add_subplot(grid[1, j+1])
        for y, lineage in enumerate(LINEAGES):
            rows = by_lineage[lineage]
            for row in rows:
                dy = offsets[(lineage, row['program_id'])]
                artist = ax.scatter(float(row[key]), y+dy, s=cfg['repeatability_point_size'],
                           marker=ROLE_MARKERS[row['priority_tier']],
                           facecolors=[to_rgba(cfg['role_colors'][row['priority_tier']], cfg['repeatability_alpha'])],
                           edgecolors=[to_rgba('#465256', cfg['repeatability_edge_alpha'])],
                           linewidths=cfg['repeatability_edge_width'], zorder=3)
                plotted_x, plotted_y = artist.get_offsets()[0]
                point_positions.append(dict(lineage=lineage, program_id=row['program_id'],
                    metric=key, source_value=row[key], plotted_x=float(plotted_x),
                    plotted_y=float(plotted_y), display_jitter_y=dy,
                    role=row['priority_tier'], marker=ROLE_MARKERS[row['priority_tier']]))
        ax.set_ylim(5.55, -.55)
        ax.set_xlim(-.025, 1.025)
        ax.set_xticks([0, .5, 1], ['0', '0.5', '1'])
        ax.set_yticks([])
        ax.axvline(0, color='#d2d6d8', lw=.45, zorder=0)
        clean_axis(ax, cfg)
        ax.spines['left'].set_visible(False)
    footer = hidden_axis(fig, grid[3, :])
    footer.text(0, .80, 'Frozen mean/median summaries. Role colours and shapes follow a.', va='center')
    footer.text(0, .24, 'Lineage-specific designs. Full GEP-labelled heatmaps in Supplementary.', va='center')
    return {'programmes':65, 'summary_values':195, 'negative_minima_plotted':0,
            'jitter_seed':cfg['repeatability_jitter_seed'],
            'jitter_axis':'vertical only, shared across metrics for each GEP',
            'aggregation':'none; every point is an existing saved summary',
            'point_positions':point_positions}


if __name__ == '__main__':
    standalone(plot_repeatability, 'Figure3_panel_b_repeatability', 'repeatability')
