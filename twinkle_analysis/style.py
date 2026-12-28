"""Shared figure style for the Twinkle BioEmu2 report.

Project conventions (plot_design.py) plus Sebastian's two standing rules:
  * no grid lines on any panel, ever;
  * replicate points carry the series colour in a lighter/darker shade, never
    black or grey. The mean symbol is the full colour.
A reference line (zero, a wild-type value) is drawn deliberately as one line,
never by restoring a grid.

Colours come from the manuscript repository's own paper/scripts/style.py, so every
figure here matches the paper. config/project.py agrees on all four nucleotide hues.
"""
from __future__ import annotations
from pathlib import Path
import csv
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from twinkle_analysis.paths import PKG, FIGURES as OUT

# Hues from the manuscript's own paper/scripts/style.py. Nucleotides carry hue; a
# deoxy nucleotide is its ribo partner tinted 45% toward white; constructs carry the
# colour of the domain they change. config/project.py agrees on all four base hues.
_BASE = {'ATP': '#1266AF', 'GTP': '#008569', 'UTP': '#BC4507', 'CTP': '#855597'}


def _tint(c, t):
    import matplotlib as mpl, numpy as np
    return mpl.colors.to_hex(np.array(mpl.colors.to_rgb(c)) * (1 - t) + t)


PALETTE = {
    # nucleotides
    'ATP': _BASE['ATP'], 'GTP': _BASE['GTP'], 'UTP': _BASE['UTP'], 'CTP': _BASE['CTP'],
    'dATP': _tint(_BASE['ATP'], .45), 'dGTP': _tint(_BASE['GTP'], .45),
    'dTTP': _tint(_BASE['UTP'], .45), 'dCTP': _tint(_BASE['CTP'], .45),
    'none': '#8C8C8C', 'Apo': '#8C8C8C', 'Mg_only': '#B9C0C6',
    # constructs, paper spelling
    'WT': '#25394B', 'Dtail': '#D9705B', 'PPGG': '#A9BF3F', 'DPP': '#C9B037',
    'Dcap': '#6E8710', 'DCTT': '#A3304F', 'DZBD': '#5AA9D6', 'DPrimase': '#0F6F9A',
    'K623A': '#7A7A7A',
    # references
    '8E2L': '#A3304F', '7T8B': '#5AA9D6', '7T8C': '#0F6F9A',
}
# this package names constructs DeltaX; the paper names them ΔX. Map both onto one colour.
for _pkg, _paper in [('DeltaTail', 'Dtail'), ('DeltaPP', 'DPP'), ('DeltaCap', 'Dcap'),
                     ('DeltaCTT', 'DCTT'), ('DeltaZBD', 'DZBD'), ('DeltaPrimase', 'DPrimase')]:
    PALETTE[_pkg] = PALETTE[_paper]
    PALETTE['\u0394' + _paper[1:]] = PALETTE[_paper]
# computational-only mutants: not in the paper palette, so derive from the cap hue they probe
for _m, _t in [('L626A', .20), ('F628A', .38), ('Double', .55), ('Triple', .70)]:
    PALETTE[_m] = _tint(PALETTE['Dcap'], _t)

# Display names: the paper spells these with Delta, so figures and tables match it.
NAMES = {'WT': 'WT', 'DeltaTail': '\u0394tail', 'DeltaCap': '\u0394cap',
         'DeltaCTT': '\u0394CTT', 'DeltaPP': '\u0394PP', 'PPGG': 'PPGG',
         'DeltaZBD': '\u0394ZBD', 'DeltaPrimase': '\u0394Primase', 'K623A': 'K623A',
         'L626A': 'L626A', 'F628A': 'F628A', 'Double': 'F621A/F628A',
         'Triple': 'F617A/F621A/F628A',
         'none': 'Apo', 'Mg_only': 'Mg\u00b2\u207a only',
         'ATP': 'ATP', 'GTP': 'GTP', 'UTP': 'UTP', 'CTP': 'CTP',
         'dATP': 'dATP', 'dGTP': 'dGTP', 'dCTP': 'dCTP', 'dTTP': 'dTTP'}

MARKERS = {'WT': 'o', 'DeltaTail': 's', 'PPGG': '^', 'DeltaPP': '<', 'DeltaCap': 'v',
           'DeltaCTT': 'P', 'DeltaZBD': 'D', 'DeltaPrimase': 'h', 'K623A': 'X',
           'L626A': '*', 'F628A': 'p', 'Double': 'd', 'Triple': '8'}

# Domain boundaries and colours, config/project.py REGIONS / style.py DOM.
REGIONS = {'ZBD': (32, 170), 'RPD': (171, 360), 'linker': (361, 384),
           'helicase': (385, 622), 'cap': (623, 632), 'tail': (633, 684)}
REGION_COLORS = {'ZBD': '#77B6C8', 'RPD': '#45778D', 'linker': '#CAD4E0',
                 'helicase': '#F5DF92', 'cap': '#96B218', 'tail': '#E48A7A'}
INK, SUB, RULE = '#192D3C', '#5C6B77', '#D7DEE3'

PALETTE_SOURCE = 'manuscript paper/scripts/style.py (Sebasud1220/twinkle-nucleotide-dependent-dynamics)'

NA_MARKER = dict(marker='x', s=16, linewidths=0.9, color='#B0B0B0', zorder=3)


def use():
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
        'font.size': 7.4, 'figure.facecolor': 'white', 'axes.facecolor': 'white',
        'text.color': 'black', 'axes.labelcolor': 'black', 'axes.edgecolor': 'black',
        'xtick.color': 'black', 'ytick.color': 'black', 'axes.linewidth': 0.65,
        'axes.spines.top': False, 'axes.spines.right': False,
        'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42,
        'svg.hashsalt': 'twinkle-bioemu2', 'lines.linewidth': 1.05,
        # standing rule: never any grid
        'axes.grid': False, 'font.size': 7, 'axes.labelsize': 7,
        'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'axes.linewidth': 0.6,
        'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK,
        'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False,
        'axes.spines.right': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42,
        'font.sans-serif': ['Arial', 'Liberation Sans'], 'axes.grid.which': 'major',
        'xtick.direction': 'out', 'ytick.direction': 'out',
        'legend.frameon': False, 'figure.dpi': 150,
    })


def no_grid(ax):
    """Belt and braces: strip any grid a helper may have switched on."""
    ax.grid(False)
    ax.xaxis.grid(False)
    ax.yaxis.grid(False)
    return ax


def shade(color, i, n, lo=0.30, hi=0.78):
    """Shade i of n of `color`, for replicate points. Same hue, never black/grey."""
    rgb = np.array(mpl.colors.to_rgb(color))
    if n <= 1:
        f = (lo + hi) / 2
    else:
        f = lo + (hi - lo) * i / (n - 1)
    # f toward white keeps the hue and only changes lightness
    return tuple(rgb + (1.0 - rgb) * f)


def replicate_scatter(ax, x, values, color, jitter=0.10, size=7, seed=0):
    """Plot individual replicates in shades of the series colour, mean in full colour."""
    vals = np.asarray(values, float)
    finite = np.isfinite(vals)
    rng = np.random.default_rng(seed)
    n = len(vals)
    for i, v in enumerate(vals):
        c = shade(color, i, n)
        xi = x + rng.uniform(-jitter, jitter)
        if np.isfinite(v):
            ax.scatter([xi], [v], s=size, color=c, edgecolors='none', zorder=2)
    if finite.any():
        ax.scatter([x], [np.nanmean(vals)], s=26, color=color, edgecolors='white',
                   linewidths=0.5, zorder=4)
    return finite.sum()


def export(fig, name, panel_rows=None, panel_fields=None):
    """Editable SVG + PDF, 600 dpi PNG, and the panel's source CSV."""
    OUT.mkdir(parents=True, exist_ok=True)
    for ax in fig.get_axes():
        no_grid(ax)
    paths = []
    for ext in ('svg', 'pdf'):
        p = OUT / f'{name}.{ext}'
        fig.savefig(p, facecolor='white', bbox_inches='tight')
        paths.append(p)
    p = OUT / f'{name}.png'
    fig.savefig(p, dpi=600, facecolor='white', bbox_inches='tight')
    paths.append(p)
    if panel_rows:
        c = OUT / f'{name}_panel.csv'
        with c.open('w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=panel_fields or list(panel_rows[0]),
                               lineterminator='\n')
            w.writeheader(); w.writerows(panel_rows)
        paths.append(c)
    return paths
