"""Figures built only from data actually measured in this container:
experimental reference coordinates, computed masses, and token counts.
No sampled BioEmu2 data exist yet, so no results panels are drawn."""
from __future__ import annotations
import csv, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from twinkle_analysis import style as S

from twinkle_analysis.paths import OUTPUTS, EXTRA, ROOT
ORDER = ['WT', 'DeltaCTT', 'DeltaTail', 'DeltaCap', 'PPGG', 'DeltaPP', 'DeltaZBD',
         'DeltaPrimase', 'K623A', 'L626A', 'F628A', 'Double', 'Triple']


def read(p):
    with Path(p).open() as fh:
        return list(csv.DictReader(fh))


def f(v):
    try:
        x = float(v)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


# ---------------------------------------------------------------- Figure R1
def fig_reference_benchmark():
    rows = read(OUTPUTS / 'reference_observables.csv')
    refs = ['8E2L', '7T8B', '7T8C']
    obs = [('F621_F628_centroid_dist', 'F621–F628 centroid (Å)'),
           ('F621_F628_plane_angle', 'F621–F628 plane angle (°)'),
           ('P631_min_dist_618', 'P631–618 min dist (Å)'),
           ('K623_NZ_to_D611_trans', 'K623 NZ–D611 trans (Å)'),
           ('K421_NZ_to_phosphate', 'K421 NZ–phosphate (Å)'),
           ('R609_CZ_trans_to_phosphate', 'R609 trans–phosphate (Å)')]
    S.use()
    fig, axes = plt.subplots(2, 3, figsize=(7.15, 4.2))
    panel = []
    for ax, (key, label) in zip(axes.ravel(), obs):
        by_ref = {ref: [f(r[key]) for r in rows if r['reference'] == ref] for ref in refs}
        finite = np.array([v for vs in by_ref.values() for v in vs if np.isfinite(v)])
        if finite.size:
            lo, hi = float(finite.min()), float(finite.max())
            span = max(hi - lo, 1e-6)
            na_y = lo - 0.30 * span          # reserved band, visually outside the data
            ax.set_ylim(lo - 0.46 * span, hi + 0.12 * span)
        else:
            na_y = 0.0
        for xi, ref in enumerate(refs):
            vals = by_ref[ref]
            col = S.PALETTE[ref]
            n_ok = S.replicate_scatter(ax, xi, vals, col, seed=hash(key) % 1000)
            if n_ok == 0:
                ax.scatter([xi], [na_y], **S.NA_MARKER)
                ax.annotate('NA', (xi, na_y), textcoords='offset points', xytext=(0, -8),
                            ha='center', fontsize=6.0, color='#8A8A8A')
            for ci, v in enumerate(vals):
                panel.append(dict(figure='R1', observable=key, reference=ref,
                                  chain_index=ci, value='NA' if np.isnan(v) else round(v, 3)))
        if finite.size:
            ax.axhline(na_y + 0.15 * (float(finite.max()) - float(finite.min()) or 1e-6),
                       color='#D5D5D5', lw=0.5, zorder=0)
        ax.set_xticks(range(len(refs)))
        ax.set_xticklabels(refs)
        ax.set_ylabel(label)
        ax.set_xlim(-0.5, len(refs) - 0.5)
    for ax in axes.ravel():
        S.no_grid(ax)
    fig.suptitle('Experimental reference geometry, per subunit (grey × = not resolved)',
                 fontsize=8, y=1.00)
    fig.tight_layout()
    p = S.export(fig, 'R1_reference_observables', panel)
    plt.close(fig)
    return p


# ---------------------------------------------------------------- Figure R2
def fig_mass_ladder():
    rows = read(EXTRA / 'mass_ladder.csv')
    S.use()
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.15, 3.0),
                                  gridspec_kw=dict(width_ratios=[1.45, 1]))
    panel = []
    for nm in ORDER:
        sub = sorted([r for r in rows if r['construct'] == nm], key=lambda r: int(r['n_chains']))
        x = [int(r['n_chains']) for r in sub]
        y = [f(r['protein_kDa']) for r in sub]
        col = S.PALETTE[nm]
        ax.plot(x, y, '-', color=col, lw=1.0, zorder=2)
        ax.scatter(x, y, s=9, color=col, edgecolors='none', zorder=3)
        for xi, yi in zip(x, y):
            panel.append(dict(figure='R2', construct=nm, n_chains=xi, protein_kDa=yi))
    ax.set_xlabel('protein chains in the complex')
    ax.set_ylabel('calculated mass (kDa)')
    ax.set_xticks(range(1, 9))
    ax.set_title('Mass ladder for mass-photometry comparison', fontsize=8)
    for nm, dy in (('WT', 0), ('DeltaZBD', 0), ('DeltaPrimase', 0)):
        yv = [f(r['protein_kDa']) for r in rows
              if r['construct'] == nm and int(r['n_chains']) == 8][0]
        ax.annotate(S.NAMES.get(nm, nm), (8, yv), textcoords='offset points',
                    xytext=(4, dy), fontsize=6.6, color=S.PALETTE[nm], va='center')
    ax.set_xlim(0.6, 9.9)

    # monomer masses, highlighting the DeltaPrimase discrepancy
    mono = [(nm, f([r for r in rows if r['construct'] == nm
                    and int(r['n_chains']) == 1][0]['protein_kDa'])) for nm in ORDER]
    ax2.barh(range(len(mono)), [m for _, m in mono],
             color=[S.PALETTE[n] for n, _ in mono], height=0.68)
    ax2.set_yticks(range(len(mono)))
    ax2.set_yticklabels([S.NAMES.get(n, n) for n, _ in mono], fontsize=6.6)
    ax2.invert_yaxis()
    ax2.set_xlabel('monomer mass (kDa)')
    ax2.set_title('Monomer masses', fontsize=8)
    i = ORDER.index('DeltaPrimase')
    ax2.set_xlim(0, max(m for _, m in mono) * 1.34)
    ax2.axvline(31.6, color='black', lw=0.8, ls='--', zorder=5)
    ax2.annotate('draft 31.6 kDa', (31.6, -0.72), fontsize=6.4, color='black',
                 ha='center', va='bottom', annotation_clip=False)
    ax2.annotate('35.9 calculated', (mono[i][1], i), textcoords='offset points',
                 xytext=(4, 0), fontsize=6.4, color=S.PALETTE['DeltaPrimase'], va='center')
    for ax_ in (ax, ax2):
        S.no_grid(ax_)
    fig.tight_layout()
    p = S.export(fig, 'R2_mass_ladder', panel)
    plt.close(fig)
    return p


# ---------------------------------------------------------------- Figure R3
def fig_compute_projection():
    rows = read(ROOT / 'token_counts.csv')
    S.use()
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.15, 2.9))
    panel, cost = [], []
    for nm in ORDER:
        sub = [r for r in rows if r['construct'] == nm]
        toks = [int(r['tokens']) for r in sub]
        col = S.PALETTE[nm]
        S.replicate_scatter(ax, ORDER.index(nm), toks, col, jitter=0.16, seed=7)
        for r in sub:
            panel.append(dict(figure='R3', construct=nm, ccd=r['ccd'], dna=r['dna'],
                              tokens=int(r['tokens']), chains=int(r['chains'])))
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([S.NAMES.get(n, n) for n in ORDER], rotation=90, fontsize=6.4)
    ax.set_ylabel('tokens per system')
    ax.set_title('System size across the 234-condition matrix', fontsize=8)
    ax.axhline(10000, color='black', lw=0.8, ls='--')
    ax.annotate('10k-token physicality caution (model card)', (0, 10000),
                textcoords='offset points', xytext=(2, 4), fontsize=6.2)
    ax.set_ylim(0, 11200)

    # projected GPU-hours, published B200 throughput band
    draws = np.array([20, 50, 100, 200])
    per_sample = np.array([5.0, 20.0])       # s/sample at ~4k tokens, read from docs plots
    for i, sec in enumerate(per_sample):
        gh = 234 * draws * sec / 3600.0 + 234 * 60 / 3600.0
        ax2.plot(draws, gh, '-o', ms=3.4, color=S.shade(S.PALETTE['WT'], i, 2, 0.0, 0.45),
                 label=f'{sec:.0f} s per sample')
        for d, g in zip(draws, gh):
            cost.append(dict(figure='R3b', draws_per_condition=int(d),
                             seconds_per_sample=sec, gpu_hours_b200=round(g, 1)))
    ax2.set_xlabel('draws per condition (234 conditions)')
    ax2.set_ylabel('projected GPU-hours (B200)')
    ax2.set_xticks(draws)
    ax2.set_title('Projected cost, unvalidated', fontsize=8)
    ax2.legend(fontsize=6.4, loc='upper left')
    for ax_ in (ax, ax2):
        S.no_grid(ax_)
    fig.tight_layout()
    p = S.export(fig, 'R3_system_size_and_compute', panel)
    import csv as _csv
    cp = S.OUT / 'R3_compute_projection_panel.csv'
    with cp.open('w', newline='') as fh:
        w = _csv.DictWriter(fh, fieldnames=list(cost[0]), lineterminator='\n')
        w.writeheader(); w.writerows(cost)
    plt.close(fig)
    return p + [cp]


if __name__ == '__main__':
    made = []
    for fn in (fig_reference_benchmark, fig_mass_ladder, fig_compute_projection):
        made += fn()
    print(f'{len(made)} files written')
    for p in made:
        print('  ', p)
