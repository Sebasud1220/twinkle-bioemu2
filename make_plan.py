"""Emit run_plan.csv: the ordered list of systems to sample, cheapest and most
informative first. Every row names a system that exists in one of the two manifests,
so a runner can be driven straight from this file.

The reduction: wild type carries the full nucleotide ladder, variants carry apo plus two
nucleotides. ATP and UTP are the default two because the hydrolysis and unwinding assays
use those; change VARIANT_NTS to pick others.
"""
import os, sys, csv, argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = Path(os.environ.get('TWINKLE_PKG') or (HERE / 'twinkle_bioemu2'
      if (HERE / 'twinkle_bioemu2/build.py').is_file()
      else '/home/user/twinkle_upload/twinkle_bioemu2'))
sys.path.insert(0, str(PKG))
import build as B  # noqa: E402

NINE = ['none', 'ATP', 'GTP', 'CTP', 'UTP', 'dATP', 'dGTP', 'dCTP', 'dTTP']
DNA_NTS = ['none', 'ATP', 'UTP', 'CTP', 'dGTP']       # matched conditions for the DNA stage
DNA_CONSTRUCTS = ['WT', 'DeltaCap', 'DeltaCTT', 'DeltaTail', 'DeltaPrimase']
EXPERIMENTAL = ['DeltaTail', 'DeltaCap', 'DeltaCTT', 'DeltaPP', 'PPGG', 'DeltaZBD',
                'DeltaPrimase', 'K623A']                # the panel minus WT
COMPUTATIONAL = ['L626A', 'F628A', 'Double', 'Triple']

# Monomers and dimers only; rings are deferred until the GPU budget justifies them.
# Draws escalate pilot -> screening -> intermediate -> production, each stage a fresh seed block.
STAGES = dict(pilot=5, screening=20, intermediate=50, production=200)

TIERS = [
    dict(tier='1_wt_core', constructs=['WT'], nts=NINE, sizes=[1, 2], dnas=['noDNA'],
         why='The primary wild-type matrix: 9 nucleotide conditions x monomer and dimer. '
             'A monomer is the control for intrinsic variability; a dimer carries the '
             'intersubunit pocket. Interpret this before expanding.'),
    dict(tier='2_mg_control', constructs=['WT'], nts=['Mg_only'], sizes=[1, 2], dnas=['noDNA'],
         why='Mg without nucleotide, to separate Mg-associated from nucleotide-associated '
             'effects. Apo is defined as neither nucleotide nor Mg.'),
    dict(tier='3_experimental', constructs=EXPERIMENTAL, nts=NINE, sizes=[1, 2], dnas=['noDNA'],
         why='The eight remaining experimentally characterized constructs.'),
    dict(tier='4_dna', constructs=DNA_CONSTRUCTS, nts=DNA_NTS, sizes=[1, 2], dnas=['fork'],
         why='Fork DNA on selected constructs under matched conditions. Below six chains a '
             'closed ring cannot form, so this reports surface engagement, not pore threading.'),
    dict(tier='5_computational', constructs=COMPUTATIONAL, nts=NINE, sizes=[1, 2], dnas=['noDNA'],
         why='Computational-only mutants, reported separately from the experimental panel. '
             'Lowest priority.'),
]

def load():
    rows = {}
    for src, origin in [(PKG / 'generated/conditions.csv', 'generated'),
                        (HERE / 'generated_extra/extra_conditions.csv', 'generated_extra')]:
        for r in csv.DictReader(src.open()):
            n = int(r.get('n_chains') or 6)
            rows[(r['construct'], r['nt'], r['dna'], n)] = (r, origin)
    return rows


def build_plan(stage='pilot'):
    rows = load()
    plan, seed = [], 1_000_000
    for t in TIERS:
        for size in t['sizes']:
            for dna in t['dnas']:
                for nm in t['constructs']:
                    for nt in t['nts']:
                        key = (nm, nt, dna, size)
                        if key not in rows:
                            raise KeyError(f'no system for {key}')
                        r, origin = rows[key]
                        plan.append(dict(
                            order=len(plan) + 1, tier=t['tier'], system=r['system'],
                            construct=nm,
                            panel='model_only' if nm in COMPUTATIONAL else 'experimental',
                            nt=nt, dna=dna, n_chains=size,
                            n_nt=r.get('n_nt') or r.get('nt_count') or 0,
                            n_mg=r.get('n_mg') or r.get('mg_count') or 0,
                            manifest=origin, path=r['path'], sha256=r['sha256'],
                            seed_base=seed, stage=stage, draws=STAGES[stage],
                            pilot=STAGES['pilot'], screening=STAGES['screening'],
                            intermediate=STAGES['intermediate'], production=STAGES['production'],
                            status='pending', rationale=t['why']))
                        seed += 10_000
    return plan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(HERE / 'run_plan.csv'))
    ap.add_argument('--stage', default='pilot', choices=list(STAGES))
    a = ap.parse_args()
    plan = build_plan(a.stage)
    out = Path(a.out)
    with out.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(plan[0]), lineterminator='\n')
        w.writeheader(); w.writerows(plan)
    assert len({r['system'] for r in plan}) == len(plan), 'duplicate system in plan'
    assert len({r['seed_base'] for r in plan}) == len(plan), 'duplicate seed'
    from collections import Counter
    c = Counter(r['tier'] for r in plan)
    for t in TIERS:
        print(f"  {t['tier']:17s} {c[t['tier']]:4d} conditions")
    tot = len(plan) * STAGES[a.stage]
    print(f'OK | {len(plan)} conditions | stage {a.stage} = {STAGES[a.stage]} draws '
          f'= {tot} structures | {out}')


if __name__ == '__main__':
    main()
