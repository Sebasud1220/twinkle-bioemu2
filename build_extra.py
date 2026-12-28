"""Extra BioEmu2 input sets, built on the package's own validated constructs.

Does not touch twinkle_bioemu2/generated. Writes to generated_extra/.
  1. Mass ladder (monomer..octamer) per construct, for mass-photometry comparison.
  2. Oligomer-state systems, k = 1..8 protein chains, apo and k NTP + k Mg.
  3. Five- versus six- NTP/Mg WT systems (base matrix already has six).
"""
import sys, os, csv, json, itertools, argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent

PKG = Path(os.environ.get('TWINKLE_PKG') or (HERE / 'twinkle_bioemu2' if (HERE / 'twinkle_bioemu2/build.py').is_file() else '/home/user/twinkle_upload/twinkle_bioemu2'))
sys.path.insert(0, str(PKG))
import build as B  # validated generator from the supplied package

OUT = HERE / 'generated_extra'
ASYM = [chr(c) for c in range(ord('A'), ord('Z') + 1)] + [f'c{i}' for i in range(40)]

# Average (not monoisotopic) residue masses, Da — mass photometry reports average mass.
AA = dict(G=57.0519, A=71.0788, S=87.0782, P=97.1167, V=99.1326, T=101.1051,
          C=103.1388, L=113.1594, I=113.1594, N=114.1038, D=115.0886, Q=128.1307,
          K=128.1741, E=129.1155, M=131.1926, H=137.1411, F=147.1766, R=156.1875,
          Y=163.1760, W=186.2132)
WATER = 18.01528
# Average formula masses of the free acids / ion, Da.
LIG = dict(ATP=507.18, GTP=523.18, UTP=484.14, CTP=483.16,
           DTP=491.18, DGT=507.18, TTP=482.17, DCP=467.16, MG=24.305)

def mass(seq):
    return sum(AA[a] for a in seq) + WATER

def entities(seq, nt, dna, top, bottom, nchain, nlig):
    prot = ASYM[:nchain]
    ents = [dict(entity_type='protein', sequence=seq, asym_ids=prot)]
    used = len(prot)
    if dna == 'fork':
        ents += [dict(entity_type='dna', sequence=s, asym_ids=[ASYM[used + i]])
                 for i, s in enumerate([top, bottom])]
        used += 2
    if nt != 'none' and nlig > 0:
        for code in (B.CODES[nt], 'MG'):
            ents.append(dict(entity_type='ligand', ccd_code=code,
                             asym_ids=ASYM[used:used + nlig]))
            used += nlig
    return ents

def write_system(folder, name, seq, nt, dna, top, bottom, nchain, nlig):
    body = json.dumps({'entities': entities(seq, nt, dna, top, bottom, nchain, nlig)}, indent=2) + '\n'
    (folder / 'systems' / f'{name}.yaml').write_text(body)
    return B.digest(body)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--max-oligomer', type=int, default=8)
    ap.add_argument('--parse', action='store_true')
    a = ap.parse_args()
    _, _, top, bottom = B.inputs()
    (OUT / 'systems').mkdir(parents=True, exist_ok=True)
    names = B.CORE + B.EXT
    ladder, plan = [], []

    for nm in names:
        seq, ids, desc = B.construct(nm)
        m1 = mass(seq)
        for k in range(1, a.max_oligomer + 1):
            ladder.append(dict(construct=nm, panel='experimental' if nm in B.CORE else 'model_only',
                               edit=desc, length=len(seq), n_chains=k,
                               protein_kDa=round(m1 * k / 1000, 2),
                               plus_ATP_Mg_kDa=round((m1 * k + k * (LIG['ATP'] + LIG['MG'])) / 1000, 2)))
    # Monomers, dimers and trimers get every nucleotide state: the NTP site is formed at a
    # subunit interface (cis Walker A/B + trans arginine finger), so a monomer cannot hold a
    # complete site, a dimer is the minimum, and a trimer is the smallest unit with a fully
    # flanked central subunit. k >= 4 keeps the apo/ATP ladder only, for the MP match.
    jobs = {}
    for nm in names:
        for k in range(1, a.max_oligomer + 1):
            # k <= 3 carries the full nucleotide ladder and both DNA states: these are the
            # sizes that fit a 16 GB GPU. A closed ring cannot form below six chains, so
            # fork systems here are a surface-binding control, not pore engagement.
            states = list(B.CODES) if k <= 3 else ['none', 'ATP']
            dnas = ('noDNA', 'fork') if k <= 3 else ('noDNA',)
            for nt in states:
                for dna in dnas:
                    jobs[(nm, nt, dna, k)] = 'small_oligomer_ntp' if k <= 3 else 'oligomer_ladder'
    for (nm, nt, dna, k), label in sorted(jobs.items()):
        seq, _, _ = B.construct(nm)
        group = 'experimental' if nm in B.CORE else 'model_only'
        nlig = 0 if nt == 'none' else k
        name = f'{nm}__{nt}__{dna}__n{k}'
        h = write_system(OUT, name, seq, nt, dna, top, bottom, k, nlig)
        plan.append(dict(system=name, set=label, panel=group, construct=nm,
                         nt=nt, dna=dna, n_chains=k, n_nt=nlig, n_mg=nlig,
                         path=f'systems/{name}.yaml', sha256=h))
    # Five versus six NTP/Mg, WT hexamer, every nucleotide and both DNA states.
    seq, _, _ = B.construct('WT')
    # Mg-only control: distinguishes nucleotide-associated from Mg-associated effects.
    # entities() couples Mg to the nucleotide, so these are written directly.
    for nm in names:
        seq, _, _ = B.construct(nm)
        for k in (1, 2):
            ents = [dict(entity_type='protein', sequence=seq, asym_ids=ASYM[:k]),
                    dict(entity_type='ligand', ccd_code='MG', asym_ids=ASYM[k:k + k])]
            name = f'{nm}__Mg_only__noDNA__n{k}'
            body = json.dumps({'entities': ents}, indent=2) + '\n'
            (OUT / 'systems' / f'{name}.yaml').write_text(body)
            plan.append(dict(system=name, set='mg_only',
                             panel='experimental' if nm in B.CORE else 'model_only',
                             construct=nm, nt='Mg_only', dna='noDNA', n_chains=k,
                             n_nt=0, n_mg=k, path=f'systems/{name}.yaml',
                             sha256=B.digest(body)))

    for nt, dna, nlig in itertools.product([c for c in B.CODES if c != 'none'], ('noDNA', 'fork'), (5,)):
        name = f'WT__{nt}__{dna}__nt{nlig}mg{nlig}'
        h = write_system(OUT, name, seq, nt, dna, top, bottom, 6, nlig)
        plan.append(dict(system=name, set='ligand_stoichiometry', panel='experimental', construct='WT',
                         nt=nt, dna=dna, n_chains=6, n_nt=nlig, n_mg=nlig,
                         path=f'systems/{name}.yaml', sha256=h))

    for rows, fn in ((ladder, 'mass_ladder.csv'), (plan, 'extra_conditions.csv')):
        with (OUT / fn).open('w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator='\n')
            w.writeheader(); w.writerows(rows)

    if a.parse:
        from bioemu2 import System
        for r in plan:
            s = System.from_yaml(OUT / r['path'])
            # count NTP and Mg separately: the Mg-only control has Mg without a nucleotide
            want = r['n_chains'] + 2 * (r['dna'] == 'fork') + r['n_nt'] + r['n_mg']
            B.check(len(s.chain_ids) == len(set(s.chain_ids)) == want,
                    f"{r['system']}: {len(s.chain_ids)} chains, expected {want}")
    print(f"OK | {len(plan)} extra systems | {len(ladder)} mass-ladder rows | parsed={a.parse}")

if __name__ == '__main__':
    main()
