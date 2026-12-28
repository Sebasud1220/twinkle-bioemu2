"""Run the geometric observables on the experimental references (real coordinates).

This both produces the benchmark table and exercises the same code path that will
later read BioEmu2 samples, so the observables are tested on real structures.
"""
from __future__ import annotations
import csv, sys
from pathlib import Path
import numpy as np
import biotite.structure as struc

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from twinkle_analysis import refmap, geometry as G

from twinkle_analysis.paths import OUTPUTS as OUT


def index_from_reference(r: refmap.Reference) -> tuple[G.Index, np.ndarray]:
    a = r.array
    human = np.array([r.human_of.get((str(c), int(i)), -1)
                      for c, i in zip(a.chain_id, a.res_id)], dtype=int)
    elem = np.array([str(e) for e in a.element])
    ix = G.Index(chain=np.array([str(c) for c in a.chain_id]),
                 res_id=np.asarray(a.res_id, int),
                 res_name=np.array([str(n) for n in a.res_name]),
                 atom_name=np.array([str(n) for n in a.atom_name]),
                 human=human, element=elem,
                 protein_chains=[str(c) for c in r.protein_chains],
                 dna_chains=[str(c) for c in r.dna_chains],
                 ligand_chains={k: [str(c) for c in v] for k, v in r.ligands.items()})
    return ix, np.asarray(a.coord, float)


def ligand_chain_by_protein(ix: G.Index, xyz) -> dict[str, str]:
    """Assign each NTP to the protein chain it sits closest to (one-to-one, greedy)."""
    nt = [c for c in ix.ligand_chains.get('ATP', [])]
    if not nt:
        return {}
    pairs = []
    for lc in nt:
        li = ix.heavy(ix.sel(chain=lc, res_name='ATP'))
        for pc in ix.protein_chains:
            pi = ix.heavy(ix.sel(chain=pc))
            # ligands are often deposited on the same auth chain as their protein
            pi = pi[~np.isin(pi, li)]
            pairs.append((G._min_dist(xyz, li, pi), lc, pc))
    pairs.sort()
    used_l, used_p, out = set(), set(), {}
    for d, lc, pc in pairs:
        if lc in used_l or pc in used_p or not np.isfinite(d):
            continue
        out[pc] = lc
        used_l.add(lc); used_p.add(pc)
    return out


def run(pdb_id: str) -> list[dict]:
    r = refmap.load(pdb_id)
    ix, xyz = index_from_reference(r)
    nb = G.neighbours(xyz, ix)
    lig = ligand_chain_by_protein(ix, xyz)
    rows = []
    for c in ix.protein_chains:
        row = dict(reference=pdb_id, chain=c, ccw=nb[c][0], cw=nb[c][1],
                   ntp_chain=lig.get(c, 'NA'))
        row.update({f'F621_F628_{k}': v for k, v in
                    G.phe_pair_geometry(xyz, ix, c).items()})
        row.update(G.pro_packing(xyz, ix, c))
        row.update(G.lys_to_trans_asp(xyz, ix, c, nb[c]))
        row.update(G.phosphate_geometry(xyz, ix, c, nb[c], lig))
        # The trans partner is whichever ring direction actually presents the residue;
        # the other direction points away across the ring. Keep both, plus the nearer.
        for h in (611, 613):
            a, b = row[f'K623_NZ_to_D{h}_ccw'], row[f'K623_NZ_to_D{h}_cw']
            vals = [v for v in (a, b) if np.isfinite(v)]
            row[f'K623_NZ_to_D{h}_trans'] = min(vals) if vals else np.nan
        for lab in ('R609_CZ',):
            a, b = row[f'{lab}_ccw_to_phosphate'], row[f'{lab}_cw_to_phosphate']
            vals = [v for v in (a, b) if np.isfinite(v)]
            row[f'{lab}_trans_to_phosphate'] = min(vals) if vals else np.nan
        rows.append(row)
    ring = G.ring_geometry(xyz, ix)
    for row in rows:
        row.update(ring)
    return rows


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    allrows = []
    for pid in ('8E2L', '7T8B', '7T8C'):
        allrows += run(pid)
    keys = list(allrows[0])
    with (OUT / 'reference_observables.csv').open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys, lineterminator='\n')
        w.writeheader(); w.writerows(allrows)
    # compact console summary only
    import statistics as st
    for pid in ('8E2L', '7T8B', '7T8C'):
        rs = [r for r in allrows if r['reference'] == pid]
        def m(k):
            v = [r[k] for r in rs if isinstance(r[k], (int, float)) and np.isfinite(r[k])]
            return f'{st.mean(v):.2f}' if v else 'NA'
        print(f"{pid}: n={rs[0]['n_subunits']} radius={rs[0]['ring_radius']:.1f} "
              f"planarity={rs[0]['ring_planarity']:.2f} rise={rs[0]['mean_rise']:.2f} "
              f"twist={rs[0]['mean_twist']:.1f}")
        print(f"   F621-F628 centroid={m('F621_F628_centroid_dist')} "
              f"angle={m('F621_F628_plane_angle')} offset={m('F621_F628_offset')}")
        print(f"   P631-618 min={m('P631_min_dist_618')} P631-620 min={m('P631_min_dist_620')}")
        print(f"   K623->D611 trans={m('K623_NZ_to_D611_trans')} "
              f"D613 trans={m('K623_NZ_to_D613_trans')}")
        print(f"   K421={m('K421_NZ_to_phosphate')} E445={m('E445_OE_to_phosphate')} "
              f"R609trans={m('R609_CZ_trans_to_phosphate')}")
