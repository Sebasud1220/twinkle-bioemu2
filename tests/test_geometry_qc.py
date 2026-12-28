"""Unit tests: synthetic geometry with analytically known answers, plus a real
experimental structure as an integration check."""
import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from twinkle_analysis import geometry as G, qc


def make_index(chain, res_id, res_name, atom_name, human, element,
               protein_chains, dna_chains=(), ligand_chains=None):
    return G.Index(chain=np.array(chain), res_id=np.array(res_id, int),
                   res_name=np.array(res_name), atom_name=np.array(atom_name),
                   human=np.array(human, int), element=np.array(element),
                   protein_chains=list(protein_chains), dna_chains=list(dna_chains),
                   ligand_chains=dict(ligand_chains or {}))


def ideal_ring(n, radius=30.0, rise=0.0, atoms_per_chain=4):
    """n subunits evenly spaced on a circle in the xy-plane."""
    ch, rid, rn, an, hu, el, xyz = [], [], [], [], [], [], []
    for k in range(n):
        a = 2 * np.pi * k / n
        c = np.array([radius * np.cos(a), radius * np.sin(a), rise * k])
        for j in range(atoms_per_chain):
            ch.append(chr(ord('A') + k)); rid.append(100 + j); rn.append('ALA')
            an.append('CA'); hu.append(500 + j); el.append('C')
            xyz.append(c + np.array([j * 0.1, 0.0, 0.0]))
    ix = make_index(ch, rid, rn, an, hu, el, [chr(ord('A') + k) for k in range(n)])
    return ix, np.array(xyz)


@pytest.mark.parametrize('n', [6, 7, 8])
def test_ring_twist_is_360_over_n(n):
    ix, xyz = ideal_ring(n)
    r = G.ring_geometry(xyz, ix)
    assert r['n_subunits'] == n
    assert r['mean_twist'] == pytest.approx(360.0 / n, abs=0.5)
    assert r['ring_radius'] == pytest.approx(30.0, abs=0.5)
    assert r['ring_planarity'] == pytest.approx(0.0, abs=1e-6)


def test_ring_order_is_geometric_not_alphabetical():
    ix, xyz = ideal_ring(6)
    # shuffle chain labels so alphabetical order no longer matches ring order
    remap = {'A': 'F', 'B': 'A', 'C': 'E', 'D': 'B', 'E': 'D', 'F': 'C'}
    ix.chain = np.array([remap[c] for c in ix.chain])
    ix.protein_chains = sorted(set(ix.chain.tolist()))
    order = G.ring_order(xyz, ix)
    assert set(order) == set(ix.protein_chains)
    nb = G.neighbours(xyz, ix)
    # every chain's neighbours must be its true circular neighbours
    for i, c in enumerate(order):
        assert nb[c] == (order[i - 1], order[(i + 1) % len(order)])


def test_ring_rise_detected():
    ix, xyz = ideal_ring(6, rise=2.0)
    r = G.ring_geometry(xyz, ix)
    assert r['ring_planarity'] > 0.5          # not a flat ring
    assert r['mean_rise'] > 0.5


def phe_pair(dist, angle_deg, offset=0.0):
    """Two hexagonal rings: B is `dist` from A along z, tilted by angle_deg."""
    ang = np.linspace(0, 2 * np.pi, 6, endpoint=False)
    ring = np.stack([1.4 * np.cos(ang), 1.4 * np.sin(ang), np.zeros(6)], axis=1)
    t = np.radians(angle_deg)
    rot = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
    b = ring @ rot.T + np.array([offset, 0.0, dist])
    ch = ['A'] * 12
    rid = [621] * 6 + [628] * 6
    hu = [621] * 6 + [628] * 6
    an = G.RING_F * 2
    ix = make_index(ch, rid, ['PHE'] * 12, an, hu, ['C'] * 12, ['A'])
    return ix, np.vstack([ring, b])


def test_phe_geometry_recovers_known_values():
    ix, xyz = phe_pair(dist=4.0, angle_deg=30.0)
    g = G.phe_pair_geometry(xyz, ix, 'A')
    assert g['centroid_dist'] == pytest.approx(4.0, abs=1e-6)
    assert g['plane_angle'] == pytest.approx(30.0, abs=1e-6)
    assert g['offset'] == pytest.approx(0.0, abs=1e-6)


def test_phe_offset_is_in_plane_component():
    ix, xyz = phe_pair(dist=3.5, angle_deg=0.0, offset=2.0)
    g = G.phe_pair_geometry(xyz, ix, 'A')
    assert g['offset'] == pytest.approx(2.0, abs=1e-6)
    assert g['centroid_dist'] == pytest.approx(np.hypot(3.5, 2.0), abs=1e-6)


def test_missing_residue_gives_nan_not_zero():
    ix, xyz = phe_pair(4.0, 0.0)
    ix.human = np.where(ix.human == 628, -1, ix.human)   # 628 unresolved
    g = G.phe_pair_geometry(xyz, ix, 'A')
    assert np.isnan(g['centroid_dist']) and not g['centroid_dist'] == 0


def test_clash_detection():
    ch = ['A', 'A']; rid = [1, 2]
    ix = make_index(ch, rid, ['ALA'] * 2, ['CB'] * 2, [1, 2], ['C', 'C'], ['A'])
    far = np.array([[0, 0, 0], [5.0, 0, 0]])
    near = np.array([[0, 0, 0], [1.5, 0, 0]])     # < 0.75*(1.7+1.7)=2.55
    assert qc.steric_clashes(far, ix)['clashes'] == 0
    assert qc.steric_clashes(near, ix)['clashes'] == 1


def test_chain_continuity():
    n = 5
    ix = make_index(['A'] * n, list(range(1, n + 1)), ['ALA'] * n, ['CA'] * n,
                    list(range(1, n + 1)), ['C'] * n, ['A'])
    good = np.array([[3.8 * i, 0, 0] for i in range(n)])
    assert qc.chain_continuity(good, ix)['continuity_pass']
    bad = good.copy(); bad[3] += 6.0
    assert not qc.chain_continuity(bad, ix)['continuity_pass']


def test_mg_coordination_counts_first_shell():
    # one Mg with six oxygens at 2.1 A
    pos = [[0, 0, 0]]
    for d in ([2.1, 0, 0], [-2.1, 0, 0], [0, 2.1, 0], [0, -2.1, 0], [0, 0, 2.1], [0, 0, -2.1]):
        pos.append(list(d))
    ix = make_index(['L'] + ['W'] * 6, [1] + [2] * 6, ['MG'] + ['HOH'] * 6,
                    ['MG'] + ['O'] * 6, [-1] * 7, ['MG'] + ['O'] * 6, [])
    r = qc.mg_coordination(np.array(pos, float), ix)
    assert r['mg_count'] == 1 and r['mg_mean_coord'] == 6 and r['mg_pass']


def test_mg_absent_is_nan_not_zero():
    ix = make_index(['A'], [1], ['ALA'], ['CA'], [1], ['C'], ['A'])
    r = qc.mg_coordination(np.zeros((1, 3)), ix)
    assert r['mg_count'] == 0 and np.isnan(r['mg_pass'])


def test_pore_threading_inside_versus_outside():
    ix, xyz = ideal_ring(6, radius=30.0)
    ss_ch = ['T'] * 4
    ss_rid = [1, 2, 3, 4]
    base_ix = make_index(list(ix.chain) + ss_ch, list(ix.res_id) + ss_rid,
                         list(ix.res_name) + ['DT'] * 4, list(ix.atom_name) + ["C1'"] * 4,
                         list(ix.human) + [-1] * 4, list(ix.element) + ['C'] * 4,
                         ix.protein_chains, ['T'])
    inside = np.vstack([xyz, np.array([[0, 0, z] for z in (-3, -1, 1, 3)], float)])
    outside = np.vstack([xyz, np.array([[80, 0, z] for z in (-3, -1, 1, 3)], float)])
    assert qc.pore_threading(inside, base_ix, 'T', ss_rid)['threading_pass']
    assert not qc.pore_threading(outside, base_ix, 'T', ss_rid)['threading_pass']


def test_nm_to_angstrom_conversion_constant():
    assert G.NM_TO_A == 10.0


@pytest.mark.skipif(not Path('/home/user/twinkle_analysis/refs/8E2L.cif').exists(),
                    reason='reference not downloaded')
def test_integration_real_structure_8e2l():
    from twinkle_analysis import refbench
    rows = refbench.run('8E2L')
    assert len(rows) == 6
    assert rows[0]['n_subunits'] == 6
    assert rows[0]['mean_twist'] == pytest.approx(60.0, abs=2.0)
    # the canonical trans arginine finger should reach the phosphates in one direction
    best = min(min(r['R609_CZ_ccw_to_phosphate'], r['R609_CZ_cw_to_phosphate'])
               for r in rows if np.isfinite(r['R609_CZ_cw_to_phosphate'])
               or np.isfinite(r['R609_CZ_ccw_to_phosphate']))
    assert best < 5.0


# ---------------------------------------------------------------- sample I/O
def test_sample_block_roundtrip(tmp_path):
    """Write a block exactly as run.py does, then read it back through samples.py.

    Coordinates are arbitrary: this tests the I/O path, chain typing, human-number
    attachment and the nm->Angstrom conversion, not any structural claim.
    """
    import mdtraj, json
    import numpy as np
    from bioemu2 import System, check_physicality, save_frames
    from twinkle_analysis import samples

    sysf = Path('/home/user/twinkle_upload/twinkle_bioemu2/generated/systems/WT__ATP__fork.yaml')
    s = System.from_yaml(sysf)
    top = s.topology
    rng = np.random.default_rng(0)
    # two frames of plausible-magnitude coordinates, in NANOMETRES (mdtraj's unit)
    xyz_nm = rng.normal(0, 3.0, size=(2, top.n_atoms, 3)).astype(np.float32)
    traj = mdtraj.Trajectory(xyz_nm, top)
    out = tmp_path / 'WT__ATP__fork' / 'smoke' / '1000000'
    out.mkdir(parents=True)
    save_frames(traj, out)
    (out / 'done.json').write_text(json.dumps({'settings': {'n': 2}}))

    ix, xyz_a, meta, passed = samples.load_block(out, construct='WT')
    assert xyz_a.shape == (2, top.n_atoms, 3)
    # the conversion must be exactly x10 from what mdtraj holds
    assert np.allclose(xyz_a, mdtraj.load(str(out / 'samples.xtc'),
                                          top=str(out / 'topology.cif')).xyz * 10.0,
                       atol=1e-3)
    assert len(ix.protein_chains) == 6
    assert len(ix.dna_chains) == 2
    # human numbering reached the protein atoms
    assert (ix.human == 621).any() and (ix.human == 628).any()
    # and was not attached to DNA or ligand atoms
    for c in ix.dna_chains:
        assert set(ix.human[ix.chain == c].tolist()) == {-1}
