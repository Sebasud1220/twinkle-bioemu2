"""Geometric observables for Twinkle hexamer ensembles and experimental references.

All distances are in ANGSTROM. Sample frames arriving from mdtraj are in nanometres
and must be multiplied by 10 before entering here (see `coords_from_mdtraj`).
Missing or unresolved readouts return numpy.nan, never 0.0.
Subunit neighbours are determined geometrically (closest ring neighbour by centroid
angle), never from alphabetical chain order.
"""
from __future__ import annotations
from dataclasses import dataclass, field
import numpy as np

CONTACT = 4.0          # primary contact cutoff, A
CONTACT_SENS = 4.5     # sensitivity cutoff, A
NM_TO_A = 10.0

RING_F = ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ']
ASP_O = ['OD1', 'OD2']
GLU_O = ['OE1', 'OE2']
PHOS = ['PA', 'PB', 'PG', 'O1A', 'O2A', 'O1B', 'O2B', 'O1G', 'O2G', 'O3G']


@dataclass
class Index:
    """Atom-level index with human numbering attached."""
    chain: np.ndarray        # (n_atoms,) str
    res_id: np.ndarray       # (n_atoms,) int, structure numbering
    res_name: np.ndarray     # (n_atoms,) str
    atom_name: np.ndarray    # (n_atoms,) str
    human: np.ndarray        # (n_atoms,) int, human position or -1
    element: np.ndarray      # (n_atoms,) str
    protein_chains: list[str] = field(default_factory=list)
    dna_chains: list[str] = field(default_factory=list)
    ligand_chains: dict[str, list[str]] = field(default_factory=dict)

    def sel(self, chain=None, human=None, atoms=None, res_name=None):
        m = np.ones(len(self.chain), bool)
        if chain is not None:
            m &= self.chain == chain
        if human is not None:
            m &= self.human == human
        if res_name is not None:
            m &= self.res_name == res_name
        if atoms is not None:
            m &= np.isin(self.atom_name, atoms)
        return np.flatnonzero(m)

    def heavy(self, idx):
        return idx[self.element[idx] != 'H']


def coords_from_mdtraj(traj) -> np.ndarray:
    """mdtraj stores nm; this returns Angstrom."""
    return np.asarray(traj.xyz, dtype=float) * NM_TO_A


def _centroid(xyz, idx):
    if len(idx) == 0:
        return np.full(3, np.nan)
    return xyz[idx].mean(axis=0)


def _plane_normal(xyz, idx):
    if len(idx) < 3:
        return np.full(3, np.nan)
    p = xyz[idx] - xyz[idx].mean(axis=0)
    # smallest-variance direction is the ring normal
    return np.linalg.svd(p, full_matrices=False)[2][-1]


def _angle_between(u, v):
    if np.any(np.isnan(u)) or np.any(np.isnan(v)):
        return np.nan
    c = abs(float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return float(np.degrees(np.arccos(np.clip(c, 0.0, 1.0))))


def _min_dist(xyz, a, b):
    if len(a) == 0 or len(b) == 0:
        return np.nan
    d = np.linalg.norm(xyz[a][:, None, :] - xyz[b][None, :, :], axis=-1)
    return float(d.min())


def _n_contacts(xyz, a, b, cutoff):
    if len(a) == 0 or len(b) == 0:
        return np.nan
    d = np.linalg.norm(xyz[a][:, None, :] - xyz[b][None, :, :], axis=-1)
    return int((d < cutoff).sum())


def chain_centroids(xyz, ix: Index) -> dict[str, np.ndarray]:
    out = {}
    for c in ix.protein_chains:
        idx = ix.heavy(ix.sel(chain=c))
        out[c] = _centroid(xyz, idx)
    return out


def ring_order(xyz, ix: Index) -> list[str]:
    """Order protein chains around the ring geometrically (not alphabetically)."""
    cen = chain_centroids(xyz, ix)
    chains = [c for c in ix.protein_chains if not np.any(np.isnan(cen[c]))]
    if len(chains) < 3:
        return chains
    pts = np.array([cen[c] for c in chains])
    axis = np.linalg.svd(pts - pts.mean(0), full_matrices=False)[2][-1]
    ref = pts[0] - pts.mean(0)
    ref = ref - np.dot(ref, axis) * axis
    ref /= np.linalg.norm(ref)
    perp = np.cross(axis, ref)
    ang = []
    for p in pts - pts.mean(0):
        q = p - np.dot(p, axis) * axis
        ang.append(np.arctan2(np.dot(q, perp), np.dot(q, ref)))
    return [chains[i] for i in np.argsort(ang)]


def neighbours(xyz, ix: Index) -> dict[str, tuple[str, str]]:
    """Geometric ring neighbours: chain -> (counter-clockwise, clockwise)."""
    order = ring_order(xyz, ix)
    n = len(order)
    return {c: (order[(i - 1) % n], order[(i + 1) % n]) for i, c in enumerate(order)}


# ---------------------------------------------------------------- observables

def phe_pair_geometry(xyz, ix: Index, chain, h_a=621, h_b=628):
    """Centroid distance, ring-plane angle and lateral offset for two Phe rings."""
    ia = ix.sel(chain=chain, human=h_a, atoms=RING_F)
    ib = ix.sel(chain=chain, human=h_b, atoms=RING_F)
    if len(ia) < 3 or len(ib) < 3:
        return dict(centroid_dist=np.nan, plane_angle=np.nan, offset=np.nan)
    ca, cb = _centroid(xyz, ia), _centroid(xyz, ib)
    na, nb = _plane_normal(xyz, ia), _plane_normal(xyz, ib)
    v = cb - ca
    d = float(np.linalg.norm(v))
    # offset = component of the centroid separation in the plane of ring A
    perp = float(abs(np.dot(v, na)))
    off = float(np.sqrt(max(d * d - perp * perp, 0.0)))
    return dict(centroid_dist=d, plane_angle=_angle_between(na, nb), offset=off)


def pro_packing(xyz, ix: Index, chain, h_pro=631, partners=(618, 620)):
    idx = ix.heavy(ix.sel(chain=chain, human=h_pro))
    out = {}
    for p in partners:
        jdx = ix.heavy(ix.sel(chain=chain, human=p))
        out[f'P{h_pro}_min_dist_{p}'] = _min_dist(xyz, idx, jdx)
        out[f'P{h_pro}_contacts_{p}'] = _n_contacts(xyz, idx, jdx, CONTACT)
        out[f'P{h_pro}_contacts_{p}_sens'] = _n_contacts(xyz, idx, jdx, CONTACT_SENS)
    return out


def lys_to_trans_asp(xyz, ix: Index, chain, nb, h_lys=623, h_asps=(611, 613)):
    """K623 NZ to trans-subunit D611/D613 carboxylate oxygens."""
    nz = ix.sel(chain=chain, human=h_lys, atoms=['NZ'])
    out = {}
    for side, other in zip(('ccw', 'cw'), nb):
        for h in h_asps:
            jdx = ix.sel(chain=other, human=h, atoms=ASP_O)
            out[f'K{h_lys}_NZ_to_D{h}_{side}'] = _min_dist(xyz, nz, jdx)
    return out


def phosphate_geometry(xyz, ix: Index, chain, nb, lig_chain_by_prot=None):
    """K421, E445 (cis) and R609 (trans) relative to the bound NTP phosphates."""
    out = {}
    lig = lig_chain_by_prot.get(chain) if lig_chain_by_prot else None
    pidx = np.array([], int) if lig is None else ix.sel(chain=lig, atoms=PHOS)
    for label, h, atoms, src in (('K421_NZ', 421, ['NZ'], chain),
                                 ('E445_OE', 445, GLU_O, chain),
                                 ('R609_CZ_ccw', 609, ['CZ', 'NH1', 'NH2'], nb[0]),
                                 ('R609_CZ_cw', 609, ['CZ', 'NH1', 'NH2'], nb[1])):
        out[f'{label}_to_phosphate'] = _min_dist(xyz, ix.sel(chain=src, human=h, atoms=atoms), pidx)
    return out


def region_dispersion(all_xyz, ix: Index, lo, hi, atom='CA'):
    """Per-human-position spread of a region across chains and frames (A).

    all_xyz: (n_frames, n_atoms, 3). Returns {human_position: rms spread or nan}.
    """
    out = {}
    for h in range(lo, hi + 1):
        pts = []
        for c in ix.protein_chains:
            idx = ix.sel(chain=c, human=h, atoms=[atom])
            if len(idx) == 1:
                pts.append(all_xyz[:, idx[0], :])
        if not pts:
            out[h] = np.nan
            continue
        p = np.stack(pts, axis=1)                      # (frames, chains, 3)
        p = p - p.mean(axis=1, keepdims=True)          # remove per-frame ring centre
        out[h] = float(np.sqrt((p ** 2).sum(-1).mean()))
    return out


def ring_geometry(xyz, ix: Index):
    """Ring radius, planarity and inter-subunit rise/twist along the ring axis."""
    order = ring_order(xyz, ix)
    cen = chain_centroids(xyz, ix)
    if len(order) < 3:
        return dict(n_subunits=len(order), ring_radius=np.nan, ring_planarity=np.nan,
                    mean_rise=np.nan, mean_twist=np.nan)
    pts = np.array([cen[c] for c in order])
    mid = pts.mean(0)
    axis = np.linalg.svd(pts - mid, full_matrices=False)[2][-1]
    rad = np.linalg.norm(np.cross(pts - mid, axis), axis=1)
    height = (pts - mid) @ axis
    rises, twists = [], []
    for i in range(len(order)):
        a, b = pts[i] - mid, pts[(i + 1) % len(order)] - mid
        rises.append(abs(float(np.dot(b - a, axis))))
        pa = a - np.dot(a, axis) * axis
        pb = b - np.dot(b, axis) * axis
        twists.append(_angle_between(pa, pb))
    return dict(n_subunits=len(order), ring_radius=float(rad.mean()),
                ring_planarity=float(height.std()),
                mean_rise=float(np.mean(rises)), mean_twist=float(np.nanmean(twists)))
