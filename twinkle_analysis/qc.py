"""Structure QC for BioEmu2 Twinkle samples, beyond the protein-only default report.

Every check returns an explicit pass/fail plus the measured value, so failures can be
counted against a stated denominator. Distances are in ANGSTROM.
A failed fold is a modelling failure, not a biological negative: callers must report
all-frame rates and valid-subset rates separately.
"""
from __future__ import annotations
import numpy as np
from . import geometry as G

CA_CA_MIN, CA_CA_MAX = 3.60, 4.20      # consecutive Ca-Ca, A (trans peptide ~3.8)
CLASH_FACTOR = 0.75                     # fraction of summed vdW radii
VDW = dict(C=1.70, N=1.55, O=1.52, S=1.80, P=1.80, MG=1.73, H=1.20)
MG_COORD_MIN, MG_COORD_MAX = 1.90, 2.60     # Mg-O first shell, A
WC_MIN, WC_MAX = 2.60, 3.40                 # Watson-Crick N-N hydrogen bond, A


def _radii(elements):
    return np.array([VDW.get(str(e).upper(), 1.70) for e in elements])


def chain_continuity(xyz, ix: G.Index):
    """Consecutive CA-CA distances inside each protein chain."""
    bad, worst = 0, 0.0
    total = 0
    for c in ix.protein_chains:
        idx = ix.sel(chain=c, atoms=['CA'])
        if len(idx) < 2:
            continue
        order = np.argsort(ix.res_id[idx])
        p = xyz[idx[order]]
        d = np.linalg.norm(np.diff(p, axis=0), axis=1)
        # only judge residues that are consecutive in numbering
        rid = ix.res_id[idx[order]]
        adj = np.diff(rid) == 1
        d = d[adj]
        total += int(d.size)
        bad += int(((d < CA_CA_MIN) | (d > CA_CA_MAX)).sum())
        if d.size:
            worst = max(worst, float(np.abs(d - 3.80).max()))
    return dict(continuity_breaks=bad, continuity_pairs=total,
                continuity_worst_dev=worst if total else np.nan,
                continuity_pass=bool(total and bad == 0))


def steric_clashes(xyz, ix: G.Index, max_pairs=4_000_000):
    """Non-bonded heavy-atom overlaps below CLASH_FACTOR * (r_i + r_j)."""
    heavy = ix.heavy(np.arange(len(ix.chain)))
    p = xyz[heavy]
    r = _radii(ix.element[heavy])
    res_key = np.array([f'{c}|{i}' for c, i in zip(ix.chain[heavy], ix.res_id[heavy])])
    # grid search so this stays linear in atom count
    cell = 4.0
    grid = {}
    for i, q in enumerate(np.floor(p / cell).astype(int)):
        grid.setdefault(tuple(q), []).append(i)
    clashes = 0
    checked = 0
    worst = np.inf
    for key, members in grid.items():
        near = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    near += grid.get((key[0] + dx, key[1] + dy, key[2] + dz), [])
        near = np.array(near)
        m = np.array(members)
        d = np.linalg.norm(p[m][:, None, :] - p[near][None, :, :], axis=-1)
        lim = CLASH_FACTOR * (r[m][:, None] + r[near][None, :])
        same = res_key[m][:, None] == res_key[near][None, :]
        selfpair = m[:, None] == near[None, :]
        bad = (d < lim) & ~same & ~selfpair
        clashes += int(bad.sum()) // 2
        checked += int(bad.size)
        if bad.any():
            worst = min(worst, float((d - lim)[bad].min()))
        if checked > max_pairs:
            break
    return dict(clashes=clashes, clash_worst_overlap=(0.0 if not np.isfinite(worst) else -worst),
                clash_pass=clashes == 0)


def mg_coordination(xyz, ix: G.Index):
    """First-shell oxygen count and distances for each Mg ion."""
    mg = np.flatnonzero(ix.res_name == 'MG')
    if mg.size == 0:
        return dict(mg_count=0, mg_mean_coord=np.nan, mg_min_dist=np.nan, mg_pass=np.nan)
    ox = np.flatnonzero((ix.element == 'O') | (ix.element == 'o'))
    coords, mins = [], []
    for m in mg:
        if ox.size == 0:
            coords.append(0); mins.append(np.nan); continue
        d = np.linalg.norm(xyz[ox] - xyz[m], axis=1)
        coords.append(int(((d >= MG_COORD_MIN) & (d <= MG_COORD_MAX)).sum()))
        mins.append(float(d.min()))
    ok = all(c >= 4 for c in coords) and all(
        np.isnan(x) or x >= MG_COORD_MIN * 0.9 for x in mins)
    return dict(mg_count=int(mg.size), mg_mean_coord=float(np.mean(coords)),
                mg_min_dist=float(np.nanmin(mins)) if mins else np.nan, mg_pass=bool(ok))


def ligand_site_assignment(xyz, ix: G.Index, ntp_resname):
    """One-to-one assignment of each NTP to a protein-protein interface."""
    lig_res = sorted({(str(c), int(i)) for c, i in zip(ix.chain, ix.res_id)
                      if ix.res_name[(ix.chain == c) & (ix.res_id == i)].size
                      and ix.res_name[(ix.chain == c) & (ix.res_id == i)][0] == ntp_resname})
    if not lig_res:
        return dict(ntp_count=0, ntp_assigned=0, ntp_unique_sites=0, ntp_pass=np.nan)
    pairs = []
    for (lc, lr) in lig_res:
        li = ix.heavy(np.flatnonzero((ix.chain == lc) & (ix.res_id == lr)))
        for pc in ix.protein_chains:
            pi = ix.heavy(ix.sel(chain=pc))
            pi = pi[~np.isin(pi, li)]
            pairs.append((G._min_dist(xyz, li, pi), (lc, lr), pc))
    pairs.sort(key=lambda t: (np.inf if not np.isfinite(t[0]) else t[0]))
    usedl, usedp, assign = set(), set(), {}
    for d, lkey, pc in pairs:
        if lkey in usedl or pc in usedp or not np.isfinite(d) or d > 6.0:
            continue
        assign[lkey] = pc; usedl.add(lkey); usedp.add(pc)
    return dict(ntp_count=len(lig_res), ntp_assigned=len(assign),
                ntp_unique_sites=len(set(assign.values())),
                ntp_pass=len(assign) == len(lig_res))


def duplex_pairing(xyz, ix: G.Index, top_chain, bottom_chain, n_bp=20):
    """Watson-Crick N1/N3 pairing across the intended 20-bp duplex."""
    t = ix.sel(chain=top_chain, atoms=['N1', 'N3'])
    b = ix.sel(chain=bottom_chain, atoms=['N1', 'N3'])
    if len(t) == 0 or len(b) == 0:
        return dict(bp_formed=np.nan, bp_expected=n_bp, duplex_pass=np.nan)
    tr = sorted(set(ix.res_id[t].tolist()))
    br = sorted(set(ix.res_id[b].tolist()))
    pairs = list(zip(tr[-n_bp:], br[:n_bp][::-1]))   # top 3' end pairs bottom 5' end
    formed = 0
    for ti, bi in pairs:
        ia = t[ix.res_id[t] == ti]
        ib = b[ix.res_id[b] == bi]
        d = G._min_dist(xyz, ia, ib)
        if np.isfinite(d) and WC_MIN <= d <= WC_MAX:
            formed += 1
    return dict(bp_formed=formed, bp_expected=len(pairs),
                duplex_pass=formed >= 0.8 * len(pairs))


def pore_threading(xyz, ix: G.Index, ss_chain, ss_res_ids):
    """Is the 5' single-stranded arm inside the ring, not beside it?

    A base is threaded when its radial distance from the ring axis is below the mean
    subunit-centroid radius and it lies between the ring faces.
    """
    order = G.ring_order(xyz, ix)
    cen = G.chain_centroids(xyz, ix)
    if len(order) < 3:
        return dict(threaded_bases=np.nan, ss_bases=len(ss_res_ids), threading_pass=np.nan)
    pts = np.array([cen[c] for c in order])
    mid = pts.mean(0)
    axis = np.linalg.svd(pts - mid, full_matrices=False)[2][-1]
    ring_r = float(np.linalg.norm(np.cross(pts - mid, axis), axis=1).mean())
    half = float(np.abs((pts - mid) @ axis).max()) + 6.0
    n = 0
    for rid in ss_res_ids:
        idx = ix.heavy(np.flatnonzero((ix.chain == ss_chain) & (ix.res_id == rid)))
        if idx.size == 0:
            continue
        p = xyz[idx].mean(0) - mid
        radial = float(np.linalg.norm(np.cross(p, axis)))
        axial = float(abs(np.dot(p, axis)))
        if radial < ring_r and axial < half:
            n += 1
    return dict(threaded_bases=n, ss_bases=len(ss_res_ids),
                threading_pass=n >= 3)
