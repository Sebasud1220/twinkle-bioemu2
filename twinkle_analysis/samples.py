"""Read a finished BioEmu2 sampling block into the analysis Index.

A block directory holds samples.xtc, topology.cif, physicality.json and done.json
(written by run.py via bioemu2.save_frames). mdtraj stores nanometres; coordinates
are converted to Angstrom on the way in, once, here.

Human numbering comes from the package's residue_map.csv, which lists, per construct,
the chain position -> human position mapping including gaps and non-native ends.
"""
from __future__ import annotations
import csv, json
from pathlib import Path
import numpy as np
import mdtraj

from . import geometry as G

from twinkle_analysis.paths import PKG


def human_map(construct: str, residue_map_csv: Path | None = None) -> dict[int, int]:
    """chain_position (1-based) -> human position, or -1 where non-native."""
    p = residue_map_csv or (PKG / 'generated/residue_map.csv')
    out = {}
    with p.open() as fh:
        for r in csv.DictReader(fh):
            if r['construct'] != construct:
                continue
            h = r['human_position']
            out[int(r['chain_position'])] = int(h) if h not in ('', 'None') else -1
    if not out:
        raise KeyError(f'construct {construct!r} not in {p}')
    return out


def index_from_topology(top: mdtraj.Topology, construct: str,
                        residue_map_csv: Path | None = None) -> G.Index:
    hmap = human_map(construct, residue_map_csv)
    chain_ids, res_ids, res_names, atom_names, humans, elements = [], [], [], [], [], []
    protein, dna, ligands = [], [], {}
    for ch in top.chains:
        cid = ch.chain_id if getattr(ch, 'chain_id', None) else str(ch.index)
        kinds = {r.name for r in ch.residues}
        is_prot = any(r.is_protein for r in ch.residues)
        is_dna = any(getattr(r, 'is_nucleic', False) for r in ch.residues)
        if is_prot:
            protein.append(cid)
        elif is_dna:
            dna.append(cid)
        else:
            for k in kinds:
                ligands.setdefault(k, []).append(cid)
        # position within this chain drives the human mapping for protein chains
        for pos, res in enumerate(ch.residues, start=1):
            h = hmap.get(pos, -1) if is_prot else -1
            for at in res.atoms:
                chain_ids.append(cid); res_ids.append(res.resSeq)
                res_names.append(res.name); atom_names.append(at.name)
                humans.append(h)
                elements.append(at.element.symbol if at.element is not None else 'X')
    return G.Index(chain=np.array(chain_ids), res_id=np.array(res_ids, int),
                   res_name=np.array(res_names), atom_name=np.array(atom_names),
                   human=np.array(humans, int), element=np.array(elements),
                   protein_chains=protein, dna_chains=dna, ligand_chains=ligands)


def load_block(block_dir: str | Path, construct: str | None = None,
               residue_map_csv: Path | None = None):
    """Return (Index, coords_angstrom [n_frames, n_atoms, 3], meta, passed_mask)."""
    d = Path(block_dir)
    meta = json.loads((d / 'done.json').read_text()) if (d / 'done.json').is_file() else {}
    if construct is None:
        # runs/<CONSTRUCT>__<nt>__<dna>/<stage>/<seed>/
        construct = d.parent.parent.name.split('__')[0]
    traj = mdtraj.load(str(d / 'samples.xtc'), top=str(d / 'topology.cif'))
    ix = index_from_topology(traj.topology, construct, residue_map_csv)
    xyz = G.coords_from_mdtraj(traj)          # nm -> Angstrom, explicit
    passed = None
    pj = d / 'physicality.json'
    if pj.is_file():
        recs = json.loads(pj.read_text())
        passed = np.array([r['status'] == 'passed' for r in recs], bool)
    return ix, xyz, meta, passed


def iter_blocks(runs_dir: str | Path, system: str, stage: str | None = None):
    """Yield every completed block for one system, newest stage layout."""
    base = Path(runs_dir) / system
    if not base.is_dir():
        return
    for stage_dir in sorted(base.iterdir()):
        if stage and stage_dir.name != stage:
            continue
        for seed_dir in sorted(stage_dir.iterdir()):
            if (seed_dir / 'done.json').is_file():
                yield seed_dir
