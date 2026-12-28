"""Map experimental reference structures onto human Twinkle (Q96RR1) numbering.

8E2L is Lates calcarifer (fish); 7T8B/7T8C are human W315L variants. Mapping is by
global pairwise alignment of the modelled sequence to human 32-684, so every reported
reference position is an alignment-derived equivalent, never an assumed offset.
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np
import biotite.structure.io.pdbx as pdbx
import biotite.structure as struc
import biotite.sequence as seq
import biotite.sequence.align as align

from twinkle_analysis.paths import REFS, PKG


@dataclass
class Reference:
    pdb_id: str
    array: struc.AtomArray          # first model, all chains
    protein_chains: list[str]
    dna_chains: list[str]
    ligands: dict[str, list[str]]   # comp_id -> chain ids
    human_of: dict[tuple[str, int], int]   # (chain, res_id) -> human position
    identity: float                 # sequence identity to human 32-684
    aligned: int


def human_wt() -> str:
    sys.path.insert(0, str(PKG))
    import build as B
    return B.inputs()[0]


def _chain_sequence(arr: struc.AtomArray, chain: str) -> tuple[str, list[int]]:
    """One-letter sequence and matching residue ids for one polymer chain."""
    sub = arr[(arr.chain_id == chain) & struc.filter_amino_acids(arr)]
    if sub.array_length() == 0:
        return '', []
    ids, names = struc.get_residues(sub)
    letters = []
    for n in names:
        try:
            letters.append(seq.ProteinSequence.convert_letter_3to1(n))
        except KeyError:
            letters.append('X')
    return ''.join(letters), [int(i) for i in ids]


def load(pdb_id: str, wt: str | None = None) -> Reference:
    wt = wt or human_wt()
    f = pdbx.CIFFile.read(REFS / f'{pdb_id}.cif')
    arr = pdbx.get_structure(f, model=1, use_author_fields=True)
    arr = arr[~arr.hetero | np.isin(arr.res_name, ['ATP', 'MG', 'ADP', 'GTP'])]

    prot = sorted({c for c in np.unique(arr.chain_id)
                   if struc.filter_amino_acids(arr[arr.chain_id == c]).any()})
    dna = sorted({c for c in np.unique(arr.chain_id)
                  if struc.filter_nucleotides(arr[arr.chain_id == c]).any()})
    ligs: dict[str, list[str]] = {}
    for comp in ('ATP', 'MG', 'ADP', 'GTP'):
        ch = sorted({str(c) for c in arr.chain_id[arr.res_name == comp]})
        if ch:
            ligs[comp] = ch

    matrix = align.SubstitutionMatrix.std_protein_matrix()
    human = seq.ProteinSequence(wt.replace('X', ''))
    mapping: dict[tuple[str, int], int] = {}
    ident = 0.0
    naln = 0
    for ci, chain in enumerate(prot):
        letters, ids = _chain_sequence(arr, chain)
        if not letters:
            continue
        target = seq.ProteinSequence(letters.replace('X', 'A'))
        aln = align.align_optimal(human, target, matrix, gap_penalty=(-11, -1),
                                  terminal_penalty=False)[0]
        trace = aln.trace
        pairs = 0
        same = 0
        for h_idx, t_idx in trace:
            if h_idx >= 0 and t_idx >= 0:
                mapping[(chain, ids[t_idx])] = 32 + int(h_idx)
                pairs += 1
                if human[h_idx] == target[t_idx]:
                    same += 1
        if ci == 0:
            naln = pairs
            ident = same / pairs if pairs else 0.0
    return Reference(pdb_id, arr, prot, dna, ligs, mapping, ident, naln)


if __name__ == '__main__':
    for pid in ('8E2L', '7T8B', '7T8C'):
        r = load(pid)
        print(f'{pid}: protein chains={r.protein_chains} dna={r.dna_chains} '
              f'ligands={ {k: len(v) for k, v in r.ligands.items()} }')
        print(f'   aligned {r.aligned} residues to human 32-684, identity {r.identity:.1%}')
        for probe in (611, 613, 617, 621, 623, 628, 631, 632, 634, 635, 421, 445, 609):
            hits = [rid for (c, rid), h in r.human_of.items() if h == probe and c == r.protein_chains[0]]
            print(f'      human {probe} -> {r.protein_chains[0]}:{hits[0] if hits else "NA"}', end='')
        print()
