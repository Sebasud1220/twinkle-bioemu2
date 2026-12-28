"""Exact token/atom counts per system class, using BioEmu2's own structure builder."""
import sys, os, csv, json
from pathlib import Path
from bioemu2 import System
from bioemu2.structure.all_atom_structure import AllAtomStructure

HERE = Path(__file__).resolve().parent
GEN = Path(os.environ.get('TWINKLE_PKG') or (HERE / 'twinkle_bioemu2' if (HERE / 'twinkle_bioemu2/build.py').is_file() else '/home/user/twinkle_upload/twinkle_bioemu2')) / 'generated'
rows = list(csv.DictReader((GEN/'conditions.csv').open()))
# One representative per (construct, nt-class, dna) is enough: tokens depend only on
# sequence length, ligand identity and DNA presence.
seen = {}
for r in rows:
    key = (r['construct'], r['ccd'], r['dna'])
    seen.setdefault(key, r)
print(f'{len(rows)} systems, {len(seen)} distinct token classes', file=sys.stderr)
out = []
for (construct, ccd, dna), r in sorted(seen.items()):
    s = System.from_yaml(GEN/r['path'])
    st = AllAtomStructure.from_system(s, mode='structure')
    ntok = int(getattr(st, 'num_tokens', 0) or 0)
    natom = int(getattr(st, 'num_atoms', 0) or 0)
    out.append(dict(construct=construct, ccd=ccd or 'none', dna=dna,
                    chains=len(s.chain_ids), tokens=ntok, atoms=natom,
                    protein_residues=int(r['protein_residues']),
                    dna_bases=int(r['dna_bases'])))
w = csv.DictWriter(sys.stdout, fieldnames=list(out[0]), lineterminator='\n')
w.writeheader(); w.writerows(out)
