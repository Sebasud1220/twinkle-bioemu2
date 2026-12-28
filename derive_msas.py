"""Derive every construct's A3M from one wild-type alignment.

The MSA supplies evolutionary context for the WT fold. A point substitution does not
change which homologues are found, and a deletion construct is a column subset of the
WT alignment, so one WT search covers all thirteen constructs: the query row is rewritten
to the construct's own sequence and the homologue columns are carried across by human
numbering. Non-native residues (the DeltaPrimase initiator M and LEHHHHHH tag) have no
WT counterpart and become a gap column in every homologue row.

Consequence worth stating plainly: only the WT sequence -- UniProt Q96RR1 residues 32-684,
a published reference sequence -- is ever needed as a search query. No unpublished
construct leaves the machine.

shortcut: insertion columns (a3m lowercase) are dropped rather than re-indexed, so the
output is a gapped alignment without insertions. Upgrade if a model needs the insertions.
"""
import os, sys, csv, argparse
from pathlib import Path
from collections import defaultdict

HERE = Path(__file__).resolve().parent
PKG = Path(os.environ.get('TWINKLE_PKG') or (HERE / 'twinkle_bioemu2'
      if (HERE / 'twinkle_bioemu2/build.py').is_file()
      else '/home/user/twinkle_upload/twinkle_bioemu2'))


def read_a3m(path):
    """Return (names, rows) with every row reduced to the query's match columns."""
    names, seqs, cur = [], [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if cur:
                seqs.append(''.join(cur))
            names.append(line[1:].strip())
            cur = []
        elif line.strip():
            cur.append(line.strip())
    if cur:
        seqs.append(''.join(cur))
    if not seqs:
        raise ValueError(f'{path}: no sequences')
    query = ''.join(c for c in seqs[0] if not c.islower())
    if '-' in query:
        raise ValueError(f'{path}: query row carries gaps; not a query-anchored a3m')
    rows = []
    for s in seqs:
        kept = [c for c in s if not c.islower()]          # lowercase = insertion
        if len(kept) != len(query):
            raise ValueError(f'{path}: row has {len(kept)} match columns, query has {len(query)}')
        rows.append(kept)
    return names, query, rows


def residue_map():
    out = defaultdict(list)
    with (PKG / 'generated/residue_map.csv').open() as fh:
        for r in csv.DictReader(fh):
            h = r['human_position']
            out[r['construct']].append((int(r['chain_position']),
                                        int(h) if h not in ('', 'NA') else None,
                                        r['aa']))
    for name in out:
        out[name].sort()
    return out


def derive(query, rows, mapping, wt_lo=32):
    """Columns for one construct. mapping: [(chain_pos, human_pos|None, aa)]."""
    picked, qline = [], []
    for _, human, aa in mapping:
        qline.append(aa)
        if human is None:
            picked.append(None)                            # no WT counterpart
        else:
            col = human - wt_lo
            if not 0 <= col < len(query):
                raise ValueError(f'human {human} outside WT 32-684')
            picked.append(col)
    out = []
    for row in rows:
        out.append(''.join('-' if c is None else row[c] for c in picked))
    out[0] = ''.join(qline)                                # query row = this construct
    return out


def main(a3m, dest, quiet=False):
    sys.path.insert(0, str(PKG))
    import build as B
    names, query, rows = read_a3m(a3m)
    wt_seq, _, _ = B.construct('WT')
    # An AlphaFold job may carry flanks the construct does not have (e.g. an initiator M),
    # so locate WT 32-684 inside the query and keep only its columns.
    off = query.find(wt_seq)
    if off < 0:
        raise ValueError(f'WT 32-684 is not a substring of the a3m query ({len(query)} aa)')
    if off or len(query) != len(wt_seq):
        rows = [r[off:off + len(wt_seq)] for r in rows]
        query = query[off:off + len(wt_seq)]
        if not quiet:
            print(f'  trimmed query {off} left, {len(rows[0])} columns kept')
    dest = Path(dest); dest.mkdir(parents=True, exist_ok=True)
    mp = residue_map()
    written = []
    for nm in B.CORE + B.EXT:
        seq, _, _ = B.construct(nm)
        out = derive(query, rows, mp[nm])
        if out[0] != seq:
            raise ValueError(f'{nm}: derived query does not match construct sequence')
        p = dest / f'{nm}.a3m'
        with p.open('w') as fh:
            for n, s in zip(names, out):
                fh.write(f'>{n}\n{s}\n')
        written.append((nm, len(seq), len(out)))
    if not quiet:
        for nm, ln, depth in written:
            print(f'  {nm:14s} {ln:4d} aa  depth {depth}')
        print(f'OK | {len(written)} a3m files | depth {len(rows)} | {dest}')
    return written


def selftest():
    """Fabricate a WT a3m, then check the derivations that matter."""
    sys.path.insert(0, str(PKG))
    import build as B
    wt, _, _ = B.construct('WT')
    # two homologues: one identical, one with an insertion and a gap
    rows_raw = [wt, wt[:100] + 'ggg' + wt[100:300] + '-' * 10 + wt[310:]]
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        a3m = Path(tmp) / 'WT.a3m'
        a3m.write_text(''.join(f'>s{i}\n{s}\n' for i, s in enumerate(rows_raw)))
        names, query, rows = read_a3m(a3m)
        assert query == wt, 'query not recovered'
        assert len(rows[1]) == 653, 'insertion not stripped'
        assert rows[1][300:310] == list('-' * 10), 'gap block lost'
        mp = residue_map()
        for nm, expect_len in zip(B.CORE + B.EXT, B.LENGTHS):
            seq, _, _ = B.construct(nm)
            out = derive(query, rows, mp[nm])
            assert out[0] == seq, nm
            assert all(len(r) == expect_len for r in out), nm
        # DeltaCap removes human 623-632: column 622-32 must be gone from the homologue row
        cap = derive(query, rows, mp['DeltaCap'])
        assert len(cap[0]) == 643 and 'FNKNKARL' in cap[0], 'cap junction'
        # K623A: homologue row unchanged, query row carries the A
        k = derive(query, rows, mp['K623A'])
        assert k[0][623 - 32] == 'A' and k[1][623 - 32] == wt[623 - 32], 'substitution'
        # DeltaPrimase: tag columns are gaps in the homologue row
        dp = derive(query, rows, mp['DeltaPrimase'])
        assert dp[0].endswith('LEHHHHHH') and dp[1].endswith('-' * 8), 'tag gap'
    print('selftest OK')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('a3m', nargs='?', help='wild-type a3m, query = human 32-684')
    ap.add_argument('--out', default=str(HERE / 'alignments'))
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.a3m:
        main(a.a3m, a.out)
    else:
        ap.error('give a WT a3m, or --selftest')
