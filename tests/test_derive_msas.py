"""The alignment derivation: synthetic self-check, plus the real WT file when present."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import derive_msas as D  # noqa: E402

sys.path.insert(0, str(D.PKG))
import build as B  # noqa: E402


def test_selftest():
    D.selftest()


def test_offset_query_is_trimmed(tmp_path):
    """An AlphaFold query with an initiator M must still derive cleanly."""
    wt, _, _ = B.construct('WT')
    a3m = tmp_path / 'WT.a3m'
    a3m.write_text(f'>query\nM{wt}\n>h1\nM{wt}\n')
    out = tmp_path / 'out'
    written = D.main(a3m, out, quiet=True)
    assert len(written) == 13
    for nm, length, _ in written:
        seq, _, _ = B.construct(nm)
        lines = (out / f'{nm}.a3m').read_text().splitlines()
        assert lines[1] == seq, nm
        assert length == len(seq)


def test_real_wt_alignment_if_present(tmp_path):
    src = ROOT / 'alignments_src/WT_af3_unpaired.a3m'
    if not src.is_file():
        return  # not shipped in every checkout
    written = D.main(src, tmp_path, quiet=True)
    depths = {nm: d for nm, _, d in written}
    assert len(written) == 13
    assert min(depths.values()) > 1000, depths


def test_run_plan_rows_all_resolve():
    """Every planned system must exist in a manifest, with unique seeds."""
    sys.path.insert(0, str(ROOT))
    import make_plan
    plan = make_plan.build_plan("pilot")
    assert len(plan) == 286, len(plan)
    assert len({r['system'] for r in plan}) == len(plan)
    assert len({r['seed_base'] for r in plan}) == len(plan)
    for r in plan:
        base = ROOT / ('twinkle_bioemu2/generated' if r['manifest'] == 'generated'
                       else 'generated_extra')
        assert (base / r['path']).is_file() or (D.PKG / 'generated' / r['path']).is_file(), r
