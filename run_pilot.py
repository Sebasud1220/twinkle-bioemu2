"""Drive the sampling from a plain machine with a GPU — no Colab, no notebook.

Does what the notebook's cells do, minus the google.colab mount and upload: checks the
GPU, derives the alignments, builds the plan, then walks run_plan.csv calling the right
runner for each row. Resumable: a block that already has done.json is skipped, so rerun
freely after a crash or a disconnect.

    python -I run_pilot.py --checkpoint /path/to/checkpoint.ckpt --tier 1_wt_core
    python -I run_pilot.py --checkpoint ... --tier 1_wt_core --stage screening
    python -I run_pilot.py --dry-run --tier 1_wt_core        # no GPU needed

Progress is appended to progress.csv after every system, so an interrupted run leaves a
readable record rather than nothing.
"""
import os, sys, csv, json, time, argparse, subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
REV = 'c87387a640c2a63d4a187f24c55e93552429903e'


def gpu_report():
    """What we are actually running on. Returns a dict; never guesses."""
    info = {}
    try:
        import torch
        info['torch'] = torch.__version__
        info['cuda_available'] = torch.cuda.is_available()
        info['cuda'] = torch.version.cuda
        if torch.cuda.is_available():
            p = torch.cuda.get_device_properties(0)
            info['gpu'] = p.name
            info['vram_GiB'] = round(p.total_memory / 1024**3, 1)
            info['capability'] = f'{p.major}.{p.minor}'
    except Exception as e:
        info['torch_error'] = str(e)
    info['python'] = sys.version.split()[0]
    return info


def ensure_alignments(quiet=False):
    aln = HERE / 'alignments'
    if len(list(aln.glob('*.a3m'))) == 13:
        return aln
    src = HERE / 'alignments_src/WT_af3_unpaired.a3m'
    if not src.is_file():
        sys.exit(f'no alignments and no source at {src}')
    sys.path.insert(0, str(HERE))
    import derive_msas
    derive_msas.main(src, aln, quiet=quiet)
    return aln


def ensure_plan(stage):
    plan = HERE / 'run_plan.csv'
    rows = list(csv.DictReader(plan.open())) if plan.is_file() else []
    if not rows or rows[0].get('stage') != stage:
        subprocess.run([sys.executable, '-I', str(HERE / 'make_plan.py'),
                        '--stage', stage], cwd=HERE, check=True)
        rows = list(csv.DictReader(plan.open()))
    return rows


def already_done(out, system, draws):
    """A block counts as done only if done.json exists and records at least `draws`."""
    f = Path(out) / system / 'done.json'
    if not f.is_file():
        return False
    try:
        return int(json.loads(f.read_text()).get('n', 0)) >= draws
    except Exception:
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--checkpoint')
    ap.add_argument('--tier', action='append', help='repeatable; default every tier in order')
    ap.add_argument('--stage', default='pilot',
                    choices=['pilot', 'screening', 'intermediate', 'production'])
    ap.add_argument('--out', default=str(HERE / 'runs'))
    ap.add_argument('--batch', type=int, default=1)
    ap.add_argument('--limit', type=int, help='stop after this many systems')
    ap.add_argument('--dry-run', action='store_true', help='print the commands, run nothing')
    a = ap.parse_args()

    info = gpu_report()
    print('environment:', json.dumps(info))
    if not a.dry_run:
        if not info.get('cuda_available'):
            sys.exit('no CUDA device. BioEmu2 needs a GPU; use --dry-run to inspect the plan.')
        if not a.checkpoint:
            sys.exit('--checkpoint is required unless --dry-run')

    aln = ensure_alignments(quiet=True)
    rows = ensure_plan(a.stage)
    if a.tier:
        rows = [r for r in rows if r['tier'] in a.tier]
    if a.limit:
        rows = rows[:a.limit]
    if not rows:
        sys.exit('no rows selected; check --tier')
    print(f'{len(rows)} conditions, stage {a.stage}, {rows[0]["draws"]} draws each')

    prog = HERE / 'progress.csv'
    new = not prog.is_file()
    fh = prog.open('a', newline='')
    w = csv.DictWriter(fh, fieldnames=['when', 'system', 'tier', 'stage', 'draws',
                                       'status', 'seconds'], lineterminator='\n')
    if new:
        w.writeheader()

    t0 = time.time()
    for i, r in enumerate(rows, 1):
        draws = int(r['draws'])
        if already_done(a.out, r['system'], draws):
            print(f'[{i}/{len(rows)}] {r["system"]} already done')
            continue
        runner = 'run_extra.py' if r['manifest'] == 'generated_extra' else 'twinkle_bioemu2/run.py'
        cmd = [sys.executable, runner, r['system'],
               '--msa', str(aln / f'{r["construct"]}.a3m'),
               '--checkpoint', a.checkpoint or 'CHECKPOINT',
               '--revision', REV, '--out', a.out,
               '--n', str(draws), '--seed', r['seed_base'], '--batch', str(a.batch)]
        if a.dry_run:
            print(' '.join(cmd))
            continue
        print(f'[{i}/{len(rows)}] {r["tier"]} {r["system"]}', flush=True)
        s = time.time()
        p = subprocess.run(cmd, cwd=HERE)
        w.writerow(dict(when=time.strftime('%Y-%m-%dT%H:%M:%S'), system=r['system'],
                        tier=r['tier'], stage=a.stage, draws=draws,
                        status='ok' if p.returncode == 0 else f'exit{p.returncode}',
                        seconds=round(time.time() - s, 1)))
        fh.flush()
        print(f'  {time.time()-s:.0f}s, {time.time()-t0:.0f}s total', flush=True)
    fh.close()
    if not a.dry_run:
        print(f'progress written to {prog}')


if __name__ == '__main__':
    main()
