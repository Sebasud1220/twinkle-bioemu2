"""Run one monomer/dimer/oligomer system from generated_extra/.

run.py drives the 234 hexamer conditions and validates against generated/conditions.csv;
these extra systems are not in that manifest, so they get this runner instead. Same
output layout as run.py (samples.xtc, topology.cif, physicality.json, done.json), so the
analysis code reads both without changes. Resumable: a block with done.json is skipped.
"""
import argparse, csv, json, sys, time
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent


def filehash(p):
    h = sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('system', help='system id from generated_extra/extra_conditions.csv')
    ap.add_argument('--msa', required=True,
                    help="path to a local .a3m, or the literal word 'colabfold' to use the "
                         "public ColabFold service (this uploads the sequence)")
    ap.add_argument('--checkpoint', type=Path, required=True)
    ap.add_argument('--revision', required=True)
    ap.add_argument('--manifest', type=Path, default=HERE / 'generated_extra/extra_conditions.csv')
    ap.add_argument('--out', type=Path, default=HERE / 'runs_extra')
    ap.add_argument('--n', type=int, default=5, help='samples in this block')
    ap.add_argument('--seed', type=int, default=1_000_000)
    ap.add_argument('--batch', type=int, default=1)
    a = ap.parse_args()

    rows = {r['system']: r for r in csv.DictReader(a.manifest.open())}
    if a.system not in rows:
        sys.exit(f'unknown system {a.system!r}; see {a.manifest}')
    row = rows[a.system]
    sys_file = a.manifest.parent / row['path']

    block = a.out / a.system / str(a.seed)
    if (block / 'done.json').is_file():
        print(f'{a.system} seed {a.seed}: already complete, skipping')
        return

    import torch
    import bioemu2 as bio
    if not torch.cuda.is_available():
        sys.exit('CUDA device required')
    if not a.checkpoint.is_file():
        sys.exit(f'checkpoint not found: {a.checkpoint}')

    system = bio.System.from_yaml(sys_file)
    if a.msa == 'colabfold':
        print('WARNING: querying the public ColabFold service; the protein sequence leaves '
              'this machine. Supply a local .a3m instead to keep it private.', flush=True)
        msa = bio.get_msa(system)
    else:
        p = Path(a.msa)
        if not p.is_file():
            sys.exit(f'local alignment not found: {p}')
        msa = bio.get_msa(system, source=p)

    model = bio.load_model(checkpoint_path=a.checkpoint, precision='bf16-mixed')
    session = bio.EmuSession(system, model=model, mode='equilibrium', msa=msa)

    block.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    traj = session.sample(num_samples=a.n, batch_size=a.batch, seed=a.seed, sampler='edm')
    elapsed = time.monotonic() - start

    phys = bio.check_physicality(traj, system=system)
    bio.save_frames(traj, block, physicality=phys)
    record = dict(
        settings=dict(system=a.system, n=a.n, seed=a.seed, batch=a.batch,
                      stage='extra', mode='equilibrium', sampler='edm',
                      precision='bf16-mixed', revision=a.revision,
                      system_sha256=row['sha256'], checkpoint_hash=filehash(a.checkpoint),
                      msa=('colabfold' if a.msa == 'colabfold' else filehash(a.msa)),
                      n_chains=int(row['n_chains']), n_nt=int(row['n_nt']),
                      torch=str(torch.__version__)),
        hashes={f: filehash(block / f) for f in
                ('samples.xtc', 'topology.cif', 'physicality.json')},
        protein_pass=int(sum(phys.passed)), block_seconds=round(elapsed, 3),
        device=torch.cuda.get_device_name(),
        peak_allocated_bytes=torch.cuda.max_memory_allocated())
    tmp = block / 'done.tmp'
    tmp.write_text(json.dumps(record, indent=2) + '\n')
    tmp.replace(block / 'done.json')
    print(f'{a.system} seed {a.seed}: {elapsed:.1f}s / {a.n} = {elapsed/a.n:.1f}s per sample | '
          f'peak {record["peak_allocated_bytes"]/2**30:.1f} GiB | '
          f'protein pass {record["protein_pass"]}/{a.n}', flush=True)


if __name__ == '__main__':
    main()
