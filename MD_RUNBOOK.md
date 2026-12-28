# Atomistic MD — second track, runnable alongside the BioEmu2 sampling

This is a **separate** pipeline from BioEmu2, already written and tested in the manuscript
repository. Nothing here has been run on a GPU. Give this file to whoever runs the MD side.

Repository: https://github.com/Sebasud1220/twinkle-nucleotide-dependent-dynamics

## Read these three first, in order

`STATUS.md`, then `DECISIONS.md`, then `MANUSCRIPT_CONTEXT.md` (not the PDF). The
repository's `CLAUDE.md` holds its working rules and they are binding.

## The production gate — do not touch it

`hpc/submit_production.sh` refuses to start unless `config/PRODUCTION_APPROVED` exists, and
**only the project owner creates that file**, after reading `reports/RESOURCES.md`.

Do not create it. Do not work around it. Do not call a run "production" that did not pass
through it. If you believe production should start, say so and stop.

## MD scope is narrower than the BioEmu2 scope

The repository restricts MD to WT Apo, ATP, UTP, CTP, dGTP, extended on 2026-12-25 to
ΔZBD, ΔCTT, Δcap and Δtail. **No PPGG, no other mutants, no other nucleotides** without the
owner's approval. The nine-nucleotide, thirteen-construct matrix belongs to BioEmu2, not
here. Do not widen the MD scope to match it.

## What exists

Five matched WT systems and six variant systems are built and statically checked: about
522,000 atoms each, net charge zero, finite energies, 31–34 Å between periodic images.
Force field and nucleotide parameters are complete with 14 passing tests.

`simulations/*/system.cif` is gitignored, but it is build output — regenerate it from the
tracked `structures/` and `parameters/` with `scripts/40_build_systems.py` in a few minutes.
Do not hand-edit `inputs/`; it is read-only.

## Steps

    git clone https://github.com/Sebasud1220/twinkle-nucleotide-dependent-dynamics
    cd twinkle-nucleotide-dependent-dynamics
    conda env create -f environment.yml        # or mamba; gives the twinkle-md env
    python scripts/40_build_systems.py         # rebuilds the solvated systems
    python -m pytest tests/ -q                 # parameters and workflow tests must pass

Then, per condition and replica:

    python scripts/12_run.py <cond> <rep> minimize    --platform CUDA
    python scripts/12_run.py <cond> <rep> equilibrate --platform CUDA
    python scripts/12_run.py <cond> <rep> pilot       --platform CUDA --hours 11
    python scripts/13_qc.py                           # writes qc_pilot.json

`<cond>` is one of Apo ATP UTP CTP dGTP; `<rep>` is 1, 2 or 3. Runs are segmented at 1 ns
with checkpoints every 1 ns, so a disconnect costs at most the current segment — rerun the
same command and it resumes. Equilibration is a fixed 3.25 ns ladder with decreasing
restraints; parameters live in `config/md.yaml` and nowhere else.

## Measure before committing

Run the benchmark and record **actual** ns/day for a 522,000-atom system on the GPU you
have. Do not estimate from literature values and do not copy a number from this file —
there isn't one, deliberately.

Then do the arithmetic in the open: pilot is 5 ns per replica, production is 100 ns per
replica across 15 replicas (5 conditions × 3). Report total GPU-days before asking for
approval.

## Colab Pro, honestly

A 522,000-atom system is large. The pilot is plausible on an A100 across a few sessions
given the 1 ns segmentation. **Production almost certainly is not**: 15 × 100 ns at this
system size is GPU-weeks, and Colab sessions are time-limited and pre-emptible. Run the
benchmark, report the number, and let the owner decide. Do not start production to "see how
far it gets".

Write checkpoints to Drive so a dropped session loses nothing.

## Rules that apply to every output

- Never fabricate results, plots or motions. The figure and movie scripts already refuse
  test data for publication output — do not disable that.
- Never compute coupling efficiencies from the manuscript's unmatched assays.
- A replica is the unit of replication. Six sites in a ring are not independent.
- Residue numbers are human Q96RR1 throughout. AF3 = seqid + 31; 8E2L (*Lates*) = human − 120.
- Update `STATUS.md` after each milestone.

## Reporting back

Per condition and replica: stage reached, wall time, ns/day, whether QC passed, and the
path to `qc_pilot.json`. Name anything not attempted and why. Do not describe a run as
complete until `13_qc.py` says so.
