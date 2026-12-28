# Twinkle × BioEmu2

Equilibrium conformational sampling of human Twinkle helicase (UniProt Q96RR1, residues
32–684) across nine nucleotide states and thirteen constructs, with the analysis that
reads the samples.

**Nothing has been sampled yet.** This repository holds validated inputs, a run plan and
tested analysis code. There are no results in it, and none are implied.

## Start here

    ./setup.sh                                        # regenerates every input, ~1 min
    python -I run_pilot.py --dry-run --tier 1_wt_core # inspect the plan, no GPU needed
    python -I run_pilot.py --checkpoint CKPT --tier 1_wt_core

Handing this to an agent — Antigravity, Codex, Gemini? Give it **`PROMPT.md`**. It is
tool-agnostic and carries the constraints that matter. For the parallel molecular dynamics
track, give it **`MD_RUNBOOK.md`**.

Current state is in **`STATUS.md`**. Read that before assuming anything is finished.

## Why `setup.sh` instead of committed inputs

The 1,108 system YAML files are build output. `build.py` regenerates them and
`build.py --check` verifies the result byte-for-byte against a fresh generation, so
committing them would add a thousand files that prove nothing. The same holds for the
thirteen alignments, which `derive_msas.py` derives from one wild-type file, and for the
run plan.

## What is here

| Path | What |
|---|---|
| `twinkle_bioemu2/` | the original package, unmodified — generator, runner, FASTAs, design figure |
| `alignments_src/` | the wild-type AlphaFold alignment, 7,052 sequences |
| `derive_msas.py` | derives all 13 construct alignments from it — no sequence leaves the machine |
| `build_extra.py` | monomer/dimer/trimer systems, the oligomer ladder, the Mg-only control |
| `make_plan.py` | writes `run_plan.csv`: 286 conditions in five tiers |
| `run_pilot.py` | local GPU runner, resumable, with a `progress.csv` trail |
| `run_extra.py` | single-system runner for the extra manifests |
| `twinkle_analysis/` | geometry, QC, sample loading, figure style, report |
| `tests/` | 20 tests |
| `outputs/` | the input-validation report and figures, and the Colab notebook |

## Ground rules

- Never send a sequence to an external alignment service. The alignments are already here.
- Never fabricate, estimate or placehold a result.
- BioEmu2 sampling frequencies are **not** thermodynamic populations, binding energies,
  transition rates or molecular dynamics. Call the maps conformational-density maps.
- Keep the experimental panel separate from the computational-only mutants everywhere.
- Absent residues are `NA`, never `0`.
- Do not modify `twinkle_bioemu2/`.

Figure colours, type and layout come from the manuscript's own `paper/scripts/style.py` in
[`twinkle-nucleotide-dependent-dynamics`](https://github.com/Sebasud1220/twinkle-nucleotide-dependent-dynamics).
