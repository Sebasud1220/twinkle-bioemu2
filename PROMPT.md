# Hand-off prompt — Twinkle × BioEmu2

For Codex, Gemini, Antigravity, or any coding agent. Tool-agnostic: no step assumes a
particular assistant, and a human can follow it just as well.

    git clone https://github.com/Sebasud1220/twinkle-bioemu2
    cd twinkle-bioemu2
    ./setup.sh

`setup.sh` regenerates every input — 234 hexamer systems, 874 extra systems, the thirteen
alignments, the run plan, token counts and the reference structures — in about a minute.
They are build output, deliberately not committed; `build.py --check` verifies the
regeneration byte-for-byte. Run it before anything else.

---

## Your task

Run Microsoft BioEmu2 equilibrium sampling on human Twinkle helicase constructs, using the
prepared inputs in this repository, then run the supplied analysis over the samples.

Everything needed is here once `setup.sh` has run. **Nothing is missing and nothing needs
downloading except the model checkpoint.** Do not regenerate inputs, do not redesign the matrix, do not substitute
another structure predictor.

## Hard constraints — do not violate these

1. **Never send any sequence to an external service.** The alignments are already here. The
   `--msa colabfold` option exists in `run_extra.py`; do not use it. If you think you need
   it, you have missed `derive_msas.py` — read step 2 again.
2. **Never fabricate, simulate, estimate, or placehold a result.** If a run fails, report
   the failure with its actual error. An empty result is a valid outcome; an invented one
   is not.
3. **Never describe BioEmu2 sampling frequencies as thermodynamic populations, binding
   energies, transition rates, or molecular dynamics.** They are draws from a generative
   model. No kinetic, affinity, population, or mechanistic claim may rest on them.
4. **Do not modify `twinkle_bioemu2/`.** It is byte-identical to the author's archive and
   `build.py --check` verifies that by regeneration. Adding a file there breaks the check.
5. Mark unavailable readouts `NA`, never `0`. Retain failed draws and report denominators.
6. Do not purchase compute. Do not push to any repository.

## Steps

### 1. Environment

GPU with compute capability 7.5+ and Linux. Install BioEmu2 at the pinned revision:

    REV=c87387a640c2a63d4a187f24c55e93552429903e
    git clone https://github.com/microsoft/bioemu2 && cd bioemu2 && git checkout $REV
    pip install -e '.[cuda]'      # use '.[cuda12]' for compute capability 7.0 or 7.5

Then `bash scripts/00_preflight.sh` — it checks the revision, the GPU, the checkpoint and
the thirteen alignments, and fails loudly if any is absent.

### 2. Alignments — already solved

    python -I derive_msas.py alignments_src/WT_af3_unpaired.a3m --out alignments

This writes thirteen `alignments/<Construct>.a3m` from one wild-type alignment of 7,052
sequences. Expect depth 7052 on every file. One search covers all thirteen because a point
substitution does not change which homologues are found and a deletion construct is a
column subset. **No sequence leaves the machine.**

### 2b. Running outside Colab (Antigravity, a workstation, any GPU box)

If you have a filesystem and a GPU directly — which an agent like Antigravity does — **skip
the notebook**. It exists only for Colab and its first cells import `google.colab` for Drive
mounting and file upload, which will not resolve. Use the plain runner instead:

    python -I run_pilot.py --dry-run --tier 1_wt_core        # inspect, no GPU needed
    python -I run_pilot.py --checkpoint /path/to/checkpoint.ckpt --tier 1_wt_core

It prints the GPU, VRAM, capability, CUDA and torch versions it actually found; derives the
alignments if they are absent; builds the plan for the stage; then walks `run_plan.csv`
calling the right runner per row. Resumable — a block with `done.json` recording enough
draws is skipped, so rerun after any interruption. Every system appends to `progress.csv`
as it finishes, so an interrupted run still leaves a readable record.

Escalate with `--stage screening`, then `intermediate`, then `production`. Each stage is a
fresh seed block; earlier draws are kept, not replaced.

### 3. Measure before you commit

Run exactly one system and record seconds per sample and peak GPU memory:

    python run_extra.py WT__ATP__noDNA__n2 --msa alignments/WT.a3m \
        --checkpoint $CKPT --revision $REV --out runs --n 5 --seed 1000000 --batch 1

Report those two numbers before starting the batch. Do not project from the published
benchmark plots; measure.

### 4. Sample, in plan order

`run_plan.csv` is the run list, in priority order. Work down it. Monomers and dimers only —
full rings are deferred until the GPU budget justifies them.

| Tier | Conditions | What it is |
|---|---|---|
| `1_wt_core` | 18 | The primary wild-type matrix: 9 nucleotide conditions × monomer and dimer. **Interpret this before expanding.** |
| `2_mg_control` | 2 | Mg without nucleotide, separating Mg effects from nucleotide effects. Apo means neither. |
| `3_experimental` | 144 | The eight remaining experimentally characterized constructs. |
| `4_dna` | 50 | Fork DNA on WT, Δcap, ΔCTT, Δtail, ΔPrimase under matched apo/ATP/UTP/CTP/dGTP. |
| `5_computational` | 72 | Computational-only mutants, reported separately. Lowest priority. |

286 conditions. Draws escalate per stage: pilot 5, screening 20, intermediate 50,
production 200, each stage a fresh seed block. Regenerate for a later stage with
`python -I make_plan.py --stage screening`. Tier 1 at production is 3,600 structures.

Keep the experimental panel and the computational-only mutants separate in **every** table
and figure. Mark absent residues `NA`, never 0.

A dimer is about 1,370 tokens and fits a 16 GB T4 comfortably; adding fork DNA roughly
doubles that. Measure before assuming.

Use `run_extra.py` for rows whose `manifest` is `generated_extra`, and
`twinkle_bioemu2/run.py` for rows whose `manifest` is `generated`. Both are resumable: a
block with `done.json` is skipped, so rerunning after a crash is safe and free.

Do not use context parallelism. At ~4,000 tokens a 4×4 grid is about sixteen times worse
per GPU than 1×1 in total throughput. One GPU per system; parallelise across systems.
Fall back to a 2×2 grid only on an out-of-memory error.

### 5. Analyse

    python -m pytest tests/ -q          # 19 tests, all must pass
    python twinkle_analysis/refbench.py
    python twinkle_analysis/figures.py
    python twinkle_analysis/report.py

`twinkle_analysis/samples.py` loads a finished block; `geometry.py` has the pocket and ring
observables; `qc.py` has the structure checks. Ring neighbours are assigned geometrically,
never by chain letter — do not "fix" that to alphabetical.

Still unwritten, and yours to add if asked: conformational clustering and PCA, and the
comparison against atomistic MD (no trajectories were supplied).

### 6. Report back

State, for each tier attempted: conditions run, draws per condition, how many passed the
physicality check, and the denominator. Name every condition not attempted and why. Give
measured runtime and peak memory, never projected. Say plainly if a tier was skipped.

## Second track: atomistic MD

`MD_RUNBOOK.md` covers the molecular dynamics pipeline, which can run in parallel on a
different machine. It is a **separate** effort from BioEmu2 with a **narrower** scope, and
it has its own hard rule: production MD refuses to start unless the project owner has
created `config/PRODUCTION_APPROVED`. Do not create that file and do not work around it.

Read `MD_RUNBOOK.md` before touching anything in the manuscript repository.

## Figure style — use the manuscript's own

Colours, type and layout come from `paper/scripts/style.py` in
`Sebasud1220/twinkle-nucleotide-dependent-dynamics`, mirrored in
`twinkle_analysis/style.py`. Nucleotides carry hue (ATP #1266AF, GTP #008569, UTP #BC4507,
CTP #855597); a deoxy nucleotide is its ribo partner tinted 45% toward white; constructs
carry the colour of the domain they change. Do not invent colours, and do not reorder the
hues — these appear in published figures.

7 pt Arial, 0.6 pt axes, no top or right spine, **no gridlines anywhere**, white
background. Show distributions, not bare mean bars. Export SVG, PDF and 600 dpi PNG with
`svg.fonttype: none` and `pdf.fonttype: 42` so the text stays editable in Illustrator.
Every figure writes its source CSV beside it.

Call these conformational-density maps, never free-energy landscapes.

## Context worth knowing

- Wild type is UniProt Q96RR1 residues 32–684, 653 aa. Human numbering throughout.
- The ΔPrimase construct in this package is 318 aa and computes to **35.90 kDa**, which
  contradicts the 31.6 kDa in the author's draft. Flag it; do not silently correct either.
- Reference structures: 8E2L is fish (*Lates calcarifer*), hexamer, ATP·Mg in only five of
  six subunits, ssDNA with no duplex. 7T8B and 7T8C are human W315L octamer and heptamer,
  no ligands, no DNA. None has a fork, so fork observables are `NA` on all references.
- Mass photometry reports average mass, with a practical floor near 30–40 kDa.
