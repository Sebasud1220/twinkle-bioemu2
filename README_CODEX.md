# Twinkle × BioEmu2 — reference notes

**Handing this to an agent? Give it `PROMPT.md`.** That file is the tool-agnostic hand-off:
it works for Codex, Gemini, or any coding assistant, and states the constraints that matter
(no sequence uploads, no fabricated results, no thermodynamic claims from sampling frequencies).
This README is the human reference.

Everything needed to run BioEmu2 on small Twinkle oligomers on a Colab GPU, plus the
analysis code that reads the results. Prepared on a CPU-only container: **no sampling has
been run and this package contains no sampled data.**

## What to run

Open `outputs/Twinkle_BioEmu2_colab_monomer_dimer.ipynb` in Google Colab
(Runtime → Change runtime type → **GPU**) and work top to bottom. It installs BioEmu2 at
the pinned commit, mounts Drive so a disconnect loses nothing, clones this repo, fetches
the checkpoint, runs one system as a measurement, then a batch you choose.

Order matters: **run cell 7 (a single system) before the cell 8 batch.** It prints seconds
per sample and peak GPU memory, which is the only honest basis for deciding how much of
the matrix fits in a session.

## What is in `generated_extra/` (848 systems, all parse-validated)

| Set | Count | What |
|---|---|---|
| `small_oligomer_ntp` | 702 | 13 constructs × 9 nucleotide states × {1, 2, 3} chains × {no DNA, fork}. **This is the Colab target.** |
| `oligomer_ladder` | 130 | 4–8 chains, apo and ATP only, for matching mass-photometry species. |
| `ligand_stoichiometry` | 16 | WT hexamer with **five** NTP·Mg instead of six. |

All 13 constructs are present in every set, mutants included: WT, ΔCTT, Δtail, Δcap, PPGG,
ΔPP, ΔZBD, ΔPrimase, K623A, and the four model-only variants L626A, F628A, F621A/F628A,
F617A/F621A/F628A.

**Why 2 and 3 chains matter.** The NTP site is formed *at a subunit interface*: the cis
Walker A lysine and Walker B glutamate from one subunit plus the trans arginine finger from
its neighbour. Measured in 8E2L: K421 2.58 Å, E445 2.89 Å, trans-R609 3.26 Å to the bound
phosphates. A monomer therefore cannot form a complete site; a dimer is the minimum, and a
trimer is the smallest unit whose central subunit is flanked on both sides. Monomers are
still worth running as the no-interface control.

The 234-condition hexamer matrix in `twinkle_bioemu2/generated/` is **not** a Colab target:
~4,220 tokens, which will not fit a 16 GB T4.

## Alignments — solved, nothing uploaded

`alignments_src/WT_af3_unpaired.a3m` is your own AlphaFold alignment for Twinkle WT,
**7,052 sequences**, recovered from `folds_2026_05_11_12_29/twinkle_wt/msas/` in Drive.
(The later `Downloads/fold_twinkle_wt/msas/` copy held only a `.DS_Store` — the folder
skeleton synced, the files did not.)

Derive all thirteen construct alignments from it, into the `alignments/` layout `run.py`
and `run_extra.py` already expect:

    python -I derive_msas.py alignments_src/WT_af3_unpaired.a3m --out alignments

Why one search covers thirteen constructs: a point substitution does not change which
homologues are found, and a deletion construct is a column subset of the WT alignment. So
the query row is rewritten per construct and the homologue columns are carried across by
human numbering, taken from `generated/residue_map.csv`. Non-native residues — the
DeltaPrimase initiator M and LEHHHHHH tag — have no WT counterpart and become a gap column
in every homologue row. The AlphaFold query carries an initiator M your constructs lack;
the deriver locates WT 32-684 inside it and keeps only those columns.

Effective depth after trimming, counting rows with at least 30% coverage of the construct:
5,373 (76%) for the full-length constructs, up to 6,164 (87%) for DeltaPrimase.

Verified through BioEmu2's own `get_msa` on a monomer, a dimer, a trimer and a
hexamer-with-fork. **No sequence is sent anywhere.** `--msa colabfold` still exists in
`run_extra.py` but there is now no reason to use it, and it still warns.

Insertion columns (a3m lowercase) are dropped rather than re-indexed, so the derived files
are gapped alignments without insertions.

## Running a system outside Colab

    python run_extra.py WT__ATP__noDNA__n2 \
        --msa alignments/WT.a3m \
        --checkpoint /path/to/bioemu2-preview/checkpoint.ckpt \
        --revision c87387a640c2a63d4a187f24c55e93552429903e \
        --out runs_extra --n 5 --seed 1000000 --batch 1

Resumable: a block that already has `done.json` is skipped, so rerun freely.
Output layout matches `run.py` (`samples.xtc`, `topology.cif`, `physicality.json`,
`done.json`), so the analysis reads both without changes.

For the hexamer matrix on a real allocation, use `twinkle_bioemu2/run.py` with
`scripts/00_preflight.sh` → `scripts/02_smoke.sh` → `scripts/03_production.sh`.

## Analysis (runs on CPU, once samples exist)

    pip install torch --index-url https://download.pytorch.org/whl/cpu
    pip install ./bioemu2 matplotlib pytest     # or any bioemu2 install
    python -m pytest tests/ -q                  # 19 tests
    python twinkle_analysis/refbench.py         # reference geometry, no samples needed
    python twinkle_analysis/figures.py
    python twinkle_analysis/report.py

Run the derivation once before any sampling; everything else is already validated.

`twinkle_analysis/samples.py` reads a finished block into the analysis index, converting
mdtraj nanometres to Ångström once, on entry. `geometry.py` has the pocket and ring
observables, `qc.py` the structure checks (clashes, continuity, Mg coordination, duplex
pairing, pore threading). Unresolved readouts are NaN and plot as a distinct symbol, never
as zero. Ring neighbours are assigned geometrically, never by chain letter.

Not yet written: conformational clustering / PCA, and the MD comparison (no trajectories
were available).

## Contents

    twinkle_bioemu2/      the original package, unmodified (byte-identical to your archive)
    alignments_src/       your recovered WT AlphaFold alignment, 7,052 sequences
    derive_msas.py        derives all 13 construct a3m files from it
    PROMPT.md             the hand-off prompt: give this to Codex, Gemini or any agent
    make_plan.py          writes run_plan.csv
    run_plan.csv          315 conditions in run order, with seeds and the reason for each
    generated_extra/      497 extra systems + extra_conditions.csv + mass_ladder.csv
    run_extra.py          runner for the extra systems, resumable
    build_extra.py        regenerates generated_extra/ from the package's own validated code
    twinkle_analysis/     geometry, qc, samples, refmap, refbench, figures, style, report
    tests/                16 tests, incl. a real-structure integration check
    scripts/              preflight, checkpoint fetch, smoke, production, rebuild
    outputs/              report (PDF + HTML), figures (SVG/PDF/600 dpi PNG + panel CSVs),
                          the Colab notebook, reference_observables.csv
    token_counts.csv      exact token count for all 234 hexamer conditions

## The run plan

`run_plan.csv` is the ordered run list. Wild type carries all nine nucleotide states; the
twelve variants carry apo plus ATP and UTP (the nucleotides your assays use). Four tiers:

| Tier | Conditions | Chains | What it answers |
|---|---|---|---|
| `1_interface` | 90 | 2, 3 | The NTP site is formed at a subunit interface, so two chains is the minimal complete site and three gives a flanked central subunit. |
| `2_monomer_ctrl` | 45 | 1 | No interface, no complete site. Negative control. |
| `3_interface_dna` | 90 | 2, 3 | Surface binding only — a closed ring needs six chains. A control, not pore engagement. |
| `4_hexamer` | 90 | 6 | The only size that can encircle DNA. Needs a 40 GB+ GPU. |

Change the variant nucleotides with `python -I make_plan.py --variant-nts none,ATP,dGTP`.

## Read first

`outputs/Twinkle_BioEmu2_report.pdf` — input validation, the reference benchmark
(8E2L / 7T8B / 7T8C), the ΔPrimase 35.90 vs 31.6 kDa discrepancy, compute projections,
limitations, and three discriminating experiments.
