# Status — Twinkle × BioEmu2

Updated 28 December 2026. **Nothing has been sampled. No GPU has run. There are no results.**

## Done

| Part | State | Where |
|---|---|---|
| BioEmu2 verified | repo `microsoft/bioemu2`, pinned `c87387a6`, API read from source | — |
| Inputs | 234 hexamer + 874 extra systems, all parse through BioEmu2 | `twinkle_bioemu2/generated/`, `generated_extra/` |
| Supplied package | byte-identical to the author's archive, unmodified | `twinkle_bioemu2/` |
| Alignments | **solved.** WT AlphaFold a3m, 7,052 sequences, recovered from Drive; all 13 constructs derived; accepted by `get_msa` | `alignments_src/`, `derive_msas.py` |
| Run plan | 286 conditions, 5 tiers, monomer+dimer only, staged 5/20/50/200 | `run_plan.csv`, `make_plan.py` |
| Mg-only control | 26 systems, Mg without nucleotide | `generated_extra/` set `mg_only` |
| Figure style | **now the manuscript's own** `paper/scripts/style.py` palette, type and rules | `twinkle_analysis/style.py` |
| Reference benchmark | 8E2L, 7T8B, 7T8C: ring geometry, pocket distances, human mapping | `outputs/reference_observables.csv` |
| Analysis code | geometry, QC, sample loading, figures, report | `twinkle_analysis/`, 20 tests pass |
| Colab notebook | GPU sampling, Drive-backed, resumable | `outputs/*.ipynb` |
| Hand-off prompts | tool-agnostic, for Codex/Gemini/human | `PROMPT.md`, `MD_RUNBOOK.md` |

## Not done

- **All sampling.** No structure has been generated. Every figure that needs samples is unwritten.
- **Benchmark.** Seconds per sample and peak memory are unmeasured; this container has no GPU.
- **Clustering, PCA, density maps, contact networks** — need samples.
- **Figures 2–10** of the specification — need samples. Only the three input-validation figures exist.
- **MD.** Systems are built and checked in the manuscript repo; nothing has run. Production is gated on `config/PRODUCTION_APPROVED`, which only you create.
- **Experimental data integration** (Figure 8/9) — the repository is cloned but hydrolysis, unwinding, binding and mass-photometry tables are not yet wired into the analysis.

## Compute used

Zero GPU. CPU only: input generation, parsing, reference geometry, figures, tests.

## Scope note

The manuscript repo's `CLAUDE.md` limits **MD** to WT Apo/ATP/UTP/CTP/dGTP plus ΔZBD, ΔCTT,
Δcap, Δtail. The nine-nucleotide, thirteen-construct matrix in this package is **BioEmu2
only** and was authorised separately in conversation on 28 December 2026. The MD scope is
unchanged.

## Next

1. Open the Colab notebook, attach a GPU, run the single-system cell, record seconds per sample and peak memory.
2. Run tier `1_wt_core` at pilot (18 conditions × 5 draws = 90 structures).
3. Report QC pass rates and denominators before escalating to screening.
