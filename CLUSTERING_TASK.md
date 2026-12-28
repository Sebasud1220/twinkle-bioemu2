# Task: conformational clustering, shared PCA and density maps

CPU-only work, doable now, before any sampling exists. Write it against synthetic ensembles
and it will be ready the moment real samples land.

## What to build

A new module `twinkle_analysis/ensembles.py`, plus tests in `tests/test_ensembles.py`.

### 1. Common coordinate system

Matched systems must be comparable, so projections have to share a basis.

- Build the residue set shared by the systems being compared, by **human numbering**, using
  `generated/residue_map.csv`. A residue absent from a construct is absent from the shared
  set — never substituted, never zero-filled.
- Superpose on the manuscript's core: `config/project.py` in the manuscript repository
  defines `CORE` as residues 360–610 **excluding** (415–423), (441–449), (513–518),
  (604–610). Mirror that definition here rather than inventing one.
- Do **global** and **domain-specific** superposition separately, so internal flexibility is
  distinguished from relative domain motion. Domains come from `REGIONS` in
  `twinkle_analysis/style.py`.

### 2. Shared PCA

- Fit the PCA on the **pooled** matched ensembles, then project each condition into that one
  basis. Do not fit a separate PCA per condition and compare the axes; they are not
  comparable.
- Report explained variance per component and keep the components used.
- Identical axes, limits and scaling across every panel of a comparison.

### 3. Density and clustering

- Call the 2-D distributions **conformational-density maps**. Never free-energy landscapes,
  never populations, never thermodynamic weights. No kT, no ΔG axis.
- Choose the cluster count **from the data** — silhouette, gap statistic, or an equivalent —
  and record the criterion, the range searched and the chosen value in the output. Do not
  hardcode k.
- For each cluster emit a **medoid** (an actual sampled structure, not a mean) and write it
  as mmCIF with its source block and frame index.
- Report cluster occupancy as **descriptive sample counts and fractions of draws**, phrased
  as such. These are generative-model draw frequencies, not equilibrium populations.

### 4. Symmetry-aware matching

Chain labels are arbitrary. Before comparing dimer interfaces or contact maps, match chains
geometrically and take the best assignment over permutations. `twinkle_analysis/geometry.py`
already orders ring subunits geometrically — reuse that approach, do not sort by chain letter.

### 5. Contacts and covariance

- Residue–residue contact frequency per condition, and difference matrices against matched WT.
- Structural covariance and a contact network; report standard network metrics.
- Candidate communication paths between the nucleotide pocket, the cap (623–632), the linker
  and the N-terminal domain. Label these **candidate**; they are hypotheses from geometry.

## Constraints

- Seed blocks are the unit of replication. Draws within a block are **not** independent
  replicates and must not be treated as such.
- Absent residues are `NA`, never `0`.
- Keep the experimental panel and the computational-only mutants (L626A, F628A, F621A/F628A,
  F617A/F621A/F628A) separate in every output.
- Figures use `twinkle_analysis/style.py`, which mirrors the manuscript's palette. No grids,
  white background, SVG + PDF + 600 dpi PNG, and a source CSV beside every figure.
- Every figure must refuse to render from synthetic or test data. Follow the manuscript
  repository's rule: publication output reads real samples only.

## Testing without samples

`twinkle_analysis/samples.py` loads a finished block. Write a fixture that fabricates a small
ensemble in that exact shape — a handful of frames, correct topology, correct chain and
residue indexing — and test:

- the shared residue set is the intersection by human numbering, and shrinks correctly for a
  deletion construct;
- PCA projection of the pooled set is reproducible and the axes are shared;
- cluster count selection returns something sane on data with a known number of groups;
- the medoid is an actual frame, not an average;
- chain matching is invariant to relabelling the chains;
- NA propagates and never becomes 0.

Mark the fixture clearly as synthetic. It is for testing only and must never reach a figure.

## Done looks like

`pytest tests/ -q` passes, `ensembles.py` runs end to end on the synthetic fixture, and a
short note in `STATUS.md` records what is implemented and what still needs real samples.
