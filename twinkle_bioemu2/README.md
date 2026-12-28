# Twinkle BioEmu2 • Claude Code package

Extract this folder at the project root. Paste the following into the existing session.

> Read twinkle_bioemu2/TASK.md and execute it. Use the supplied scripts and validated inputs. Reuse our figure style. Keep chat output to key results, files and blockers.

If file transfer is inconvenient, paste PASTE.txt directly instead. No manuscript upload needed. The script prepares compositions, not bound poses. No simulation data are included.

## Commands from this folder

    python build.py --check
    python run.py WT__ATP__fork smoke
    python plot_design.py

The first two are CPU checks. The figure uses Matplotlib. To rebuild generated inputs, run python build.py. To validate the installed BioEmu2 parser, run python build.py --check --parse. Use an isolated Linux GPU environment per Microsoft's pinned revision. Provide a compatible local BioEmu2 checkpoint, a local A3M for each construct, and the checkout commit. On an existing four-GPU allocation, with BIOEMU2_CHECKPOINT and BIOEMU2_REVISION set, use

    torchrun --standalone --nproc-per-node=4 run.py WT__ATP__fork smoke --checkpoint "$BIOEMU2_CHECKPOINT" --revision "$BIOEMU2_REVISION" --execute

For a single GPU replace the torchrun prefix through --nproc-per-node=4 with python. The GPU path is a starter to validate on that host. Use screen then extend for production, passing an identical --out and --batch. Test two smoke frames separately. Only the four 5-draw and four 45-draw blocks count toward the 200 target. One system per process group. Use a shared filesystem, one writer per block. Move an incomplete block aside after confirming its job stopped. Keep raw data, alignments and checkpoints outside Git. Analysis and report generation are Claude's task after validation. No GPU job has run here.

## Provenance

- WT and tagged ΔPrimase sequences and all three C-terminal deletion strings supplied by Sebastian. WT matches [Q96RR1](https://www.uniprot.org/uniprotkb/Q96RR1/entry) positions 32–684. ΔPP follows Colin Hart's Twinkle research paper, section 3.1. Verify the sample identity against plasmid records before publication.
- TWINKLE_manuscript_reorganized_clean.pdf, Methods pp. 3 and 8–9, Table 3, and TWINKLE_supplement_matched_clean_1.pdf, Tables S1–S2 and Figure S22. The 13 constructs comprise nine with at least one experimental readout, including K623A, plus four computational variants. These are not all equally characterized.
- [Microsoft BioEmu2](https://github.com/microsoft/bioemu2), especially MODEL_CARD.md and docs/system.md, docs/msa.md, docs/sampling.md and docs/context-parallel-sampling.md. [PDB chemical components](https://www.rcsb.org/ligand/DTP) for DTP, DGT, DCP, TTP, ATP, GTP, CTP, UTP and MG.
- All 234 compositions and the figure derive from sequences. The figure uses a fallback palette. Reuse exact project colors in palette.json if available. No coordinate files, experimental spreadsheets, model weights or third-party software are bundled.
