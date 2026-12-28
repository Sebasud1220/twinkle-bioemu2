#!/usr/bin/env bash
# Only if 02_smoke.sh dies with CUDA OOM at batch 1. run.py requires world size 1
# or a square grid of at least 4, so the smallest fallback is 2x2.
set -euo pipefail
PKG="${TWINKLE_PKG:?}"; cd "$PKG"
torchrun --standalone --nproc-per-node=4 run.py "${1:-WT__ATP__fork}" smoke \
    --checkpoint "$BIOEMU2_CHECKPOINT" --revision "$BIOEMU2_REVISION" \
    --out "${TWINKLE_RUNS:-$PKG/runs}" --batch 1 --execute
