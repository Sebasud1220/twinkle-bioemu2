#!/usr/bin/env bash
# Fetch the BioEmu2 checkpoint onto the GPU host. Model weights stay outside Git.
set -euo pipefail
DEST="${BIOEMU2_CHECKPOINT_DIR:?set BIOEMU2_CHECKPOINT_DIR, outside the repo}"
mkdir -p "$DEST"
hf download microsoft/bioemu2 --include "checkpoints/bioemu2-preview/*" --local-dir "$DEST"
echo "export BIOEMU2_CHECKPOINT=$DEST/checkpoints/bioemu2-preview/checkpoint.ckpt"
