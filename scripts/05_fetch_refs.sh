#!/usr/bin/env bash
# The three experimental references used by refbench.py. Public PDB entries.
set -euo pipefail
DEST="$(cd "$(dirname "$0")/.." && pwd)/refs"; mkdir -p "$DEST"
for id in 8E2L 7T8B 7T8C; do
  [[ -s "$DEST/$id.cif" ]] || curl -sL "https://files.rcsb.org/download/$id.cif" -o "$DEST/$id.cif"
  echo "$id.cif $(stat -c%s "$DEST/$id.cif") bytes"
done
