#!/usr/bin/env bash
# Reproduce every generated input. Idempotent; safe to rerun.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
PY="${PYTHON:-python}"
cd "$ROOT/twinkle_bioemu2"
"$PY" -I build.py                       # 234 hexamer systems
"$PY" -I build.py --check               # regenerates and compares byte-for-byte
cd "$ROOT"
"$PY" -I build_extra.py                 # 874 extra systems incl. the Mg-only control
"$PY" -I derive_msas.py alignments_src/WT_af3_unpaired.a3m --out alignments
"$PY" -I make_plan.py                   # run_plan.csv, 286 conditions
# token_counts needs BioEmu2's structure builder; setup must still finish without it.
if "$PY" -c 'import bioemu2' >/dev/null 2>&1; then
  "$PY" -I token_counts.py > token_counts.csv
else
  echo "token_counts.py: skipped, bioemu2 not installed yet. Rerun setup.sh after installing it."
fi
bash scripts/05_fetch_refs.sh                # 8E2L, 7T8B, 7T8C from RCSB (public)
echo
echo "Ready. Next:  $PY -I run_pilot.py --dry-run --tier 1_wt_core"
