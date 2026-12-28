#!/usr/bin/env bash
# One command: revalidate inputs, rebuild every derived table, figure and the report.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PKG="${TWINKLE_PKG:-$ROOT/twinkle_bioemu2}"
# in the author's working tree the package sits outside this folder
[ -f "$PKG/build.py" ] || PKG=/home/user/twinkle_upload/twinkle_bioemu2
PY="${PYTHON:-$ROOT/.venv/bin/python}"; [ -x "$PY" ] || PY=python
export TWINKLE_PKG="$PKG"
cd "$PKG"  && "$PY" -I build.py --check --parse
cd "$ROOT" && "$PY" -I token_counts.py > token_counts.csv
"$PY" build_extra.py --parse
[ -s "$ROOT/refs/8E2L.cif" ] || bash "$ROOT/scripts/05_fetch_refs.sh"
"$PY" twinkle_analysis/refbench.py > /dev/null
"$PY" twinkle_analysis/figures.py  > /dev/null
"$PY" -m pytest tests/ -q
"$PY" twinkle_analysis/report.py
