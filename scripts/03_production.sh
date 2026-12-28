#!/usr/bin/env bash
# Screen (4 blocks of 5) then extend (4 blocks of 45) across the manifest.
# One system per process; run.py resumes completed blocks and refuses to mix settings.
# Single GPU per system: at ~4.2k tokens the published B200 curves show context
# parallelism buys capacity, not throughput, so parallelise over systems instead.
set -euo pipefail
PKG="${TWINKLE_PKG:?}"; cd "$PKG"
STAGE="${1:?screen|extend}"
GPUS="${GPUS:-$(nvidia-smi -L | wc -l)}"
BATCH="${BATCH:-1}"
mapfile -t SYSTEMS < <(python -I - <<'PY'
import csv
for r in csv.DictReader(open('generated/conditions.csv')):
    print(r['system'])
PY
)
printf '%s\n' "${SYSTEMS[@]}" | xargs -P "$GPUS" -I{} bash -c '
  i=$(( ${RANDOM} % '"$GPUS"' ))
  CUDA_VISIBLE_DEVICES=$(( $$ % '"$GPUS"' )) \
  python run.py "$1" '"$STAGE"' \
      --checkpoint "$BIOEMU2_CHECKPOINT" --revision "$BIOEMU2_REVISION" \
      --out "${TWINKLE_RUNS:-'"$PKG"'/runs}" --batch '"$BATCH"' --execute \
      >> "logs/$1.'"$STAGE"'.log" 2>&1 || echo "FAILED $1" >> logs/failures.txt
' _ {}
