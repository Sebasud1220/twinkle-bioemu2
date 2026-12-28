#!/usr/bin/env bash
# One system, two frames, single GPU. This is the measurement that pins down
# peak memory and seconds-per-sample before any allocation is committed.
set -euo pipefail
PKG="${TWINKLE_PKG:?}"; cd "$PKG"
SYS="${1:-WT__ATP__fork}"
/usr/bin/time -v python run.py "$SYS" smoke \
    --checkpoint "$BIOEMU2_CHECKPOINT" \
    --revision   "$BIOEMU2_REVISION" \
    --out        "${TWINKLE_RUNS:-$PKG/runs}" \
    --batch 1 --execute 2>&1 | tee "smoke_${SYS}.log"
python - "$SYS" <<'PY'
import json,sys,glob
for f in sorted(glob.glob(f"runs/{sys.argv[1]}/smoke/*/done.json")):
    d=json.load(open(f))
    print(f"{f}: {d['block_seconds']:.1f}s for {d['settings']['n']} frames "
          f"({d['block_seconds']/d['settings']['n']:.1f}s/sample), "
          f"peak {d['peak_allocated_bytes']/2**30:.1f} GiB on {d['device']}, "
          f"protein_pass {d['protein_pass']}/{d['settings']['n']}")
PY
