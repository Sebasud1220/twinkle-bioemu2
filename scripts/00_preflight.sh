#!/usr/bin/env bash
# Verify a GPU host before spending allocation. Prints a PASS/FAIL line per check.
set -uo pipefail
PKG="${TWINKLE_PKG:-$(cd "$(dirname "$0")/.." && pwd)/twinkle_bioemu2}"
[ -f "$PKG/build.py" ] || { echo "set TWINKLE_PKG to the twinkle_bioemu2 folder"; exit 1; }
# setup.sh writes the alignments at the repository root, keeping twinkle_bioemu2/ unmodified
ALN="${TWINKLE_ALIGNMENTS:-$(cd "$(dirname "$0")/.." && pwd)/alignments}"
ok(){ printf 'PASS  %s\n' "$1"; }; bad(){ printf 'FAIL  %s\n' "$1"; FAILED=1; }
FAILED=0
[[ "$(uname -s)" == Linux ]] && ok "Linux host" || bad "Linux host required"
command -v nvidia-smi >/dev/null && ok "nvidia-smi present" || bad "no nvidia-smi"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null | sed 's/^/      GPU: /'
python -c "import torch;assert torch.cuda.is_available()" 2>/dev/null \
  && ok "torch sees CUDA ($(python -c 'import torch;print(torch.__version__)'))" || bad "torch/CUDA unavailable"
python -c "import bioemu2" 2>/dev/null && ok "bioemu2 importable" || bad "bioemu2 not installed"
[[ -n "${BIOEMU2_REVISION:-}" ]] && ok "BIOEMU2_REVISION=$BIOEMU2_REVISION" || bad "BIOEMU2_REVISION unset"
[[ -f "${BIOEMU2_CHECKPOINT:-/nonexistent}" ]] && ok "checkpoint file present" || bad "BIOEMU2_CHECKPOINT missing"
# Local MSAs: run.py refuses --execute without one A3M per construct.
miss=0
for f in "$PKG"/generated/fasta/*.fasta; do
  c=$(basename "$f" .fasta)
  [[ -s "$ALN/$c.a3m" ]] || { miss=$((miss+1)); echo "      missing alignments/$c.a3m"; }
done
[[ $miss -eq 0 ]] && ok "13 local A3M alignments present" || bad "$miss local A3M alignments missing"
python -I "$PKG/build.py" --check --parse >/dev/null 2>&1 \
  && ok "234 systems parse with installed bioemu2" || bad "system parse failed"
df -BG --output=avail "$PKG" | tail -1 | sed 's/^/      free disk: /'
exit $FAILED
