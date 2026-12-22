#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd -P)
cd "$root"
if [[ ${1:-} == --list ]]; then
  printf '%s\n' 0[1-6]-*/*.i
  exit 0
fi
: "${MOOSE_DIR:?Set MOOSE_DIR to the MOOSE checkout used to build Phase Field}"
exe=$(cd "$MOOSE_DIR/modules/phase_field" && pwd -P)/phase_field-opt
[[ -x "$exe" ]] || { echo "Build phase_field-opt first" >&2; exit 1; }
if [[ ${1:-} == --check-all ]]; then
  for f in 0[1-6]-*/*.i; do
    echo "Checking $f"
    "$exe" -i "$root/$f" --check-input
  done
  exit 0
fi
input=${1:-}
[[ "$input" =~ ^0[1-6]-[a-zA-Z0-9-]+/[a-zA-Z0-9_]+\.i$ && -f "$input" ]] || {
  echo "Usage: bash scripts/run.sh <listed input> [MOOSE options]. See --list or --check-all." >&2
  exit 2
}
shift
mkdir -p "$root/runs"
dir=$(mktemp -d "$root/runs/$(basename "$input" .i).XXXXXXXX")
cd "$dir"
printf 'Working directory: %s\n' "$dir"
exec "$exe" -i "$root/$input" "$@"
