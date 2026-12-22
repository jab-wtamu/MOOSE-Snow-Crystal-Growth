#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd -P)
: "${MOOSE_DIR:?Set MOOSE_DIR to a dedicated MOOSE checkout}"
app=$(cd "$MOOSE_DIR/modules/phase_field" && pwd -P)
export MOOSE_DIR=$(cd "$app/../.." && pwd -P)
[[ -f "$app/Makefile" ]] || { echo "Missing Phase Field Makefile" >&2; exit 1; }
threads=${BUILD_THREADS:-2}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid BUILD_THREADS" >&2; exit 1; }
cd "$root"
files=(include/{kernels,materials}/*.h src/{kernels,materials}/*.C)
for f in "${files[@]}"; do
  dest="$app/$f"
  if [[ -L "$dest" ]] || { [[ -e "$dest" ]] && ! cmp -s "$f" "$dest"; }; then
    echo "Refusing to replace $dest. Use a clean checkout." >&2
    exit 1
  fi
done
for f in "${files[@]}"; do
  mkdir -p "$app/$(dirname "$f")"
  if [[ ! -e "$app/$f" ]]; then cp -n "$f" "$app/$f"; fi
  cmp -s "$f" "$app/$f" || exit 1
done
make -C "$app" -j"$threads" METHOD=opt
test -x "$app/phase_field-opt"
printf 'Built %s\n' "$app/phase_field-opt"
