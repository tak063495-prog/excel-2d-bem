#!/usr/bin/env bash
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd -- "$here/../../.." && pwd)"
python="$(command -v "${PYTHON:-python3}")"
scratch="$(mktemp -d)"
mkdir -p "$scratch/source"
cp -a "$repo/source/elastic_bem_unified" "$scratch/source/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export GIT_DIR="$repo/.git" GIT_WORK_TREE="$repo"
solver="$scratch/source/elastic_bem_unified"
status=0
for script in verify_phase0 verify_gravity verify_source_fmm; do
    if "$python" -u "$solver/$script.py" > "$here/regression-$script.log" 2>&1; then
        printf '%s PASS\n' "$script"
    else
        printf '%s exit=%s\n' "$script" "$?"
        status=1
    fi
done
printf 'Machine-readable reports are under %s/validation/elastoplastic\n' "$scratch"
exit "$status"
