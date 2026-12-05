#!/usr/bin/env bash
# Item 7 regressions for 2026-12-05b, run in a detached scratch worktree of the same commit so the
# 2026-12-05 evidence is not overwritten. Usage (repo root): bash validation/slip_surface_dd/2026-12-05b/run_regressions_b.sh <scratch-worktree>
set -uo pipefail
repo="$PWD"; wt="$1"; out="$repo/validation/slip_surface_dd/2026-12-05b/regression"; mkdir -p "$out"
py="$repo/.venv/bin/python"
cd "$wt"
export PYTHONPATH="$wt/source/elastic_bem_unified" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
v=validation/slip_surface_dd/2026-12-05
PYTHON="$py" bash "$v/run_regressions.sh" 2>&1 | tee "$out/regressions-P0-P1-P7.log"
cp "$v"/regression-verify_*.log "$v"/regression-verify_*.json "$out/" 2>/dev/null
"$py" "$v/verify_srm_acceptance_v2.py" 2>&1 | tee "$out/pr16-judge.log"; cp "$v/srm_acceptance_v2/regression.json" "$out/pr16-judge-regression.json"
"$py" "$v/test_search.py" -v 2>&1 | tee "$out/test_search.log"
"$py" "$v/test_contact.py" 2>&1 | tee "$out/test_contact.log"
"$py" validation/slip_surface_dd/2026-12-05b/test_b.py -v 2>&1 | tee "$out/test_b.log"
echo DONE
