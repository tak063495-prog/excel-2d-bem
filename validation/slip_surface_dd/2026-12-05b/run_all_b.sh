#!/usr/bin/env bash
# Reproduce the 2026-12-05b evidence from the repository root (see README.md).
set -uo pipefail
v=validation/slip_surface_dd/2026-12-05b
export PYTHONPATH="$PWD/source/elastic_bem_unified" OPENBLAS_NUM_THREADS=1 DD_WORKERS=${DD_WORKERS:-6}
python "$v/test_b.py" -v                                     2>&1 | tee "$v/b-unit.log"
python -u "$v/run_b1_search.py" slope-sweep                  2>&1 | tee "$v/b1-slope-sweep.log"            # 3-point rule (as V1)
python -u "$v/run_b1_search.py" slope-sweep --composite      2>&1 | tee "$v/b1-slope-sweep-composite.log"
python -u "$v/run_b1_search.py" slope-refine --composite     2>&1 | tee "$v/b1-slope-refine-composite.log"
python -u "$v/run_b1_search.py" footing-refine --composite   2>&1 | tee "$v/b4-footing-refine-composite.log"
python -u "$v/run_b1_search.py" footing-sweep --composite    2>&1 | tee "$v/b4-footing-sweep-composite.log"
python -u "$v/run_b2_case3.py"                               2>&1 | tee "$v/b2-case3-ranges.log"
OPENBLAS_NUM_THREADS=3 BLAS_THREADS=3 python -u "$v/run_b3_contact.py" --cases 2,0,1,3 2>&1 | tee "$v/b3-contact-residual.log"
OPENBLAS_NUM_THREADS=3 BLAS_THREADS=3 python -u "$v/run_b3_contact.py" --cases 2,0 --extra 2>&1 | tee -a "$v/b3-contact-residual.log"
OPENBLAS_NUM_THREADS=3 python -u "$v/run_b5_v5v6.py" --spacing 0.5 --end-spacing 0.0625 2>&1 | tee "$v/b5-v5-v6.log"
python "$v/plot_b.py"
