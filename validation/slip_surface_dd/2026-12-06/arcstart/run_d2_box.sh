#!/bin/sh
# arcstart: box equivalent of pc/run_d2_pc.ps1 (same env as dense_reference/run_case.sh) -> arcstart/box-runs/<Case>/ch<chord>-<control>-<tag>/
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
CASE=$1; CH=$2; CTL=${3:-arclength}; TH=${4:-1}; TAG=${5:-fix}   # env SEC_CAP=ratio(default)/neg/off
case $CASE in Case3) SRC=k0-A-local-shear ;; *) SRC=b1-refined ;; esac
OUTD="$HERE/box-runs/$CASE/ch$CH-$CTL-$TAG"
if [ -e "$OUTD/d2.json" ]; then echo exists; exit 1; fi
mkdir -p "$OUTD"; git -C "$HERE" rev-parse HEAD > "$OUTD/commit.txt"
cd "$HERE/../d"
date '+start %Y-%m-%d %H:%M:%S %Z' > "$OUTD/run.log"
env -u PIVOT_MARCH -u INTERFACE_SPACING PYTHONPATH=/workspace/excel-2d-bem-arcstart-wt-20261206/source/elastic_bem_unified \
  OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH SPACING=0.25 END_SPACING=0.0625 GRADING=0.5 CHORD=$CH CONTROL=$CTL GRAVITY_WORKERS=${GRAVITY_WORKERS:-1} \
  PLATEAU_TOL=1e-9 MECH=1 MAX_STEPS=${MAX_STEPS:-600} THREADS=$TH DUMP_DIR="$OUTD" \
  /workspace/excel-2d-bem-dd-v2-20261205/.venv/bin/python3 -u run_d2_dd.py "$CASE" "$SRC" circle mc_cap "$OUTD/d2.json" >> "$OUTD/run.log" 2>&1
date '+end %Y-%m-%d %H:%M:%S %Z' >> "$OUTD/run.log"
