#!/bin/sh
# FMM 化の照合基準（Dense）: 1 case x 1 chord in one command.
# usage: sh run_case.sh CASE CHORD [THREADS]     e.g. sh run_case.sh Case1 0.03125
# env CONTROL=mean (default; mean-slip displacement control after the first load step) | arclength,
#     GRAVITY_WORKERS (default 1; forked processes for the gravity load vector, bit-identical results)
# Fixed: shape=circle (least-squares circle, entry/exit fixed, d1-fit-lines.json), tension=mc_cap,
# BEM spacing 0.25 m, end spacing 0.0625 m, grading 0.5, follow2 as in run_d2_dd.py, PLATEAU_TOL 1e-9, MECH 1.
# Output: <CASE>/ch<CHORD>-<CONTROL>/ (d2.json, meta.json, steps.csv, nodes_mechanism.csv, nodes_final.csv, steps_nodes.npz, run.log, commit.txt)
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
CASE=$1; CH=$2; TH=${3:-1}
case $CASE in Case3) SRC=k0-A-local-shear ;; *) SRC=b1-refined ;; esac
CTL=${CONTROL:-mean}
OUTD="$HERE/$CASE/ch$CH-$CTL"
if [ -e "$OUTD/d2.json" ]; then echo "$OUTD/d2.json exists (data is never overwritten)"; exit 1; fi
mkdir -p "$OUTD"
git -C "$HERE" rev-parse HEAD > "$OUTD/commit.txt"
git -C "$HERE" status --short -- "$HERE/../d/run_d2_dd.py" >> "$OUTD/commit.txt"
cd "$HERE/../d"
date '+start %Y-%m-%d %H:%M:%S %Z' > "$OUTD/run.log"
env -u PIVOT_MARCH -u INTERFACE_SPACING SPACING=0.25 END_SPACING=0.0625 GRADING=0.5 CHORD=$CH CONTROL=$CTL GRAVITY_WORKERS=${GRAVITY_WORKERS:-1} PLATEAU_TOL=1e-9 MECH=1 \
  MAX_STEPS=${MAX_STEPS:-600} THREADS=$TH DUMP_DIR="$OUTD" \
  python3 -u run_d2_dd.py "$CASE" "$SRC" circle mc_cap "$OUTD/d2.json" >> "$OUTD/run.log" 2>&1
date '+end %Y-%m-%d %H:%M:%S %Z' >> "$OUTD/run.log"
