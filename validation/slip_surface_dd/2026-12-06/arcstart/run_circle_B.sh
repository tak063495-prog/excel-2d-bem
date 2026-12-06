#!/bin/sh
# arcstart: re-run the 4 circle cases x chords 0.25/0.125/0.0625 (arc-length, mc_cap) with fix B (SEC_CAP=neg), 4 at a time.
# Case1 0.25 B is already in box-runs/Case1/ch0.25-arclength-fixB.
cd "$(dirname "$0")/.."
xargs -P 4 -L 1 sh -c 'SEC_CAP=neg GRAVITY_WORKERS=2 sh arcstart/run_d2_box.sh $0 $1 arclength 1 fixB' < arcstart/jobs-circle-B.txt
