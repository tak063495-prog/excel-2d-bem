#!/bin/sh
# usage: run_jobs.sh JOBFILE NPAR  (each line: CASE SOURCE SHAPE TENSION); logs d2-...log
cat "$1" | xargs -P "$2" -L 1 sh -c 'env -u MOUTH -u PIVOT timeout 1800 python -u run_d2_dd.py "$0" "$1" "$2" "$3" > "d2-$0-$1-$2-$3.log" 2>&1'
