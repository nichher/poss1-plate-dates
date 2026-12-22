#!/bin/bash
# r2_run.sh VARIANT : committed scripts, unchanged, on that variant's copy of the repo
D=WORKDIR/work/runs/$1/repo; cd $D; mkdir -p log
for s in 05_nuclear_rerun 06_shadow_test 11_concentration 12_plate_properties 13_kp_year_check 10_strict_date_trace; do nice python3 -I scripts/$s.py > log/$s.log 2>&1; echo "$1 $s exit $?"; done
nice python3 -I scripts/shadow_recheck/run_shadow_recheck.py --no-verify > log/recheck.log 2>&1; echo "$1 recheck exit $?"
