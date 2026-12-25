#!/bin/zsh
# Edge task 2: all runs of edge2_family.py behind writeup/phase3_edge2.md, one after the other (never two at a time).
# Run from the project root:   zsh results/exp25_theory/edge2_run_all.sh [log folder]
# Before every job the memory check must print OK (tools/memcheck.py 1).  Each job: below 1 GB, below 10 minutes.
# Only stored states are read; no eigenvalue run is made.
cd . || exit 1
LOG=${1:-results/exp25_theory}
T=results/exp24/theory_helper
S5="$T/extraN_c5_N120.json,$T/extraN_c5_N240.json,$T/extraN_c5_N960.json"
S8="$T/extraN_c8_N120.json,$T/extraN_c8_N240.json,$T/extraN_c8_N960.json"
S13="$T/extraN_c13_N120.json,$T/extraN_c13_N240.json,results/exp25/runs/c13_N480.json,$T/extraN_c13_N960.json"
S20="$T/extraN_c20_N240.json,results/exp25/runs/c20_N480.json,$T/extraN_c20_N960.json"
M5=$T/extraN_c5_N1920.json; M8=$T/extraN_c8_N1920.json; M13=$T/extraN_c13_N1920.json; M20=results/exp25/runs/c20_N1920.json
run() {   # run c J tag mu-list states main [NAME=value ...]
  local c=$1 J=$2 tag=$3 mu=$4 st=$5 main=$6; shift 6
  /usr/bin/python3 tools/memcheck.py 1 || { echo "memory check failed before c=$c $tag"; exit 1; }
  env E2_JMAX=$J E2_TAG=$tag E2_MU=$mu E2_STATES=$st "$@" PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge2_family.py $c $main > $LOG/edge2_run_c${c}${tag}.log 2>&1
  echo "c=$c J=$J tag=$tag exit $? : $(grep -E "^total time" $LOG/edge2_run_c${c}${tag}.log)"
}
ALL="0.3,0.1,0.03,0.01,0.003"
# 1. reference runs (untagged output files): smooth members up to about psi_(4c+12)
run 20 45 "" $ALL $S20 $M20
run 13 31 "" $ALL $S13 $M13
run 8 19 "" $ALL $S8 $M8
run 5 13 "" $ALL $S5 $M5
# 2. the number of smooth members
for J in 7 19; do run 5 $J _J$J 0.03 "" $M5; done
for J in 7 13 25; do run 8 $J _J$J 0.03 "" $M8; done
for J in 7 13 19 25; do run 13 $J _J$J 0.03 "" $M13; done
for J in 7 13 19 25 31 37; do run 20 $J _J$J 0.03 "" $M20; done
# 3. the centres of the new members (coarser and finer), with the reference number of smooth members
run 5 13 _coarse 0.03 "" $M5 E2_DPHI_MAIN=1.0 E2_DPHI_SIDE=2.0
run 5 13 _fine 0.03 "" $M5 E2_DPHI_MAIN=0.25 E2_DPHI_SIDE=0.5
run 8 19 _coarse 0.03 "" $M8 E2_DPHI_MAIN=1.0 E2_DPHI_SIDE=2.0
run 8 19 _fine 0.03 "" $M8 E2_DPHI_MAIN=0.25 E2_DPHI_SIDE=0.5
run 13 31 _coarse 0.03 "" $M13 E2_DPHI_MAIN=1.0 E2_DPHI_SIDE=2.0
run 13 31 _fine 0.03 "" $M13 E2_DPHI_MAIN=0.35 E2_DPHI_SIDE=0.7
run 20 45 _coarse 0.03 "" $M20 E2_DPHI_MAIN=1.0 E2_DPHI_SIDE=2.0
run 20 45 _mainfine 0.03 "" $M20 E2_DPHI_MAIN=0.3 E2_DPHI_SIDE=1.3
run 20 45 _xlow 0.03 "" $M20 E2_XLOW=0.7 E2_DPHI_SIDE=1.3
# 4. the zeros deep in the valley left out (as in edge_family.py), to show that they do not matter
run 20 45 _nolow 0.03 "" $M20 E2_LOWZ=0
echo "all done"
