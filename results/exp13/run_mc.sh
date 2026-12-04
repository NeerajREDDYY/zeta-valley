#!/bin/sh
# Experiment 13 Monte Carlo runs (sequential; each uses 5 processes)
cd "$(dirname "$0")/../.."
export PYTHONPATH=src
for job in "gue2000 400" "cue1000 1000" "gue8000 200" "gue500 800" "cue300 1500" "grid16 40" "grid32 40" "grid128 40" "grid256 40"; do
  set -- $job
  ./.venv/bin/python experiments/exp13_montecarlo.py $1 $2 > results/exp13/mc_$1.log 2>&1
done
./.venv/bin/python experiments/exp13_montecarlo.py table > results/exp13/montecarlo.log 2>&1
echo done > results/exp13/mc_all_done.flag
