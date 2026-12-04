#!/bin/zsh
# Experiment 12 job queue 4 (4 threads): drift scripts again, now with the 100,000-zero valley of Experiment 7
cd "$(dirname "$0")/../.."
export NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 PYTHONPATH=src
./.venv/bin/python experiments/exp12e_kapitza.py > results/exp12/kapitza.log 2>&1
./.venv/bin/python experiments/exp12d_drift.py analyse > results/exp12/drift.log 2>&1
echo QUEUE4 DONE >> results/exp12/drift.log
