#!/bin/sh
# Experiment 16: random-matrix predictions and all analyses (at most 4 processes / threads)
cd "$(dirname "$0")/../.."
export PYTHONPATH=src:experiments OMP_NUM_THREADS=1
./.venv/bin/python experiments/exp16_rmt.py 240 4 > results/exp16/rmt.log 2>&1
NUMBA_NUM_THREADS=4 ./.venv/bin/python experiments/exp16_collapse.py > results/exp16/collapse.log 2>&1
NUMBA_NUM_THREADS=4 ./.venv/bin/python experiments/exp16_shapes.py > results/exp16/shapes.log 2>&1
NUMBA_NUM_THREADS=4 ./.venv/bin/python experiments/exp16_pole.py > results/exp16/pole.log 2>&1
NUMBA_NUM_THREADS=4 ./.venv/bin/python experiments/exp16_lfun.py > results/exp16/lfunctions.log 2>&1
echo all done > results/exp16/analysis_done.flag
