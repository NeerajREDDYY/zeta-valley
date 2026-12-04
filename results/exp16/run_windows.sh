#!/bin/sh
# Experiment 16: prime-sum estimates for the large windows (4 threads)
cd "$(dirname "$0")/../.."
export PYTHONPATH=src:experiments NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=1
./.venv/bin/python experiments/exp16_window.py 1e6 10000 1e6_a 1e4,1e6 32
./.venv/bin/python experiments/exp16_window.py 1e10 2000 1e10 1e4,1e6,1e7,1e8 32
./.venv/bin/python experiments/exp16_window.py 1e6 10000 1e6_b 1e8 32
echo all done
