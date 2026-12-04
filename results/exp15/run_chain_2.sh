#!/bin/sh
# second chain of zero computations (3 processes). Waits for chi7c_a from the first chain, stops that chain, then runs.
export NUMBA_NUM_THREADS=3 OMP_NUM_THREADS=3 PYTHONPATH=src
P=./.venv/bin/python
while [ ! -f results/exp15/zeros/chi7c_a.npz ]; do /bin/sleep 5; done
pkill -f run_zeros_1.sh
pkill -f "exp15_zeros.py chi7c_b"
/bin/sleep 2
$P experiments/exp15_zeros_family.py q1000 3
$P experiments/exp15_zeros_family.py q100000 3
$P experiments/exp15_degree2.py delta 450 3 1e6
$P experiments/exp15_zeros_family.py q100 3
$P experiments/exp15_zeros_family.py q10000 3
$P experiments/exp15_zeros.py chi4 4 3 0 10000 3
$P experiments/exp15_zeros.py chi5 5 4 0 10000 3
$P experiments/exp15_zeros.py chi7c_b 7 4 0 10000 3
$P experiments/exp15_degree2.py e11 300 3 1e6
