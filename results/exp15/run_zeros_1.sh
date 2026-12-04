#!/bin/sh
# zeros for the data sets of experiment 15 (parts 1 and 3). Run from the project root.
# (first started with 4 processes: chi3 and chi5c_a were made that way; restarted with 3 processes)
export NUMBA_NUM_THREADS=3 OMP_NUM_THREADS=3 PYTHONPATH=src
P=./.venv/bin/python
$P experiments/exp15_zeros.py chi3 3 2 0 20000 3
$P experiments/exp15_zeros.py chi5c_a 5 2 0 10000 3
$P experiments/exp15_zeros.py chi5c_b 5 3 0 10000 3
$P experiments/exp15_zeros.py chi7c_a 7 2 0 10000 3
$P experiments/exp15_zeros.py chi7c_b 7 4 0 10000 3
$P experiments/exp15_zeros.py chi4 4 3 0 20000 3
$P experiments/exp15_zeros.py chi5 5 4 0 20000 3
