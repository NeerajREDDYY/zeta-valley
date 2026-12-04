#!/bin/sh
# third chain, one process: the real characters mod 4 and mod 5 up to height 10000, then their prime-sum tests
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src
P=./.venv/bin/python
$P experiments/exp15_zeros.py chi4 4 3 0 10000 1
$P experiments/exp15_primetest.py chi4
$P experiments/exp15_zeros.py chi5 5 4 0 10000 1
$P experiments/exp15_primetest.py chi5
