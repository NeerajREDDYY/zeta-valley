#!/bin/sh
# all the analysis steps of experiment 15, in order (after the zero lists and the prime-sum tests exist)
export NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 PYTHONPATH=src
P=./.venv/bin/python
$P experiments/exp15_reference_curve.py > results/exp15/reference_curve.log 2>&1
$P experiments/exp15_check_exp6.py > results/exp15/check_exp6.log 2>&1
$P experiments/exp15_analysis.py > results/exp15/analysis.log 2>&1
$P experiments/exp15_gram.py > results/exp15/gram.log 2>&1
$P experiments/exp15_mechanism.py > results/exp15/mechanism.log 2>&1
$P experiments/exp15_tables.py > /dev/null 2>&1
$P experiments/exp15_paper_table.py > results/exp15/paper_table.log 2>&1
$P experiments/exp15_figures.py
