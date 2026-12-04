#!/bin/zsh
# Experiment 12 job queue 1 (4 threads): order-by-order runs
cd "$(dirname "$0")/../.."
export NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 PYTHONPATH=src
for job in "zeros 500" "zeros 1000" "zeros 2000" "transplant 500" "transplant 2000" "guefast 500" "guefast 1000" "guefast 2000" "zeros 5000" "transplant 5000" "guefast 5000"; do
  ./.venv/bin/python experiments/exp12a_orders.py ${=job} >> results/exp12/orders.log 2>&1
done
echo QUEUE1 DONE >> results/exp12/orders.log
