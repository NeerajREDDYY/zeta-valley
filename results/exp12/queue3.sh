#!/bin/zsh
# Experiment 12 job queue 3 (4 threads): reruns of the transplant with the count-offset reference, then the summary
cd "$(dirname "$0")/../.."
export NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 PYTHONPATH=src
while ! grep -q "QUEUE2 DONE" results/exp12/residual.log 2>/dev/null; do /bin/sleep 10; done
for n in 500 2000 10000; do
  ./.venv/bin/python experiments/exp12b_residual.py transplant $n >> results/exp12/residual_rerun.log 2>&1
done
./.venv/bin/python experiments/exp12a_orders.py transplant 5000 >> results/exp12/orders_rerun.log 2>&1
echo QUEUE3 DONE >> results/exp12/residual_rerun.log
