#!/bin/zsh
# Experiment 12 job queue 2 (4 threads). Starts when queue 1 has finished.
cd "$(dirname "$0")/../.."
export NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 PYTHONPATH=src
while ! grep -q "QUEUE1 DONE" results/exp12/orders.log; do /bin/sleep 20; done
PY=./.venv/bin/python
for job in "zeros 500" "zeros 1000" "zeros 2000" "zeros 5000" "zeros 10000" "zeros 20000" "transplant 500" "transplant 2000" "transplant 10000" "picket 500" "picket 2000" "picket 10000" \
           "gue 500" "gue 2000" "gue 10000" "gue 500 split" "gue 2000 split" "gue 10000 split"; do
  $PY experiments/exp12b_residual.py ${=job} >> results/exp12/residual.log 2>&1
done
echo STAGE1 DONE >> results/exp12/residual.log
$PY experiments/exp12b_residual.py zeros 50000 >> results/exp12/residual.log 2>&1
$PY experiments/exp12c_bumps.py 50000 > results/exp12/bumps.log 2>&1
$PY experiments/exp12d_drift.py build >> results/exp12/drift_build.log 2>&1
$PY experiments/exp12d_drift.py analyse > results/exp12/drift.log 2>&1
# reruns of the small order-by-order cases with the final version of the script
for job in "zeros 500" "zeros 1000" "zeros 2000" "transplant 500" "transplant 2000" "guefast 500" "guefast 1000" "guefast 2000"; do
  $PY experiments/exp12a_orders.py ${=job} >> results/exp12/orders_rerun.log 2>&1
done
$PY experiments/exp12b_residual.py transplant 50000 >> results/exp12/residual.log 2>&1
$PY experiments/exp12a_orders.py zeros 10000 >> results/exp12/orders.log 2>&1
$PY experiments/exp12a_orders.py guefast 10000 >> results/exp12/orders.log 2>&1
echo QUEUE2 DONE >> results/exp12/residual.log
