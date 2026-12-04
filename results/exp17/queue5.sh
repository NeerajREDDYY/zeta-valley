#!/bin/sh
# Queue 5 (one worker): second cut-off at N = 2880 (secant estimate of c*(2880)).
cd "$(dirname "$0")/../.." || exit 1
export PYTHONPATH=src
PY=./.venv/bin/python
$PY experiments/exp17_nsweep.py sweep --spec dh --cutoffs 7643/250 --Ns 2880 --nocert --evenonly --ascending --workers 1
echo QUEUE5 DONE
