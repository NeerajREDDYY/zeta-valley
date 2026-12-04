#!/bin/sh
# Queue 6 (one worker): two more sizes for the zeta sweep at c = 100, to narrow the bracket of N*.
cd "$(dirname "$0")/../.." || exit 1
export PYTHONPATH=src
PY=./.venv/bin/python
$PY experiments/exp17_nsweep.py sweep --spec zeta --nocert --evenonly --ascending --workers 1 --cutoffs 100 --Ns 950 850
echo QUEUE6 DONE
