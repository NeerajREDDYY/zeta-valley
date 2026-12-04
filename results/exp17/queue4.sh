#!/bin/sh
# Queue 4 (one worker): zeta at c = 12, 14 for larger N; DH at N = 2880 as a test of the extrapolation.
cd "$(dirname "$0")/../.." || exit 1
export PYTHONPATH=src
PY=./.venv/bin/python
$PY experiments/exp17_nsweep.py sweep --spec zeta --cutoffs 12 14 --Ns 60 80 100 120 160 240 480 640 --nocert --evenonly --ascending --workers 1
$PY experiments/exp17_nsweep.py sweep --spec dh --cutoffs 3057/100 --Ns 2880 --nocert --evenonly --ascending --workers 1
$PY experiments/exp17_nsweep.py sweep --spec dh --cutoffs 61/2 --Ns 2880 --nocert --evenonly --ascending --workers 1
echo QUEUE4 DONE
