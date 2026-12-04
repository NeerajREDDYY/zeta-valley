#!/bin/sh
# Queue 2 (one worker): large cut-offs at several matrix sizes (certified), DH inertia counts.
cd "$(dirname "$0")/../.." || exit 1
export PYTHONPATH=src
PY=./.venv/bin/python
S="$PY experiments/exp17_nsweep.py sweep --ascending --workers 1"
I="$PY experiments/exp17_nsweep.py inertia --ascending --workers 1"
$S --spec chi3 --cutoffs 60 --Ns 120 240 480
$S --spec chi5 --cutoffs 60 --Ns 120 240 480
$I --spec dh --cutoffs 100 200 --Ns 120 240 480
$S --spec chi3 --cutoffs 100 --Ns 120 240 480
$S --spec chi4 --cutoffs 100 --Ns 120 240 480
$S --spec chi5 --cutoffs 100 150 --Ns 120 240 480
$I --spec dh --cutoffs 100 200 --Ns 960
$S --spec chi3 --cutoffs 100 --Ns 960
$S --spec chi5 --cutoffs 150 --Ns 960
$PY experiments/exp17_nsweep.py sweep --spec dh --cutoffs 61/2 30 --Ns 2880 --nocert --evenonly --ascending --workers 1
echo QUEUE2 DONE
