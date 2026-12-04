#!/bin/sh
# Queue 1 (one worker): zero-side curves, then zeta N-sweeps for N*.
cd "$(dirname "$0")/../.." || exit 1
export PYTHONPATH=src
PY=./.venv/bin/python
EXP17_WORKERS=1 $PY experiments/exp17_decomp.py C --N 240
S="$PY experiments/exp17_nsweep.py sweep --spec zeta --nocert --evenonly --ascending --workers 1"
$S --cutoffs 13 --Ns 20 30 40 50 60 70 80 100 120 160 240 320 480 640
$S --cutoffs 20 --Ns 40 60 80 90 100 110 120 140 160 200 240 320 480
$S --cutoffs 30 --Ns 80 120 140 160 180 200 220 240 280 320 400 480 640
$S --cutoffs 40 --Ns 120 160 200 240 260 280 300 320 360 400 480 640
$S --cutoffs 50 --Ns 160 200 250 300 320 340 360 380 400 450 500 600 800
$S --cutoffs 67 --Ns 200 300 360 400 440 480 500 520 540 560 600 640 720 800 960
$S --cutoffs 100 --Ns 250 400 500 600 700 750 800 900 1000 1200
echo QUEUE1 DONE
