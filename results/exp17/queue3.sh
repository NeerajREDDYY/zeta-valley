#!/bin/sh
# Queue 3 (one worker): eigenvalue-only N-sweeps of the Davenport-Heilbronn matrix near the sign change.
cd "$(dirname "$0")/../.." || exit 1
export PYTHONPATH=src
PY=./.venv/bin/python
S="$PY experiments/exp17_nsweep.py sweep --spec dh --nocert --evenonly --ascending --workers 1"
$S --cutoffs 121/4 123/4 --Ns 80 90 100 140 160 180 200 280 320 360 400 480 560 640 720 800 960 1120 1280 1440
$S --cutoffs 30 61/2 --Ns 80 160 320 480 640 960 1280
$S --cutoffs 61/2 --Ns 1920
$S --cutoffs 3057/100 --Ns 240 480 960 1440
echo QUEUE3 DONE
