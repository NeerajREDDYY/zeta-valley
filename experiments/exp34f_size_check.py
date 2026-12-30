"""Experiment 34f: windows of the Davenport-Heilbronn function again at a larger matrix (size check, F34.8).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34f_size_check.py go 21 450

Same runs as "exp34_dh_bends.py run"; the other mode word keeps these extra jobs out of the count of the job queue.
Data: results/exp34/char_bends_dh_k<k>_N<N>.json.  Reading: experiments/exp34e_blaw.py old (column P_a).
"""
import sys

import exp34_dh_bends as dh

if __name__ == "__main__":
    dh.run(int(sys.argv[2]), int(sys.argv[3]))
