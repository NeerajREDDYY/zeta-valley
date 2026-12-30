"""Experiment 34f: windows of the Davenport-Heilbronn function again at a larger matrix (size check, F34.8).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34f_size_check.py go 21 450
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34f_size_check.py outcome

"go" does the same runs as "exp34_dh_bends.py run"; the other mode word keeps these extra jobs out of the count of the
job queue.  Data: results/exp34/char_bends_dh_k<k>_N<N>.json.  "outcome" prints the second measure P at both sizes and
the registered statements S1 to S3 of F34.8, and writes results/exp34/size_check_outcome.txt.
"""
import sys

import exp34_dh_bends as dh

KS = (19, 21, 22, 23, 24)
REF = (19, 23)
LOG = {21: 1.08, 22: 0.0, 24: -0.09}


def outcome():
    rows = dh.rows()
    out = []

    def pr(s=""):
        out.append(s); print(s)

    P = {(k, N): dh.projection(k, v)[0] for (k, N), (v, ok) in rows.items() if k in KS and N in (320, 450)}
    ok = all(rows[(k, 450)][1] for k in KS)
    pr("Size check of the DH windows (F34.8): second measure P at matrix sizes 320 and 450; every lowest state at size 450 simple and even: %s" % ok)
    pr("     k     P (320)    P (450)    change")
    for k in KS:
        pr("    %2d    %+.3f     %+.3f     %+.3f" % (k, P[(k, 320)], P[(k, 450)], P[(k, 450)] - P[(k, 320)]))
    m = sum(P[(k, 450)] for k in REF) / len(REF)
    pr("mean P of the references 19 and 23 at size 450: %.3f" % m)
    r = {k: P[(k, 450)] / m for k in LOG}
    for k in LOG:
        pr("    r_P below %d at size 450: %+.3f   'log' %+.2f   difference %.3f" % (k, r[k], LOG[k], abs(r[k] - LOG[k])))
    pr("(S1) r_P below 21 within 0.3 of +1.08: %s" % ("HELD" if abs(r[21] - LOG[21]) <= 0.3 else "FAILED"))
    n2 = int(abs(r[22]) <= 0.3) + int(abs(r[24] - LOG[24]) <= 0.3)
    pr("(S2) size of r_P below 22 at most 0.3, and r_P below 24 within 0.3 of -0.09: %s" % ("HELD" if n2 == 2 else "partly" if n2 == 1 else "FAILED"))
    n3 = sum(abs(P[(k, 450)] - P[(k, 320)]) <= 0.08 for k in KS)
    pr("(S3) each P at size 450 within 0.08 of its value at size 320: %d of 5: %s" % (n3, "HELD" if n3 == 5 else "partly" if n3 == 4 else "FAILED"))
    (dh.OUT / "size_check_outcome.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "go":
        dh.run(int(sys.argv[2]), int(sys.argv[3]))
    else:
        outcome()
