"""Experiment 34h: outcome of the third batch, the reversed bends (registered in F34.17).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34h_batch3.py

Windows: modulus 13, t = 1/2: 36, 42 (references 37, 41, 43); modulus 11, t = 1/2: 28 (references 29, 31, 37);
modulus 11, t = inf: 26 (references 29, 31, 37).  Matrix size 320.  r_P = P(k) / mean P of the references.
Writes results/exp34/fam_batch3_outcome.txt and .json.  Written before the runs had finished; reads no value until then.
"""
import json

import numpy as np

import exp34c_family_bends as fam
import exp34e_blaw as bl
from exp34g_batch2 import load

CASES = ((13, 2, "1/2", (36, 42), (37, 41, 43)), (11, 1, "1/2", (28,), (29, 31, 37)), (11, 1, "inf", (26,), (29, 31, 37)))
RHO = 0.11


def main():
    out = []

    def pr(s=""):
        out.append(s); print(s)

    pr("Third batch (F34.17): reversed bends, matrix size 320.")
    pr("   function               k     a(k)     b(k)    'log'   refined     P       r_P    r_P/'log'  |  P_b1   cos_b1")
    res = []
    for q, kp, t, ks, refs in CASES:
        name = fam.register(q, kp, t)
        rows = load(fam.tag(q, kp, t))
        b = bl.log_coeffs(name, 60)
        w = {k: bl.window(name, k, rows[(k, 320)][0], b) for k in ks + refs}
        ok = all(rows[(k, 320)][1] for k in ks + refs)
        m = float(np.mean([w[k]["P_a"] for k in refs]))
        pr("   modulus %d, t = %s: P of the references %s: %s, mean %.3f; every lowest state simple and even: %s"
           % (q, t, refs, ", ".join("%.3f" % w[k]["P_a"] for k in refs), m, ok))
        for k in ks:
            r = w[k]; lg = r["b"] / r["a"]; rp = r["P_a"] / m
            res.append({"q": q, "t": t, "k": k, "a": r["a"], "b": r["b"], "log": lg, "refined": (lg + RHO) / (1 + RHO), "P": r["P_a"], "rP": rp,
                        "ratio": rp / lg, "P_b1": r["P_b1"], "cos_b1": r["cos_b1"], "ref_mean": m})
            pr("   modulus %2d, t = %-4s   %2d   %+.3f   %+.3f   %+.2f    %+.2f    %+.3f   %+.3f    %.2f     |  %+.3f   %+.2f"
               % (q, t, k, r["a"], r["b"], lg, (lg + RHO) / (1 + RHO), r["P_a"], rp, rp / lg, r["P_b1"], r["cos_b1"]))
    n1 = sum(z["rP"] < 0 for z in res)
    pr("(H1) reversed (r_P negative): %d of 4  ->  %s" % (n1, "HELD" if n1 == 4 else "partly" if n1 == 3 else "FAILED"))
    n2 = sum(0.5 <= z["ratio"] <= 1.0 for z in res)
    pr("(H2) r_P over 'log' between 0.5 and 1.0: %d of 4  ->  %s" % (n2, "HELD" if n2 >= 3 else "FAILED" if n2 <= 1 else "partly"))
    n3 = sum(abs(z["rP"] - z["refined"]) <= 0.25 for z in res)
    pr("(H3) r_P within 0.25 of (b/a + 0.11)/1.11: %d of 4  ->  %s" % (n3, "HELD" if n3 >= 3 else "FAILED" if n3 <= 1 else "partly"))
    (bl.OUT / "fam_batch3_outcome.txt").write_text("\n".join(out) + "\n")
    json.dump(res, open(bl.OUT / "fam_batch3_outcome.json", "w"), indent=1)


if __name__ == "__main__":
    main()
