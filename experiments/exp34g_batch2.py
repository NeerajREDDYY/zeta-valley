"""Experiment 34g: outcome of the second batch for the even function at modulus 13 (registered in F34.13).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34g_batch2.py

Reads results/exp34/fam13_2_tinf_k<k>_N<N>.json for k = 44 ... 53; writes results/exp34/fam13_batch2_outcome.txt and .json.
r_P = P(k) / mean P of the references 47 and 53 (matrix size 320);  P_b1 and the cosine as in exp34e_blaw.py.
"""
import json

import numpy as np

import exp34c_family_bends as fam
import exp34e_blaw as bl

KS = (44, 45, 46, 47, 48, 49, 50, 51, 53)
REF = (47, 53)


def load(name_tag):
    vals = []
    for path in sorted(bl.OUT.glob("%s_k*_N*.json" % name_tag)):
        vals += list(json.load(open(path)).values())
    out = {}
    for k, N in sorted({(v["m"], v["N"]) for v in vals}):
        r = dict((v["j"], v) for v in vals if v["m"] == k and v["N"] == N)
        if all(j in r for j in range(-18, 1)):
            out[(k, N)] = (np.array([r[j]["ln_eps"] for j in range(-18, 1)]), all(r[j]["simple_even"] for j in range(-18, 1)))
    return out


def main():
    name = fam.register(13, 2, "inf")
    rows = load(fam.tag(13, 2, "inf"))
    b = bl.log_coeffs(name, 70)
    out = []

    def pr(s=""):
        out.append(s); print(s)

    res = {}
    for k in KS:
        v, ok = rows[(k, 320)]
        res[k] = bl.window(name, k, v, b); res[k]["simple_even"] = bool(ok)
    m = float(np.mean([res[k]["P_a"] for k in REF]))
    pr("Second batch, even function at modulus 13 (F34.13), matrix size 320; every lowest state simple and even: %s" % all(r["simple_even"] for r in res.values()))
    pr("mean P of the references 47 and 53: %.3f (%.3f, %.3f)" % (m, res[47]["P_a"], res[53]["P_a"]))
    pr("     k     a(k)     b(k)    'log'      P       r_P    |   P_b1   cos_b1   |D_b1|/|D_law|")
    for k in KS:
        r = res[k]
        r["r_P"] = r["P_a"] / m
        pr("    %2d   %+.3f   %+.3f   %+.2f   %+.3f   %s   |  %+.3f   %+.2f       %.2f"
           % (k, r["a"], r["b"], r["b"] / r["a"], r["P_a"], "  (ref) " if k in REF else "%+.3f  " % r["r_P"], r["P_b1"], r["cos_b1"], r["norm_b1_over_a"]))
    pr("(G1) r_P below 46 at least 2: %+.3f  ->  %s" % (res[46]["r_P"], "HELD" if res[46]["r_P"] >= 2 else "FAILED"))
    pr("(G2) size of r_P below 50 at most 0.3: %+.3f  ->  %s" % (res[50]["r_P"], "HELD" if abs(res[50]["r_P"]) <= 0.3 else "FAILED"))
    n3 = sum(abs(res[k]["r_P"] - res[k]["b"] / res[k]["a"]) <= 0.3 for k in (44, 49, 51))
    pr("(G3) r_P below 44, 49, 51 within 0.3 of the table: %d of 3  ->  %s" % (n3, "HELD" if n3 == 3 else "partly" if n3 == 2 else "FAILED"))
    big = [k for k in KS if res[k]["norm_b1_over_a"] >= 0.3]
    bad = [k for k in big if not (0.3 <= res[k]["P_b1"] <= 0.7 and res[k]["cos_b1"] >= 0.9)]
    pr("(G4) windows where the b-law is not small: %s; outside (P_b1 not in 0.3 ... 0.7, or cosine below 0.9): %s  ->  %s"
       % (big, bad, "HELD" if len(bad) <= 1 else "FAILED" if len(bad) >= 3 else "partly"))
    if (46, 450) in rows:
        v, ok = rows[(46, 450)]
        p450 = bl.window(name, 46, v, b)["P_a"]
        ch = abs(p450 - res[46]["P_a"]) / abs(res[46]["P_a"])
        pr("(G5) P below 46: %+.3f at size 320, %+.3f at size 450 (simple and even: %s): change %.1f per cent  ->  %s"
           % (res[46]["P_a"], p450, ok, 100 * ch, "HELD" if ch <= 0.10 else "FAILED"))
        res["46_N450"] = {"P_a": p450}
    else:
        pr("(G5) the window 46 at size 450 is not complete yet")
    (bl.OUT / "fam13_batch2_outcome.txt").write_text("\n".join(out) + "\n")
    json.dump({str(k): v for k, v in res.items()}, open(bl.OUT / "fam13_batch2_outcome.json", "w"), indent=1)


if __name__ == "__main__":
    main()
