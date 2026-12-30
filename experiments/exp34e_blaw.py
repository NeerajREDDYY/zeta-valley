"""Experiment 34e: one law for every window?  The summed wave law, re-sorted by whole numbers ("chirps"), with the
weight of each near whole number replaced by the coefficient of ln f.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34e_blaw.py check            (the re-sorting itself; no measured value)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34e_blaw.py old              (windows already read: exp33 and DH)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34e_blaw.py dial             (the dial windows)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34e_blaw.py fam 13 2 inf     (a family member)

The summed law is  W(c) = sum over n = 2..600 of a(n) h_c(n),  h_c(x) = x^-1/2 A(x) cos(2 pi (d (x - 1/x) + phase(x))).
For coefficients a(n) of period P, Poisson summation sorts the same sum by whole numbers m instead:
    W(c) = sum over m of  ahat(m) H_c(m / P),    ahat(m) = (1/P) sum_r a(r) e^(2 pi i m r / P),   H_c(kappa) = integral of h_c(x) e^(-2 pi i kappa x) dx.
The piece of m ("chirp of m") has a point of stationary phase x* = sqrt(c / (m - c)) only for c < m: it is the bend below m.
For the functions used here ahat(m) = g a(m) with one constant g (the functional equation).  So the summed law gives every
whole number m the weight a(m).  The b-law gives the near whole numbers m = k, ..., k + J the weight b(m) instead
(b = coefficients of ln f) and leaves the rest of the law as it is:
    D_b = D_law + sum over m in S of (b(m) / a(m) - 1) D_chirp(m).
Measures on the 17 steps below k (nothing fitted, no line removed):
    P_a  = <D_meas, D_law> / <D_law, D_law>          (the second measure of F34.2a)
    P_b0 = the same with D_b, S = {k}                 P_b1 = the same with D_b, S = {k, ..., k + J},  J = floor(0.16 (k - 0.3))
    cos  = <D_meas, D_b1> / (|D_meas| |D_b1|)
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
from exp33zy_two_parts import part, rows_of
from exp33zi_bend_weights import factor

OUT = Path(__file__).resolve().parents[1] / "results" / "exp34"
X0, X1, PTS = 1.5, 600.5, 48          # range of the integral over x; points per cycle of the fastest part


def d2(v, h=1 / 64):
    v = np.asarray(v, dtype=float)
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def grid(k):
    return np.array([k + j / 64 for j in range(-18, 1)])


def avals(name):
    vals = ph.FAM[name][2]
    return [1.0] if vals is None else [float(v) for v in vals]


def a_of(name, n):
    v = avals(name)
    return v[(n - 1) % len(v)]


def log_coeffs(name, nmax):
    """b(n) = coefficient of n^-s in ln f(s):  a(n) ln n = sum over d | n, d > 1, of c(d) a(n/d);  b = c / ln."""
    c = [0.0] * (nmax + 1)
    for n in range(2, nmax + 1):
        tot = a_of(name, n) * math.log(n)
        for d in range(2, n):
            if n % d == 0:
                tot -= c[d] * a_of(name, n // d)
        c[n] = tot
    return [0.0, 0.0] + [c[n] / math.log(n) for n in range(2, nmax + 1)]


def ahat(name, m):
    v = avals(name); P = len(v)
    return sum(v[r - 1] * np.exp(2j * np.pi * m * r / P) for r in range(1, P + 1)) / P


def g_const(name):
    """ahat(m) / a(m), which must be one constant; returns (constant, largest deviation)."""
    v = avals(name); P = len(v)
    rs = [ahat(name, m) / v[(m - 1) % P] for m in range(1, P + 1) if abs(v[(m - 1) % P]) > 1e-9]
    g = rs[int(np.argmax([abs(v[(m - 1) % P]) for m in range(1, P + 1) if abs(v[(m - 1) % P]) > 1e-9]))]
    return g, max(abs(r - g) for r in rs)


def unit_chirps(name, c, ms):
    """u[m][i] = 2 Re( g H_c(m / P) ) at the cut-offs c[i]: the chirp of m with the weight 1."""
    cond, C = ph.FAM[name][0], ph.FAM[name][1]
    P = len(avals(name))
    g, _ = g_const(name)
    fmax = max(c) / cond + max(ms) / P
    x = np.linspace(X0, X1, int((X1 - X0) * fmax * PTS) + 1)
    w = np.full(len(x), x[1] - x[0]); w[0] = w[-1] = 0.5 * (x[1] - x[0])
    xs = (x + 1 / x) / 2
    out = {m: np.zeros(len(c)) for m in ms}
    for i, cc in enumerate(c):
        d = cc / cond
        r0 = np.arctan(math.pi / (2 * np.log(2 * cc * xs))) / (2 * math.pi)
        phase = -C + (C + 0.25) * (2 / math.pi) * np.arcsin(1 / xs) - r0 - 0.125
        A = (math.sqrt(2) / math.pi) / (np.sqrt(d) * xs * (xs * xs - 1) ** 0.25)
        h = w * A * np.cos(2 * np.pi * (d * (x - 1 / x) + phase)) / np.sqrt(x)
        for m in ms:
            H = np.sum(h * np.exp(-2j * np.pi * (m / P) * x))
            out[m][i] = 2 * (g * H).real
    return out


def near(k):
    return list(range(k, k + int(0.16 * (k - 0.3)) + 1))


def window(name, k, v, b):
    """all measures of one window; v = 19 values of ln eps at k - 18/64 ... k"""
    c = grid(k)
    Dm = d2(v); DL = d2(part(name, c, 2, 600))
    ms = [m for m in near(k) if abs(a_of(name, m)) > 1e-9 or abs(b[m]) > 1e-9]
    u = unit_chirps(name, c, ms) if ms else {}
    Db0 = DL.copy(); Db1 = DL.copy(); Dk = np.zeros(len(DL))
    for m in ms:
        dm = d2(u[m])
        shift = (b[m] - a_of(name, m)) * dm
        Db1 += shift
        if m == k:
            Db0 += shift; Dk = a_of(name, m) * dm
    pr = lambda D: float((Dm * D).sum() / (D * D).sum())
    return {"k": k, "a": a_of(name, k), "b": b[k], "P_a": pr(DL), "P_b0": pr(Db0), "P_b1": pr(Db1),
            "cos_a": float((Dm * DL).sum() / math.sqrt((Dm * Dm).sum() * (DL * DL).sum())),
            "cos_b1": float((Dm * Db1).sum() / math.sqrt((Dm * Dm).sum() * (Db1 * Db1).sum())),
            "norm_b1_over_a": float(math.sqrt((Db1 * Db1).sum() / (DL * DL).sum())),
            "chirp_share": float((Dk * DL).sum() / (DL * DL).sum()), "near": ms}


def kind(k):
    f = factor(k)
    if len(f) == 1:
        j = list(f.values())[0]
        return "prime" if j == 1 else "power %d" % j
    return "composite"


def table(title, name, wins, pr):
    """wins: list of (k, N, v)"""
    b = log_coeffs(name, max(k for k, N, v in wins) + 12)
    g, dev = g_const(name)
    pr("")
    pr("%s   (ahat/a = %.4f%+.4fi, largest deviation %.1e)" % (title, g.real, g.imag, dev))
    pr("     k     N   kind        a(k)    b(k)     P_a    P_b0    P_b1   cos_a  cos_b1  |D_b1|/|D_law|  chirp share")
    res = []
    for k, N, v in wins:
        if abs(a_of(name, k)) < 1e-9 and abs(b[k]) < 1e-9:
            continue
        r = window(name, k, v, b); r["N"] = N; r["name"] = name; r["kind"] = kind(k)
        res.append(r)
        pr("   %3d   %3d   %-10s %+.3f  %+.3f   %+.3f  %+.3f  %+.3f   %+.2f   %+.2f      %.2f          %.2f"
           % (k, N, r["kind"], r["a"], r["b"], r["P_a"], r["P_b0"], r["P_b1"], r["cos_a"], r["cos_b1"], r["norm_b1_over_a"], r["chirp_share"]))
    return res


def summary(res, pr, label):
    big = [r for r in res if r["norm_b1_over_a"] >= 0.3]
    for key in ("P_a", "P_b0", "P_b1"):
        v = np.array([r[key] for r in big])
        pr("   %s  %-5s over the %d windows with |D_b1| at least 0.3 |D_law|: mean %.3f, standard deviation %.3f, lowest %.3f, highest %.3f"
           % (label, key, len(big), v.mean(), v.std(), v.min(), v.max()))
    ca = np.array([r["cos_a"] for r in res]); cb = np.array([r["cos_b1"] for r in res])
    pr("   %s  cos with the summed law: median %.2f;  cos with the b-law: median %.2f  (all %d windows)" % (label, np.median(ca), np.median(cb), len(res)))


def check(pr):
    """the re-sorting on the law alone: the chirp of k carries the law's bend below k"""
    pr("Check of the re-sorting (no measured value): share of the law's curvature below k carried by the chirp of k alone,")
    pr("and by the chirps of k ... k + J;  rest = rms of what is left over the rms of the law's curvature (17 steps below k).")
    for name, ks in (("zeta", (7, 10, 13)), ("chi4", (13, 21)), ("chi5", (16, 19))):
        for k in ks:
            if not a_of(name, k):
                continue
            c = grid(k); DL = d2(part(name, c, 2, 600))
            ms = [m for m in near(k) if a_of(name, m)]
            u = unit_chirps(name, c, ms)
            D1 = a_of(name, k) * d2(u[k]); DJ = sum(a_of(name, m) * d2(u[m]) for m in ms)
            pr("   %-5s k = %2d: chirp of k: share %.3f, rest %.3f;   chirps of %s: share %.3f, rest %.3f"
               % (name, k, (D1 * DL).sum() / (DL * DL).sum(), math.sqrt(((DL - D1) ** 2).sum() / (DL * DL).sum()),
                  ms, (DJ * DL).sum() / (DL * DL).sum(), math.sqrt(((DL - DJ) ** 2).sum() / (DL * DL).sum())))


def split(pr):
    """Does the weight of the chirp of k depend on the distance from k?  Blocks of the 17 steps below k (far ... near).
    For every window and block: y = <D_meas, D_u> / <D_u, D_u>, D_u = curvature of the chirp of k with the weight 1.
    Pooled least squares over the windows:  y = B (b(k) + rho a(k)).  EXPLORATION on windows already read."""
    import exp34_dh_bends as dh
    import exp34b_dial as dial
    wins = []
    for name in ("zeta", "chi4", "chi3", "chi5"):
        q = ph.FAM[name][0]
        wins += [(name, name, k, np.asarray(v[:19])) for k, (N, v) in sorted(rows_of(name).items()) if k / q >= 2]
    wins += [("dh", "dh", k, v) for (k, N), (v, ok) in sorted(dh.rows().items()) if N <= 320]
    rows = dial.rows()
    for t in dial.TS:
        dial.register(t)
        wins += [("dial t=%s" % t, dial.name_of(t), k, v) for (tt, k, N), (v, ok) in sorted(rows.items()) if tt == t]
    blocks = [("17/64 to 13/64", 0, 5), ("12/64 to 9/64", 5, 9), ("8/64 to 5/64", 9, 13), ("4/64 to 1/64", 13, 17), ("all 17 steps", 0, 17)]
    bcache = {}
    data = []
    for label, name, k, v in wins:
        if name not in bcache:
            bcache[name] = log_coeffs(name, 60)
        a, b = a_of(name, k), bcache[name][k]
        if abs(a) < 1e-9:
            continue
        Dm = d2(v); Du = d2(unit_chirps(name, grid(k), [k])[k])
        data.append((label, k, a, b, [float((Dm[i:j] * Du[i:j]).sum() / (Du[i:j] * Du[i:j]).sum()) for _, i, j in blocks]))
    pr("Weight of the chirp of k, block by block (distance below k), %d windows; pooled fit y = B (b + rho a)." % len(data))
    pr("   block              B       rho     rms left    | mean y/a: b = a (no split)   b = 0 (Euler composite)   a b < 0 (reversed)")
    A = np.array([[d[3], d[2]] for d in data])
    res = []
    for n, (title, i, j) in enumerate(blocks):
        y = np.array([d[4][n] for d in data])
        (c1, c2), *_ = np.linalg.lstsq(A, y, rcond=None)
        left = math.sqrt(((A @ np.array([c1, c2]) - y) ** 2).mean())
        g1 = [d[4][n] / d[2] for d in data if abs(d[3] - d[2]) < 1e-9]
        g2 = [d[4][n] / d[2] for d in data if abs(d[3]) < 1e-9]
        g3 = [d[4][n] / d[2] for d in data if d[2] * d[3] < -0.01]
        pr("   %-16s %.3f   %+.3f    %.3f       |      %+.3f (%d)              %+.3f (%d)               %+.3f (%d)"
           % (title, c1, c2 / c1, left, np.mean(g1), len(g1), np.mean(g2), len(g2), np.mean(g3), len(g3)))
        res.append({"block": title, "B": float(c1), "rho": float(c2 / c1), "rms_left": left,
                    "mean_ratio_b_eq_a": float(np.mean(g1)), "mean_ratio_b_zero": float(np.mean(g2)), "mean_ratio_reversed": float(np.mean(g3))})
    json.dump({"blocks": res, "windows": [{"set": d[0], "k": d[1], "a": d[2], "b": d[3], "y": d[4]} for d in data]}, open(OUT / "blaw_split.json", "w"), indent=1)


def main():
    mode = sys.argv[1]
    out = []

    def pr(s=""):
        out.append(s); print(s)

    if mode == "check":
        check(pr)
        (OUT / "blaw_check.txt").write_text("\n".join(out) + "\n")
        return
    if mode == "split":
        split(pr)
        (OUT / "blaw_split.txt").write_text("\n".join(out) + "\n")
        return
    allres = []
    if mode == "old":
        pr("The b-law on windows that were read before (EXPLORATION): experiment 33 (zeta, characters) and the DH function.")
        for name in ("zeta", "chi4", "chi3", "chi5"):
            q = ph.FAM[name][0]
            wins = [(k, N, np.asarray(v[:19])) for k, (N, v) in sorted(rows_of(name).items()) if k / q >= 2]
            res = table(name, name, wins, pr); summary(res, pr, name); allres += res
        import exp34_dh_bends as dh
        wins = [(k, N, v) for (k, N), (v, ok) in sorted(dh.rows().items()) if N <= 320]      # the size check (F34.8) is read by exp34f
        res = table("Davenport-Heilbronn", "dh", wins, pr); summary(res, pr, "dh"); allres += res
        tag = "old"
    elif mode == "dial":
        import exp34b_dial as dial
        pr("The b-law on the dial windows (modulus 7).")
        rows = dial.rows()
        for t in dial.TS:
            dial.register(t)
            wins = [(k, N, v) for (tt, k, N), (v, ok) in sorted(rows.items()) if tt == t]
            if wins:
                res = table("dial t = %s" % t, dial.name_of(t), wins, pr); summary(res, pr, "t = %s" % t)
                for r in res:
                    r["t"] = t
                allres += res
        tag = "dial"
    elif mode == "fam":
        import exp34c_family_bends as fam
        q, kp, t = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        name = fam.register(q, kp, t)
        vals = []
        for path in sorted(OUT.glob("%s_k*_N*.json" % fam.tag(q, kp, t))):
            vals += list(json.load(open(path)).values())
        wins = []
        for k, N in sorted({(v["m"], v["N"]) for v in vals}):
            r = dict((v["j"], v) for v in vals if v["m"] == k and v["N"] == N)
            if all(j in r for j in range(-18, 1)):
                wins.append((k, N, np.array([r[j]["ln_eps"] for j in range(-18, 1)])))
        pr("The b-law on the function %s." % fam.tag(q, kp, t))
        res = table(fam.tag(q, kp, t), name, wins, pr); summary(res, pr, fam.tag(q, kp, t)); allres += res
        tag = fam.tag(q, kp, t)
    (OUT / ("blaw_%s.txt" % tag)).write_text("\n".join(out) + "\n")
    json.dump(allres, open(OUT / ("blaw_%s.json" % tag), "w"), indent=1)


if __name__ == "__main__":
    main()
