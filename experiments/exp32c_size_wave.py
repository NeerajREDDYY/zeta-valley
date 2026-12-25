"""Experiment 32, part 3: is the uneven settling with the matrix size a wave of the primes?

    PYTHONPATH=src ./.venv/bin/python experiments/exp32c_size_wave.py 8 60 330
    PYTHONPATH=src ./.venv/bin/python experiments/exp32c_size_wave.py 5 20 260

Input: the lowest states at every matrix size N = first ... last (results/exp32/scan, made by
exp32b_size_scan.py).  g(N) = ln eps(N-1) - ln eps(N) is the gain from the one new mode at the
height t_N = 2 pi N / ln c.

Part 1 (mechanism).  First-order perturbation theory says: gain = W_NN x (last coefficient)^2 / eps,
with W_NN a smooth, slowly growing diagonal entry.  We print g(N) eps(N) / xi_N(N)^2 (vector of unit
length); if the mechanism is right this is smooth in N although g itself jumps up and down.

Part 2 (primes).  The side waves of the true state above the end have the phases t ln n, n a prime
power below c (F32.3).  On the ring points t_N this is a wave in N with frequency ln n / ln c
(taken modulo 1 and folded into 0 ... 1/2).  We divide g by a smooth trend and compute the
periodogram.  Written down BEFORE the first look at the data (25 December 2026, 05:35, commit ea6a31b):
  - peaks at the frequencies of the prime powers n < c;
  - no peak at the other whole numbers (c = 8: n = 6, folded frequency 0.1383) - the control.
Output: results/exp32/size_wave_c<c>.txt / .json
"""
import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
SCAN = ROOT / "exp32" / "scan"
mp.mp.dps = 60


def fold(f):
    f = f % 1.0
    return min(f, 1.0 - f)


def prime_power(n):
    for p in range(2, n + 1):
        if n % p == 0:
            while n % p == 0:
                n //= p
            return n == 1
    return False


def main():
    c, first, last = (int(a) for a in sys.argv[1:4])
    L = math.log(c)
    data = {}
    for N in range(first, last + 1):
        p = SCAN / ("c%d_N%d.json" % (c, N))
        if not p.exists():
            continue
        d = json.load(open(p))
        xi = [mp.mpf(x) for x in d["xi"]]
        # even vector on modes -N..N: norm^2 = xi_0^2 + 2 sum xi_j^2
        nrm2 = xi[0] ** 2 + 2 * mp.fsum(x * x for x in xi[1:])
        sgn = 1 if xi[0] > 0 else -1
        data[N] = (mp.mpf(d["smallest_eigenvalue"]), float(xi[-1] ** 2 / nrm2), float(sgn * xi[-1] / mp.sqrt(nrm2)))
    Ns = [N for N in sorted(data) if N - 1 in data]
    out = []

    def pr(s=""):
        print(s, flush=True)
        out.append(s)

    pr("c = %d: every matrix size N = %d ... %d (%d gains).  t_N = 2 pi N/ln c; the end 4 pi c is at N = %.1f; c^2 ln c = %.0f"
       % (c, Ns[0], Ns[-1], len(Ns), 2 * c * L, c * c * L))
    g = np.array([float(mp.log(data[N - 1][0] / data[N][0])) for N in Ns])
    gabs = np.array([float((data[N - 1][0] - data[N][0]) / data[N][0]) for N in Ns])
    x2 = np.array([data[N][1] for N in Ns])
    q = gabs / x2                      # = W_NN / eps  if the mechanism holds (same unit for every N)
    lq = np.log(q)
    pr("")
    pr("PART 1. gain g(N) and the last coefficient.  q(N) = [eps(N-1) - eps(N)] / [eps(N) xi_N^2]")
    pr("   largest / smallest gain g in the range: %.3e / %.3e  (ratio %.1f)" % (g.max(), g.min(), g.max() / g.min()))
    nn = np.array(Ns, float)
    A = np.vstack([np.ones_like(nn), np.log(nn)]).T
    coef, *_ = np.linalg.lstsq(A, lq, rcond=None)
    res = lq - A @ coef
    pr("   ln q(N) = %.3f + %.3f ln N, rms of the rest %.4f, largest %.4f   (for comparison: rms of ln g about its own line: %.3f)"
       % (coef[0], coef[1], res.std(), np.abs(res).max(),
          (np.log(g) - A @ np.linalg.lstsq(A, np.log(g), rcond=None)[0]).std()))
    pr("   so the gain is the square of the new coefficient times a smooth factor: %s"
       % ("YES (rest below 5%)" if np.abs(res).max() < 0.05 else
          "roughly (the gain itself ranges over a factor %.0f; after the division the scatter is %.0f%% rms)"
          % (g.max() / g.min(), 100 * res.std())))
    pr("")
    pr("PART 2. the wave in N.  r(N) = ln g(N) minus a smooth trend (polynomial of degree 4 in ln N)")
    B = np.vstack([np.log(nn) ** k for k in range(5)]).T
    r = np.log(g) - B @ np.linalg.lstsq(B, np.log(g), rcond=None)[0]
    r = r - r.mean()
    fs = np.linspace(0.0, 0.5, 5001)[1:]
    P = np.array([abs(np.sum(r * np.exp(-2j * np.pi * f * nn))) ** 2 for f in fs]) / len(nn) ** 2 * 4   # amplitude^2 of a cosine
    med = float(np.median(P))
    pr("   rms of r = %.3f;  median of the periodogram (amplitude^2) = %.2e" % (r.std(), med))
    pr("")
    pr("   predicted places (frequency ln n/ln c folded into 0..1/2), amplitude of the wave found there (largest within +-0.004):")
    pr("     n   kind            frequency   amplitude   amplitude^2 / median")
    pred = {}
    for n in range(2, c):
        f = fold(math.log(n) / L)
        sel = np.abs(fs - f) <= 0.004
        a2 = float(P[sel].max()) if sel.any() else float("nan")
        kind = "prime power" if prime_power(n) else "not a prime power"
        pred[n] = {"frequency": f, "amplitude": math.sqrt(a2), "ratio_to_median": a2 / med, "prime_power": prime_power(n)}
        pr("   %3d   %-17s %.4f     %.4f      %8.1f" % (n, kind, f, math.sqrt(a2), a2 / med))
    pr("")
    pr("   the ten highest peaks of the periodogram (local maxima), and the nearest predicted place:")
    peaks = [i for i in range(1, len(P) - 1) if P[i] > P[i - 1] and P[i] >= P[i + 1]]
    peaks.sort(key=lambda i: -P[i])
    cand = {}
    for n in range(2, c):
        cand["n=%d" % n] = fold(math.log(n) / L)
    for n in range(2, c):
        for m in range(n + 1, c):
            if prime_power(n) and prime_power(m):
                cand["%d-%d" % (m, n)] = fold((math.log(m) - math.log(n)) / L)
                cand["%d+%d" % (m, n)] = fold((math.log(m) + math.log(n)) / L)
    for n in range(2, c):
        if prime_power(n):
            cand["2x%d" % n] = fold(2 * math.log(n) / L)
    top = []
    for i in peaks[:10]:
        name, f0 = min(cand.items(), key=lambda kv: abs(kv[1] - fs[i]))
        pr("     f = %.4f   amplitude %.4f   (%.0f x median)   nearest: %-6s at %.4f  (off by %+.4f)"
           % (fs[i], math.sqrt(P[i]), P[i] / med, name, f0, fs[i] - f0))
        top.append({"f": float(fs[i]), "amplitude": float(math.sqrt(P[i])), "nearest": name, "off": float(fs[i] - f0)})
    # ---- Part 3 (added on 25 December 2026 at 05:50, AFTER the first look at part 2 for c = 8) ----
    pr("")
    pr("PART 3 (added after the first look at part 2).  The signed last coefficient y(N) = N^2 xi_N / |xi| (sign fixed by xi_0 > 0).")
    pr("   In y the waves add up (in ln g they do not), so the sizes can be compared with Lambda(n)/sqrt(n) of F32.3.")
    y = nn ** 2 * np.array([data[N][2] for N in Ns])
    C = np.vstack([np.log(nn) ** k for k in range(5)]).T
    ysm = C @ np.linalg.lstsq(C, y, rcond=None)[0]
    yr = y - ysm
    scale = float(np.sqrt(np.mean(y ** 2)))
    P3 = np.array([abs(np.sum(yr * np.exp(-2j * np.pi * f * nn))) ** 2 for f in fs]) / len(nn) ** 2 * 4
    med3 = float(np.median(P3))
    pr("   rms of y = %.3e; after removing a smooth trend the rms is %.3e; median of the periodogram %.2e" % (scale, yr.std(), med3))
    pr("     n   kind            frequency   amplitude / rms(y)   amplitude^2 / median    Lambda(n)/sqrt(n)   amplitude / [Lambda/sqrt(n)] (n = 3 set to 1)")
    amp = {}
    for n in range(2, c):
        f = fold(math.log(n) / L)
        sel = np.abs(fs - f) <= 0.004
        amp[n] = (f, math.sqrt(float(P3[sel].max())), float(P3[sel].max()) / med3)

    def lam(n):
        for q in range(2, n + 1):
            if n % q == 0:
                m = n
                while m % q == 0:
                    m //= q
                return math.log(q) if m == 1 else 0.0
        return 0.0
    ref3 = amp[3][1] / (lam(3) / math.sqrt(3)) if c > 3 else 1.0
    part3 = {}
    for n in range(2, c):
        f, a, rr = amp[n]
        w = lam(n) / math.sqrt(n)
        pr("   %3d   %-17s %.4f        %.4f             %8.1f             %.3f               %s"
           % (n, "prime power" if prime_power(n) else "not a prime power", f, a / scale, rr, w,
              ("%.2f" % (a / w / ref3)) if w > 0 else "-"))
        part3[n] = {"frequency": f, "amplitude_over_rms": a / scale, "ratio_to_median": rr, "weight": w}
    peaks3 = [i for i in range(1, len(P3) - 1) if P3[i] > P3[i - 1] and P3[i] >= P3[i + 1]]
    peaks3.sort(key=lambda i: -P3[i])
    pr("   the eight highest peaks of this periodogram:")
    for i in peaks3[:8]:
        name, f0 = min(cand.items(), key=lambda kv: abs(kv[1] - fs[i]))
        pr("     f = %.4f   amplitude / rms(y) = %.4f   (%.0f x median)   nearest: %-6s at %.4f  (off by %+.4f)"
           % (fs[i], math.sqrt(P3[i]) / scale, P3[i] / med3, name, f0, fs[i] - f0))
    text = "\n".join(out) + "\n"
    (ROOT / "exp32" / ("size_wave_c%d.txt" % c)).write_text(text)
    (ROOT / "exp32" / ("size_wave_c%d.json" % c)).write_text(json.dumps(
        {"c": c, "N": Ns, "gain_ln": g.tolist(), "last_coefficient_squared": x2.tolist(), "q": q.tolist(),
         "predicted": pred, "top_peaks": top, "median_periodogram": med,
         "signed_last_coefficient_times_N2": y.tolist(), "part3": part3}, indent=1))


main()
