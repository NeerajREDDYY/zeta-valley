"""Experiment 13, part 3b: hold-out test of the optimised weights on real primes.

The weights were optimised with random-matrix formulas only (exp13_best_weight.py optimise; no primes,
no zeros). Here they are used in the real prime sum for the 1000 zeros near zero number 10^6, with
largest prime power X = 10^6 (u_max = 1.205) and X = 10^8 (u_max = 1.606): the prime power n gets the
weight w(u_opt * ln n / ln X), u_opt = 1.2 or 1.6 (the value the weight was optimised for).

The code that measures the error is a copy of `real_prime_errors` of exp6d_best_cutoff.py (same grid,
same crossing rule), changed only to accept arbitrary weights and to keep the error of every zero.

    PYTHONPATH=src .venv/bin/python experiments/exp13_holdout_primes.py 1e6
    PYTHONPATH=src .venv/bin/python experiments/exp13_holdout_primes.py 1e6 nufft  (check of the fast summation)
    PYTHONPATH=src .venv/bin/python experiments/exp13_holdout_primes.py 1e8 nufft  (direct: about 3.7e11 sines)
    PYTHONPATH=src .venv/bin/python experiments/exp13_holdout_primes.py table

Outputs: results/exp13/holdout_<X>.npz (error of every zero for every weight), holdout.json
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np
from numba import njit, prange

from zv import RESULTS
from zv import primesum as ps
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"
U_OPT = {10**6: 1.2, 10**8: 1.6}


@njit(cache=True, parallel=True)
def _weighted_sums(t, log_n, coef):
    """coef: (shapes, terms). Returns (shapes, len(t)): sum_j coef[s, j] sin(t log_n[j])."""
    out = np.zeros((coef.shape[0], t.shape[0]))
    for i in prange(t.shape[0]):
        acc = np.zeros(coef.shape[0])
        for j in range(log_n.shape[0]):
            v = np.sin(t[i] * log_n[j])
            for k in range(coef.shape[0]):
                acc[k] += coef[k, j] * v
        out[:, i] = acc
    return out


@njit(cache=True)
def _spread(xs, cre, cim, Mr, msp, tau):
    """Gaussian gridding (Greengard & Lee 2004): put the sources (xs in [0, 2 pi), complex strengths
    cre + i cim, one row per shape) on the uniform grid of Mr points, each on its 2 msp nearest points."""
    S = cre.shape[0]
    gre = np.zeros((S, Mr))
    gim = np.zeros((S, Mr))
    hx = 2 * np.pi / Mr
    for j in range(xs.shape[0]):
        m0 = int(np.floor(xs[j] / hx))
        for l in range(-msp + 1, msp + 1):
            d = xs[j] - (m0 + l) * hx
            g = np.exp(-d * d / (4 * tau))
            mm = (m0 + l) % Mr
            for s in range(S):
                gre[s, mm] += cre[s, j] * g
                gim[s, mm] += cim[s, j] * g
    return gre, gim


def _weighted_sums_nufft(t, log_n, coef, msp=14):
    """The same sums as _weighted_sums, sum_j coef[s, j] sin(t_i log_n[j]) on the uniform grid t, by a
    non-uniform FFT of type 1 (Gaussian gridding, oversampling 2). Used for X = 10^8, where the direct
    double loop needs 3.7e11 sines; checked against the direct sum on a random subset of the grid in `run`."""
    N = len(t)
    M = N + (N % 2)  # number of modes, even
    dt = t[1] - t[0]
    xs = dt * log_n  # in [0, 2 pi) because dt * ln X << 1
    assert xs.max() < np.pi
    # sum_j c_j exp(i t_i w_j), t_i = t0 + i dt, i = k + M/2  ->  strengths c_j exp(i (t0 + M/2 dt) w_j)
    ph = (t[0] + 0.5 * M * dt) * log_n
    cre, cim = coef * np.cos(ph)[None, :], coef * np.sin(ph)[None, :]
    Mr = 2 * M
    tau = np.pi * msp / (3.0 * M * M)
    gre, gim = _spread(xs, cre, cim, Mr, msp, tau)
    k = np.arange(-M // 2, M // 2)
    out = np.zeros((coef.shape[0], N))
    for s in range(coef.shape[0]):
        F = np.fft.ifft(gre[s] + 1j * gim[s])[k % Mr] * np.sqrt(np.pi / tau) * np.exp(k.astype(float) ** 2 * tau)
        out[s] = F.imag[:N]
    return out


def shapes_for(x_max):
    """Weights as functions of r = ln n / ln X_max in [0, 1]."""
    d = json.loads((OUT / "best_weight.json").read_text())
    u_opt = U_OPT[x_max]
    e = d["by_u_max"][str(u_opt)]
    out = [(f"a={a:g}", rc.linear_family(a, 1.0)) for a in (1.0, 0.5, 0.375, 0.25, 0.125)]
    for name, v in e["weights"].items():
        out.append((name, rc.PLWeight(np.array(v.get("knots", e["knots"])) / u_opt, v["w_at_knots"])))
    return out


def real_prime_errors(zero, index, weights, x_max, method="direct"):
    """Error (in gaps) of every zero, estimated with the weighted prime sum, for each weight in `weights`
    (functions of r = ln n / ln x_max). Zero number k is where the count passes k - 1/2."""
    n, p, m = ps.prime_power_terms(int(x_max))
    log_n = np.log(n.astype(float))
    base = -(1 / np.pi) * np.log(p.astype(float)) / (np.sqrt(n.astype(float)) * log_n)
    r = np.minimum(log_n / np.log(x_max), 1.0)
    coef = np.array([base * (np.ones_like(r) if name == "a=1" else w(r)) for name, w in weights])
    gaps = ps.mean_spacing(zero)
    step = float(gaps.min()) / 60
    t = np.arange(zero[0] - 3.0, zero[-1] + 3.0, step)
    print(f"  {len(n)} prime powers, {len(t)} grid points, {len(n) * len(t):.2e} sines", flush=True)
    if method == "direct":
        sums = _weighted_sums(t, log_n, coef)
    else:
        sums = _weighted_sums_nufft(t, log_n, coef)
        pick = np.sort(np.random.default_rng(1).choice(len(t), size=120, replace=False))
        direct = _weighted_sums(t[pick], log_n, coef)
        print(f"  non-uniform FFT against the direct sum at {len(pick)} random grid points: largest difference "
              f"{np.abs(direct - sums[:, pick]).max():.2e} (sums are of size {np.abs(direct).max():.2f})", flush=True)
    counts = ps.smooth_count(t)[None, :] + sums
    errs = np.full((len(weights), len(zero)), np.nan)
    for s, count in enumerate(counts):
        for i, z in enumerate(zero):
            a = np.searchsorted(t, z - 1.5 * gaps[i])
            b = np.searchsorted(t, z + 1.5 * gaps[i])
            seg = count[a:b] - (index[i] - 0.5)
            cross = np.nonzero((seg[:-1] < 0) & (seg[1:] >= 0))[0]
            if len(cross) == 0:
                continue
            j = cross[len(cross) // 2]
            pos = t[a + j] + step * (-seg[j]) / (seg[j + 1] - seg[j])
            errs[s, i] = (pos - z) / gaps[i]
    return errs


def run(x_max, method="direct", tag=""):
    t0 = time.time()
    d = np.load(RESULTS / "exp6" / "predictions_1e6.npz")
    zero, index = d["zero"], d["n"]
    weights = shapes_for(x_max)
    print(f"X_max = {x_max}: {len(zero)} zeros, heights {zero[0]:.1f} to {zero[-1]:.1f}, shapes: {[w[0] for w in weights]}", flush=True)
    errs = real_prime_errors(zero, index, weights, x_max, method)
    np.savez(OUT / (f"holdout_{x_max:.0e}".replace("+0", "").replace("+", "") + tag + ".npz"), err=errs, names=np.array([w[0] for w in weights]),
             u_max=np.log(x_max) / np.log(zero.mean() / (2 * np.pi)))
    for (name, _), e in zip(weights, errs):
        print(f"  {name:14s} rms error {np.sqrt(np.nanmean(e**2)):.5f}  zeros used {int(np.isfinite(e).sum())}", flush=True)
    print(f"  {time.time() - t0:.0f} s", flush=True)


def table():
    """Measured error and gain over the sharp cut (block bootstrap over zeros), next to the predictions."""
    rng = np.random.default_rng(13)
    mc = json.loads((OUT / "best_weight_mc.json").read_text()) if (OUT / "best_weight_mc.json").exists() else {"rows": []}
    old = json.loads((RESULTS / "exp6" / "best_cutoff.json").read_text())
    res = {"rows": []}
    for x_max, tag in ((10**6, "1e6"), (10**8, "1e8")):
        p = OUT / f"holdout_{tag}.npz"
        if not p.exists():
            continue
        d = np.load(p)
        err, names, u_max = d["err"], [str(v) for v in d["names"]], float(d["u_max"])
        e2 = np.where(np.isfinite(err), err, 0.0) ** 2
        N = err.shape[1]
        block = 20
        starts = rng.integers(0, N - block + 1, size=(2000, N // block))
        idx = (starts[:, :, None] + np.arange(block)[None, None, :]).reshape(2000, -1)
        boot = np.sqrt(e2[:, idx].mean(axis=2))  # (shapes, 2000)
        sharp = names.index("a=1")
        print(f"\nReal primes, 1000 zeros near zero number 10^6, largest prime power {tag} (u_max = {u_max:.4f})")
        print("  weight           measured  +-(boot)   gain over sharp  +-      predicted E (GUE MC)  predicted gain   cluster formula E / gain    exp6d measured")
        for s, name in enumerate(names):
            E = float(np.sqrt(e2[s].mean()))
            gain = 1 - E / float(np.sqrt(e2[sharp].mean()))
            gain_b = 1 - boot[s] / boot[sharp]
            pred = [r for r in mc["rows"] if r["weight"] == name and abs(r["u_max"] - u_max) < 1e-6]
            pred_sharp = [r for r in mc["rows"] if r["weight"] == "a=1" and abs(r["u_max"] - u_max) < 1e-6]
            oldrow = [r for r in old["real_primes_check"] if r["window"] == "1e6" and r["X_max"] == x_max and r["shape"] == name.replace("a=", "a = ")]
            ae = np.abs(err[s][np.isfinite(err[s])])
            row = {"X_max": x_max, "u_max": u_max, "weight": name, "measured": E, "measured_boot_err": float(boot[s].std()), "gain_over_sharp": gain,
                   "gain_boot_err": float(gain_b.std()), "zeros_used": int(np.isfinite(err[s]).sum()),
                   "median_abs": float(np.median(ae)), "p95_abs": float(np.quantile(ae, 0.95)), "max_abs": float(ae.max()),
                   "kurtosis": float(np.mean(ae**4) / np.mean(ae**2) ** 2)}
            txt = ""
            if pred:
                row.update(predicted_mc=pred[0]["E_mc"], predicted_mc_err=pred[0]["E_mc_err"], predicted_gain_mc=pred[0]["gain_over_sharp"], predicted_gain_mc_err=pred[0]["gain_err"],
                           predicted_cluster=pred[0]["E_cluster"], predicted_gain_cluster=1 - pred[0]["E_cluster"] / pred_sharp[0]["E_cluster"])
                txt = (f"{pred[0]['E_mc']:.5f}+-{pred[0]['E_mc_err']:.5f}    {100 * pred[0]['gain_over_sharp']:6.1f}%        "
                       f"{pred[0]['E_cluster']:.5f} / {100 * row['predicted_gain_cluster']:5.1f}%")
            if oldrow:
                row["exp6d_measured"] = oldrow[0]["measured"]
                txt += f"      {oldrow[0]['measured']:.5f}"
            res["rows"].append(row)
            print(f"  {name:14s}  {E:.5f}  {boot[s].std():.5f}    {100 * gain:6.1f}%  {100 * gain_b.std():4.1f}%     {txt}")
        print("  distribution of |error|:  weight, median, 95 %, largest, kurtosis")
        for row in res["rows"][-len(names):]:
            print(f"     {row['weight']:14s} {row['median_abs']:.5f}  {row['p95_abs']:.5f}  {row['max_abs']:.5f}  {row['kurtosis']:.1f}")
    (OUT / "holdout.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "table":
        table()
    elif len(sys.argv) > 2 and sys.argv[2] == "nufft":
        # for 10^6 the result is written next to the direct one (holdout_1e6_nufft.npz), as a check of the method
        x = int(float(sys.argv[1]))
        run(x, "nufft", "_nufft" if x == 10**6 else "")
    else:
        run(int(float(sys.argv[1])))
