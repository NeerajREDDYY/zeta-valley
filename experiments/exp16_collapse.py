"""Experiment 16, step 4: the one-variable law, redone with error bars.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp16_collapse.py

Needs: results/exp6/predictions_*.npz (stored prime-sum estimates), results/exp16/window_*.npz (new
large windows), results/exp16/rmt.json (direct random-matrix predictions), results/exp16/explicit_*.npz
(explicit formula with true zeros for the windows up to zero 11000).

What is computed
  u      for a sharp cut u = ln(X*) / ln(t / 2 pi) with X* the geometric mean of the largest prime
         power <= X and the next prime power (the sum is the same for every cut-off between the two);
         for a taper that ends at X, u_max = ln X / ln(t / 2 pi).
  high   every window from zero 10^4 upward (u is the same for all its zeros to 1%): for every cut-off
         the rms and median error of the prime sum, a block-bootstrap standard error, the direct
         random-matrix prediction at the same u, and the band-limit recipe applied to the true zeros of
         the window (periodic window, outer 15% dropped) compared with the prime sum ON THE SAME ZEROS.
  low    zeros 1 to 2000, where ln(t / 2 pi) changes by up to a factor 4.5 inside a window: u is
         assigned to every (zero, cut-off) pair and the pairs are put into bins of u. Compared: the
         prime sum, the explicit formula with true zeros without the pole term (the recipe on true
         zeros, exact) and the random-matrix curve averaged over the same pairs.
  euler  Euler-product cut against sharp cut, same zeros, with paired bootstrap errors.
  gonek  Gonek's taper against the direct random-matrix prediction for the same taper.

Output: results/exp16/collapse.json and the printed tables (collapse.log).
"""

from __future__ import annotations

import json

import numpy as np

from zv import primesum as ps

import exp16_common as c

BLOCK = 25
NBOOT = 400
U_EDGES = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.15, 1.3, 1.5, 1.75, 2.0, 2.3, 2.6, 3.0, 4.0, 6.0, 10.0, 20.0]
NEW_X = {"1e6": [1e4, 1e6, 1e8], "1e10": [1e4, 1e6, 1e7, 1e8]}
RMT = json.loads((c.OUT / "rmt.json").read_text())


def rmt(a, u):
    return RMT["cuts"][f"{a:g}|{c.ukey(u)}"]


def rmt_curve():
    """Sharp-cut random-matrix error as a function of u: log-linear interpolation on the fine grid
    (step 0.05 up to 3.2, then 3.5 ... 16), continued with the 1/u^2 law above 16."""
    pts = sorted((v["u"], v["rms"]) for k, v in RMT["cuts"].items() if v["a"] == 1 and (abs(v["u"] * 20 - round(v["u"] * 20)) < 1e-9))
    gu = np.array([p[0] for p in pts])
    ge = np.log(np.array([p[1] for p in pts]))

    def f(u):
        u = np.asarray(u, dtype=float)
        inside = np.exp(np.interp(np.clip(u, gu[0], gu[-1]), gu, ge))
        return np.where(u > gu[-1], inside * (gu[-1] / np.maximum(u, 1e-9)) ** 2, inside)

    return f


def boot(fun, n):
    return c.boot_stat(fun, n, block=BLOCK, n_boot=NBOOT)


def new_window(label):
    """Merge the files of a new window: dict with zero, index, gap and all error arrays."""
    out = {}
    for tag in c.NEW[label]:
        d = np.load(c.OUT / f"window_{tag}.npz")
        for k in d.files:
            out[k] = d[k]
    out["gap"] = ps.mean_spacing(out["zero"])
    return out


def recipe_on_window(zero, cuts):
    """Band-limit recipe on the true zeros of one window (periodic). Returns errors (cuts, zeros)."""
    x = ps.smooth_count(zero)
    err, num = c.recipe_errors(x, cuts)
    return err


def high_rows(label, zero, cols, source):
    """cols: list of (name, a, u, errors, n1) with n1 the largest prime power in a sharp sum (else None).
    One row per column with all comparisons."""
    n = len(zero)
    inv = float(np.mean(1 / np.log(zero / (2 * np.pi))))
    curve = rmt_curve()
    rec = recipe_on_window(zero, [(a, u) for _, a, u, _, _ in cols])
    rows = []
    for (name, a, u, e, n1), r in zip(cols, rec):
        central = np.isfinite(r)
        r0 = rmt(a, u)
        v, se = boot(lambda ix: [c.rms(e[ix]), c.med(e[ix])], n)
        ec, rc = e[central], r[central]

        def paired(ix):
            return [c.rms(ec[ix]) / c.rms(rc[ix]), c.med(ec[ix]) / c.med(rc[ix])]

        pv, pse = boot(paired, int(central.sum()))
        ok = np.isfinite(ec) & np.isfinite(rc)
        rows.append({
            "window": label, "source": source, "cut": name, "a": a, "u": u, "zeros": n,
            "rms": v[0], "rms_se": se[0], "median": v[1], "median_se": se[1],
            "rmt_rms": r0["rms"], "rmt_rms_se": r0["rms_se"], "rmt_median": r0["median"], "rmt_median_se": r0["median_se"],
            "ratio_rmt": v[0] / r0["rms"], "ratio_rmt_se": float(np.hypot(se[0] / r0["rms"], v[0] * r0["rms_se"] / r0["rms"] ** 2)),
            "ratio_rmt_median": v[1] / r0["median"], "ratio_rmt_median_se": se[1] / r0["median"],
            "central_zeros": int(central.sum()), "rms_central": c.rms(ec), "recipe_rms": c.rms(rc),
            "ratio_recipe": pv[0], "ratio_recipe_se": pse[0], "ratio_recipe_median": pv[1], "ratio_recipe_median_se": pse[1],
            "correlation": float(np.corrcoef(ec[ok], rc[ok])[0, 1]), "rms_difference": c.rms((ec - rc)[ok]),
            "no_crossing": int(np.isnan(e).sum()),
        })
        if n1 is not None:
            # the cut-off could equally be put anywhere from n1 to the next prime power: range of the prediction
            n2 = c.effective_cut(n1) ** 2 / n1
            rows[-1]["rmt_rms_if_cut_at_last_term"] = float(curve(np.log(n1) * inv))
            rows[-1]["rmt_rms_if_cut_at_next_term"] = float(curve(np.log(n2) * inv))
    return rows


def high():
    rows = []
    for label in c.HIGH:
        s = c.stored(label)
        inv = float(np.mean(1 / s["logt"]))
        cols = [(f"sharp {X}", 1.0, np.log(c.effective_cut(X)) * inv, s[f"sharp_{X}"], c.largest_prime_power(X)) for X in c.CUTS]
        cols += [(f"gonek {X}", 0.5, 2 * np.log(X) * inv, s[f"gonek_{X}"], None) for X in c.CUTS_GONEK]
        rows += high_rows(label, s["zero"], cols, "exp6")
    for label, Xs in NEW_X.items():
        w = new_window(label)
        inv = float(np.mean(1 / np.log(w["zero"] / (2 * np.pi))))
        cols, seen = [], set()
        for X in Xs:
            for k in range(1, 9):
                b = round(X ** (k / 8), 9)
                n_last = c.largest_prime_power(b)
                if n_last in seen:
                    continue
                seen.add(n_last)
                cols.append((f"sharp {n_last}", 1.0, np.log(c.effective_cut(b)) * inv, w[f"sharp_{X:g}_{k}"], n_last))
            for a in c.A_GRID[1:]:
                cols.append((f"a={a:g} X={X:g}", a, np.log(X) * inv, w[f"fam_{X:g}_{a:g}"], None))
        rows += high_rows(label, w["zero"], cols, "exp16")
    return rows


def low():
    """Bins of per-zero u for the windows of zeros 1 to 2000 (and, as a check, the 1e4 window)."""
    curve = rmt_curve()
    rows, identity = [], []
    for label in c.LOW + ["1e4"]:
        s = c.stored(label)
        ex = np.load(c.OUT / f"explicit_{label}.npz")
        n = len(s["zero"])
        U = np.array([np.log(c.effective_cut(X)) / s["logt"] for X in c.CUTS])      # cuts, zeros
        P = np.array([s[f"sharp_{X}"] for X in c.CUTS])
        R = np.array([ex[f"recipe_{X}"] for X in c.CUTS])
        F = np.array([ex[f"formula_{X}"] for X in c.CUTS])
        for X, p, f in zip(c.CUTS, P, F):
            d = np.abs(p - f)
            identity.append({"window": label, "X": X, "median_abs_difference": float(np.nanmedian(d)),
                             "rms_difference": c.rms(p - f), "share_above_1e-3": float(np.mean(d > 1e-3))})
        C2 = curve(U) ** 2
        for lo, hi in zip(U_EDGES[:-1], U_EDGES[1:]):
            m = (U >= lo) & (U < hi)
            if m.sum() < 60:
                continue

            def stat(ix):
                mm = m[:, ix]
                p, r, c2, u = P[:, ix][mm], R[:, ix][mm], C2[:, ix][mm], U[:, ix][mm]
                pred = np.sqrt(np.mean(c2)) if len(c2) else np.nan
                return [c.rms(p), c.rms(r), pred, c.rms(p) / pred, c.rms(r) / pred, c.rms(p) / c.rms(r), c.med(r), np.mean(u) if len(u) else np.nan]

            v, se = boot(stat, n)
            rows.append({"window": label, "u_lo": lo, "u_hi": hi, "pairs": int(m.sum()), "zeros_involved": int(m.any(axis=0).sum()),
                         "u_mean": v[7], "prime_sum_rms": v[0], "prime_sum_rms_se": se[0], "zeros_only_rms": v[1], "zeros_only_rms_se": se[1],
                         "rmt": v[2], "ratio_prime_sum_rmt": v[3], "ratio_prime_sum_rmt_se": se[3],
                         "ratio_zeros_only_rmt": v[4], "ratio_zeros_only_rmt_se": se[4],
                         "ratio_prime_sum_zeros_only": v[5], "ratio_prime_sum_zeros_only_se": se[5], "zeros_only_median": v[6]})
    return rows, identity


def euler():
    rows = []
    for label in c.LOW + c.HIGH:
        s = c.stored(label)
        n = len(s["zero"])
        for X in c.CUTS:
            a, b = s[f"sharp_{X}"], s[f"euler_{X}"]
            v, se = boot(lambda ix: [c.rms(b[ix]) / c.rms(a[ix]) - 1, c.rms(a[ix]), c.rms(b[ix])], n)
            rows.append({"window": label, "X": X, "sharp": v[1], "euler": v[2], "euler_over_sharp_minus_1": v[0], "se": se[0]})
    return rows


def main():
    res = {"block": BLOCK, "bootstrap_samples": NBOOT}
    res["high"] = high()
    res["low"], res["identity"] = low()
    res["euler"] = euler()

    # how large is the sampling scatter of an rms over N levels in the random-matrix model?
    st = np.load(c.OUT / "rmt_samples.npy")
    keys = list(RMT["cuts"].keys())
    res["rmt_sample_scatter"] = {}
    for u in (0.5, 0.8, 1.0, 1.5, 2.0, 3.0):
        i = keys.index(f"1|{c.ukey(u)}")
        per = np.sqrt(st[:, i, 1] / st[:, i, 0])
        res["rmt_sample_scatter"][str(u)] = float(per.std(ddof=1) / per.mean())
    (c.OUT / "collapse.json").write_text(json.dumps(res, indent=1))

    print("Relative scatter of the rms error between random-matrix samples of 1400 levels:", {k: round(v, 4) for k, v in res["rmt_sample_scatter"].items()})
    print("\nHIGH WINDOWS, sharp cut: prime sum against random matrices and against the recipe on the same zeros")
    print(" window  src    cut              u     rms     +-     RMT     ratio  +-    med/RMTmed  | central: ratio to recipe +-   median-ratio  corr   rms diff")
    for r in res["high"]:
        if r["a"] != 1:
            continue
        print(f" {r['window']:>5} {r['source']:>5} {r['cut']:>16} {r['u']:6.3f} {r['rms']:.5f} {r['rms_se']:.5f} {r['rmt_rms']:.5f}  {r['ratio_rmt']:.3f} {r['ratio_rmt_se']:.3f}   "
              f"{r['ratio_rmt_median']:.3f}      |  {r['ratio_recipe']:.3f} {r['ratio_recipe_se']:.3f}   {r['ratio_recipe_median']:.3f}   {r['correlation']:.3f}  {r['rms_difference']:.5f}")
    print("\nHIGH WINDOWS, tapers (a = 0.5 with 'gonek' = stored runs of experiment 6)")
    for r in res["high"]:
        if r["a"] == 1:
            continue
        print(f" {r['window']:>5} {r['source']:>5} {r['cut']:>16} {r['u']:6.3f} {r['rms']:.5f} {r['rms_se']:.5f} {r['rmt_rms']:.5f}  {r['ratio_rmt']:.3f} {r['ratio_rmt_se']:.3f}   "
              f"{r['ratio_rmt_median']:.3f}      |  {r['ratio_recipe']:.3f} {r['ratio_recipe_se']:.3f}   {r['ratio_recipe_median']:.3f}   {r['correlation']:.3f}  {r['rms_difference']:.5f}")
    print("\nLOW WINDOWS, bins of per-zero u")
    print("   window    u bin      pairs zeros  <u>   prime sum  +-     zeros only +-      RMT     primes/RMT +-    zeros-only/RMT +-   primes/zeros-only +-")
    for r in res["low"]:
        print(f" {r['window']:>9} {r['u_lo']:5.2f}-{r['u_hi']:5.2f} {r['pairs']:5d} {r['zeros_involved']:5d} {r['u_mean']:5.2f}  {r['prime_sum_rms']:.5f} {r['prime_sum_rms_se']:.5f}  "
              f"{r['zeros_only_rms']:.5f} {r['zeros_only_rms_se']:.5f}  {r['rmt']:.5f}   {r['ratio_prime_sum_rmt']:6.3f} {r['ratio_prime_sum_rmt_se']:.3f}    "
              f"{r['ratio_zeros_only_rmt']:.3f} {r['ratio_zeros_only_rmt_se']:.3f}      {r['ratio_prime_sum_zeros_only']:6.3f} {r['ratio_prime_sum_zeros_only_se']:.3f}")
    print("\nIDENTITY CHECK: explicit formula (100000 zeros, with pole term) against the stored prime-sum estimates")
    for r in res["identity"]:
        print(f" {r['window']:>9} X = {r['X']:>8}  median |difference| {r['median_abs_difference']:.2e}  rms {r['rms_difference']:.2e}  share above 0.001 gaps {r['share_above_1e-3']:.3f}")
    print("\nEULER PRODUCT AGAINST SHARP CUT: rms(euler)/rms(sharp) - 1 in percent (standard error)")
    print("        X " + " ".join(f"{w:>12}" for w in c.LOW + c.HIGH))
    for X in c.CUTS:
        cells = [next(r for r in res["euler"] if r["window"] == w and r["X"] == X) for w in c.LOW + c.HIGH]
        print(f" {X:>8} " + " ".join(f"{100 * r['euler_over_sharp_minus_1']:+6.1f} ({100 * r['se']:3.1f})" for r in cells))


if __name__ == "__main__":
    main()
