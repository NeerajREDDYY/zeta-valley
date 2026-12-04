"""Experiment 15, the step at X = q t / 2 pi: a deviation from the random-matrix curve that comes from Gram's law.

    PYTHONPATH=src .venv/bin/python experiments/exp15_gram.py

Part A. For the true zeros gamma of each L-function: the mean of exp(2 i theta(gamma)), times
L = 2 pi * density. For random-matrix levels there is no preferred phase and the mean is 0. For zeros,
the classical argument (the sum over zeros of the factor of the functional equation, by the lemma of
Gonek used for Landau's formula) gives
        mean of exp(2 i theta_chi(gamma)) = - (q / phi(q)) / L,       L = ln(q t / 2 pi)
(zeros avoid the Gram points). In the unfolded variable x = theta/pi this is a sharp line at frequency
u = 1 in the spectrum of the zeros, of relative strength 1/L. It is caught by the prime sum exactly when
X passes q t / 2 pi. Another way to see that the mean cannot be 0: at a zero, theta(gamma)/pi = n - 1/2 - S
with S the mean of S(t) just below and just above the zero, so exp(2 i theta(gamma)) = -exp(-2 pi i S), and
S is small (rms about 0.3). This holds for every L-function, also in degree 2.

Part B. The error of the prime-sum estimate, divided by the random-matrix prediction at the same u,
binned by v = ln X - L = ln( X / (q t / 2 pi) ) instead of u. A step at v = 0 is the line of part A.

Output: results/exp15/gram.json
"""

from __future__ import annotations

import json
import math

import numpy as np

from zv import RESULTS, lfun
from zv import zeros as zz

OUT = RESULTS / "exp15"
L_EDGES = [4.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0]
DV = math.log(2.0) / 9  # bin width in v; v = 0 and v = +-ln 2 are bin edges
V_EDGES = DV * np.arange(-21, 22)
SINGLE = ["zeta", "chi3", "chi4", "chi5", "chi5c_a", "chi5c_b", "chi7c_a", "chi7c_b"]
FAMILIES = ["q100", "q1000", "q10000", "q100000"]


def phi(q):
    return sum(1 for a in range(1, q + 1) if math.gcd(a, q) == 1)


def mobius(n):
    out, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            out = -out
        p += 1
    return -out if n > 1 else out


def jack_mean(values, n_jack=20, groups=None):
    """Mean of complex values with a jackknife error (contiguous blocks, or groups)."""
    n = len(values)
    lab = (np.arange(n) * n_jack // n) if groups is None else np.unique(groups, return_inverse=True)[1]
    k = lab.max() + 1
    sums = np.array([values[lab == g].sum() for g in range(k)])
    cnts = np.array([(lab == g).sum() for g in range(k)])
    loo = (sums.sum() - sums) / (cnts.sum() - cnts)
    m = values.mean()
    err = math.sqrt((k - 1) / k * np.sum(np.abs(loo - loo.mean()) ** 2))
    return m, err


def load_single(name):
    if name == "zeta":
        return lfun.DirichletL(1, 1), zz.load_zeros_float(100000), None
    p = OUT / "zeros" / f"{name}.json"
    if not p.exists():
        return None
    info = json.loads(p.read_text())
    return lfun.DirichletL(info["q"], info["l"]), np.load(OUT / "zeros" / f"{name}.npz")["zeros"], None


def family_members(fam):
    out = []
    for m in sorted((OUT / "zeros").glob("q*.json")):
        info = json.loads(m.read_text())
        if info.get("family") == fam:
            out.append(info)
    return out


def main():
    g = json.loads((OUT / "reference_curve.json").read_text())
    curve = lfun.curve_fn(g["u"], g["rms_error"])
    result = {"bias": {}, "steps": {}}

    print("Part A. L * mean of exp(2 i theta(gamma)) over the zeros; prediction: -q/phi(q), imaginary part 0")
    for name in SINGLE:
        got = load_single(name)
        if got is None:
            continue
        obj, zero, _ = got
        zero = zero[30:]
        L = 2 * np.pi * obj.density(zero)
        val = L * np.exp(2j * (obj.theta(zero)))
        rows = []
        for lo, hi in zip(L_EDGES[:-1], L_EDGES[1:]):
            r = (L >= lo) & (L < hi)
            if r.sum() < 300:
                continue
            m, e = jack_mean(val[r])
            m2, e2 = jack_mean((L * np.exp(4j * obj.theta(zero)))[r])
            rows.append({"L_lo": lo, "L_hi": hi, "zeros": int(r.sum()), "re": float(m.real), "im": float(m.imag), "err": float(e),
                         "second_harmonic_re": float(m2.real), "second_harmonic_im": float(m2.imag), "second_harmonic_err": float(e2)})
            print(f"  {name:8s} L {lo:.0f}-{hi:.0f}  {r.sum():6d} zeros   {m.real:+.3f} {m.imag:+.3f}i  +- {e:.3f}    "
                  f"(prediction {-obj.q / phi(obj.q):+.3f});   second harmonic exp(4 i theta): {m2.real:+.3f} {m2.imag:+.3f}i +- {e2:.3f}")
        result["bias"][name] = {"prediction": -obj.q / phi(obj.q), "windows": rows}
    for fam in FAMILIES:
        vals, grp = [], []
        for info in family_members(fam):
            obj = lfun.DirichletL(info["q"], info["l"])
            zero = np.load(OUT / "zeros" / f"{info['name']}.npz")["zeros"][3:]
            L = 2 * np.pi * obj.density(zero)
            vals.append(L * np.exp(2j * obj.theta(zero)))
            grp.append(np.full(len(zero), info["q"]))
        if not vals:
            continue
        vals, grp = np.concatenate(vals), np.concatenate(grp)
        m, e = jack_mean(vals, groups=grp)
        result["bias"][fam] = {"prediction": -1.0, "zeros": int(len(vals)), "re": float(m.real), "im": float(m.imag), "err": float(e)}
        print(f"  {fam:8s} all zeros but the lowest 3 of each member: {len(vals)} zeros   {m.real:+.3f} {m.imag:+.3f}i +- {e:.3f}   (prediction about -1.00)")
    for name in ("delta", "e11"):
        p = OUT / "zeros" / f"{name}.npz"
        if not p.exists():
            continue
        import sys
        sys.path.insert(0, str(RESULTS.parent / "experiments"))
        info = json.loads((OUT / "zeros" / f"{name}.json").read_text())
        obj = lfun.Degree2L(name, info["weight"], info["level"], info["eps"], [0, 1])
        zero = np.load(p)["zeros"][10:]
        L = 2 * np.pi * obj.density(zero)
        m, e = jack_mean(L * np.exp(2j * obj.theta(zero)))
        result["bias"][name] = {"zeros": int(len(zero)), "re": float(m.real), "im": float(m.imag), "err": float(e)}
        print(f"  {name:8s} (degree 2) {len(zero)} zeros   {m.real:+.3f} {m.imag:+.3f}i +- {e:.3f}   (no formula for the constant was derived here)")

    print("\nPart C. lines of the zeros at other frequencies: L * mean of exp(2 i theta(gamma)) * y^(i gamma), y = a/b")
    print("   prediction (same lemma): - (q/phi(q)) * mu(a) chi(a) conj(chi(b)) sqrt(a) / (phi(a) sqrt(b));  0 if y is irrational")
    ys = [(1, 1), (2, 1), (1, 2), (3, 1), (1, 3), (4, 1), (1, 4), (5, 1), (1, 5), (6, 1), (7, 1), (10, 1), (3, 2), (2, 3), (5, 2), (5, 3), (30, 1)]
    result["lines"] = {}
    for name in ("zeta", "chi3", "chi4", "chi5", "chi5c_a", "chi7c_a"):
        got = load_single(name)
        if got is None:
            continue
        obj, zero, _ = got
        zero = zero[30:]
        L = 2 * np.pi * obj.density(zero)
        base = L * np.exp(2j * obj.theta(zero))
        rows = []
        print(f"  {name} ({len(zero)} zeros)")
        for a, b in ys + [(0, 0)]:
            if a == 0:
                y, pred, lab = math.exp(0.5), 0.0, "sqrt(e)"
            else:
                y, lab = a / b, f"{a}/{b}"
                chi_a = obj.values[a % obj.q]
                chi_b = obj.values[b % obj.q]
                pred = -(obj.q / phi(obj.q)) * mobius(a) * chi_a * np.conj(chi_b) * math.sqrt(a) / (phi(a) * math.sqrt(b))
            m, e = jack_mean(base * np.exp(1j * math.log(y) * zero))
            rows.append({"y": lab, "measured_re": float(m.real), "measured_im": float(m.imag), "err": float(e),
                         "predicted_re": float(np.real(pred)), "predicted_im": float(np.imag(pred))})
            print(f"     y = {lab:8s} measured {m.real:+.3f} {m.imag:+.3f}i +- {e:.3f}    predicted {np.real(pred):+.3f} {np.imag(pred):+.3f}i")
        result["lines"][name] = rows

    print("\nPart B. measured error / random-matrix prediction, binned by v = ln(X / (q t / 2 pi))")
    sets = {}
    for name in SINGLE:
        p = OUT / "pred" / f"{name}.npz"
        if p.exists():
            d = np.load(p)
            sets[name] = ({k: d[k] for k in d.files}, None, 30)
    for fam in FAMILIES:
        parts = []
        for info in family_members(fam):
            p = OUT / "pred" / f"{info['name']}.npz"
            if p.exists():
                d = np.load(p)
                parts.append(({k: d[k] for k in d.files}, info["q"]))
        if parts:
            nc = min(p[0]["err"].shape[1] for p in parts)
            d = {k: np.concatenate([p[0][k][:, :nc] if p[0][k].ndim == 2 else p[0][k] for p in parts]) for k in ("err", "u", "gap", "index", "zero")}
            d["cut_last"] = None
            d["logx"] = np.concatenate([np.log(p[0]["cut_last"][:nc].astype(float))[None, :].repeat(len(p[0]["zero"]), 0) for p in parts])
            sets[fam] = (d, np.concatenate([np.full(len(p[0]["zero"]), p[1]) for p in parts]), 3)
    for name, (d, groups, skip) in sets.items():
        L = 2 * np.pi / d["gap"]
        logx = d["logx"] if d.get("logx") is not None else np.log(d["cut_last"].astype(float))[None, :].repeat(len(L), 0)
        v = logx - L[:, None]
        rows_out = []
        for lo, hi in zip(L_EDGES[:-1], L_EDGES[1:]):
            rows = (L >= lo) & (L < hi) & (d["index"] > skip)
            if rows.sum() < 400:
                continue
            t = lfun.bin_ratios(d["err"], d["u"], curve, rows=rows, edges=V_EDGES, key=v, groups=groups, min_points=300)
            rows_out.append({"L_lo": lo, "L_hi": hi, "zeros": int(rows.sum()), "L_mean": float(L[rows].mean()),
                             "v": [b["key"] for b in t], "ratio": [b["ratio"] for b in t], "ratio_err": [b["ratio_err"] for b in t],
                             "rms": [b["rms"] for b in t]})
            print(f"  {name:8s} L {lo:.0f}-{hi:.0f} ({rows.sum()} zeros):")
            print("      v     " + " ".join(f"{b['key']:+.2f}" for b in t))
            print("      ratio " + " ".join(f"{b['ratio']:5.2f}" for b in t))
            by_edge = {round(b["u_lo"] / DV): b for b in t}
            for label, k in (("X = q t / 2 pi", 0), ("X = 2 q t / 2 pi", 9), ("X = (1/2) q t / 2 pi", -9)):
                lo_b, hi_b = by_edge.get(k - 1), by_edge.get(k)
                if lo_b and hi_b:
                    step = hi_b["ratio"] / lo_b["ratio"] - 1
                    err = (hi_b["ratio"] / lo_b["ratio"]) * math.hypot(hi_b["ratio_err"] / hi_b["ratio"], lo_b["ratio_err"] / lo_b["ratio"])
                    rows_out[-1].setdefault("steps", {})[label] = {"below": lo_b["ratio"], "above": hi_b["ratio"], "step": step, "err": err}
                    print(f"      step at {label}: ratio {lo_b['ratio']:.3f} just below, {hi_b['ratio']:.3f} just above: {step:+.1%} +- {err:.1%}")
        result["steps"][name] = rows_out
    (OUT / "gram.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
