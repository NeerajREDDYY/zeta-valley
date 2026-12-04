"""Experiment 8b, shared pieces: the data sets, the one selection rule, and the reading of a formula as waves.

Experiment 8b repairs Experiment 8 (symbolic regression on the zeta zeros). Rules used everywhere:

  Data.       Pairs (t_n, d_n): zero and its shift from the smooth count, in gaps.
              Truth: d_n = S(t_n) = - sum over prime powers of sin(t_n ln p^m) / (pi m p^(m/2)).
  Hold-out.   A fixed random quarter of the points is kept away from the search.
  Selection.  From the list of formulas a run returns (one per size), take the one with the
              smallest error on the held-out quarter (the simplest one if several tie).
  Reading.    The chosen formula is expanded so that products of sines become sums of waves.
              A wave counts if its amplitude is at least FLOOR = 0.003 gaps (the floor of the Fourier baseline).
  Matching.   A wave "is a prime power" if its frequency is within a quarter of the frequency
              resolution 2 pi / (t_last - t_first) of ln(p^m), for p^m below e^5.
              Every other counted wave is an "other wave" (a false one), except waves slower than a
              quarter of the resolution, which are trends. Other waves within one resolution of a
              prime power are also listed as "near misses" (they stay false in the counts).
"""

from __future__ import annotations

import json
import signal

import numpy as np
import sympy
from sympy.simplify.fu import TR8

from zv import RESULTS, surrogate
from zv import primesum as ps
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp8b"
RUNS = OUT / "runs"
OLD = RESULTS / "exp8"
W_MAX = 5.0
FLOOR = 0.003
TOL = 0.25  # in units of the frequency resolution
X0, X1 = sympy.Symbol("x0"), sympy.Symbol("x1")
STRONG_NOISE = {100: 0.4479, 1000: 0.4754}  # the level used by mistake in Experiment 8 (std of d - three instead of d + three)
FAKE_PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]


# ---------------------------------------------------------------- arithmetic helpers


def prime_power(n: int):
    """(p, m) if n = p^m, else None."""
    if n < 2:
        return None
    p = next(d for d in range(2, n + 1) if n % d == 0)
    m, r = 0, n
    while r % p == 0:
        r //= p
        m += 1
    return (p, m) if r == 1 else None


PRIME_POWERS = [n for n in range(2, int(np.exp(W_MAX)) + 1) if prime_power(n)]


def theory_amplitude(n: int) -> float:
    p, m = prime_power(n)
    return 1.0 / (np.pi * m * np.sqrt(n))


def match_prime_power(w: float, resolution: float, tol: float = TOL):
    """The prime power n below e^5 with |ln n - w| <= tol * resolution, or None."""
    if not (0 < w <= W_MAX + 1e-9):
        return None
    n = int(round(np.exp(w)))
    for cand in (n - 1, n, n + 1):
        if cand in PRIME_POWERS and abs(np.log(cand) - w) <= tol * resolution:
            return cand
    return None


def chance_cover(resolution: float, lo: float, hi: float, tol: float = TOL, targets=None) -> float:
    """Share of the frequency axis [lo, hi] that lies within tol * resolution of a target (default: ln of prime powers)."""
    targets = [np.log(n) for n in PRIME_POWERS] if targets is None else targets
    w = np.linspace(lo, hi, 200001)
    cov = np.zeros(len(w), bool)
    for x in targets:
        cov |= np.abs(w - x) <= tol * resolution
    return float(cov.mean())


# ---------------------------------------------------------------- data sets


def shifts(levels):
    n = np.arange(1, len(levels) + 1)
    return (n - 0.5) - ps.smooth_count(levels)


def three_waves(t):
    """The three strongest waves of the truth, with the true sign."""
    return -sum(np.sin(np.log(p) * t) / (np.pi * np.sqrt(p)) for p in (2, 3, 5))


def random_split(n: int):
    """Fixed random split: three quarters for the search, one quarter held out."""
    perm = np.random.default_rng(2026 + n).permutation(n)
    test = np.sort(perm[: n // 4])
    train = np.sort(perm[n // 4 :])
    return train, test


def unit_noise(count: int):
    """The same random numbers as the noise of Experiment 8 (generator seed 11, first 100 then 1000 draws), with std 1."""
    rng = np.random.default_rng(11)
    z100 = rng.normal(0, 1, 100)
    z1000 = rng.normal(0, 1, 1000)
    return {100: z100, 1000: z1000}[count]


def residual_after_primes():
    """Zeros 1 to 2000: (zero - zero predicted by Gonek's tapered prime sum with X = 1000, terms up to 10^6) in gaps."""
    parts = [np.load(RESULTS / "exp6" / f"predictions_{w}.npz") for w in ("1-100", "101-1000", "1001-2000")]
    zero = np.concatenate([p["zero"] for p in parts])
    pred = np.concatenate([p["gonek_1000"] for p in parts])
    resid = (zero - pred) / ps.mean_spacing(zero)
    return zero, resid - resid.mean()


_CACHE: dict = {}


def dataset(name: str) -> dict:
    """Return dict(X, y, train, test, resolution, note). X has one column (t) except for the two-stage sets."""
    if name in _CACHE:
        return _CACHE[name]
    note = ""
    if name.startswith("resid_"):
        t, resid = residual_after_primes()
        kind = name[len("resid_") :]
        if kind == "real":
            y = resid
        elif kind.startswith("shuf"):
            y = np.random.default_rng(100 + int(kind[4:])).permutation(resid)
        elif kind.startswith("plant"):
            amp = {"A": 0.0013, "B": 0.0026, "C": 0.0052}[kind[5:]]
            y = np.random.default_rng(200).permutation(resid) + amp * np.sin(0.9 * t)
            note = f"shuffled residual (seed 200) + {amp} sin(0.9 t)"
        else:
            raise ValueError(name)
        idx = np.arange(len(t))
        train, test = idx[0::2], idx[1::2]  # odd-numbered zeros (n = 1, 3, ...) for the search, even-numbered held out
        X = t[:, None]
        y = y / resid.std()  # in units of the rms residual (0.0041 gaps), so that the search works with numbers near 1
        note = (note + "; " if note else "") + f"target divided by the rms residual {resid.std():.6f} gaps"
    elif name.startswith("peaks_"):
        base = json.loads((OLD / "baseline.json").read_text())["staircase_first_100000"]
        rows = [r for r in base["peaks"] if r["prime"]]
        if name == "peaks_primes":
            rows = [r for r in rows if r["power"] == 1]
            X = np.array([[r["frequency"]] for r in rows])
        else:
            X = np.array([[r["frequency"], float(r["power"])] for r in rows])
        y = np.array([r["amplitude"] for r in rows])
        train, test = random_split(len(y))
        t = X[:, 0]
    else:
        kind, count = name.rsplit("_N", 1)
        count = int(count)
        zeros = load_zeros_float(100000)[:count]
        t = zeros
        if kind == "zeta":
            y = shifts(t)
        elif kind == "planted1":
            y = -np.sin(np.log(2) * t) / (np.pi * np.sqrt(2))
        elif kind == "planted3":
            y = three_waves(t)
        elif kind == "planted3_noise":
            level = float(np.std(shifts(t) - three_waves(t)))  # the part of the real data not carried by the three waves
            y = three_waves(t) + level * unit_noise(count)
            note = f"noise std {level:.4f}"
        elif kind == "planted3_noise_strong":
            y = three_waves(t) + STRONG_NOISE[count] * unit_noise(count)
            note = f"noise std {STRONG_NOISE[count]:.4f} (the level used by mistake in Experiment 8)"
        elif kind == "fake":
            y = -sum(np.sin(np.log(p + 0.5) * t) / (np.pi * np.sqrt(p)) for p in FAKE_PRIMES)
            note = "waves at ln(p + 1/2), p <= 47, amplitudes 1/(pi sqrt p)"
        elif kind == "fakegue":
            t = surrogate.surrogate_levels("gue", count, 1)
            y = -sum(np.sin(np.log(p + 0.5) * t) / (np.pi * np.sqrt(p)) for p in FAKE_PRIMES)
            note = "the fake-prime waves sampled at random-matrix levels (sample 1) instead of at the zeros"
        elif kind.startswith("gue"):
            t = surrogate.surrogate_levels("gue", count, int(kind[3:]))
            d = shifts(t)
            y = d - np.polyval(np.polyfit(t, d, 1), t)  # linear trend removed
            note = "random-matrix levels, linear trend removed"
        else:
            raise ValueError(name)
        train, test = random_split(count)
        X = t[:, None]
    if not name.startswith("peaks_"):
        y = y - y[train].mean()  # centred on the search points (not for the amplitude law, where the level matters)
    out = dict(X=X, y=y, train=train, test=test, resolution=float(2 * np.pi / (t.max() - t.min())), note=note)
    _CACHE[name] = out
    return out


# ---------------------------------------------------------------- the selection rule


def select(front):
    """Index of the formula with the smallest held-out error (the simplest one if several are within 1e-9 relative)."""
    ok = [i for i, r in enumerate(front) if r["loss_test"] is not None and np.isfinite(r["loss_test"])]
    if not ok:
        return None
    best = min(front[i]["loss_test"] for i in ok)
    ties = [i for i in ok if front[i]["loss_test"] <= best * (1 + 1e-9) + 1e-300]
    return min(ties, key=lambda i: front[i]["complexity"])


def select_two_percent(front, var):
    """The rule of Experiment 8, kept for comparison: walk from simple to complex, keep the last formula
    that improves the explained variance of the search points by at least 2%."""
    kept, last = None, 0.0
    for i in sorted(range(len(front)), key=lambda i: front[i]["complexity"]):
        share = 1 - front[i]["loss_train"] / var
        if share >= last + 0.02:
            kept, last = i, share
    return kept


# ---------------------------------------------------------------- reading a formula as waves


class _Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise _Timeout()


def _phasor_terms(expr):
    """Split an expanded expression into wave terms, other trig terms and the rest.

    Returns (waves, others, rest): waves is a list of (frequency, coefficient(x0), phase, kind),
    meaning coefficient * sin(frequency * x0 + phase) after sign fixing.
    """
    waves, others, rest = [], [], []
    for term in sympy.Add.make_args(expr):
        trig = term.atoms(sympy.sin, sympy.cos)
        if not trig:
            if not term.is_polynomial(X0):
                raise ValueError("term that is neither a polynomial nor a sine")
            rest.append(term)
            continue
        coef, dep = term.as_independent(sympy.sin, sympy.cos)
        if len(trig) != 1 or not isinstance(dep, (sympy.sin, sympy.cos)) or not coef.is_polynomial(X0) or not dep.args[0].is_polynomial(X0):
            raise ValueError("term that is not polynomial x sine of a polynomial")
        arg = dep.args[0]
        slope = sympy.diff(arg, X0)
        if not slope.is_number:
            others.append(term)  # a sine whose frequency changes with t ("chirp"): not a wave
            continue
        a = float(slope)
        b = float(arg.subs(X0, 0))
        if isinstance(dep, sympy.cos):
            b += np.pi / 2  # cos(u) = sin(u + pi/2)
        if a < 0:  # sin(-|a| x + b) = -sin(|a| x - b)
            a, b, coef = -a, -b, -coef
        waves.append((a, coef, b))
    return waves, others, rest


def read_waves(equation: str, t: np.ndarray, floor: float = FLOOR, seconds: int = 60) -> dict:
    """Read a formula in x0 as a list of waves.

    Products of sines are turned into sums (sin a sin b = [cos(a-b) - cos(a+b)] / 2, and so on).
    For every frequency, the amplitude is the root mean square over the data points of the size of the wave
    (a coefficient that depends on t is allowed; the wave is then marked "modulated").
    Returns dict(status, waves=[{frequency, amplitude, modulated}], other_terms=[...], check).
    """
    old = signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(seconds)
    try:
        expr = sympy.sympify(equation, locals={"x0": X0, "x1": X1})
        full = sympy.lambdify(X0, expr, "numpy")
        expanded = sympy.expand(TR8(sympy.expand(expr)))
        waves, others, rest = _phasor_terms(expanded)
    except _Timeout:
        return {"status": "timeout", "waves": [], "other_terms": []}
    except Exception as err:  # noqa: BLE001
        return {"status": f"error: {type(err).__name__}", "waves": [], "other_terms": []}
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)

    t = np.asarray(t, dtype=float)
    groups: dict = {}
    for a, coef, b in waves:
        c = np.broadcast_to(np.asarray(sympy.lambdify(X0, coef, "numpy")(t), dtype=float), t.shape)
        key = round(a, 9)
        groups[key] = groups.get(key, 0) + c * np.exp(1j * b)
    out, recon = [], np.zeros_like(t)
    for a, ph in sorted(groups.items()):
        if a == 0:
            recon = recon + np.imag(ph)
            continue
        size = np.abs(ph)
        amp = float(np.sqrt(np.mean(size**2)))
        recon = recon + np.imag(ph * np.exp(1j * a * t))
        if amp >= floor:
            out.append({"frequency": float(a), "amplitude": amp, "modulated": bool(np.std(size) > 1e-3 * max(amp, 1e-300))})
    other_terms = []
    for term in others:
        v = np.broadcast_to(np.asarray(sympy.lambdify(X0, term, "numpy")(t), dtype=float), t.shape)
        recon = recon + v
        rms = float(np.sqrt(np.mean(v**2)))
        if rms >= floor / np.sqrt(2):
            other_terms.append({"term": str(term)[:120], "rms": rms})
    for term in rest:
        recon = recon + np.broadcast_to(np.asarray(sympy.lambdify(X0, term, "numpy")(t), dtype=float), t.shape)
    direct = np.broadcast_to(np.asarray(full(t), dtype=float), t.shape)
    check = float(np.max(np.abs(recon - direct)))
    return {"status": "ok" if check < 1e-6 * max(1.0, float(np.max(np.abs(direct)))) else "mismatch", "waves": out, "other_terms": other_terms, "check": check}


def spectrum_waves(equation: str, t_lo: float, t_hi: float, resolution: float, floor: float = FLOOR, w_max: float = 5.5) -> dict:
    """Fallback for formulas that cannot be expanded (other operators than + x sin): take the formula on a fine
    grid in t, Fourier-analyse it with a Hann taper, and list the peaks above the floor, strongest first, at least six
    resolutions apart (as in the Fourier baseline; this skips the side ripples of a strong peak)."""
    expr = sympy.sympify(equation, locals={"x0": X0, "x1": X1})
    f = sympy.lambdify(X0, expr, "numpy")
    grid = np.arange(t_lo, t_hi, 0.05)
    with np.errstate(all="ignore"):
        y = np.broadcast_to(np.asarray(f(grid), dtype=float), grid.shape).copy()
    if not np.all(np.isfinite(y)):
        return {"status": "not finite on the grid", "waves": [], "other_terms": []}
    taper = np.sin(np.pi * (grid - grid[0]) / (grid[-1] - grid[0])) ** 2
    y = y - np.sum(taper * y) / taper.sum()
    w = np.arange(0.02, w_max, resolution / 8)
    amp = np.empty(len(w))
    ty = taper * y
    for i in range(0, len(w), 500):
        amp[i : i + 500] = np.abs(2 * (ty[None, :] * np.exp(-1j * w[i : i + 500, None] * grid[None, :])).sum(1) / taper.sum())
    idx = [i for i in range(1, len(w) - 1) if amp[i] > amp[i - 1] and amp[i] >= amp[i + 1] and amp[i] > floor]
    idx.sort(key=lambda i: -amp[i])
    chosen = []
    for i in idx:
        if all(abs(w[i] - w[j]) > 6 * resolution for j in chosen):
            chosen.append(i)
    waves = []
    for i in sorted(chosen):
        y0, y1, y2 = amp[i - 1], amp[i], amp[i + 1]
        sh = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
        waves.append({"frequency": float(w[i] + sh * (w[1] - w[0])), "amplitude": float(y1 - 0.25 * (y0 - y2) * sh), "modulated": False})
    return {"status": "ok (spectrum)", "waves": waves, "other_terms": []}


def classify_waves(waves, resolution: float, extra_targets=None) -> dict:
    """Sort the waves of a formula.

    prime_powers        frequency within a quarter resolution of ln(p^m)
    fake_hits           the same for the made-up frequencies of the fake-prime control (extra_targets: {label: frequency})
    slow                frequency below a quarter resolution (less than a quarter of a cycle over the data): a trend, not a wave
    other_frequencies   every other wave
    near_misses         those of the other waves that are within one resolution of ln(p^m): [integer, frequency]
    """
    hits, fake_hits, other, near, slow = [], [], [], [], []
    for wv in waves:
        w = wv["frequency"]
        if w < TOL * resolution:
            slow.append(round(w, 6))
            continue
        n = match_prime_power(w, resolution)
        if n is not None:
            hits.append(n)
            continue
        label = None
        if extra_targets:
            for lab, x in extra_targets.items():
                if abs(x - w) <= TOL * resolution:
                    label = lab
        if label is not None:
            fake_hits.append(label)
            continue
        other.append(round(w, 5))
        n1 = match_prime_power(w, resolution, tol=1.0)
        if n1 is not None:
            near.append([n1, round(w, 5)])
    return {"prime_powers": sorted(set(hits)), "fake_hits": sorted(set(fake_hits)), "other_frequencies": other, "near_misses": near, "slow": slow}


def analyse_formula(equation: str, t: np.ndarray, resolution: float, extra_targets=None) -> dict:
    """The full reading of one formula: waves, prime-power hits, other frequencies."""
    r = read_waves(equation, t)
    if r["status"] != "ok":
        r2 = spectrum_waves(equation, float(t.min()), float(t.max()), resolution)
        r2["status"] = f"{r2['status']} after expansion gave: {r['status']}"
        r = r2
    out = classify_waves(r["waves"], resolution, extra_targets)
    out.update(reading=r["status"], waves=r["waves"], other_terms=r.get("other_terms", []))
    return out
