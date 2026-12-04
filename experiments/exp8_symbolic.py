"""Experiment 8: can symbolic regression find the primes in the zeros, and anything beyond them?

Symbolic regression (PySR) searches for a short formula that fits data.
Three parts, each with controls:

  A. Direct search. Data: (t_n, d_n) = (zero, its shift from the smooth formula).
     Truth: d(t) = sum over prime powers of sin(t ln p^m) / (pi m p^(m/2)) (plus sampling effects).
     Controls: made-up data with 1 or 3 known waves (can the tool find them at all?),
     and random-matrix levels (what does it "find" when there are no primes?).
  B. Two-stage search. A plain Fourier analysis first lists peaks (frequency, amplitude);
     symbolic regression then looks for the law amplitude = f(frequency).
     Truth for primes: amplitude = exp(-frequency / 2) / pi.
  C. Residual search. After removing the prime sum (primes up to 1000) from the first 2000 zeros,
     is anything left that a formula can describe? Null: the same residuals in shuffled order.

    PYTHONPATH=src .venv/bin/python experiments/exp8_symbolic.py [seconds per run]

Outputs: results/exp8/symbolic.json (one entry per run; finished runs are kept).
"""

from __future__ import annotations

import json
import os
import sys
import time

os.environ.setdefault("JULIA_DEPOT_PATH", str(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".venv", "julia_depot")))
os.environ.setdefault("PYTHON_JULIACALL_THREADS", "8")
os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")

import numpy as np
import sympy

from zv import RESULTS, surrogate
from zv import primesum as ps
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp8"
SECONDS = float(sys.argv[1]) if len(sys.argv) > 1 else 180.0
WAVES = {2: 1 / (np.pi * np.sqrt(2)), 3: 1 / (np.pi * np.sqrt(3)), 5: 1 / (np.pi * np.sqrt(5))}


def shifts(levels):
    n = np.arange(1, len(levels) + 1)
    return (n - 0.5) - ps.smooth_count(levels)


def frequencies_in(expr, x0):
    """All coefficients w of x0 inside sin(...) or cos(...) of a sympy expression."""
    out = []
    for node in sympy.preorder_traversal(expr):
        if isinstance(node, (sympy.sin, sympy.cos)):
            slope = sympy.diff(node.args[0], x0)
            if slope.is_number:
                out.append(abs(float(slope)))
    return sorted(set(round(w, 6) for w in out))


def match_prime_powers(freqs, resolution):
    hits = []
    for w in freqs:
        n = int(round(np.exp(w)))
        if n >= 2 and abs(np.log(n) - w) <= resolution:
            p = next(d for d in range(2, n + 1) if n % d == 0)
            r = n
            while r % p == 0:
                r //= p
            if r == 1:
                hits.append({"frequency": w, "integer": n, "error": float(w - np.log(n))})
    return hits


def run_sr(X, y, binary, unary, maxsize, seed, nested=None, seconds=None):
    from pysr import PySRRegressor

    model = PySRRegressor(
        niterations=1_000_000,
        timeout_in_seconds=seconds or SECONDS,
        binary_operators=binary,
        unary_operators=unary,
        nested_constraints=nested,
        maxsize=maxsize,
        populations=24,
        population_size=40,
        parallelism="multithreading",
        random_state=seed,
        progress=False,
        verbosity=0,
        temp_equation_file=True,
    )
    model.fit(X, y)
    return model


def direct_case(name, t, y, seed):
    """Part A: one direct search on (t, y)."""
    t0 = time.time()
    model = run_sr(t[:, None], y, ["+", "*"], ["sin"], 30, seed, nested={"sin": {"sin": 0}})
    x0 = sympy.Symbol("x0")
    resolution = 2 * np.pi / (t[-1] - t[0])
    var = float(np.var(y))
    front = []
    for _, row in model.equations_.iterrows():
        freqs = frequencies_in(row["sympy_format"], x0)
        front.append(
            {
                "complexity": int(row["complexity"]),
                "loss": float(row["loss"]),
                "share_of_variance_explained": 1 - float(row["loss"]) / var,
                "equation": str(row["equation"]),
                "frequencies": freqs,
                "prime_power_hits": match_prime_powers(freqs, resolution),
            }
        )
    best = min(front, key=lambda r: r["loss"])
    chosen = model.get_best()
    return {
        "case": name,
        "points": int(len(t)),
        "seed": seed,
        "seconds": time.time() - t0,
        "frequency_resolution": resolution,
        "variance_of_target": var,
        "most_accurate": best,
        "picked_by_pysr": {
            "complexity": int(chosen["complexity"]),
            "loss": float(chosen["loss"]),
            "share_of_variance_explained": 1 - float(chosen["loss"]) / var,
            "equation": str(chosen["equation"]),
            "frequencies": frequencies_in(chosen["sympy_format"], x0),
            "prime_power_hits": match_prime_powers(frequencies_in(chosen["sympy_format"], x0), resolution),
        },
        "front": front,
    }


def part_a_cases():
    zeros = load_zeros_float(100000)
    rng = np.random.default_rng(11)
    cases = []
    for count in (100, 1000):
        t = zeros[:count]
        d = shifts(t)
        one = WAVES[2] * np.sin(np.log(2) * t)
        three = sum(a * np.sin(np.log(p) * t) for p, a in WAVES.items())
        noise_level = float(np.std(d - three))
        gue_t = surrogate.surrogate_levels("gue", count, 1)
        cases += [
            (f"control_1_wave_N{count}", t, one),
            (f"control_3_waves_N{count}", t, three),
            (f"control_3_waves_plus_noise_N{count}", t, three + rng.normal(0, noise_level, count)),
            (f"zeta_zeros_N{count}", t, d - d.mean()),
            (f"random_matrix_N{count}", gue_t, shifts(gue_t) - shifts(gue_t).mean()),
        ]
    return cases


def part_b():
    """Law of the peak amplitudes found by plain Fourier analysis."""
    base = json.loads((OUT / "baseline.json").read_text())["staircase_first_100000"]
    peaks = [r for r in base["peaks"] if r["nearest_integer"]]
    out = {}
    for label, rows in (("all_peaks", peaks), ("peaks_at_primes_only", [r for r in peaks if r["prime"] and r["power"] == 1])):
        w = np.array([r["frequency"] for r in rows])
        a = np.array([r["amplitude"] for r in rows])
        model = run_sr(w[:, None], a, ["+", "*", "/"], ["exp", "sqrt", "log"], 12, 0, seconds=min(SECONDS, 90.0))
        front = [{"complexity": int(r["complexity"]), "loss": float(r["loss"]), "equation": str(r["equation"])} for _, r in model.equations_.iterrows()]
        chosen = model.get_best()
        truth = np.exp(-w / 2) / np.pi
        out[label] = {
            "peaks": int(len(rows)),
            "picked_by_pysr": {"complexity": int(chosen["complexity"]), "loss": float(chosen["loss"]), "equation": str(chosen["equation"])},
            "loss_of_true_law_exp(-w/2)/pi": float(np.mean((a - truth) ** 2)),
            "variance_of_amplitudes": float(np.var(a)),
            "front": front,
        }
    return out


def part_c(seed=0):
    """Residual after removing primes up to 1000: zeros 1 to 2000."""
    parts = [np.load(RESULTS / "exp6" / f"predictions_{w}.npz") for w in ("1-100", "101-1000", "1001-2000")]
    zero = np.concatenate([p["zero"] for p in parts])
    pred = np.concatenate([p["gonek_1000"] for p in parts])
    resid = (zero - pred) / ps.mean_spacing(zero)
    resid = resid - resid.mean()
    rng = np.random.default_rng(3)
    out = {"rms_residual_in_gaps": float(resid.std())}
    for label, y in (("residual", resid), ("residual_shuffled", rng.permutation(resid))):
        model = run_sr(zero[:, None], y, ["+", "*"], ["sin"], 30, seed, nested={"sin": {"sin": 0}})
        x0 = sympy.Symbol("x0")
        var = float(np.var(y))
        best = min((r for _, r in model.equations_.iterrows()), key=lambda r: r["loss"])
        out[label] = {
            "share_of_variance_explained_by_most_accurate_formula": 1 - float(best["loss"]) / var,
            "complexity": int(best["complexity"]),
            "equation": str(best["equation"]),
            "frequencies": frequencies_in(best["sympy_format"], x0),
        }
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "symbolic.json"
    done = json.loads(path.read_text()) if path.exists() else {}

    def save():
        path.write_text(json.dumps(done, indent=1))

    for name, t, y in part_a_cases():
        for seed in (0, 1):
            key = f"A/{name}/seed{seed}"
            if key in done:
                continue
            res = direct_case(name, t, y, seed)
            done[key] = res
            save()
            b = res["picked_by_pysr"]
            print(f"{key}: explained {b['share_of_variance_explained']:.3f}, complexity {b['complexity']}, prime hits {[h['integer'] for h in b['prime_power_hits']]}, freqs {b['frequencies'][:8]}", flush=True)
    if "B" not in done:
        done["B"] = part_b()
        save()
        for k, v in done["B"].items():
            print("B", k, v["picked_by_pysr"], "true-law loss", v["loss_of_true_law_exp(-w/2)/pi"], flush=True)
    if "C" not in done:
        done["C"] = part_c()
        save()
        print("C", json.dumps(done["C"], indent=1), flush=True)
    print("done")


if __name__ == "__main__":
    main()
