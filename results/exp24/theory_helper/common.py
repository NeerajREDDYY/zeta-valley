"""Shared helpers for the phase-2 T1..T4 scripts (read-only use of the project's stored runs)."""
import json
import re
from pathlib import Path

import mpmath as mp
from flint import acb, arb, ctx

RUNS = Path("results/exp19/runs")
HERE = Path("results/exp24/theory_helper")
mp.mp.dps = 80


def Xi(t, digits=70):
    """Riemann's Xi(t) = xi(1/2 + i t), real for real t. Returns an mpf."""
    old = ctx.prec
    ctx.prec = 500 + int(1.3 * abs(float(t)))
    try:
        s = acb(arb("0.5"), arb(mp.nstr(mp.mpf(t), 70)))
        val = s * (s - 1) / 2 * (-(s / 2) * arb.pi().log()).exp() * (s / 2).gamma() * s.zeta()
        return mp.mpf(val.real.mid().str(digits, radius=False))
    finally:
        ctx.prec = old


def load_runs():
    runs = {}
    for path in sorted(RUNS.glob("c*_N*.json")):
        c, N = map(int, re.match(r"c(\d+)_N(\d+)", path.stem).groups())
        d = json.loads(path.read_text())
        d["xi"] = [mp.mpf(x) for x in d["xi"]]
        d["L"] = mp.mpf(d["L"])
        d["eps"] = mp.mpf(d["smallest_eigenvalue"])
        runs.setdefault(c, {})[N] = d
    return runs
