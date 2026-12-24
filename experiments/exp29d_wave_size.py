"""Experiment 29d: how large is the wave above the end of the method?

Run (about 2 minutes per cut-off, well under 1 GB):

    PYTHONPATH=src ./.venv/bin/python experiments/exp29d_wave_size.py 13 results/exp24/theory_helper/extraN_c13_N1920.json
    PYTHONPATH=src ./.venv/bin/python experiments/exp29d_wave_size.py 5 results/exp24/theory_helper/extraN_c5_N1920.json

Above the height 4 pi c the transform F of the ground state is a plain wave (FINDINGS F29.7).  A matching
at the turning point (heuristic, see FINDINGS F29.9) predicts its size with no fitted number:

    F(t) = B (sinh 2w)^(-1/2) cos(phase),   x = t/(4 pi c) = cosh w,
    B^2 = 2^14 pi^4 c^(7/2) e^(-4 pi c) F(0)^2 / Xi(0)^2        (unit normalisation: sum of xi_j^2 = 1)

The script evaluates F from a stored ground state at random heights in windows of x, multiplies by
sqrt(sinh 2w), and fits the main wave (phase t L/2 - pi m(x), m from F29.7) together with one side
wave of frequency L/2 - ln q for every prime power q up to c.  It prints (main wave)^2 / B^2 per
window.  Narrow windows cannot separate the waves (the first one or two lines for each cut-off).
"""
import json, math, sys
import mpmath as mp
import numpy as np
mp.mp.dps = 95
c = int(sys.argv[1]); path = sys.argv[2]
d = json.load(open(path))
xi = [mp.mpf(v) for v in d["xi"]]; L = mp.mpf(d["L"]); N = len(xi) - 1
norm = mp.sqrt(xi[0]**2 + 2*sum(x*x for x in xi[1:])); xi = [x/norm for x in xi]
step = 2*mp.pi/L; tj2 = [(step*j)**2 for j in range(N+1)]
def F(t):
    s = xi[0]/t; t2 = t*t
    for j in range(1, N+1):
        s += xi[j]*2*t/(t2 - tj2[j])
    return 2/mp.sqrt(L)*mp.sin(t*L/2)*s
F0 = float(mp.sqrt(L)*xi[0]); Xi0 = 0.4971207781883141
T = 4*math.pi*c; Lf = float(L); top = 2*math.pi*N/Lf
B2pred = 2**14*math.pi**4*c**3.5*math.exp(-4*math.pi*c)*F0**2/Xi0**2
A_edge = 2*math.pi**2*c*c - 9*math.pi*c - 0.5
def Ifun(x):
    w = np.arccosh(x); return np.exp(-w) - np.cosh(w)*np.log1p(np.exp(-2*w))
qs = [q for q in (2,3,4,5,7,8,9,11,13,16,17,19) if q <= c]
rng = np.random.default_rng(0)
print("c = %d, N = %d, F(0)^2/Xi(0)^2 = %.4f, predicted B^2 = %.4e, edge scale A/4 pi c = %.1f" % (c, N, F0**2/Xi0**2, B2pred, A_edge/T))
edges = [1.08, 1.2, 1.4, 1.7, 2.1, 2.6, 3.3, 4.2, 5.5, 7.5, 10.5, 15, 22, 32]
for lo, hi in zip(edges[:-1], edges[1:]):
    if hi*T > 0.85*top: break
    npts = 260
    ts = np.sort(rng.uniform(lo*T, hi*T, npts))
    vals = np.array([float(F(mp.mpf(float(t)))) for t in ts])
    x = ts/T; w = np.arccosh(x)
    y = vals*np.sqrt(np.sinh(2*w))
    Theta = ts*Lf/2 - math.pi*(2*c*Ifun(x) - 9/(4*math.pi)*np.arcsin(1/x))
    cols = [np.cos(Theta), np.sin(Theta)]
    for q in qs:
        cols += [np.cos(ts*(Lf/2 - math.log(q))), np.sin(ts*(Lf/2 - math.log(q)))]
    A = np.vstack(cols).T
    co, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ co
    a2 = co[0]**2 + co[1]**2
    sub = sum(co[2*i]**2 + co[2*i+1]**2 for i in range(1, len(qs)+1))
    print("  x %5.2f-%5.2f: main wave^2 / predicted = %.3f ; side waves together %.3f ; phase %.3f turns ; unexplained %.1f%%"
          % (lo, hi, a2/B2pred, sub/B2pred, math.atan2(co[1], co[0])/(2*math.pi), 100*res.var()/y.var()), flush=True)
