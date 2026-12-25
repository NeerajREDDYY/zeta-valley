import json, math, sys, glob, re
import numpy as np
sys.path.insert(0, "experiments")
import exp33p_wave_formula as wf
import exp33o_phase_law as ph
from pathlib import Path

def fit(d, y, f):
    A = np.vstack([np.cos(2*np.pi*f*d), np.sin(2*np.pi*f*d), np.ones(len(d))]).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return (math.atan2(-co[1], co[0])/(2*math.pi)) % 1.0, math.hypot(co[0], co[1])

# (E) does the 1.5 wave get smaller like 1/sqrt(c)?  zeta, infinite matrix, c = 4..12, in three windows
d, le = wf.measured("zeta", 4, 12, True)
y = wf.detr(d, le)
print("(E) size of the wave 1.5 in windows of zeta (ln rho, infinite matrix), against 1/sqrt(c):")
for lo, hi in ((4, 6.67), (6.67, 9.33), (9.33, 12)):
    s = (d >= lo) & (d <= hi)
    phi, amp = fit(d[s], y[s], 1.5)
    cm = d[s].mean()
    p = ph.predict("zeta", 2)
    model = (1/math.sqrt(2)) * (math.sqrt(2)/math.pi) / (math.sqrt(cm) * 1.25 * (1.25**2 - 1) ** 0.25)
    print("    c = %.2f to %.2f: amplitude %.4f, model %.4f, ratio %.2f;  amplitude x sqrt(c) = %.3f;  phase %.3f (formula %.3f)" % (lo, hi, amp, model, amp/model, amp*math.sqrt(cm), phi, p["phase"]))
for name in ("chi3",):
    d, le = wf.measured(name)
    y = wf.detr(d, le)
    for lo, hi in ((4, 6.5), (6.5, 9)):
        s = (d >= lo) & (d <= hi)
        phi, amp = fit(d[s], y[s], 1.5)
        cm = d[s].mean()
        model = (1/math.sqrt(2)) * (math.sqrt(2)/math.pi) / (math.sqrt(cm) * 1.25 * (1.25**2 - 1) ** 0.25)
        print("    %s d = %.1f to %.1f: amplitude %.4f, model %.4f, ratio %.2f;  amplitude x sqrt(d) = %.3f" % (name, lo, hi, amp, model, amp/model, amp*math.sqrt(cm)))

# (C) small cut-offs: ln eps at N = 180 for c = 2..4 (step 1/32) against the formula
ROOT = Path("results/exp33/runs")
rows = []
for f in glob.glob(str(ROOT / "c*_N180.json")):
    m = re.match(r"c(\d+)(?:p(\d+))?_N180\.json", Path(f).name)
    c = float(m.group(1) + "." + (m.group(2) or "0"))
    if 1.2 <= c <= 4.0001:
        rows.append((c, math.log(float(json.load(open(f))["smallest_eigenvalue"]))))
rows.sort()
d = np.array([r[0] for r in rows]); le = np.array([r[1] for r in rows])
print("(C) small cut-offs: %d points from %g to %g at matrix 180" % (len(d), d[0], d[-1]))
for lo, hi in ((2.0, 4.0), (1.25, 2.0), (1.25, 4.0)):
    s = (d >= lo - 1e-9) & (d <= hi + 1e-9)
    y = wf.detr(d[s], le[s])
    w = wf.detr(d[s], wf.formula("zeta", d[s]))
    w1 = wf.detr(d[s], wf.formula("zeta", d[s], pairs=False))
    print("    c = %.2f to %.2f (%d points): correlation formula/measured %.3f (single waves only %.3f); rms formula %.4f, measured %.4f" % (lo, hi, int(s.sum()), np.corrcoef(w, y)[0,1], np.corrcoef(w1, y)[0,1], w.std(), y.std()))
