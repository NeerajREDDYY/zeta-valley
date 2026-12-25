import json, math, sys, glob, re
import numpy as np
sys.path.insert(0, "experiments")
import exp33p_wave_formula as wf
import exp33o_phase_law as ph
from pathlib import Path

FS = {2: 1.5, 3: 8/3, 4: 3.75, 5: 4.8, 7: 48/7}
def joint(d, y, qs, extra=(5/6,)):
    cols = [np.ones(len(d))]
    fs = [FS[q] for q in qs] + list(extra)
    for f in fs:
        cols += [np.cos(2*np.pi*f*d), np.sin(2*np.pi*f*d)]
    A = np.vstack(cols).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    out = {}
    for i, q in enumerate(qs):
        a, b = co[1 + 2*i], co[2 + 2*i]
        out[q] = ((math.atan2(-b, a)/(2*math.pi)) % 1.0, math.hypot(a, b))
    return out

def model_amp(q, cm):
    p, m = wf.PP[q]
    xs = (q + 1/q)/2
    return (1/(m*p**(m/2))) * (math.sqrt(2)/math.pi) / (math.sqrt(cm) * xs * (xs*xs - 1)**0.25)

d, le = wf.measured("zeta", 4, 10, True)
print("zeta, ln rho (infinite matrix), step 1/16.  Wave of q fitted in windows below and above c = q (joint fit with 1.5, 0.8333, 2.667, 3.75, 4.8, 6.857):")
for q, wins in ((7, ((4, 6.95), (7.05, 10))), (5, ((4, 4.95), (5.05, 7.5), (7.5, 10)))):
    for lo, hi in wins:
        s = (d >= lo) & (d <= hi)
        y = wf.detr(d[s], le[s])
        r = joint(d[s], y, [2, 3, 4, 5, 7])
        cm = d[s].mean()
        phi, amp = r[q]
        pp = ph.predict("zeta", q)["phase"]
        print("    q = %d, c = %.2f to %.2f (%d points, %s c = q): amplitude %.4f (model %.4f, ratio %.2f), phase %.3f (formula %.3f, off %+.3f)"
              % (q, lo, hi, int(s.sum()), "BELOW" if hi < q else "above", amp, model_amp(q, cm), amp/model_amp(q, cm), phi, pp, ph.cyc(phi - pp)))
# small cut-offs, step 1/32, matrix 180: q = 2 below and above 2; q = 3 below and above 3
ROOT = Path("results/exp33/runs")
rows = []
for f in glob.glob(str(ROOT / "c*_N180.json")):
    m = re.match(r"c(\d+)(?:p(\d+))?_N180\.json", Path(f).name)
    c = float(m.group(1) + "." + (m.group(2) or "0"))
    if 1.2 <= c <= 4.0001:
        rows.append((c, math.log(float(json.load(open(f))["smallest_eigenvalue"]))))
rows.sort()
d = np.array([r[0] for r in rows]); le = np.array([r[1] for r in rows])
print("zeta, small cut-offs (matrix 180, step 1/32):")
for q, wins, qs in ((2, ((1.25, 1.97), (2.03, 2.97), (3.03, 4.0)), [2]), (3, ((2.03, 2.97), (3.03, 4.0)), [2, 3]), (3, ((1.25, 1.97),), [2, 3])):
    for lo, hi in wins:
        s = (d >= lo) & (d <= hi)
        y = wf.detr(d[s], le[s], 2)
        r = joint(d[s], y, qs, extra=())
        cm = d[s].mean()
        phi, amp = r[q]
        pp = ph.predict("zeta", q)["phase"]
        # r0 at this small c
        xs = (q + 1/q)/2
        r0 = math.atan(math.pi/(2*math.log(2*cm*xs)))/(2*math.pi)
        C = 7/8
        pp = (-C + (C + 0.25)*(2/math.pi)*math.asin(1/xs) - r0 - 0.125) % 1.0
        print("    q = %d, c = %.2f to %.2f (%d points, %s c = q; waves fitted: %s; quadratic trend): amplitude %.4f (model %.4f, ratio %.2f), phase %.3f (formula %.3f, off %+.3f)"
              % (q, lo, hi, int(s.sum()), "BELOW" if hi < q else "above", qs, amp, model_amp(q, cm), amp/model_amp(q, cm), phi, pp, ph.cyc(phi - pp)))
