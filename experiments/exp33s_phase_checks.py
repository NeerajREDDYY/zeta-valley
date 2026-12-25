import json, math, sys
import numpy as np
sys.path.insert(0, "experiments")
import exp33o_phase_law as ph
import exp33n_second_wave as sw
import exp33c_zero_model as zm

def fit(d, y, f):
    A = np.vstack([np.cos(2*np.pi*f*d), np.sin(2*np.pi*f*d), np.ones(len(d))]).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return (math.atan2(-co[1], co[0])/(2*math.pi)) % 1.0, math.hypot(co[0], co[1])/math.sqrt(2), 1 - np.var(y - A@co)/np.var(y)

def detr(d, v, order=3):
    x = (d - d.mean())/(d.max()-d.min())
    return v - np.polyval(np.polyfit(x, v, order), x)

# (b) infinite-matrix rho for zeta on 4..10
lim = json.load(open("results/exp33/limits.json"))
cs = np.array(sorted(float(k) for k in lim if 4 - 1e-9 <= float(k) <= 10 + 1e-9 and abs(float(k)*16 - round(float(k)*16)) < 1e-9))
lr = np.log(np.array([lim["%g" % v]["rho_inf"] for v in cs]))
y = detr(cs, lr)
print("(b) zeta, ln rho for an infinite matrix, %d points:" % len(cs))
for q in (2, 3, 4, 5):
    p = ph.predict("zeta", q)
    phi, rms, sh = fit(cs, y, q - 1/q)
    print("    q=%d: phase predicted %.3f, measured %.3f (%+.3f); rms measured %.4f, model %.4f, ratio %.2f; explains %.1f%%" % (q, p["phase"], phi, ph.cyc(phi - p["phase"]), rms, p["rms_model"], rms/p["rms_model"], 100*sh))
# (c) the model itself with the true zeros
P = np.array([zm.P(c)[0] for c in cs])
yP = detr(cs, np.log(P))
print("(c) the zero model P(c) itself (true zeros), ln P, cubic trend removed: rms %.4f (measured ln rho: %.4f); correlation with measured %.3f" % (yP.std(), y.std(), np.corrcoef(yP, y)[0,1]))
for q in (2, 3, 4, 5):
    p = ph.predict("zeta", q)
    phi, rms, sh = fit(cs, yP, q - 1/q)
    print("    q=%d: phase formula %.3f, model sum %.3f (%+.3f); rms model sum %.4f, formula %.4f, ratio %.2f" % (q, p["phase"], phi, ph.cyc(phi - p["phase"]), rms, p["rms_model"], rms/p["rms_model"]))
# (a) pair waves (second order): sign -chi(q1)chi(q2), constants at x* = cosh(ln r)
def pair(fam, q1, q2):
    cond, C, vals, (d1, d2) = ph.FAM[fam]
    r = q1/q2; xs = (r + 1/r)/2; dmid = 0.5*(d1+d2)
    r0 = math.atan(math.pi/(2*math.log(2*cond*dmid*xs)))/(2*math.pi)
    phi = -C + (C + 0.25)*(2/math.pi)*math.asin(1/xs) - r0 - 0.125
    s = -ph.chi(fam, q1)*ph.chi(fam, q2)
    if s < 0: phi += 0.5
    return r - 1/r, phi % 1.0, xs
print("(a) pair waves (second order; exploration):")
for fam, q1, q2 in (("zeta", 3, 2), ("zeta", 5, 3), ("zeta", 5, 2), ("zeta", 4, 3), ("chi4", 5, 3), ("chi3", 5, 2), ("chi3", 7, 5), ("chi4", 7, 5), ("chi4", 9, 7), ("chi4", 7, 3)):
    rows = sw.zeta_rows(4, 10) if fam == "zeta" else sw.char_rows(fam)
    d = np.array([r[0] for r in rows]); le = np.array([r[1] for r in rows])
    yy = detr(d, le)
    f, phi_p, xs = pair(fam, q1, q2)
    phi, rms, sh = fit(d, yy, f)
    print("    %-5s %d/%d: frequency %.3f (height x* = %.3f), explains %.1f%%: phase predicted %.3f, measured %.3f (%+.3f)" % (fam, q1, q2, f, xs, 100*sh, phi_p, phi, ph.cyc(phi - phi_p)))
