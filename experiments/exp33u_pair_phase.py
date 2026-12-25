import math, sys
import numpy as np
sys.path.insert(0, "experiments")
import exp33o_phase_law as ph
import exp33n_second_wave as sw
import exp33p_wave_formula as wf

def fit(d, y, f):
    A = np.vstack([np.cos(2*np.pi*f*d), np.sin(2*np.pi*f*d), np.ones(len(d))]).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return (math.atan2(-co[1], co[0])/(2*math.pi)) % 1.0, math.hypot(co[0], co[1])/math.sqrt(2), 1 - np.var(y - A@co)/np.var(y)

def pair(fam, q1, q2):
    cond, C, vals, (d1, d2) = ph.FAM[fam]
    r = q1/q2; xs = (r + 1/r)/2; dmid = 0.5*(d1+d2)
    r0 = math.atan(math.pi/(2*math.log(2*cond*dmid*xs)))/(2*math.pi)
    phi = -C + (C + 0.25)*(2/math.pi)*math.asin(1/xs) - r0 - 0.125
    s = -ph.chi(fam, q1)*ph.chi(fam, q2)
    if s < 0: phi += 0.5
    mean_inv = math.log(d2/d1)/(d2-d1)
    rms = wf.a_of(q1)*wf.a_of(q2)*(math.sqrt(2)/math.pi)/(xs*(xs*xs-1)**0.25)*math.sqrt(mean_inv)/math.sqrt(2)
    return r - 1/r, phi % 1.0, xs, rms

for fam, prs in ((sys.argv[1], [tuple(int(v) for v in a.split("/")) for a in sys.argv[2:]]),):
    rows = sw.char_rows(fam)
    d = np.array([r[0] for r in rows]); le = np.array([r[1] for r in rows])
    yy = wf.detr(d, le)
    for q1, q2 in prs:
        f, phi_p, xs, rms_m = pair(fam, q1, q2)
        phi, rms, sh = fit(d, yy, f)
        print("    %-5s pair %d/%d: frequency %.3f (height x* = %.3f), explains %.1f%%: phase predicted %.3f, measured %.3f (%+.3f); size measured/model %.2f" % (fam, q1, q2, f, xs, 100*sh, phi_p, phi, ph.cyc(phi - phi_p), rms/rms_m))
