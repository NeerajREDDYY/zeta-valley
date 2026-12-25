"""Joint fit of several fixed frequencies to the detrended wave of a family.
Usage: joint_fit.py <fam> f1,f2,... [f1,f2,...] ...   (each argument is one set)"""
import sys
import numpy as np
import exp33p_wave_formula as wf

fam = sys.argv[1]
d, v = wf.measured(fam)
y = wf.detr(d, v)
tot = float(np.sum(y ** 2))
print("%s: %d points, rms %.4f" % (fam, len(d), np.sqrt(tot / len(d))))
for arg in sys.argv[2:]:
    fs = [float(eval(t)) for t in arg.split(",")]
    cols = []
    for f in fs:
        cols += [np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d)]
    A = np.array(cols).T
    co, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ co
    parts = []
    for i, f in enumerate(fs):
        a, b = co[2 * i], co[2 * i + 1]
        parts.append("%.3f: size %.4f, phase %.3f" % (f, np.hypot(a, b), (np.arctan2(-b, a) / (2 * np.pi)) % 1))
    print("   set [%s]: explains %.1f%%;  %s" % (arg, 100 * (1 - float(np.sum(res ** 2)) / tot), ";  ".join(parts)))
