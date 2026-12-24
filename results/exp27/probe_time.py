"""Experiment 27, probe: time and memory of the full certified spectrum (both parity blocks, with vectors).
Usage: probe_time.py <c> <N> <bits>"""
import sys, time, resource
from zv import ccm
c, N, bits = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
t0 = time.time()
with ccm.working_precision(bits):
    tab = ccm.weil_tables(c, N)
    E, O = ccm.parity_blocks(c, N, tab)
    t1 = time.time()
    ev, evec = ccm.certified_spectrum(E, vectors=True)
    t2 = time.time()
    ov, ovec = ccm.certified_spectrum(O, vectors=True)
    t3 = time.time()
    print("c=%d N=%d bits=%d tables+blocks %.1fs even eig %.1fs odd eig %.1fs" % (c, N, bits, t1 - t0, t2 - t1, t3 - t2))
    print("even lowest:", [x.str(8) for x in ev[:6]])
    print("odd lowest:", [x.str(8) for x in ov[:6]])
    rel = [float(x.rad()) / abs(float(x.mid())) for x in ev[:6]]
    print("relative radius of first even eigenvalues:", ["%.1e" % r for r in rel])
    vr = max(float(v.real.rad()) for v in evec[0])
    print("largest radius in ground vector: %.1e ; imag bound %.1e" % (vr, max(float(v.imag.abs_upper()) for v in evec[0])))
print("maxrss MB: %.0f" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))
