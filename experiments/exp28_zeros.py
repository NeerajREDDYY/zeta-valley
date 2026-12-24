"""Experiment 28, step 2: the zeros of the transform F, and F at every zeta zero.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp28_zeros.py 13:240 ...
    (cutoff:N[:tag]; with tag "p2048" the ground-state file gs_c13_N240_p2048.json is used and
     the outputs get the same tag: this is the double-precision check)

Needs the ground-state file of step 1 (exp28_ground.py). For one ground state it computes

  (1) the zeta zeros gamma_k at the full working precision up to height 1.6 * 4 pi c, at 128 bits
      up to the 6000th zero, and uses the stored double-precision table up to the 100,000th;
  (2) all positive zeros z_k of F (library routine ccm_zeros; each one is isolated by an
      interval Newton step; for c >= 50 the scan of exp28_common.scan_zeros, which was checked
      against the library routine) and, for every k up to 1.15 * 4 pi c:
          delta_k = z_k - gamma_k,  F'(z_k),  F''(z_k),  F(gamma_k),
          C_meas  = delta_k z_k F'(z_k)^2 / eps                         (first-order form)
          C_exact = 2 z_k^2 F(gamma_k)^2 / (eps (z_k^2 - gamma_k^2))    (exact form)
          I_k     = sum_j xi_j^2 z_k^2 / (z_k^2 - t_j^2)
  (3) the weight of every zeta zero in the sum rule, w = 2 F(gamma)^2 / eps (the factor 2 counts
      +gamma and -gamma), for the first 100,000 zeros.

  (4) the smooth factor [t S(t)]^2 / eps on a logarithmic grid of heights above the ring points
      (from 1.2 t_N to 10^10). Above the ring points F(t)^2 = (4/L) sin^2(tL/2) [t S(t)]^2 / t^2,
      and this factor is what the tail of every sum over the zeros needs.

Outputs: results/exp28/runs/zeros_c<c>_N<N>.json, weights_c<c>_N<N>.npy (natural logarithm of
the 100,000 weights) and far_c<c>_N<N>.npz (the grid of (4)); the last two are plain double
arrays, used by exp28_analysis.py.
"""
from __future__ import annotations

import json
import math
import sys
import time

import numpy as np
from flint import acb, arb, ctx

import exp28_common as cm
from zv import ccm
from zv.zeros import load_zeros_float

NZ = 100000
K_MID = 6000
SCAN_FROM = 50          # cut-offs from here on use the scan for the zeros of F


def lnf(x: arb) -> float:
    """Natural logarithm of |x| as a float (x may be far below the double range)."""
    return float(abs(x).log().mid())


def far_grid(c: int, N: int, tag: str | None = None):
    """ln([t S(t)]^2 / eps) on a grid of ln t, step 0.004, from 1.2 t_N to 10^10."""
    name = "c%d_N%d%s" % (c, N, "_" + tag if tag else "")
    path = cm.RUNS / ("far_%s.npz" % name)
    if path.exists():
        return
    file_prec = int(tag[1:]) if tag else None
    G0 = cm.Ground(c, N, file_prec=file_prec)
    G = cm.Ground(c, N, prec=int(G0.eps_log2) + 200, file_prec=file_prec)
    lneps = float(G.eps.log().mid())
    u = np.arange(math.log(1.2 * float(G.t[N])), math.log(1e10), 0.004)
    lnq = np.array([2 * lnf(G.zS(arb(float(math.exp(v))))) - lneps for v in u])
    np.savez(path, u=u, lnq=lnq)


def run(c: int, N: int, tag: str | None = None):
    name = "c%d_N%d%s" % (c, N, "_" + tag if tag else "")
    far_grid(c, N, tag)
    out_json = cm.RUNS / ("zeros_%s.json" % name)
    out_npy = cm.RUNS / ("weights_%s.npy" % name)
    if out_json.exists() and out_npy.exists():
        print("%s: kept" % name, flush=True)
        return
    t0 = time.time()
    file_prec = int(tag[1:]) if tag else None
    G = cm.Ground(c, N, file_prec=file_prec)
    prec = G.prec
    need = cm.needed_bits(G.eps_log2)
    edge = 4 * math.pi * c
    zf = np.asarray(load_zeros_float(NZ))
    K_edge = int((zf < 1.15 * edge).sum())
    K_hi = int((zf < 1.6 * edge).sum())
    ctx.prec = prec
    gam = cm.true_zeros(K_hi)

    # ---- (2) zeros of F
    if c >= SCAN_FROM:
        # scan + Newton (exp28_common.scan_zeros); the library routine is very slow here
        zeros, total = cm.scan_zeros(c, N, 1.16 * edge, file_prec=file_prec)
        if total != N:
            raise RuntimeError("the scan found %d zeros of S, not N = %d" % (total, N))
        finder = "scan"
        G = cm.Ground(c, N, file_prec=file_prec)
        n_cmp = len(zeros) - 1 if float(zeros[-1].mid()) > 1.16 * edge else len(zeros)
    else:
        xs = [x / G.A0 for x in G.xi]              # library convention: sum of all xi_j = 1
        zeros, info = ccm.ccm_zeros(xs, G.L)
        total, finder, n_cmp = len(zeros), "library ccm_zeros", len(zeros)
    ctx.prec = prec
    K = min(K_edge, n_cmp)
    rows = []
    for k in range(K):
        z, g = zeros[k], gam[k]
        delta = z - g
        f1, f2 = G.F_d1_d2_at_zero(z)
        fg = G.F(g)
        c_meas = delta * z * f1 * f1 / G.eps
        c_exact = 2 * z * z * fg * fg / (G.eps * (z * z - g * g))
        ik = G.I_closed(z)
        rows.append({
            "k": k + 1, "gamma": cm.s_full(g, prec), "z": cm.s_full(z, prec),
            "delta": cm.s40(delta), "delta_rel_radius": cm.rel_radius(delta),
            "F1": cm.s40(f1), "F2": cm.s40(f2), "F_at_gamma": cm.s40(fg),
            "C_meas": cm.s40(c_meas), "C_meas_rel_radius": cm.rel_radius(c_meas),
            "C_exact": cm.s40(c_exact), "C_exact_rel_radius": cm.rel_radius(c_exact),
            "I": cm.s40(ik),
        })
    t1 = time.time()

    # ---- (3) weights at all zeta zeros
    lnw = np.empty(NZ)
    ln2eps = math.log(2) - float(G.eps.log().mid())
    worst_hi = 0.0
    for j in range(K_hi):
        v = G.F(gam[j])
        worst_hi = max(worst_hi, cm.rel_radius(v))
        lnw[j] = 2 * lnf(v) + ln2eps
    # zeros at 128 bits up to K_MID: once from these, once from the doubles (to test the doubles)
    far_prec = int(G.eps_log2) + 200
    ctx.prec = 128
    mid = [zz.imag for zz in acb.zeta_zeros(1, K_MID)]
    ctx.prec = far_prec
    Gf = cm.Ground(c, N, prec=far_prec, file_prec=file_prec)
    lnw_double_mid = np.empty(K_MID)
    worst_far = 0.0
    for j in range(K_MID):
        if j >= K_hi:
            v = Gf.F(arb(mid[j].mid()))
            worst_far = max(worst_far, cm.rel_radius(v))
            lnw[j] = 2 * lnf(v) + ln2eps
        v = Gf.F(arb(float(zf[j])))
        lnw_double_mid[j] = 2 * lnf(v) + ln2eps
    for j in range(K_MID, NZ):
        v = Gf.F(arb(float(zf[j])))
        if j % 500 == 0:
            worst_far = max(worst_far, cm.rel_radius(v))
        lnw[j] = 2 * lnf(v) + ln2eps
    # how well do double-precision zeros give the weight?  (relative difference of the weights)
    dd = np.abs(np.expm1(lnw_double_mid - lnw[:K_MID]))
    xmid = zf[:K_MID] / edge
    double_check = {
        "max_rel_diff_x_below_0.8": float(dd[xmid < 0.8].max()) if (xmid < 0.8).any() else None,
        "max_rel_diff_x_0.8_to_1.0": float(dd[(xmid >= 0.8) & (xmid < 1.0)].max()),
        "max_rel_diff_x_1.0_to_1.6": float(dd[(xmid >= 1.0) & (xmid < 1.6)].max()),
        "max_rel_diff_x_above_1.6": float(dd[xmid >= 1.6].max()),
        "median_rel_diff_x_above_1.6": float(np.median(dd[xmid >= 1.6])),
        "weighted_sum_rel_diff_x_above_1.0": float(abs(np.exp(lnw_double_mid[xmid >= 1.0]).sum() / np.exp(lnw[:K_MID][xmid >= 1.0]).sum() - 1)),
    }

    # ---- constants for the far tail:  z S(z) = A0 + M0 / z^2 + M1 / z^4 + ...   (z above the ring points)
    ctx.prec = prec
    M0 = sum((G.cn[n] for n in range(1, N + 1)), arb(0))
    M1 = sum((G.cn[n] * G.p[n] for n in range(1, N + 1)), arb(0))
    out = {
        "cutoff": c, "N": N, "prec_bits": prec, "prec_bits_needed_by_rule": need,
        "far_prec_bits": far_prec,
        "L": cm.s40(G.L), "eps": cm.s_full(G.eps, prec), "edge_4pic": edge,
        "ring_top": float(G.t[N]),
        "sum_xi": cm.s40(G.A0), "M0": cm.s40(M0), "M1": cm.s40(M1),
        "mean_t2": cm.s40(G.mean_t2()),
        "K_edge": K_edge, "K_hi": K_hi, "K_mid": K_MID, "zeros_of_F_total": total, "zero_finder": finder,
        "zeros_of_F_all": [zz.mid().str(25, radius=False) for zz in zeros],
        "rows": rows,
        "worst_rel_radius_F_at_zero_full_prec": worst_hi,
        "worst_rel_radius_F_at_zero_far": worst_far,
        "double_zero_check": double_check,
        "seconds_zeros": t1 - t0, "seconds_total": time.time() - t0,
        "peak_memory_gb": cm.peak_gb(),
    }
    np.save(out_npy, lnw)
    out_json.write_text(json.dumps(out))
    print("%s: prec %d (rule asks %d), %d zeros of F, %d compared; worst radius of delta %.1e; "
          "double-zero check above the edge: %.1e; %.0f s; peak %.2f GB" % (
              name, prec, need, total, K, max(r["delta_rel_radius"] for r in rows),
              double_check["max_rel_diff_x_above_1.6"], time.time() - t0, cm.peak_gb()), flush=True)


def main():
    for a in sys.argv[1:]:
        v = a.split(":")
        run(int(v[0]), int(v[1]), v[2] if len(v) > 2 else None)


if __name__ == "__main__":
    main()
