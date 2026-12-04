"""Experiment 14, step 4: the lowest eigenvalue and the zeros of the ground state around c*.

For chosen t = tan(theta), cut-offs c and matrix size N: the full certified run of
zv.ccm_general.run_general_adaptive (lowest eigenvalue enclosure, parity and simplicity of the
ground state, zeros of the Fourier transform of the ground state), compared with the true zeros
of f_t on the line (results/exp14/zeros/, first 12 refined to 1024 bits with certified sign
changes; the others to about 1e-13).

With --sp also the eigenvector of the smallest positive even eigenvalue
(zv.ccm_general.smallest_positive_even) and its complex zeros, compared with the true
off-line zeros (256-bit Newton limits, not certified).

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_profile.py --ts 1 inf --cs 20 30 40 --N 120
    ... --rel 0.9 0.99 1.01 1.1     cut-offs as multiples of the bracket c* of exp14_cstar.py

Cache: results/exp14/runs/{spec}_c{c}_N{N}[_sp].json; table results/exp14/profile.csv / .json
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

from flint import acb, arb

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
RUNS = OUT / "runs"
ZEROS = OUT / "zeros"
CST = OUT / "cstar"
WORKERS = min(7, int(__import__("os").environ.get("EXP14_WORKERS", "7")))   # never more than 7
N_HP = 12
HP_BITS = 1024
MAX_PREC = 8192


def _s(x, digits=12):
    return arb(x).mid().str(digits, radius=False)


def hp_zero(args):
    q, k, t, u0 = args
    spec = cf.family_spec(q, k, t)
    z = cg.refine_online_zero(spec, u0, HP_BITS)
    with ccm.working_precision(HP_BITS + 40):
        return {"mid": z.mid().str(int(HP_BITS * 0.30103) - 2, radius=False),
                "rad": z.rad().str(3, radius=False)}


def ensure_hp(q, k, t, ex):
    path = ZEROS / ("hp_fam%d_%d_t%s.json" % (q, k, cf.tkey(t)))
    if path.exists():
        return
    d = json.loads((ZEROS / ("fam%d_%d_t%s.json" % (q, k, cf.tkey(t)))).read_text())
    hp = list(ex.map(hp_zero, [(q, k, t, u) for u in d["online"][:N_HP]]))
    path.write_text(json.dumps({"bits": HP_BITS, "online_hp": hp}, indent=1))


def start_prec(c, q):
    p = 256
    while p < 46 * float(c) / q:
        p *= 2
    return p


def compare(zs, q, k, t):
    """Distances from true zeros on the line to the nearest zero of xihat."""
    d = json.loads((ZEROS / ("fam%d_%d_t%s.json" % (q, k, cf.tkey(t)))).read_text())
    hp = json.loads((ZEROS / ("hp_fam%d_%d_t%s.json" % (q, k, cf.tkey(t)))).read_text())
    zre = [float(z.real.mid()) for z in zs]
    out_hp = []
    for h in hp["online_hp"]:
        g = arb(h["mid"]) + arb(0, arb(h["rad"]))
        i = bisect.bisect_left(zre, float(g.mid()))
        cand = [j for j in range(i - 3, i + 3) if 0 <= j < len(zs)]
        j = min(cand, key=lambda j: float(abs(zs[j] - g).mid()))
        out_hp.append(_s(abs(zs[j] - g), 6))
    zc = [complex(float(z.real.mid()), float(z.imag.mid())) for z in zs]
    resolved = 0
    dists = []
    for g in d["online"][:400]:
        i = bisect.bisect_left(zre, g)
        dd = min(abs(zc[j] - g) for j in range(max(0, i - 3), min(len(zc), i + 3)))
        dists.append(dd)
    for dd in dists:
        if dd < 1e-3:
            resolved += 1
        else:
            break
    off = []
    for h, (re_, im_) in zip(d.get("offline_hp", []), d["offline"]):
        g = acb(arb(h["im"]), -(arb(h["re"]) - arb(1) / 2))
        j = min(range(len(zs)), key=lambda j: float(abs(zs[j] - g).mid()))
        off.append({"beta": re_, "gamma": im_, "dist": _s(abs(zs[j] - g), 6),
                    "nearest": [zc[j].real, zc[j].imag]})
    return {"dist_hp": out_hp, "resolved_1e-3": resolved,
            "resolved_height": d["online"][resolved - 1] if resolved else 0.0,
            "dist_float_first_200": dists[:200], "true_online_first_200": d["online"][:200], "offline": off}


def run(args):
    q, k, t, cstr, N, sp = args
    c = Fraction(cstr)
    spec = cf.family_spec(q, k, t)
    key = "%s_c%s_N%d%s" % (spec.name, str(c).replace("/", "_"), N, "_sp" if sp else "")
    path = RUNS / (key + ".json")
    if path.exists():
        return json.loads(path.read_text())
    t0 = time.time()
    out = {"key": key, "spec": spec.name, "q": q, "k": k, "t": t, "theta": cf.theta_of(t),
           "cutoff": str(c), "cutoff_float": float(c), "N": N}
    if not sp:
        res, attempts = cg.run_general_adaptive(spec, c, N, start_prec(c, q), max_prec=MAX_PREC)
        with ccm.working_precision(res["prec_bits"]):
            eps = res["eps"]
            Lf = float(res["L"].mid())
            out.update({
                "prec_bits": res["prec_bits"], "attempts": [list(a) for a in attempts],
                "lowest_eigenvalue": _s(eps, 15),
                "lowest_eigenvalue_radius": eps.rad().str(3, radius=False),
                "sign": "+" if eps > 0 else ("-" if eps < 0 else "?"),
                "parity": res["parity"], "even_simple": bool(res["even_simple"]),
                "approx_even": [_s(x) for x in res["approx_even"]],
                "approx_odd": [_s(x) for x in res["approx_odd"]],
                "n_negative_even_approx": res["n_negative_even"],
                "n_negative_odd_approx": res["n_negative_odd"],
                "zeros_certified": bool(res["zeros_info"]["certified"]),
                "n_nonreal_zeros": res["zeros_info"]["n_nonreal"],
                "basis_max_height": 2 * math.pi * N / Lf,
                "zeros_first_40": [z.real.mid().str(18, radius=False) for z in res["zeros"][:40]],
            })
            out.update(compare(res["zeros"], q, k, t))
    else:
        prec = start_prec(c, q)
        while True:
            status = None
            try:
                with ccm.working_precision(prec):
                    tab = cg.general_tables(spec, c, N)
                    s = cg.smallest_positive_even(tab)
                    if s["certified"]:
                        zs, zinfo = cg.certified_complex_zeros(s["xi"], s["L"])
                        out.update({
                            "prec_bits": prec, "even_index": s["index"],
                            "sp_eigenvalue": _s(s["mu"], 15),
                            "certified_simple_isolated": True,
                            "n_negative_even": s["n_negative_even"],
                            "n_negative_odd": s["n_negative_odd"],
                            "approx_even": [_s(x) for x in s["approx_even"]],
                            "n_nonreal_zeros": zinfo["n_nonreal"],
                            "nonreal_zeros": [[z.real.mid().str(20, radius=False),
                                               z.imag.mid().str(20, radius=False)]
                                              for z in zs if not z.imag.is_zero()][:40],
                            "basis_max_height": 2 * math.pi * N / float(s["L"].mid())})
                        out.update(compare(zs, q, k, t))
                        break
                    status = "not certified, inertia %r" % (s["inertia_counts"],)
            except (ValueError, ZeroDivisionError) as exc:
                status = "failed: " + str(exc)[:120]
            out.setdefault("attempts", []).append([prec, status])
            if prec >= MAX_PREC:
                out["failed"] = True
                break
            prec *= 2
    out["seconds"] = round(time.time() - t0, 1)
    path.write_text(json.dumps(out, indent=1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--k", type=int, default=1)
    ap.add_argument("--ts", nargs="+", required=True)
    ap.add_argument("--cs", nargs="*", default=[])
    ap.add_argument("--rel", nargs="*", type=float, default=[])
    ap.add_argument("--relN", type=int, default=None, help="N of the c* bracket used by --rel")
    ap.add_argument("--N", type=int, default=120)
    ap.add_argument("--sp", action="store_true")
    args = ap.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    q, k = args.q, args.k
    jobs = []
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for t in [t.replace("m", "-") for t in args.ts]:   # "m1/50" = -1/50
            ensure_hp(q, k, t, ex)
            cs = list(args.cs)
            if args.rel:
                spec = cf.family_spec(q, k, t)
                b = json.loads((CST / ("%s_N%d.json" % (spec.name, args.relN or args.N))).read_text())
                cstar = Fraction(b["c_neg"])
                for r in args.rel:
                    cs.append(str(Fraction(int(round(float(cstar) * r * 1024)), 1024)))
            for c in cs:
                jobs.append((q, k, t, c, args.N, args.sp))
        futs = [ex.submit(run, j) for j in jobs]
        for fut in as_completed(futs):
            try:
                r = fut.result()
            except Exception as exc:
                print("FAILED", repr(exc)[:300], flush=True)
                continue
            if args.sp:
                print("%-20s c=%-9.4f N=%d sp=%s neg=%s+%s nonreal=%s d1=%s off=%s %.0fs"
                      % (r["spec"], r["cutoff_float"], r["N"], r.get("sp_eigenvalue"),
                         r.get("n_negative_even"), r.get("n_negative_odd"),
                         r.get("n_nonreal_zeros"), (r.get("dist_hp") or ["-"])[0],
                         [o["dist"] for o in r.get("offline", [])[:3]], r["seconds"]), flush=True)
            else:
                print("%-20s c=%-9.4f N=%d %s eps=%s neg~%d+%d d1=%s res=%d (%.1f) %.0fs"
                      % (r["spec"], r["cutoff_float"], r["N"], r["parity"], r["lowest_eigenvalue"][:12]
                         + r["lowest_eigenvalue"][r["lowest_eigenvalue"].find("e"):]
                         if "e" in r["lowest_eigenvalue"] else r["lowest_eigenvalue"][:14],
                         r["n_negative_even_approx"], r["n_negative_odd_approx"], r["dist_hp"][0],
                         r["resolved_1e-3"], r["resolved_height"], r["seconds"]), flush=True)
    summarise()


def summarise():
    rows = []
    for path in sorted(RUNS.glob("*.json")):
        r = json.loads(path.read_text())
        r.pop("dist_float_first_200", None); r.pop("true_online_first_200", None)
        r.pop("zeros_first_40", None)
        rows.append(r)
    (OUT / "profile.json").write_text(json.dumps(rows, indent=1))
    with open(OUT / "profile.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["spec", "t", "cutoff", "N", "kind", "eigenvalue", "sign", "parity",
                    "even_simple", "prec_bits", "d1", "d5", "d10", "resolved", "resolved_height",
                    "n_nonreal", "dist_offline_1", "dist_offline_2"])
        for r in rows:
            dh = r.get("dist_hp") or []
            off = r.get("offline") or []
            w.writerow([r["spec"], r["t"], r["cutoff_float"], r["N"],
                        "sp" if r["key"].endswith("_sp") else "ground",
                        r.get("lowest_eigenvalue", r.get("sp_eigenvalue")), r.get("sign", ""),
                        r.get("parity", ""), r.get("even_simple", ""), r.get("prec_bits", ""),
                        dh[0] if dh else "", dh[4] if len(dh) > 4 else "",
                        dh[9] if len(dh) > 9 else "", r.get("resolved_1e-3", ""),
                        r.get("resolved_height", ""), r.get("n_nonreal_zeros", ""),
                        off[0]["dist"] if off else "", off[1]["dist"] if len(off) > 1 else ""])


if __name__ == "__main__":
    main()
