"""Experiment 8b: read all finished runs, make the tables (summary.json, tables.md) and the figures.

    PYTHONPATH=src .venv/bin/python experiments/exp8b_analysis.py [--no-figures]

One rule for every run (see exp8b_common): the formula with the smallest held-out error is chosen, its
products of sines are expanded into waves, waves of amplitude >= 0.003 gaps are counted, and a wave is a
prime power if its frequency is within a quarter of the frequency resolution of ln(p^m), p^m < e^5.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict

import numpy as np

import exp8b_common as c

OUT = c.OUT
FAKE_TARGETS = {f"{p}+1/2": float(np.log(p + 0.5)) for p in c.FAKE_PRIMES}


def load_runs():
    runs = {}
    for path in sorted(c.RUNS.glob("*.json")):
        runs[path.stem] = json.loads(path.read_text())
    return runs


def read_run(r, entry=None):
    """Apply the one rule to a run (or to one round of an iterated run)."""
    front = (entry or r)["front"]
    pick = (entry or r)["selected"]
    d = c.dataset(r["data"])
    t = d["X"][:, 0]
    var_test = entry["variance_held_out"] if entry else r["variance_held_out"]
    var_train = entry["variance_search"] if entry else r["variance_search"]
    if pick is None:
        return None
    f = front[pick]
    if r["ops"] == "sin":
        a = c.analyse_formula(f["equation"], t, r["frequency_resolution"], FAKE_TARGETS if r["data"].startswith("fake") else None)
    else:
        s = c.spectrum_waves(f["equation"], float(t.min()), float(t.max()), r["frequency_resolution"])
        a = c.classify_waves(s["waves"], r["frequency_resolution"])
        a.update(reading=s["status"], waves=s["waves"], other_terms=[])
    two = c.select_two_percent(front, var_train)
    acc = min(range(len(front)), key=lambda i: front[i]["loss_train"] if front[i]["loss_train"] is not None else np.inf)
    alt = {}
    for label, i in (("two_percent_rule", two), ("most_accurate", acc)):
        if i is None or r["ops"] != "sin":
            alt[label] = None
            continue
        b = c.analyse_formula(front[i]["equation"], t, r["frequency_resolution"], FAKE_TARGETS if r["data"].startswith("fake") else None)
        alt[label] = {"size": front[i]["complexity"], "prime_powers": b["prime_powers"], "other": len(b["other_frequencies"]), "held_out_share": 1 - front[i]["loss_test"] / var_test}
    return {
        "size": f["complexity"],
        "largest_size_on_the_list": max(x["complexity"] for x in front),
        "held_out_share_explained": 1 - f["loss_test"] / var_test,
        "search_share_explained": 1 - f["loss_train"] / var_train,
        "reading": a["reading"],
        "prime_powers": a["prime_powers"],
        "fake_hits": a["fake_hits"],
        "other_frequencies": a["other_frequencies"],
        "near_misses": a["near_misses"],
        "slow_terms": a["slow"],
        "terms_that_are_not_waves": a["other_terms"],
        "waves": a["waves"],
        "equation": f["equation"],
        "other_rules": alt,
    }


def fmt(xs):
    return ",".join(str(x) for x in xs) if xs else "none"


def main():
    runs = load_runs()
    summary = {"rule": "smallest held-out error; products expanded; amplitude >= 0.003; quarter-resolution match", "runs_read": len(runs)}
    lines = ["# Experiment 8b: tables", "", f"Runs read: {len(runs)}", ""]
    direct = defaultdict(list)
    for key, r in runs.items():
        if r["kind"] == "direct" and not r["data"].startswith(("resid_", "peaks_")):
            a = read_run(r)
            a.update(key=key, data=r["data"], maxsize=r["maxsize"], seconds=r["seconds"], ops=r["ops"], repeat=r["repeat"], seconds_used=r["seconds_used"], cpu_seconds_used=r.get("cpu_seconds_used"), load=r["load_average_end"], threads=r["threads"])
            direct[(r["data"], r["ops"], r["maxsize"], r["seconds"])].append(a)
    summary["direct"] = {f"{k[0]}__{k[1]}_size{k[2]}_{k[3]}s": v for k, v in direct.items()}

    # ---- table A: base cases at size 30, 180 s
    lines += ["## A. Direct search, size 30, 180 s (3 threads), one line per run", "", "| data | points | run | prime powers found | other waves | terms that are not waves | size | held-out share explained |", "|---|---|---|---|---|---|---|---|"]
    order = ["planted1", "planted3", "planted3_noise", "planted3_noise_strong", "fake", "fakegue", "zeta", "gue1", "gue2", "gue3", "gue4", "gue5"]
    for n in (100, 1000):
        for kind in order:
            for a in sorted(direct.get((f"{kind}_N{n}", "sin", 30, 180), []), key=lambda a: a["repeat"]):
                extra = f" (fake found: {fmt(a['fake_hits'])})" if kind.startswith("fake") else ""
                lines.append(f"| {kind} | {n} | {a['repeat']} | {fmt(a['prime_powers'])}{extra} | {len(a['other_frequencies'])}: {fmt(a['other_frequencies'][:6])} | {len(a['terms_that_are_not_waves'])} | {a['size']} | {a['held_out_share_explained']:.3f} |")
    lines.append("")

    # ---- table B: zeta N=1000, size x time
    lines += ["## B. Zeta, first 1000 zeros: prime powers found against size and time", "", "| operators | size limit | seconds | runs | prime powers per run | median | other waves per run | size chosen | held-out share explained (median) | prime powers (union) |", "|---|---|---|---|---|---|---|---|---|---|"]
    grid = {}
    for ops in ("sin", "wide"):
        for maxsize in (30, 60, 100):
            for seconds in (180, 600, 1800, 6000):
                rows = sorted(direct.get(("zeta_N1000", ops, maxsize, seconds), []), key=lambda a: a["repeat"])
                if not rows:
                    continue
                counts = [len(a["prime_powers"]) for a in rows]
                union = sorted(set(n for a in rows for n in a["prime_powers"]))
                grid[f"{ops}_size{maxsize}_{seconds}s"] = {"runs": len(rows), "prime_powers_per_run": counts, "median": float(np.median(counts)), "other_per_run": [len(a["other_frequencies"]) for a in rows], "sizes": [a["size"] for a in rows], "held_out_share": [a["held_out_share_explained"] for a in rows], "union": union, "two_percent_rule_counts": [len(a["other_rules"]["two_percent_rule"]["prime_powers"]) if a["other_rules"]["two_percent_rule"] else None for a in rows], "most_accurate_counts": [len(a["other_rules"]["most_accurate"]["prime_powers"]) if a["other_rules"]["most_accurate"] else None for a in rows]}
                lines.append(f"| {'+ x sin' if ops == 'sin' else 'wide'} | {maxsize} | {seconds} | {len(rows)} | {fmt(counts)} | {np.median(counts):g} | {fmt([len(a['other_frequencies']) for a in rows])} | {fmt([a['size'] for a in rows])} | {np.median([a['held_out_share_explained'] for a in rows]):.3f} | {fmt(union)} |")
    summary["zeta_1000_grid"] = grid
    lines.append("")

    # ---- iterated runs
    summary["iterated"] = []
    lines += ["## C. Zeta, first 1000 zeros: fit, subtract, fit again (10 rounds of 180 s, size 30)", ""]
    for key, r in sorted(runs.items()):
        if r["kind"] != "iter":
            continue
        var0 = r["rounds_done"][0]["variance_held_out"]
        found, other, rows = set(), [], []
        for e in r["rounds_done"]:
            a = read_run(r, e)
            new = [n for n in a["prime_powers"] if n not in found]
            found |= set(a["prime_powers"])
            other += a["other_frequencies"]
            share = 1 - e["front"][e["selected"]]["loss_test"] / var0
            rows.append({"round": e["round"] + 1, "prime_powers": a["prime_powers"], "new": new, "other": a["other_frequencies"], "held_out_share_explained_so_far": share, "size": a["size"]})
        summary["iterated"].append({"key": key, "prime_powers_union": sorted(found), "count": len(found), "other_frequencies": other, "rounds": rows, "seconds_used": r["seconds_used"], "cpu_seconds_used": r.get("cpu_seconds_used")})
        lines += [f"Run {r['repeat']}: {len(found)} prime powers after {len(rows)} rounds: {fmt(sorted(found))}; other waves: {len(other)} ({fmt([round(x, 3) for x in other][:12])})", "", "| round | prime powers in this round's formula | new | other waves | held-out share explained so far |", "|---|---|---|---|---|"]
        lines += [f"| {x['round']} | {fmt(x['prime_powers'])} | {fmt(x['new'])} | {len(x['other'])} | {x['held_out_share_explained_so_far']:.3f} |" for x in rows]
        lines.append("")

    # ---- residual search
    resid = defaultdict(list)
    for key, r in runs.items():
        if r["data"].startswith("resid_"):
            front = r["front"]
            pick = r["selected"]
            acc = min(range(len(front)), key=lambda i: front[i]["loss_train"] if front[i]["loss_train"] is not None else np.inf)
            d = c.dataset(r["data"])
            w = c.read_waves(front[pick]["equation"], d["X"][:, 0], floor=0.05)
            resid[r["data"]].append(
                {
                    "repeat": r["repeat"],
                    "search_share_most_accurate": 1 - front[acc]["loss_train"] / r["variance_search"],
                    "held_out_share_most_accurate": 1 - front[acc]["loss_test"] / r["variance_held_out"],
                    "held_out_share_selected": 1 - front[pick]["loss_test"] / r["variance_held_out"],
                    "size_selected": front[pick]["complexity"],
                    "frequencies_selected": [round(x["frequency"], 4) for x in w["waves"]],
                    "wave_near_0.9": any(abs(x["frequency"] - 0.9) <= r["frequency_resolution"] for x in w["waves"]),
                    "equation_selected": front[pick]["equation"],
                }
            )
    summary["residual"] = dict(resid)
    if resid:
        lines += ["## D. Residual after the primes (first 2000 zeros; search on odd-numbered zeros, even-numbered held out)", "", "| data | run | share explained on the search points, most accurate formula | same formula on the held-out points | held-out share, chosen formula | size chosen | wave at 0.9 found |", "|---|---|---|---|---|---|---|"]
        for name in ["resid_real"] + [f"resid_shuf{k}" for k in range(1, 11)] + ["resid_plantA", "resid_plantB", "resid_plantC"]:
            for a in sorted(resid.get(name, []), key=lambda a: a["repeat"]):
                lines.append(f"| {name} | {a['repeat']} | {a['search_share_most_accurate']:.4f} | {a['held_out_share_most_accurate']:.4f} | {a['held_out_share_selected']:.4f} | {a['size_selected']} | {'yes' if a['wave_near_0.9'] else 'no'} |")
        lines.append("")

    # ---- two-stage
    law = defaultdict(list)
    for key, r in runs.items():
        if r["data"].startswith("peaks_"):
            import sympy

            d = c.dataset(r["data"])
            X, amp = d["X"], d["y"]
            f = r["front"][r["selected"]]
            expr = sympy.sympify(f["equation"], locals={"x0": c.X0, "x1": c.X1})
            fn = sympy.lambdify((c.X0, c.X1), expr, "numpy")
            m = X[:, 1] if X.shape[1] > 1 else np.ones(len(X))
            pred = np.broadcast_to(np.asarray(fn(X[:, 0], m), dtype=float), amp.shape)
            truth = np.exp(-X[:, 0] / 2) / (np.pi * m)
            ratio = pred / truth
            law[r["data"]].append(
                {
                    "repeat": r["repeat"],
                    "equation": f["equation"],
                    "size": f["complexity"],
                    "held_out_rms_error": float(np.sqrt(f["loss_test"])),
                    "held_out_rms_error_of_true_law": float(np.sqrt(np.mean((amp[d["test"]] - truth[d["test"]]) ** 2))),
                    "largest_relative_deviation_from_true_law_all_peaks": float(np.max(np.abs(ratio - 1))),
                    "median_ratio_to_true_law": float(np.median(ratio)),
                    "front": [{"size": x["complexity"], "equation": x["equation"], "loss_test": x["loss_test"]} for x in r["front"]],
                }
            )
    summary["two_stage"] = dict(law)
    if law:
        lines += ["## E. Two-stage search: law of the peak amplitudes", "", "| table | run | chosen formula (x0 = w, x1 = m) | size | held-out rms error | same for the true law | largest relative deviation from the true law |", "|---|---|---|---|---|---|---|"]
        for name, rows in law.items():
            for a in sorted(rows, key=lambda a: a["repeat"]):
                lines.append(f"| {name} | {a['repeat']} | `{a['equation']}` | {a['size']} | {a['held_out_rms_error']:.2e} | {a['held_out_rms_error_of_true_law']:.2e} | {a['largest_relative_deviation_from_true_law_all_peaks']:.2e} |")
        lines.append("")

    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    (OUT / "tables.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    if "--no-figures" not in sys.argv:
        import exp8b_figures

        exp8b_figures.main()


if __name__ == "__main__":
    main()
