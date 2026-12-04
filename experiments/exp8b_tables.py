"""Experiment 8b: the LaTeX tables of the note and the list of numbers quoted in its text.

    PYTHONPATH=src .venv/bin/python experiments/exp8b_tables.py

Reads results/exp8b/summary.json (made by exp8b_analysis.py), greedy.json, fourier.json, residual_fourier.json.
Writes results/exp8b/tex/table_*.tex (read by writeup/noteC_symbolic.tex) and results/exp8b/numbers.json.
"""

from __future__ import annotations

import json

import numpy as np

import exp8b_common as c

OUT = c.OUT
TEX = OUT / "tex"


def fmt(xs):
    return ",".join(str(x) for x in xs) if xs else "none"


def rng(xs):
    xs = list(xs)
    if not xs:
        return "--"
    lo, hi = min(xs), max(xs)
    return f"{lo:g}" if lo == hi else f"{lo:g}--{hi:g}"


def med(xs):
    return f"{np.median(list(xs)):g}"


def main():
    TEX.mkdir(exist_ok=True)
    s = json.loads((OUT / "summary.json").read_text())
    greedy = json.loads((OUT / "greedy.json").read_text())
    fourier = json.loads((OUT / "fourier.json").read_text())
    direct = s["direct"]
    numbers = {}

    def runs(data, ops="sin", size=30, seconds=180):
        return sorted(direct.get(f"{data}__{ops}_size{size}_{seconds}s", []), key=lambda a: a["repeat"])

    # ---------------- table: classical baselines and symbolic regression, like for like
    rows = []
    st, sm = fourier["staircase_minus_smooth"], fourier["samples"]

    def cell(found, other):
        return f"{found} (+{other})"

    rows.append("Fourier transform of the zero counts$^{a}$ & " + " & ".join(cell(st[k]["at_prime_powers"], st[k]["elsewhere"]) for k in ("first_100", "first_1000", "first_10000")) + r" \\")
    rows.append("Fourier transform of the samples$^{a}$ & " + " & ".join(cell(sm[k]["at_prime_powers"], sm[k]["elsewhere"]) for k in ("first_100", "first_1000", "first_10000")) + r" \\")
    rows.append(f"greedy fit of waves to the samples & {cell(len(greedy['zeta_N100']['prime_powers']), len(greedy['zeta_N100']['other_frequencies']))} & {cell(len(greedy['zeta_N1000']['prime_powers']), len(greedy['zeta_N1000']['other_frequencies']))} & not run" + r" \\")
    r100, r1000 = runs("zeta_N100"), runs("zeta_N1000")

    def sr_cell(rs):
        if not rs:
            return "not run"
        return f"{rng(len(a['prime_powers']) for a in rs)} (+{rng(len(a['other_frequencies']) for a in rs)})"

    rows.append(rf"symbolic regression, size 30, 180\,s ({len(r100)} and {len(r1000)} runs) & {sr_cell(r100)} & {sr_cell(r1000)} & not run" + r" \\")
    grid = s.get("zeta_1000_grid", {})
    best_key = max((k for k in grid if k.startswith("sin_")), key=lambda k: (grid[k]["median"], max(grid[k]["prime_powers_per_run"])), default=None)
    if best_key:
        g = grid[best_key]
        size, secs = best_key.split("_")[1][4:], best_key.split("_")[2][:-1]
        rows.append(rf"symbolic regression, best setting (size {size}, {secs}\,s, {g['runs']} runs) & & {rng(g['prime_powers_per_run'])} (+{rng(g['other_per_run'])}) & " + r" \\")
        numbers["best_grid_setting"] = {"key": best_key, **g}
    if s.get("iterated"):
        it = s["iterated"]
        rows.append(rf"symbolic regression, 10 rounds of 180\,s ({len(it)} runs) & & {rng(r['count'] for r in it)} (+{rng(len(r['other_frequencies']) for r in it)}) & " + r" \\")
    (TEX / "table_likeforlike.tex").write_text("\n".join(rows) + "\n")

    # ---------------- table: controls and zeros at size 30, 180 s
    rows = []
    labels = [("planted1", r"planted: $\ln2$"), ("planted3", r"planted: $\ln2,\ln3,\ln5$"), ("planted3_noise", "planted three + noise"), ("planted3_noise_strong", r"planted three + noise $\times3$--$5$"), ("fake", "fake primes (15 waves)"), ("fakegue", "same at random-matrix levels"), ("zeta", "zeta zeros")]
    numbers["controls"] = {}
    for n in (100, 1000):
        for kind, label in labels:
            rs = runs(f"{kind}_N{n}")
            g = greedy.get(f"{kind}_N{n}")
            if not rs:
                continue
            found = "; ".join(fmt(a["prime_powers"]) for a in rs)
            other = "; ".join(str(len(a["other_frequencies"])) for a in rs)
            if len(rs) > 2 and len({tuple(a["prime_powers"]) for a in rs}) == 1:
                found = f"{fmt(rs[0]['prime_powers'])} in each of {len(rs)} runs"
                if len({len(a["other_frequencies"]) for a in rs}) == 1:
                    other = f"{len(rs[0]['other_frequencies'])} in each"
            if kind.startswith("fake"):
                found = "; ".join(f"{len(a['fake_hits'])} fake, {len(a['prime_powers'])} true" for a in rs)
            gcell = f"{fmt(g['prime_powers'])} (+{len(g['other_frequencies'])})" if not kind.startswith("fake") else f"{len(g['fake_hits'])} fake, {len(g['prime_powers'])} true (+{len(g['other_frequencies'])})"
            if kind == "zeta" and len(g["prime_powers"]) > 6:
                gcell = f"{len(g['prime_powers'])} prime powers (+{len(g['other_frequencies'])})"
            rows.append(f"{label} & {n} & {found} & {other} & {gcell}" + r" \\")
            numbers["controls"][f"{kind}_N{n}"] = {"sr_prime_powers": [a["prime_powers"] for a in rs], "sr_other": [a["other_frequencies"] for a in rs], "sr_fake": [a["fake_hits"] for a in rs], "sr_not_waves": [len(a["terms_that_are_not_waves"]) for a in rs], "sr_held_out": [a["held_out_share_explained"] for a in rs], "greedy_prime_powers": g["prime_powers"], "greedy_other": g["other_frequencies"], "greedy_fake": g["fake_hits"]}
        gue = [a for k in range(1, 6) for a in runs(f"gue{k}_N{n}")]
        if gue:
            ggue = [greedy[f"gue{k}_N{n}"] for k in range(1, 6)]
            n_hit = sum(1 for a in gue if a["prime_powers"])
            g_hit = sum(1 for g in ggue if g["prime_powers"])
            rows.append(f"random-matrix levels ({len(gue)} runs) & {n} & none in {len(gue) - n_hit} of {len(gue)} runs & {rng(len(a['other_frequencies']) for a in gue)} & none in {5 - g_hit} of 5 (+{rng(len(g['other_frequencies']) for g in ggue)})" + r" \\")
            numbers["controls"][f"gue_N{n}"] = {"sr_runs": len(gue), "sr_runs_with_a_prime_power": n_hit, "sr_prime_powers": [a["prime_powers"] for a in gue], "sr_other": [a["other_frequencies"] for a in gue], "sr_not_waves": [len(a["terms_that_are_not_waves"]) for a in gue], "sr_held_out": [a["held_out_share_explained"] for a in gue], "greedy_prime_powers": [g["prime_powers"] for g in ggue], "greedy_other": [g["other_frequencies"] for g in ggue]}
        if n == 100:
            rows.append(r"\midrule")
    (TEX / "table_controls.tex").write_text("\n".join(rows) + "\n")

    # ---------------- table: size x time
    rows = []
    numbers["grid"] = {}
    for ops in ("sin", "wide"):
        block = []
        for size in (30, 60, 100):
            for seconds in (180, 600, 1800, 6000):
                rs = runs("zeta_N1000", ops, size, seconds)
                if not rs:
                    continue
                counts = [len(a["prime_powers"]) for a in rs]
                cpu = [a.get("cpu_seconds_used") for a in rs if a.get("cpu_seconds_used")]
                union = sorted(set(x for a in rs for x in a["prime_powers"]))
                cpu_cell = f"{round(float(np.median(cpu)), -1):.0f}" if cpu else "--"
                block.append(f"{size} & {seconds} & {cpu_cell} & {len(rs)} & {fmt(counts)} & {fmt([len(a['other_frequencies']) for a in rs])} & {fmt([a['size'] for a in rs])} & {np.median([a['held_out_share_explained'] for a in rs]):.2f} & {fmt(union)}" + r" \\")
                numbers["grid"][f"{ops}_size{size}_{seconds}s"] = {"counts": counts, "other": [len(a["other_frequencies"]) for a in rs], "near_misses": [a["near_misses"] for a in rs], "sizes": [a["size"] for a in rs], "held_out": [a["held_out_share_explained"] for a in rs], "union": union, "cpu_seconds": cpu, "wall_seconds": [a["seconds_used"] for a in rs], "load": [a["load"] for a in rs], "not_waves": [len(a["terms_that_are_not_waves"]) for a in rs], "reading": [a["reading"] for a in rs]}
        if block and ops == "wide":
            rows.append(r"\midrule")
            rows.append(r"\multicolumn{9}{l}{\emph{wider set of operators} ($+,-,\times,/,\sin,\cos,\exp,\ln,\sqrt{\ }$)} \\")
        rows += block
    (TEX / "table_grid.tex").write_text("\n".join(rows) + "\n")

    # ---------------- table: residual
    resid = s.get("residual", {})
    rows = []
    if resid:
        def cellr(names, key, scale=100):
            vals = [scale * a[key] for nme in names for a in resid.get(nme, [])]
            def num(v):
                t = f"{v:.1f}"
                t = "0.0" if t == "-0.0" else t
                return "$-$" + t[1:] if t.startswith("-") else t

            return (f"{num(np.median(vals))} ({num(min(vals))}, {num(max(vals))})" if len(vals) > 1 else num(vals[0])) if vals else "--"

        groups = [("real remainder", ["resid_real"]), ("shuffled, 10 shuffles", [f"resid_shuf{k}" for k in range(1, 11)]), ("shuffled + wave 0.0013", ["resid_plantA"]), ("shuffled + wave 0.0026", ["resid_plantB"]), ("shuffled + wave 0.0052", ["resid_plantC"])]
        rf = json.loads((OUT / "residual_fourier.json").read_text()) if (OUT / "residual_fourier.json").exists() else {}
        for label, names in groups:
            nruns = sum(len(resid.get(nme, [])) for nme in names)
            if not nruns:
                continue
            found = sum(1 for nme in names for a in resid.get(nme, []) if a["wave_near_0.9"])
            wave = f"{found} of {nruns}" if "wave" in label else "--"
            gg = [rf.get("greedy_odd_even", {}).get(nme) for nme in names]
            gg = [g for g in gg if g]
            gcell = (f"{100 * np.median([g['held_out_share_explained'] for g in gg]):.1f}" if gg else "--")
            rows.append(f"{label} & {nruns} & {cellr(names, 'search_share_most_accurate')} & {cellr(names, 'held_out_share_most_accurate')} & {cellr(names, 'held_out_share_selected')} & {wave} & {gcell}" + r" \\")
        numbers["residual"] = {k: v for k, v in resid.items()}
    (TEX / "table_residual.tex").write_text("\n".join(rows) + "\n")

    numbers["iterated"] = s.get("iterated")
    numbers["two_stage"] = s.get("two_stage")
    (OUT / "numbers.json").write_text(json.dumps(numbers, indent=1))
    for name in ("table_likeforlike", "table_controls", "table_grid", "table_residual"):
        print(f"--- {name}")
        print((TEX / f"{name}.tex").read_text())


if __name__ == "__main__":
    main()
