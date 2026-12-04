"""Experiment 8b: all symbolic-regression runs, as a queue that several workers can share.

    PYTHONPATH=src .venv/bin/python experiments/exp8b_runs.py WORKER_NAME [threads] [--list]

Every run is one job with a key. A worker takes the first job that is not done and not taken,
runs it, and writes results/exp8b/runs/<key>.json. Finished runs are never repeated.

A run = one PySR search on the search points of a data set (see exp8b_common.dataset). The file stores
the whole list of formulas (one per size) with the error on the search points and on the held-out points.
The reading of the formulas (waves, prime powers) is done later by exp8b_analysis.py.

Settings as in Experiment 8: 24 populations of 40 formulas; operators +, x, sin (no sine inside a sine).
Different from Experiment 8: 3 threads per run instead of 8 (the machine is shared), a quarter of the
points held out, and no fixed random seed (runs are "repeats"; PySR is not reproducible with several threads).
"""

from __future__ import annotations

import json
import os
import resource
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
THREADS = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2].isdigit() else "3"
os.environ.setdefault("JULIA_DEPOT_PATH", os.path.join(ROOT, ".venv", "julia_depot"))
os.environ["PYTHON_JULIACALL_THREADS"] = THREADS
os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(var, "1")

import numpy as np

import exp8b_common as c

SIN_OPS = dict(binary=["+", "*"], unary=["sin"], nested={"sin": {"sin": 0}})
WIDE_OPS = dict(binary=["+", "-", "*", "/"], unary=["sin", "cos", "exp", "log", "sqrt"], nested=None)
LAW_OPS = dict(binary=["+", "*", "/"], unary=["exp", "sqrt", "log"], nested=None)


def jobs():
    """All jobs, most important first. Each: dict(key, kind, data, maxsize, seconds, ops, rounds)."""
    out = []

    def add(data, maxsize=30, seconds=180, ops="sin", repeats=2, kind="direct", rounds=1, tag=""):
        for r in range(repeats):
            key = f"{kind}__{data}__{ops}_size{maxsize}_{seconds}s{tag}__r{r}"
            out.append(dict(key=key, kind=kind, data=data, maxsize=maxsize, seconds=seconds, ops=ops, rounds=rounds, repeat=r))

    # item 2: noise control at the right noise level
    for n in (100, 1000):
        add(f"planted3_noise_N{n}")
    # item 3: zeta, 1000 zeros, size x time (repeats as the outer loop so that partial results are balanced)
    grid = []
    for r in range(5):
        for seconds in (180, 600):
            for maxsize in (30, 60, 100):
                grid.append(dict(key=f"direct__zeta_N1000__sin_size{maxsize}_{seconds}s__r{r}", kind="direct", data="zeta_N1000", maxsize=maxsize, seconds=seconds, ops="sin", rounds=1, repeat=r))
    out += grid[:12]  # two full repeats of the grid first
    # item 4a: random-matrix levels, linear trend removed, 5 samples x 2 repeats
    for n in (100, 1000):
        for s in (1, 2, 3, 4, 5):
            add(f"gue{s}_N{n}")
    out += grid[12:]
    # the base table under the one selection rule
    add("zeta_N100", repeats=5)
    for n in (100, 1000):
        add(f"planted1_N{n}")
        add(f"planted3_N{n}")
        add(f"planted3_noise_strong_N{n}")
    # item 3b: fit, subtract, fit again (10 rounds of 180 s)
    add("zeta_N1000", kind="iter", rounds=10, repeats=2)
    # item 3c: a long search (the machine is busy: 180 s here is much less work than 180 s on a free machine)
    for r in range(2):
        for maxsize in (30, 60, 100):
            out.append(dict(key=f"direct__zeta_N1000__sin_size{maxsize}_1800s__r{r}", kind="direct", data="zeta_N1000", maxsize=maxsize, seconds=1800, ops="sin", rounds=1, repeat=r))
    # item 4b: fake primes
    for n in (100, 1000):
        add(f"fake_N{n}")
    # item 4c: residual after the primes: real (3 repeats), 10 shuffles, planted weak waves
    add("resid_real", repeats=3)
    for k in range(1, 11):
        add(f"resid_shuf{k}", repeats=1)
    add("resid_plantA")
    add("resid_plantB")
    add("resid_plantC", repeats=1)
    # item 5: wider set of operators
    for maxsize in (30, 60):
        add("zeta_N1000", maxsize=maxsize, ops="wide", repeats=3)
    # item 6: two-stage search with (w, m)
    add("peaks_wm", maxsize=15, seconds=90, ops="law", repeats=5)
    add("peaks_primes", maxsize=12, seconds=90, ops="law", repeats=2)
    # added on 4 December: the fake-prime waves sampled at random-matrix levels (points that carry no primes)
    for n in (100, 1000):
        add(f"fakegue_N{n}")
    # item 3d: one very long search each for the larger sizes (not run: see NOTES.md)
    for maxsize in (60, 100):
        out.append(dict(key=f"direct__zeta_N1000__sin_size{maxsize}_6000s__r0", kind="direct", data="zeta_N1000", maxsize=maxsize, seconds=6000, ops="sin", rounds=1, repeat=0))
    return out


def cpu_seconds():
    u = resource.getrusage(resource.RUSAGE_SELF)
    return u.ru_utime + u.ru_stime


def run_sr(X, y, ops, maxsize, seconds):
    from pysr import PySRRegressor

    spec = {"sin": SIN_OPS, "wide": WIDE_OPS, "law": LAW_OPS}[ops]
    model = PySRRegressor(
        niterations=1_000_000,
        timeout_in_seconds=seconds,
        binary_operators=spec["binary"],
        unary_operators=spec["unary"],
        nested_constraints=spec["nested"],
        maxsize=maxsize,
        populations=24,
        population_size=40,
        parallelism="multithreading",
        progress=False,
        verbosity=0,
        temp_equation_file=True,
    )
    model.fit(X, y)
    return model


def front_of(model, X, y, train, test):
    rows = []
    for i, (_, row) in enumerate(model.equations_.iterrows()):
        try:
            pred = np.asarray(model.predict(X, index=i), dtype=float)
            ok = np.all(np.isfinite(pred))
        except Exception:  # noqa: BLE001
            pred, ok = None, False
        rows.append(
            {
                "complexity": int(row["complexity"]),
                "loss_pysr": float(row["loss"]),
                "loss_train": float(np.mean((pred[train] - y[train]) ** 2)) if ok else None,
                "loss_test": float(np.mean((pred[test] - y[test]) ** 2)) if ok else None,
                "equation": str(row["equation"]),
            }
        )
    return rows


def run_job(job):
    d = c.dataset(job["data"])
    X, y, train, test = d["X"], d["y"].copy(), d["train"], d["test"]
    t0 = time.time()
    cpu0 = cpu_seconds()
    res = dict(job)
    res.update(
        points=int(len(y)),
        search_points=int(len(train)),
        held_out_points=int(len(test)),
        frequency_resolution=d["resolution"],
        variance_search=float(np.var(y[train])),
        variance_held_out=float(np.mean((y[test] - y[train].mean()) ** 2)),
        note=d["note"],
        threads=int(THREADS),
        load_average_start=os.getloadavg()[0],
        rounds_done=[],
    )
    for rnd in range(job["rounds"]):
        model = run_sr(X[train], y[train], job["ops"], job["maxsize"], job["seconds"])
        front = front_of(model, X, y, train, test)
        pick = c.select(front)
        entry = {"round": rnd, "front": front, "selected": pick, "variance_search": float(np.var(y[train])), "variance_held_out": float(np.mean(y[test] ** 2))}
        res["rounds_done"].append(entry)
        if job["rounds"] > 1 and pick is not None:
            y = y - np.asarray(model.predict(X, index=pick), dtype=float)  # subtract what was found, then search again
    res["front"] = res["rounds_done"][0]["front"]
    res["selected"] = res["rounds_done"][0]["selected"]
    if job["rounds"] == 1:
        del res["rounds_done"]
    res["seconds_used"] = time.time() - t0
    res["cpu_seconds_used"] = cpu_seconds() - cpu0  # processor time of this run, all threads: the real size of the search on a busy machine
    res["load_average_end"] = os.getloadavg()[0]
    return res


def main():
    worker = sys.argv[1] if len(sys.argv) > 1 else "w"
    todo = jobs()
    if "--list" in sys.argv:
        total = 0
        for j in todo:
            done = (c.RUNS / f"{j['key']}.json").exists()
            total += 0 if done else j["seconds"] * j["rounds"]
            print("done   " if done else "       ", j["key"])
        print(f"{len(todo)} jobs, {total / 3600:.1f} hours of search left")
        return
    c.RUNS.mkdir(parents=True, exist_ok=True)
    locks = c.OUT / "locks"
    locks.mkdir(exist_ok=True)
    for job in todo:
        path = c.RUNS / f"{job['key']}.json"
        if path.exists() or (c.OUT / "STOP").exists() or (job["seconds"] >= 6000 and "--long" not in sys.argv):
            continue
        try:
            fd = os.open(locks / f"{job['key']}.lock", os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, worker.encode())
            os.close(fd)
        except FileExistsError:
            continue
        try:
            res = run_job(job)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(res, indent=1))
            os.replace(tmp, path)
            sel = res["front"][res["selected"]] if res["selected"] is not None else None
            print(f"{time.strftime('%H:%M:%S')} {worker} {job['key']}: {res['seconds_used']:.0f} s, load {res['load_average_end']:.0f}, cpu {res['cpu_seconds_used']:.0f} s, selected size {sel['complexity'] if sel else None}, held-out share explained {1 - sel['loss_test'] / res['variance_held_out'] if sel else float('nan'):.4f}", flush=True)
        except Exception as err:  # noqa: BLE001
            print(f"{time.strftime('%H:%M:%S')} {worker} {job['key']}: FAILED {type(err).__name__}: {err}", flush=True)
        finally:
            os.remove(locks / f"{job['key']}.lock")
    print(f"{time.strftime('%H:%M:%S')} {worker} finished", flush=True)


if __name__ == "__main__":
    main()
