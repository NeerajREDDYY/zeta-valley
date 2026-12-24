#!/usr/bin/python3
"""Memory guard for the zeta-valley project (written after the crash of 17 December 2026).

It watches the machine every few seconds and, if memory gets short, it stops (kills) ONLY the
project's own Python jobs: Python processes whose working directory is inside the project folder
(or inside an extra folder named in GUARD_EXTRA_ROOTS, separated by colons). It never touches any other program.

Rules (any one is enough):
  1. the project's jobs together use more than CAP_GB            -> kill the largest project job
  2. swap in use is above SWAP_LIMIT_GB                           -> kill all project jobs
  3. the system's free-memory level is below MIN_LEVEL percent    -> kill all project jobs

Run (from any folder, with the system Python so that it is not a project job itself):
    nohup /usr/bin/python3 tools/memguard.py > /dev/null 2>&1 &
Log: results/memguard.log in the project folder.  Stop it with: kill <pid in the log's first line>.
"""
import os
import signal
import subprocess
import sys
import time

PROJECT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOTS = (PROJECT,) + tuple(r for r in os.environ.get("GUARD_EXTRA_ROOTS", "").split(":") if r)
LOG = os.path.join(PROJECT, "results", "memguard.log")
CAP_GB = float(os.environ.get("GUARD_CAP_GB", "7"))
SWAP_LIMIT_GB = float(os.environ.get("GUARD_SWAP_GB", "13"))
MIN_LEVEL = int(os.environ.get("GUARD_MIN_LEVEL", "9"))
PERIOD = 4.0
ME = os.getpid()
_cwd = {}


def sh(args):
    try:
        return subprocess.run(args, capture_output=True, text=True, timeout=20).stdout
    except Exception:
        return ""


def log(msg):
    with open(LOG, "a") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")


def cwd_of(pid):
    if pid not in _cwd:
        out = sh(["lsof", "-a", "-d", "cwd", "-p", str(pid), "-Fn"])
        path = ""
        for line in out.splitlines():
            if line.startswith("n"):
                path = line[1:]
        _cwd[pid] = path
    return _cwd[pid]


def to_gb(text):
    text = text.strip().rstrip("+-")
    try:
        if text.endswith("G"):
            return float(text[:-1])
        if text.endswith("M"):
            return float(text[:-1]) / 1024
        if text.endswith("K"):
            return float(text[:-1]) / 1048576
        if text.endswith("B"):
            return float(text[:-1]) / 1073741824
        return float(text) / 1073741824
    except ValueError:
        return 0.0


def project_jobs():
    """{pid: (GB, command)} for the project's Python processes."""
    jobs = {}
    for line in sh(["ps", "-axo", "pid=,rss=,command="]).splitlines():
        parts = line.split(None, 2)
        if len(parts) < 3:
            continue
        pid, rss, cmd = int(parts[0]), int(parts[1]), parts[2]
        if pid == ME or "ython" not in cmd or "memguard" in cmd:
            continue
        if rss < 50000 and "zeta-valley" not in cmd:      # under 50 MB: not worth an lsof call
            continue
        if any(cwd_of(pid).startswith(r) for r in ROOTS):
            jobs[pid] = (rss / 1048576.0, cmd[:120])
    if jobs:                                              # real footprint (also counts compressed memory)
        args = ["top", "-l", "1", "-stats", "pid,mem"]
        for pid in jobs:
            args += ["-pid", str(pid)]
        for line in sh(args).splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[0].isdigit() and int(parts[0]) in jobs:
                gb = to_gb(parts[1])
                pid = int(parts[0])
                jobs[pid] = (max(gb, jobs[pid][0]), jobs[pid][1])
    for pid in list(_cwd):
        if pid not in jobs and len(_cwd) > 4000:
            _cwd.pop(pid, None)
    return jobs


def swap_gb():
    out = sh(["sysctl", "-n", "vm.swapusage"])
    try:
        return float(out.split("used =")[1].split("M")[0]) / 1024
    except Exception:
        return 0.0


def level():
    try:
        return int(sh(["sysctl", "-n", "kern.memorystatus_level"]).strip())
    except Exception:
        return 100


def kill(pid, why, jobs):
    try:
        os.kill(pid, signal.SIGKILL)
        log("KILLED pid %d (%.2f GB) because %s: %s" % (pid, jobs[pid][0], why, jobs[pid][1]))
    except Exception as exc:
        log("could not kill %d: %s" % (pid, exc))


def main():
    os.makedirs(os.path.dirname(LOG), exist_ok=True)
    log("guard started, pid %d; cap %.1f GB for project jobs, swap limit %.1f GB, minimum free level %d%%; "
        "now: swap %.1f GB, free level %d%%" % (ME, CAP_GB, SWAP_LIMIT_GB, MIN_LEVEL, swap_gb(), level()))
    last = 0.0
    peak = 0.0
    while True:
        jobs = project_jobs()
        total = sum(v[0] for v in jobs.values())
        peak = max(peak, total)
        sw, lv = swap_gb(), level()
        if jobs and (sw > SWAP_LIMIT_GB or lv < MIN_LEVEL):
            why = "swap %.1f GB > %.1f" % (sw, SWAP_LIMIT_GB) if sw > SWAP_LIMIT_GB else "free level %d%% < %d%%" % (lv, MIN_LEVEL)
            for pid in sorted(jobs, key=lambda p: -jobs[p][0]):
                if jobs[pid][0] > 0.15:
                    kill(pid, why, jobs)
        elif total > CAP_GB:
            pid = max(jobs, key=lambda p: jobs[p][0])
            kill(pid, "project jobs use %.2f GB > cap %.1f GB" % (total, CAP_GB), jobs)
        if time.time() - last > 60:
            log("ok: %d project jobs, %.2f GB (peak %.2f); swap %.1f GB; free level %d%%" % (len(jobs), total, peak, sw, lv))
            last = time.time()
            peak = 0.0
        time.sleep(PERIOD)


if __name__ == "__main__":
    sys.exit(main())
