#!/usr/bin/python3
"""Memory guard for the zeta-valley project (written after the crash of 17 December 2026).

It watches the machine every few seconds and, if memory gets short, it stops (kills) ONLY the
project's own Python jobs: Python processes whose working directory is inside the project folder
(or inside an extra folder named in GUARD_EXTRA_ROOTS, separated by colons). It never touches any other program.

Rules (any one is enough):
  1. the project's jobs together use more than CAP_GB            -> kill one project job
  2. really free memory is below MIN_AVAIL_GB, or the system
     reports memory pressure "warning"                            -> kill one project job, wait, look again
  3. really free memory is below HARD_AVAIL_GB, or the pressure is
     "critical", or swap in use is above SWAP_LIMIT_GB            -> kill all project jobs
"Really free" = free + speculative + purgeable pages + half of the file cache (vm_stat).
"One job" is the largest job that is not protected; a job whose command line contains the text in
GUARD_PROTECT (for example a long run that should survive) is killed only when nothing else is left.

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
MIN_AVAIL = float(os.environ.get("GUARD_MIN_AVAIL_GB", "4"))
HARD_AVAIL = float(os.environ.get("GUARD_HARD_AVAIL_GB", "1.5"))
PROTECT = os.environ.get("GUARD_PROTECT", "")
PERIOD = 2.0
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


def avail_gb():
    """Memory that a new job can really get: free + speculative + purgeable + half of the file cache.
    (The system's own "free percentage" also counts idle memory of running programs, which cannot be
    given away without swapping, so it is not used: on 24 December 2026 it showed 75% while 5 GB were unused.)"""
    out = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout
    page = 16384
    val = {}
    for line in out.splitlines():
        if "page size of" in line:
            page = int(line.split("page size of")[1].split()[0])
        elif ":" in line:
            k, v = line.split(":", 1)
            try:
                val[k.strip().strip('"')] = int(v.strip().rstrip("."))
            except ValueError:
                pass
    pages = val.get("Pages free", 0) + val.get("Pages speculative", 0) + val.get("Pages purgeable", 0) + val.get("File-backed pages", 0) // 2
    return pages * page / 1073741824.0


def pressure():
    """1 = normal, 2 = warning, 4 = critical (the kernel's own signal)."""
    try:
        return int(sh(["sysctl", "-n", "kern.memorystatus_vm_pressure_level"]).strip())
    except Exception:
        return 1


def kill(pid, why, jobs):
    try:
        os.kill(pid, signal.SIGKILL)
        log("KILLED pid %d (%.2f GB) because %s: %s" % (pid, jobs[pid][0], why, jobs[pid][1]))
    except Exception as exc:
        log("could not kill %d: %s" % (pid, exc))


def victim(jobs):
    """The job to stop first: the largest unprotected one; a protected one only if nothing else is left."""
    big = {p: v for p, v in jobs.items() if v[0] > 0.15}
    free = {p: v for p, v in big.items() if not (PROTECT and PROTECT in v[1])}
    pool = free or big or jobs
    return max(pool, key=lambda p: pool[p][0])


def main():
    os.makedirs(os.path.dirname(LOG), exist_ok=True)
    log("guard started, pid %d; cap %.1f GB for project jobs, swap limit %.1f GB, really free memory: act below %.1f GB, "
        "stop everything below %.1f GB; protected: %r; now: swap %.1f GB, really free %.1f GB, pressure %d"
        % (ME, CAP_GB, SWAP_LIMIT_GB, MIN_AVAIL, HARD_AVAIL, PROTECT, swap_gb(), avail_gb(), pressure()))
    last = 0.0
    peak = 0.0
    low = 99.0
    while True:
        jobs = project_jobs()
        total = sum(v[0] for v in jobs.values())
        peak = max(peak, total)
        sw, av, pr = swap_gb(), avail_gb(), pressure()
        low = min(low, av)
        state = "swap %.1f GB, really free %.1f GB, pressure %d" % (sw, av, pr)
        if jobs and total > 0.3 and (sw > SWAP_LIMIT_GB or av < HARD_AVAIL or pr >= 4):
            for pid in sorted(jobs, key=lambda p: -jobs[p][0]):
                if jobs[pid][0] > 0.15:
                    kill(pid, "emergency: " + state, jobs)
            time.sleep(6)
        elif jobs and total > 1.0 and (av < MIN_AVAIL or pr >= 2):
            kill(victim(jobs), "memory is short: " + state, jobs)
            time.sleep(8)                      # give the system time to take the memory back
        elif total > CAP_GB:
            kill(victim(jobs), "project jobs use %.2f GB > cap %.1f GB" % (total, CAP_GB), jobs)
            time.sleep(4)
        if time.time() - last > 60:
            log("ok: %d project jobs, %.2f GB (peak %.2f); %s (lowest %.1f GB)" % (len(jobs), total, peak, state, low))
            last = time.time()
            peak = 0.0
            low = 99.0
        time.sleep(PERIOD)


if __name__ == "__main__":
    sys.exit(main())
