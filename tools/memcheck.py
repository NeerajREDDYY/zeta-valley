#!/usr/bin/python3
"""Is there room for a job that needs NEED_GB of memory?

    /usr/bin/python3 tools/memcheck.py 3.5        (exit code 0 = yes, 1 = no; prints the numbers)

"Free" is: free + speculative + purgeable pages + half of the file cache (from vm_stat).
A job is allowed only if, after it, at least RESERVE_GB (default 8) stay free.
Written after the crash of 17 December 2026; see tools/memguard.py.
"""
import os
import subprocess
import sys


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


def promised_gb():
    """Memory that a running large job has announced but not yet taken (file results/memreserve.json,
    written by experiments/exp25_runs.py): its announced need minus what it holds now."""
    import json
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "memreserve.json")
    try:
        d = json.load(open(path))
        rss = subprocess.run(["ps", "-o", "rss=", "-p", str(d["pid"])], capture_output=True, text=True).stdout.strip()
        if not rss:
            return 0.0                      # that job is gone
        return max(0.0, float(d["gb"]) - int(rss) / 1048576.0)
    except Exception:
        return 0.0


def main():
    need = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
    reserve = float(os.environ.get("RESERVE_GB", "8"))
    free = avail_gb() - promised_gb()
    ok = free - need >= reserve
    print("free %.1f GB, job needs %.1f GB, reserve %.1f GB: %s" % (free, need, reserve, "OK" if ok else "NO, wait or make the job smaller"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
