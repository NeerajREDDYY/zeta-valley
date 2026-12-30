#!/usr/bin/python3
"""A small job queue for the project's runs (written 30 December 2026, when little memory was free).

    nohup /usr/bin/python3 tools/jobqueue.py results/exp34/queue.txt 3 3.2 > /dev/null 2>&1 &

Reads the queue file again and again (one job per line: the arguments after the project's Python, for example
"experiments/exp34_dh_bends.py run 13 320"; lines starting with # are skipped; a line END stops the queue when
everything before it is done).  Starts the next job only if fewer than <par> of the project's "... run ..." jobs are
running (jobs started by hand are counted too) and at least <min free> GB of memory is really free (the measure of
tools/memguard.py).  A job that ends with an error (for example stopped by the memory guard) is put back, at most
three times; the run scripts skip what is already stored, so nothing is computed twice.
Log: <queue file>.log
"""
import importlib.util
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
spec = importlib.util.spec_from_file_location("memguard", os.path.join(ROOT, "tools", "memguard.py"))
mg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mg)


def log(path, msg):
    with open(path + ".log", "a") as f:
        f.write("%s %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg))


def running_runs():
    out = subprocess.run(["ps", "-axo", "command"], capture_output=True, text=True).stdout.splitlines()
    return sum(1 for line in out if " run " in line and "experiments/exp" in line and "ython" in line.split(" ")[0])


def main():
    qfile, par = sys.argv[1], int(sys.argv[2])
    min_free = float(sys.argv[3]) if len(sys.argv) > 3 else 3.2
    env = dict(os.environ, PYTHONPATH="src:experiments")
    py = os.path.join(ROOT, ".venv", "bin", "python")
    done, tries, mine = set(), {}, {}
    log(qfile, "queue started: at most %d runs at once, start only with %.1f GB really free" % (par, min_free))
    while True:
        lines = [x.strip() for x in open(qfile) if x.strip() and not x.startswith("#")]
        for cmd, (p, t0) in list(mine.items()):
            rc = p.poll()
            if rc is None:
                continue
            del mine[cmd]
            if rc == 0:
                done.add(cmd)
                log(qfile, "done (%.0f s): %s" % (time.time() - t0, cmd))
            else:
                tries[cmd] = tries.get(cmd, 0) + 1
                log(qfile, "ended with code %s (try %d): %s" % (rc, tries[cmd], cmd))
                if tries[cmd] >= 3:
                    done.add(cmd)
                    log(qfile, "GIVEN UP: %s" % cmd)
        todo = [x for x in lines if x != "END" and x not in done and x not in mine]
        if not todo and not mine and "END" in lines:
            log(qfile, "queue finished")
            return
        if todo and running_runs() < par and mg.avail_gb() >= min_free:
            cmd = todo[0]
            out = open(qfile + ".out", "a")
            mine[cmd] = (subprocess.Popen([py] + cmd.split(), cwd=ROOT, env=env, stdout=out, stderr=subprocess.STDOUT), time.time())
            log(qfile, "started: %s" % cmd)
            time.sleep(20)                 # let the new job take its memory before the next decision
        time.sleep(5)


if __name__ == "__main__":
    main()
