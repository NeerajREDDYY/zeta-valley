#!/usr/bin/env python3
"""Replace machine-specific paths by project-relative ones in text files before publishing.

    python3 tools/scrub_paths.py FILE_OR_FOLDER [FILE_OR_FOLDER ...]

Helper reports and scripts are written with absolute paths of the machine they ran on. This turns
"<project folder>/x" into "x" and the session scratch folder into "<scratch>". It only edits text
files (.py .md .txt .log .json .tex .sh .bib) and prints what it changed.
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEXT = (".py", ".md", ".txt", ".log", ".json", ".tex", ".sh", ".bib", ".out", ".err")
RULES = [
    (re.compile(r"/private/tmp/claude-\d+/s/\d+/scratchpad"), "<scratch>"),
    (re.compile(r"/tmp/claude-\d+/s/\d+/scratchpad"), "<scratch>"),
    (re.compile(r"PYTHONPATH=" + re.escape(ROOT) + r"/src"), "PYTHONPATH=src"),
    (re.compile(r"cd " + re.escape(ROOT) + r" && "), ""),
    (re.compile(re.escape(ROOT) + r"/"), ""),
    (re.compile(re.escape(ROOT)), "."),
]


def files(args):
    for a in args:
        if os.path.isdir(a):
            for d, _, names in os.walk(a):
                for n in names:
                    yield os.path.join(d, n)
        elif os.path.exists(a):
            yield a


def main():
    changed = 0
    for path in files(sys.argv[1:]):
        if not path.endswith(TEXT) or os.path.abspath(path) == os.path.abspath(__file__):
            continue
        try:
            s = open(path, encoding="utf-8").read()
        except (UnicodeDecodeError, OSError):
            continue
        t = s
        for rx, new in RULES:
            t = rx.sub(new, t)
        if t != s:
            open(path, "w", encoding="utf-8").write(t)
            changed += 1
    print("files changed: %d" % changed)


if __name__ == "__main__":
    main()
