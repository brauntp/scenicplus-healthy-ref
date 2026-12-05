#!/usr/bin/env python3
"""
Static checks for the build-2 check jobs (change 8). Read-only on the repo.

  python tests/check_static.py --repo <repo copy> --python <interpreter with pyflakes,
         numpy, pandas, h5py> --workdir <scratch dir for extracted heredocs> FILE.sbatch ...

For every sbatch given:
  1. flags: each   python "$B2_CODE/<script>.py" ... --flag   invocation (continuation
     lines joined) -> every --flag must appear in '<script> --help' output
  2. heredocs: every  python - ... <<'PYEOF' ... PYEOF  block is extracted to --workdir and
     must py_compile and pass pyflakes
  3. placeholders: no <UPPER_CASE> tokens left
  4. writes: no redirect / tee / --out* / mkdir target under $B2_CODE
Exit 0 if all pass, 1 otherwise. Prints one line per finding.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

INVOKE = re.compile(r'python\s+"\$B2_CODE/([^"]+\.py)"(.*)')
FLAG = re.compile(r"(?<![\w-])(--[a-z][a-z0-9-]*)")
WRITE = re.compile(r'(?:>>?|\btee\b(?:\s+-a)?|--out(?:-dir|-prefix)?|\bmkdir(?:\s+-p)?)\s+"?(\$\{?B2_CODE\}?[^"\s]*)')


def joined_lines(text: str):
    buf = ""
    for ln in text.splitlines():
        if ln.rstrip().endswith("\\"):
            buf += ln.rstrip()[:-1] + " "
            continue
        yield buf + ln
        buf = ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--python", required=True)
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("files", nargs="+", type=Path)
    a = ap.parse_args()
    a.workdir.mkdir(parents=True, exist_ok=False)
    bad = 0
    helpcache: dict[str, str] = {}
    for f in a.files:
        text = f.read_text()
        # 1 flags
        for ln in joined_lines(text):
            s = ln.split("#", 1)[0] if not ln.lstrip().startswith("#") else ""
            m = INVOKE.search(s)
            if not m:
                continue
            script, rest = m.group(1), re.split(r"\s(?:2>&1|\||>)", m.group(2))[0]
            flags = FLAG.findall(rest)
            if script not in helpcache:
                r = subprocess.run([a.python, str(a.repo / script), "--help"],
                                   capture_output=True, text=True)
                helpcache[script] = r.stdout + r.stderr
                if r.returncode != 0:
                    print(f"FAIL {f.name}: {script} --help exit {r.returncode}")
                    bad += 1
            for fl in flags:
                if fl not in helpcache[script]:
                    print(f"FAIL {f.name}: {script} has no {fl} in --help")
                    bad += 1
                else:
                    print(f"ok   {f.name}: {script} {fl}")
        # 2 heredocs
        for k, m in enumerate(re.finditer(r"<<'PYEOF'[^\n]*\n(.*?)\nPYEOF", text, re.S)):
            p = a.workdir / f"{f.stem}_heredoc{k}.py"
            p.write_text(m.group(1) + "\n")
            r1 = subprocess.run([a.python, "-m", "py_compile", str(p)], capture_output=True, text=True)
            r2 = subprocess.run([a.python, "-m", "pyflakes", str(p)], capture_output=True, text=True)
            if r1.returncode or r2.returncode:
                print(f"FAIL {f.name}: heredoc {k}: {r1.stderr.strip()} {r2.stdout.strip()}")
                bad += 1
            else:
                print(f"ok   {f.name}: heredoc {k} py_compile + pyflakes clean")
        # 3 placeholders
        ph = re.findall(r"<[A-Z][A-Z0-9_]{2,}>", text)
        if ph:
            print(f"FAIL {f.name}: placeholder tokens {sorted(set(ph))}")
            bad += 1
        else:
            print(f"ok   {f.name}: no <PLACEHOLDER> tokens")
        # 4 writes under $B2_CODE
        hits = []
        for i, ln in enumerate(text.splitlines(), 1):
            if ln.lstrip().startswith("#"):
                continue
            for m in WRITE.finditer(ln):
                hits.append(f"{i}: {ln.strip()}")
        if hits:
            print(f"FAIL {f.name}: write target under $B2_CODE:\n  " + "\n  ".join(hits))
            bad += 1
        else:
            print(f"ok   {f.name}: no write target under $B2_CODE")
    print(f"static checks: {'PASS' if not bad else f'{bad} FAIL'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
