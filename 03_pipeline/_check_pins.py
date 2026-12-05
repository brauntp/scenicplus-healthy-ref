import subprocess, sys

# Usage: python _check_pins.py <pins file> [--min-dists N]
#   <pins file>   one requirement per line; only 'name==version' lines are checked
#   --min-dists N plausibility floor on the number of visible distributions
#                 (default 20 = build-1 behaviour, sized for the ~900-package
#                 scenicplus env). Build 2 (change 8, S8/G1): the minimal pairing
#                 env holds ~19 distributions in total, so the default floor
#                 would report a working env as a failed query (exit 4); the G1
#                 job passes a lower floor for that env only.
# Exit: 0 all pins match | 3 drift | 4 implausibly few distributions | 2 usage
_ARGS = sys.argv[1:]
if not _ARGS or _ARGS[0] in ("-h", "--help"):
    print("usage: _check_pins.py <pins file> [--min-dists N]   (default --min-dists 20)")
    sys.exit(0 if _ARGS else 2)
MIN_DISTS = 20
if "--min-dists" in _ARGS:
    _i = _ARGS.index("--min-dists")
    try:
        MIN_DISTS = int(_ARGS[_i + 1])
    except (IndexError, ValueError):
        print("ERROR: --min-dists needs an integer", file=sys.stderr)
        sys.exit(2)
    del _ARGS[_i:_i + 2]
if len(_ARGS) != 1:
    print(f"ERROR: expected exactly one pins file, got {_ARGS}", file=sys.stderr)
    sys.exit(2)
PINS_FILE = _ARGS[0]

def installed():
    """Installed distributions, by importlib.metadata -- the same mechanism
    `import` uses. Preferred over parsing `pip list`: on the first real repair
    run pip list reported 33 of 34 packages absent while every dependent
    package still imported, which is impossible. Whatever caused that, asking
    the metadata directly removes the middleman."""
    out = {}
    try:
        from importlib.metadata import distributions
        for d in distributions():
            n = (d.metadata["Name"] or "").strip().lower().replace("_", "-")
            if n:
                out[n] = (d.version or "?").strip()
    except Exception as e:
        print(f"  importlib.metadata failed: {e}", file=sys.stderr)
    if len(out) < MIN_DISTS:
        # A real env here has hundreds. A near-empty answer is a broken query,
        # not a broken environment -- say so instead of listing every pin as
        # missing.
        r = subprocess.run([sys.executable, "-m", "pip", "list",
                            "--format=freeze", "--disable-pip-version-check"],
                           capture_output=True, text=True)
        for line in r.stdout.splitlines():
            if "==" in line:
                n, v = line.split("==", 1)
                out.setdefault(n.strip().lower().replace("_", "-"), v.strip())
    return out

want = {}
for line in open(PINS_FILE):
    line = line.strip()
    if "==" in line and "git+" not in line:
        n, v = line.split("==", 1)
        want[n.strip().lower().replace("_", "-")] = v.strip()

have = installed()
print(f"  {len(have)} distributions visible to {sys.executable}"
      f" (plausibility floor {MIN_DISTS})")
if len(have) < MIN_DISTS:
    print("  THAT COUNT IS IMPLAUSIBLE for this env -- treating it as a failed")
    print("  query, not 34 missing packages. Check by hand:")
    print(f"    {sys.executable} -m pip list | wc -l")
    print(f"    {sys.executable} -c 'import pandas; print(pandas.__version__)'")
    sys.exit(4)

drift = [(n, w, have.get(n, "MISSING")) for n, w in sorted(want.items())
         if have.get(n) != w]
missing = [d for d in drift if d[2] == "MISSING"]
if len(missing) > len(want) // 2:
    print(f"  {len(missing)} of {len(want)} pins report MISSING while "
          f"{len(have)} distributions are installed.")
    print("  That combination is suspicious rather than informative -- a real")
    print("  env with the git packages importing cannot be missing pandas.")
    print("  Sample of what IS installed:")
    for n in sorted(have)[:8]:
        print(f"    {n}=={have[n]}")
if drift:
    print(f"  {len(drift)} of {len(want)} pinned versions differ from the spec:")
    for n, w, h in drift:
        print(f"    {n:<22} spec {w:<16} installed {h}")
    sys.exit(3)
print(f"  all {len(want)} pinned versions match the spec")
