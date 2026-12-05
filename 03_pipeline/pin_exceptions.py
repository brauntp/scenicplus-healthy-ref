#!/usr/bin/env python3
"""
pin_exceptions.py <check_pins.log> <name:spec:installed> [...]   (build-2 decision B9)

Reads the drift report _check_pins.py prints before its exit 3 ("N of M pinned versions differ from the spec:"
followed by one "<name> spec <v> installed <v>" line per pin) and exits 0 ONLY if every drifted pin is one of the
approved exact name:spec:installed triplets given on the command line and none is MISSING. It then prints the matched
triplets (G1 records the pins row as EXCEPTION). Anything else -- no drift report, a row count that does not match the
report, an unapproved or MISSING pin -- exits 1 and the pins check stays FAIL. Reads only.
"""
import re
import sys


def main():
    if len(sys.argv) == 2 and sys.argv[1] in ("-h", "--help"):
        print(__doc__)
        sys.exit(0)
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    log, allowed = sys.argv[1], set(sys.argv[2:])
    txt = open(log).read()
    m = re.search(r"(\d+) of (\d+) pinned versions differ from the spec:", txt)
    if not m:
        print("no drift report in the log")
        sys.exit(1)
    rows = re.findall(r"^\s+(\S+)\s+spec (\S+)\s+installed (\S+)\s*$", txt, re.M)
    if len(rows) != int(m.group(1)):
        print(f"parsed {len(rows)} drift rows but the report says {m.group(1)}")
        sys.exit(1)
    got = sorted(f"{n}:{s}:{i}" for n, s, i in rows)
    bad = [x for x in got if x not in allowed or x.endswith(":MISSING")]
    if bad:
        print("not approved: " + " ".join(bad))
        sys.exit(1)
    print(" ".join(got))
    sys.exit(0)


if __name__ == "__main__":
    main()
