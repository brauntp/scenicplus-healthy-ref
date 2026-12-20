#!/usr/bin/env python3
"""Synthetic test of 04_db/region_arm_coverage.py.

Builds a tiny audit and two region sets where the right answer is known by
hand, and asserts the three things this script exists to get right:

  1. the join is on COORDINATES, not the BED name column (a region carries a
     different rank id in every set, so a name join matches nothing);
  2. slots and distinct regions are counted and reported SEPARATELY (a region
     unusable in two sets is two slots and one region);
  3. a region absent from the audit is fatal, not silently measurable.
"""
import json, subprocess, sys, tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "04_db" / "region_arm_coverage.py"
fails = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    if not cond:
        fails.append(name)


def run(d, extra=()):
    return subprocess.run([sys.executable, str(SCRIPT), "--audit", str(d / "audit.csv"),
                           "--region-sets", str(d / "sets"), "--out", str(d / "o"), *extra],
                          capture_output=True, text=True)


with tempfile.TemporaryDirectory() as td:
    d = Path(td)
    (d / "sets").mkdir()
    # five audited regions: r1 r2 r4 representable, r3 r5 not
    rows = [("chr1", 100, 600, 1), ("chr1", 700, 1200, 1), ("chr1", 1300, 1800, 0),
            ("chr2", 100, 600, 1), ("chr2", 700, 1200, 0)]
    (d / "audit.csv").write_text(
        "peak_id,chrom,start,end,representable\n" + "".join(
            f"{c}:{s}-{e},{c},{s},{e},{r}\n" for c, s, e, r in rows))
    # setA: r1 r3 r5 ; setB: r3 r4   -> r3 is in BOTH sets and is unusable
    (d / "sets" / "setA.bed").write_text(
        "chr1\t100\t600\tsetA_1\t3.0\t.\nchr1\t1300\t1800\tsetA_2\t2.0\t.\n"
        "chr2\t700\t1200\tsetA_3\t1.0\t.\n")
    (d / "sets" / "setB.bed").write_text(
        "chr1\t1300\t1800\tsetB_9\t2.5\t.\nchr2\t100\t600\tsetB_8\t1.5\t.\n")

    r = run(d)
    check("runs clean on consistent inputs", r.returncode == 0, f"exit {r.returncode}")
    sm = json.loads((d / "o.summary.json").read_text())
    # 5 slots; representable slots = r1, r4 = 2; unusable slots = r3,r5,r3 = 3
    check("slot count", sm["n_region_slots"] == 5, sm["n_region_slots"])
    check("unusable SLOTS counts r3 twice", sm["n_unusable_slots"] == 3,
          sm["n_unusable_slots"])
    # distinct regions = r1 r3 r5 r4 = 4 ; distinct unusable = r3, r5 = 2
    check("distinct regions", sm["n_distinct_regions"] == 4, sm["n_distinct_regions"])
    check("distinct unusable counts r3 ONCE", sm["n_distinct_unusable_regions"] == 2,
          sm["n_distinct_unusable_regions"])
    check("slots and distinct are different numbers here",
          sm["n_unusable_slots"] != sm["n_distinct_unusable_regions"])
    # the coordinate join: r3 carries setA_2 in one set and setB_9 in the other
    per = [l.split(",") for l in (d / "o.per_region.csv").read_text().splitlines()[1:]]
    r3 = [p for p in per if p[3] == "chr1:1300-1800"]
    check("the same region from two sets is ONE row (coordinate join)", len(r3) == 1,
          f"{len(r3)} rows")
    if r3:
        check("that row carries both sets", r3[0][6] == "setA;setB", r3[0][6])
        check("that row carries both differing rank ids", ";" in r3[0][7], r3[0][7])
        check("never the word 'absent'", r3[0][4] == "unmeasurable_in_prebuilt_db", r3[0][4])
    check("no region defaulted to measurable without the audit",
          sm["n_distinct_not_in_audit"] == 0)

    # a region the audit does not know must be FATAL
    with open(d / "sets" / "setB.bed", "a") as fh:
        fh.write("chr9\t5\t500\tsetB_99\t1.0\t.\n")
    r = run(d)
    check("a region missing from the audit is fatal", r.returncode != 0, f"exit {r.returncode}")
    check("and says so", "not in the audit" in (r.stdout + r.stderr))
    r = run(d, ("--allow-not-in-audit",))
    check("--allow-not-in-audit downgrades it to a count", r.returncode == 0,
          f"exit {r.returncode}")
    sm = json.loads((d / "o.summary.json").read_text())
    check("and the count is reported, not hidden",
          sm["n_distinct_not_in_audit"] == 1, sm["n_distinct_not_in_audit"])

    # a wrong sha pin must refuse
    r = run(d, ("--audit-sha256", "0" * 64, "--allow-not-in-audit"))
    check("a wrong audit sha256 refuses", r.returncode != 0, f"exit {r.returncode}")

print(f"\n{len(fails)} failed" if fails else "\nall region_arm_coverage assertions passed")
sys.exit(1 if fails else 0)
