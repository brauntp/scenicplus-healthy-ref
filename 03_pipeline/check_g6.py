#!/usr/bin/env python3
"""
Gate G6 (SPEC_scenicplus_build2 S10 A): checks on the SCENIC+ dry run, before the real run.

  1. prepare_GEX_ACC is ABSENT from the dry-run DAG (the paired object exists, so
     snakemake must not plan SCENIC+'s own label-random pairing), and the dry run
     actually planned jobs. Both read ONLY snakemake's plan -- the 'Job stats' table rows
     and 'rule X:' / 'localrule X:' lines -- never run_pipeline.sh's pre-flight text,
     which names prepare_GEX_ACC on purpose (B13).
  2. region_set_folder holds EXACTLY the expected BED files and nothing else:
       <folder>/<DAR family>/   = the 'file' entries of the DAR summary JSON (S6a)
       <folder>/<topic family>/ = the lines of the topic binarise job's expected_beds.txt (S6b)
     No other entries at any level (no stray files, hidden files or subfolders), and
     the DAR count equals --expect-dar.
  3. The prepare_GEX_ACC inputs named by the config (input_data.cisTopic_obj_fname,
     input_data.GEX_anndata_fname) are ABSENT -- the guard (RUNBOOK, 'The absent cisTopic
     object is a safety guard').

Usage
  python 03_pipeline/check_g6.py --config RUN_DIR/05_scenicplus/config.yaml \\
      --dryrun-log <snakemake -n output> --dar-summary RUN_DIR/03_dar/DARs_cell_type.summary.json \\
      --dar-family DARs_cell_type --expect-dar 22 \\
      --topic-expected RUN_DIR/04_topics/binarize/expected_beds.txt --topic-family Topics_ntop_5000
Exit 0 = PASS, 1 = FAIL (every failed check listed). Reads only; writes nothing.
"""
import argparse
import json
import os
import re
import sys
from pathlib import Path

RULE_LINE = re.compile(r"^\s*(?:local)?(?:rule|checkpoint)\s+([A-Za-z_][A-Za-z0-9_]*)\s*:\s*$")


def plan_jobs(log):
    """Job names from every snakemake 'Job stats:' table, and rule names from
    'rule X:' / 'localrule X:' / 'checkpoint X:' lines. Table layout (snakemake 7/8):
        Job stats:
        job        count
        -------  -------
        name           1
        total          1
    Anything else in the log (e.g. run_pipeline.sh pre-flight text) is ignored."""
    lines = log.splitlines()
    jobs = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "Job stats:":
            # the dashes row is within the next 3 lines (after the 'job count' header)
            j = next((k for k in range(i + 1, min(i + 4, len(lines)))
                      if lines[k].strip() and set(lines[k].strip()) <= set("- ")), None)
            if j is None:
                i += 1
                continue
            j += 1
            while j < len(lines):
                parts = lines[j].split()
                if len(parts) != 2 or not parts[1].isdigit() or parts[0] == "total":
                    break
                jobs.append(parts[0])
                j += 1
            i = j
        i += 1
    rules = [m.group(1) for m in map(RULE_LINE.match, lines) if m]
    return jobs, rules


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--dryrun-log", type=Path, required=True)
    ap.add_argument("--dar-summary", type=Path, required=True)
    ap.add_argument("--dar-family", required=True)
    ap.add_argument("--expect-dar", type=int, required=True)
    ap.add_argument("--topic-expected", type=Path, required=True)
    ap.add_argument("--topic-family", required=True)
    a = ap.parse_args()

    import yaml
    cfg = yaml.safe_load(a.config.read_text())
    inp = cfg.get("input_data", {})
    fails, lines = [], []

    def rec(ok, msg):
        lines.append(f"  [{'PASS' if ok else 'FAIL'}] {msg}")
        if not ok:
            fails.append(msg)

    # 1. DAG -- read ONLY snakemake's own plan. The log also carries run_pipeline.sh's
    # pre-flight messages, which name prepare_GEX_ACC on purpose ('input absent (intended
    # guard)', 'BYPASSED'); a whole-log substring test false-fails on real output
    # (build-2 dry run job 11621800, B13).
    log = a.dryrun_log.read_text(errors="replace") if a.dryrun_log.exists() else ""
    rec(bool(log), f"dry-run log present: {a.dryrun_log}")
    jobs, rules = plan_jobs(log)
    rec(bool(jobs), f"dry run planned jobs (snakemake 'Job stats' table parsed: {len(jobs)} job names)")
    bad = sorted(n for n in set(jobs) | set(rules) if n.startswith("prepare_GEX_ACC"))
    rec(not bad, f"prepare_GEX_ACC absent from the dry-run DAG (job table + rule lines; found {bad})")

    # 2. region_set_folder contents
    rsf = Path(inp.get("region_set_folder", ""))
    rec(rsf.is_dir(), f"region_set_folder is a directory: {rsf}")
    dar_expected = topic_expected = None
    if a.dar_summary.exists():
        dar_expected = sorted(x["file"] for x in json.loads(a.dar_summary.read_text())["sets"])
        rec(len(dar_expected) == a.expect_dar,
            f"DAR summary lists {len(dar_expected)} sets (expected {a.expect_dar})")
    else:
        rec(False, f"DAR summary missing: {a.dar_summary}")
    if a.topic_expected.exists():
        topic_expected = sorted(x.strip() for x in a.topic_expected.read_text().splitlines() if x.strip())
        rec(len(topic_expected) > 0 and all(x.endswith(".bed") and "/" not in x for x in topic_expected),
            f"topic expected list: {len(topic_expected)} bare .bed names")
    else:
        rec(False, f"topic expected list missing: {a.topic_expected}")
    if rsf.is_dir():
        top = sorted(os.listdir(rsf))
        want_top = sorted([a.dar_family, a.topic_family])
        rec(top == want_top, f"top level holds exactly {want_top} (found {top})")
        for fam, exp in ((a.dar_family, dar_expected), (a.topic_family, topic_expected)):
            d = rsf / fam
            if not d.is_dir():
                rec(False, f"{fam}/ is not a directory")
                continue
            got = sorted(os.listdir(d))
            subdirs = [x for x in got if (d / x).is_dir()]
            rec(not subdirs, f"{fam}/ has no subfolders (found {subdirs})")
            if exp is not None:
                extra, missing = sorted(set(got) - set(exp)), sorted(set(exp) - set(got))
                rec(not extra and not missing,
                    f"{fam}/ = exactly the {len(exp)} expected BEDs "
                    f"(extra {extra[:5]}, missing {missing[:5]})")
            empty = [x for x in got if x.endswith(".bed") and (d / x).stat().st_size == 0]
            rec(not empty, f"{fam}/ has no empty BED (found {empty[:5]})")

    # 3. guard paths
    for k in ("cisTopic_obj_fname", "GEX_anndata_fname"):
        v = inp.get(k)
        rec(bool(v) and not os.path.exists(v), f"guard input_data.{k} absent: {v}")

    print("GATE G6 " + ("PASS" if not fails else "FAIL"))
    print("\n".join(lines))
    sys.exit(0 if not fails else 1)


if __name__ == "__main__":
    main()
