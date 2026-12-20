#!/usr/bin/env python3
"""Assertions on A6 part (b) output: both readings must be present."""
import sys, json
from pathlib import Path
RD = Path(sys.argv[1]); fails = []
def check(n, c, d=""):
    print(f"  {'ok  ' if c else 'FAIL'}  {n}" + (f"  [{d}]" if d else ""))
    if not c: fails.append(n)
O = RD / "01_db_characterize"
s = json.load(open(O / "dropped_characterization.summary.json"))
check("both groupings recorded", s.get("group_keys") == ["granja_predicted_celltype", "patient_id"],
      str(s.get("group_keys")))
check("a group count per key", len(s.get("n_groups_per_key", [])) == 2, str(s.get("n_groups_per_key")))
t = s["tests"]
check("cell-type specificity reading present", "specificity" in t)
check("BY-PATIENT specificity reading present (the AML addition)",
      "specificity_by_patient_id" in t, str(sorted(t)))
check("the two readings are compared for agreement", "specificity_readings_agree" in t,
      str(t.get("specificity_readings_agree")))
check("per-peak table written", (O / "dropped_characterization.per_peak.csv").exists())
import pandas as pd
cols = list(pd.read_csv(O / "dropped_characterization.per_peak.csv", nrows=1).columns)
check("the by-patient specificity reaches the PER-PEAK table, not just the summary",
      "specificity_by_patient_id" in cols, str(cols))
# the matched test is the primary one and must exist for BOTH readings
for tag in ("celltype", "patient_id"):
    f = O / f"dropped_stratified_{tag}.summary.json"
    check(f"matched test ran on the {tag} reading", f.exists(), str(f.name))
    if f.exists():
        m = json.load(open(f))["matched"]
        check(f"{tag}: prevalence confound removed (ratio ~1)",
              abs(m["prevalence_ratio"] - 1.0) < 0.05, str(m["prevalence_ratio"]))
# ---- the verdict belongs to the MATCHED test, not to this script ----------
# characterize_dropped.py once printed "CUSTOM DATABASE JUSTIFIED" off the
# UNMATCHED +0.152 while reanalyze_dropped.py printed the opposite off the
# prevalence-matched -0.0265, into the same folder. These assertions fail if
# a verdict ever comes back here.
check("characterize summary carries NO verdict",
      s.get("verdict") is None and s.get("rationale") is None,
      f"verdict={s.get('verdict')!r} rationale={s.get('rationale')!r}")
check("characterize summary names where the verdict DOES come from",
      "reanalyze_dropped" in str(s.get("verdict_source", "")),
      str(s.get("verdict_source")))
_lg = O / "characterize_dropped.log"
if _lg.exists():
    _t = _lg.read_text()
    check("characterize log prints no VERDICT line",
          "VERDICT:" not in _t,
          [l for l in _t.splitlines() if "VERDICT:" in l][:1])
    check("characterize log says the verdict is reanalyze_dropped.py's",
          "reanalyze_dropped.py" in _t)
    check("characterize log labels its comparisons UNMATCHED",
          "UNMATCHED" in _t)

print(f"\n{len(fails)} failed" if fails else "\nall A6 part (b) assertions passed")
sys.exit(1 if fails else 0)
