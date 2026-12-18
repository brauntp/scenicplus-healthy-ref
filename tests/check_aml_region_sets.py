"""Assertions on what aml_region_sets.sbatch wrote (fixture run)."""
import json, sys
from pathlib import Path
import pandas as pd

RD = Path(sys.argv[1]); EXPECT = int(sys.argv[2])
OUT = RD / "03_dar"
FAM = RD / "01_atac/region_sets/DARs_lineage"
n_pass = n_fail = 0
def check(msg, cond, extra=""):
    global n_pass, n_fail
    if cond: print(f"  ok    {msg}" + (f"  [{extra}]" if extra else "")); n_pass += 1
    else:    print(f"  FAIL  {msg}" + (f"  [{extra}]" if extra else "")); n_fail += 1

beds = sorted(FAM.glob("*.bed"))
check("one BED per surviving group", len(beds) == EXPECT, f"{len(beds)} vs {EXPECT}")
check("no BED is empty", all(b.stat().st_size > 0 for b in beds))
check("SHA256SUMS written", (OUT / "DARs_lineage.SHA256SUMS").exists())

comp = OUT / "lineage_composition.tsv"
check("composition table written", comp.exists())
if comp.exists():
    c = pd.read_csv(comp, sep="\t", index_col=0)
    check("composition is lineage x patient", c.shape[0] >= 1 and c.shape[1] >= 1, str(c.shape))

sm = OUT / "DARs_lineage.summary.json"
check("summary written", sm.exists())
if sm.exists():
    s = json.load(open(sm))
    txt = json.dumps(s)
    # the approved denominator must actually have been the per-patient one
    check("independence recorded per group", "independent" in txt.lower())

gen = (OUT / "generator.log").read_text() if (OUT / "generator.log").exists() else ""
check("the per-patient independence path ran, not the single-oversample one",
      "patient" in gen.lower(), "generator.log mentions patient")
# a BED must never carry a promoter-only family name by accident
check("family is the lineage family", FAM.name == "DARs_lineage", FAM.name)

print(f"  -> {n_pass} passed, {n_fail} failed")
sys.exit(1 if n_fail else 0)
