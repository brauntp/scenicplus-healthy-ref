#!/usr/bin/env python3
"""Assertions on 05_report/patient_support.py output (tests/test_aml.sh)."""
import sys
from pathlib import Path
import pandas as pd

RUN = Path(sys.argv[1])
fails = []
def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    if not cond:
        fails.append(name)

li = pd.read_csv(RUN / "a10_links.tsv", sep="\t").set_index("target")
er = pd.read_csv(RUN / "a10_eregulons.tsv", sep="\t").set_index("eRegulon_name")

w, b, o = li.loc["WITHIN_g"], li.loc["BETWEEN_g"], li.loc["ONEPAT_g"]

# The discriminating case: BETWEEN has a high POOLED rho but must collapse
# within patient, because its correlation is entirely between-patient offsets.
check("WITHIN: pooled rho is high", w["rho_pooled"] > 0.8, f"{w['rho_pooled']}")
check("WITHIN: within-patient rho stays high", w["rho_within_patient"] > 0.8,
      f"{w['rho_within_patient']}")
check("BETWEEN: pooled rho is high", b["rho_pooled"] > 0.8, f"{b['rho_pooled']}")
check("BETWEEN: within-patient rho COLLAPSES (the whole point of A10)",
      abs(b["rho_within_patient"]) < 0.3, f"{b['rho_within_patient']}")
check("BETWEEN is separable from WITHIN by the within-patient stat alone",
      w["rho_within_patient"] - b["rho_within_patient"] > 0.5,
      f"{w['rho_within_patient']} vs {b['rho_within_patient']}")

# The approved median rule gives the OTHER patients a background of joint-high
# metacells, so even a link driven entirely by one patient does not reach a
# share near 1. Enrichment over that patient's baseline share is what actually
# separates it -- see the cohort-scale measurement in the session notes.
check("ONEPAT: the driving patient is enriched well above its baseline",
      o["top_patient_enrichment"] > 2.0, f"{o['top_patient_enrichment']}x")
check("ONEPAT: flagged as patient-dominated", bool(o["patient_dominated"]))
check("ONEPAT: the flagging patient is P0", o["top_patient"] == "P0", str(o["top_patient"]))
check("WITHIN is NOT patient-dominated", not bool(w["patient_dominated"]),
      f"share {w['top_patient_share']}")
check("nothing was dropped: every link is still present", len(li) == 4, str(len(li)))
check("all four patients contribute to the within-patient stat",
      int(w["n_patients_in_within_stat"]) == 4, str(w["n_patients_in_within_stat"]))
check("the SCENIC+ columns are carried through, not replaced",
      "scenicplus_rho" in li.columns and "scenicplus_importance" in li.columns)

check("eRegulon: the one-patient eRegulon is enriched in P0",
      er.loc["TF1_direct_+/+", "top_patient"] == "P0"
      and er.loc["TF1_direct_+/+", "top_patient_enrichment"] > 1.5,
      f"{er.loc['TF1_direct_+/+','top_patient_enrichment']}x "
      f"(raw share {er.loc['TF1_direct_+/+','top_patient_share']})")
check("eRegulon: the spread eRegulon is not flagged",
      not bool(er.loc["TF2_direct_+/+", "patient_dominated"]),
      f"share {er.loc['TF2_direct_+/+','top_patient_share']}")

print(f"\n{len(fails)} assertion(s) failed" if fails else "\nall A10 assertions passed")
sys.exit(1 if fails else 0)
