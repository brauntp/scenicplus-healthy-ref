#!/usr/bin/env python3
"""Assertions on slurm/aml_qc_paired.sbatch output."""
import sys, json
from pathlib import Path
import pandas as pd
RD = Path(sys.argv[1]); fails = []
def check(n, c, d=""):
    print(f"  {'ok  ' if c else 'FAIL'}  {n}" + (f"  [{d}]" if d else ""))
    if not c: fails.append(n)
O = RD / "02_pairing_qc"
check("summary written", (O / "summary.txt").exists())
txt = (O / "summary.txt").read_text()
check("peek, qc and validate all PASS", txt.count("PASS") == 3, txt.replace("\n", " | "))
rep = json.load(open(O / "qc_paired.json"))
check("grouped on the lineage from the purity table",
      rep["group_source"]["column"] == "atac_top_lineage"
      and rep["group_source"]["written_as"] == "majority_lineage", str(rep.get("group_source")))
check("the unmapped metacells were merged into the approved group",
      "unclassified_by_healthy_ref" in rep["group_source"]["merged"])
pp = pd.read_csv(O / "qc_paired_per_patient.tsv", sep="\t")
check("per-patient report covers every patient", len(pp) == 5, str(len(pp)))
check("per-patient report carries the cross-modal gap",
      "median_crossmodal_gap" in pp.columns, str(list(pp.columns)))
ann = (O / "annotation_symbol_overlap.txt").read_text()
check("the paired object's genes are SYMBOLS, not Ensembl ids (end-to-end)",
      "SYM" in ann and "ENSG" not in ann.split("unmatched sample")[0],
      [l for l in ann.splitlines() if "matched" in l][:2])
print(f"\n{len(fails)} failed" if fails else "\nall qc_paired sbatch assertions passed")
sys.exit(1 if fails else 0)
