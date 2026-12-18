#!/usr/bin/env python3
"""Assertions on what slurm/aml_pairing.sbatch actually produced."""
import sys, json, gzip
from pathlib import Path
import pandas as pd

RD = Path(sys.argv[1]); fails = []
def check(n, c, d=""):
    print(f"  {'ok  ' if c else 'FAIL'}  {n}" + (f"  [{d}]" if d else ""))
    if not c: fails.append(n)

P = RD / "02_pairing"
for f in ("ACC_GEX.h5mu",):
    check(f"paired object written: {f}", (RD / "02_pairing" / f).exists())
for f in ("membership_rna.tsv.gz", "membership_atac.tsv.gz", "purity.tsv",
          "pairing_diagnostics.json", "pairing_diagnostics.csv", "SHA256SUMS"):
    check(f"written: {f}", (P / f).exists())

d = json.load(open(P / "pairing_diagnostics.json"))
check("A3 exclusions recorded", [e["values"] for e in d["exclusions"]] == [["S3b", "S3c"]],
      str(d["exclusions"]))
check("A4 cap computed by the job", d["cap"]["cap"] == 60 and d["cap"]["n_capped_total"] == 260,
      str({k: d["cap"][k] for k in ("cap", "n_capped_total", "n_groups_at_cap")}))
check("gene names taken from gene_name_v44",
      d["var_handling"]["rna_var_names_from"] == "gene_name_v44")
check("the corrupt self-named column was dropped",
      "gene_name" in d["var_handling"]["rna_cleaned"]["dropped_self_named"])
check("membership self-check passed", d["membership"]["selfcheck"]["pass"])
check("purity written for every metacell",
      len(pd.read_csv(P / "purity.tsv", sep="\t")) == d["n_metacells_total"])
m = pd.read_csv(P / "membership_rna.tsv.gz", sep="\t", dtype=str, compression="gzip")
check("membership carries patient and specimen",
      {"patient_id", "specimen"}.issubset(m.columns), str(list(m.columns)))
check("no excluded specimen reached the membership",
      not ({"S3b", "S3c"} & set(m["specimen"])), str(sorted(set(m["specimen"]))))
print(f"\n{len(fails)} failed" if fails else "\nall sbatch-output assertions passed")
sys.exit(1 if fails else 0)
