#!/usr/bin/env python3
"""
Fixture for the A10 patient-support tests (tests/test_aml.sh).

    fixtures_a10.py <root>

Builds a paired object, a link table and an AUC object with KNOWN answers:

  WITHIN   region/gene covary INSIDE each patient      -> pooled high, within HIGH
  BETWEEN  each patient gets a constant offset and NO  -> pooled high, within ~0
           within-patient covariation                     (the case A10 exists for:
                                                           a link that only
                                                           separates patients)
  ONEPAT   only patient P0 has the pair switched on    -> top_patient_share ~1.0,
                                                           flagged, never dropped
4 patients x 40 metacells.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import mudata

root = Path(sys.argv[1]); root.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(99)
NP_, NMC = 4, 40
pat = np.repeat([f"P{i}" for i in range(NP_)], NMC)
n = len(pat)
mc_names = [f"{p}_mc{i}" for i, p in enumerate(pat)]

def noise(scale=1.0):
    return rng.normal(0, scale, size=n).astype(np.float32)

shared = noise()                                    # varies inside every patient
offset = np.array([{"P0": 0.0, "P1": 3.0, "P2": 6.0, "P3": 9.0}[p] for p in pat],
                  dtype=np.float32)
onepat = (pat == "P0").astype(np.float32) * 5.0

genes = {"WITHIN_g": shared * 2 + noise(0.2),
         "BETWEEN_g": offset + noise(0.2),
         "ONEPAT_g": onepat + noise(0.2),
         "FILLER_g": noise()}
regions = {"chr1:1000-1500": shared * 2 + noise(0.2),      # WITHIN
           "chr1:2000-2500": offset + noise(0.2),          # BETWEEN
           "chr1:3000-3500": onepat + noise(0.2),          # ONEPAT
           "chr1:4000-4500": noise()}                      # FILLER

# shift everything positive: the support rule is a median comparison, so only
# the ordering matters, but negative "accessibility" would read oddly.
Xr = np.vstack([genes[k] for k in genes]).T + 20.0
Xa = np.vstack([regions[k] for k in regions]).T + 20.0
obs = pd.DataFrame({"patient_id": pat}, index=mc_names)
md = mudata.MuData({
    "scRNA": ad.AnnData(X=Xr.astype(np.float32), obs=obs.copy(),
                        var=pd.DataFrame(index=list(genes))),
    "scATAC": ad.AnnData(X=Xa.astype(np.float32), obs=obs.copy(),
                         var=pd.DataFrame(index=list(regions)))})
md.write_h5mu(str(root / "ACC_GEX.h5mu"))

pd.DataFrame({
    "target": ["WITHIN_g", "BETWEEN_g", "ONEPAT_g", "FILLER_g"],
    "region": ["chr1:1000-1500", "chr1:2000-2500", "chr1:3000-3500", "chr1:4000-4500"],
    "importance": [1.0, 1.0, 1.0, 1.0],
    "rho": [0.9, 0.9, 0.5, 0.0],
}).to_csv(root / "links.tsv", sep="\t", index=False)

auc = np.vstack([onepat + rng.normal(0, 0.1, n),          # one-patient eRegulon
                 shared + rng.normal(0, 0.1, n)]).T       # spread eRegulon
mudata.MuData({"Gene_based": ad.AnnData(
    X=auc.astype(np.float32), obs=obs.copy(),
    var=pd.DataFrame(index=["TF1_direct_+/+", "TF2_direct_+/+"]))}
).write_h5mu(str(root / "AUCell_direct.h5mu"))
print(f"a10 fixture: {n} metacells, {NP_} patients")
