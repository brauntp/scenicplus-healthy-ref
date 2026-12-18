#!/usr/bin/env python3
"""
Synthetic fixture for the AML pairing tests (tests/test_aml.sh).

    fixtures_aml.py <root>

Writes, under <root>/data:
  rna.h5ad    counts (int32 CSR); obs patient_id, specimen, patient_level,
              mapping_error_QC, predicted_CellType_Broad   (NO X_glue, as on ARC)
  atac.h5ad   counts (int32 CSR); obs patient_id, specimen, patient_level,
              granja_predicted_celltype                    (NO X_glue)
  rna_glue.h5ad / atac_glue.h5ad   obsm X_glue only, rows SHUFFLED (join is by name)

Cohort shape, chosen so that every AML code path is exercised and the expected
numbers can be derived by hand (K 10, OVERSAMPLE 2, MIN_CELLS 50 -> n_mc = min(nr,na)//5):

  patient  specimens                 ATAC   RNA   n_mc
  P1       S1                         300    400    60
  P2       S2                         250    400    50
  P3       S3a(keep) S3b S3c          500    600   100   <- the three-specimen patient
  P4       S4                         600    700   120
  P5       S5                         150    200    30

  S3b (120 ATAC / 140 RNA) and S3c (80 / 100) are the post-treatment specimens.
  After excluding them P3 is 300 ATAC / 360 RNA -> 60 metacells.

  uncapped after exclusion : 60 + 50 + 60 + 120 + 30 = 320
  per-patient counts       : [30, 50, 60, 60, 120] -> MEDIAN = 60 = the A4 cap
  capped                   : 60 + 50 + 60 + 60 + 30 = 260
  strictly reduced         : P4 only                = 1
  sitting AT the cap       : P1, P3, P4             = 3

Label design (purity):
  P1 RNA is 80% Pass/'HSC MPP' and 20% Fail/'Monocyte'. The Fail cells ARE paired
     but must NOT count toward purity, so P1's rna_label_purity must be exactly
     1.0. If the QC restriction ever breaks, it falls to about 0.8 -- that is the
     point of giving the Fail cells a DIFFERENT label.
  P5 carries 'MadeUpLabel', absent from the crosswalk, so its lineage must come
     back as 'unmapped' rather than silently vanishing.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad

root = Path(sys.argv[1]); D = root / "data"; D.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261217)
# NP is 2,000 rather than 400 so that 04_db/reanalyze_dropped.py has enough
# peaks per prevalence stratum to run its 1:1 matching; at 400 it exits with
# 'no stratum had enough peaks in both classes', which is a fixture limit and
# not something the real 565,842-peak object hits.
NG, NP, LD = 200, 2000, 10

# (patient, specimen, patient_level, n_atac, n_rna, rna_label, atac_label)
SPECS = [
    ("P1", "S1",  "TRUE",  300, 400, "HSC MPP",     "HSC"),
    ("P2", "S2",  "TRUE",  250, 400, "Monocyte",    "CD14_Mono_1"),
    ("P3", "S3a", "TRUE",  300, 360, "Early GMP",   "GMP"),
    ("P3", "S3b", "FALSE", 120, 140, "Early GMP",   "GMP"),
    ("P3", "S3c", "FALSE",  80, 100, "Early GMP",   "GMP"),
    ("P4", "S4",  "TRUE",  600, 700, "B",           "B"),
    ("P5", "S5",  "TRUE",  150, 200, "MadeUpLabel", "MadeUpGranja"),
]

def build(which):
    rows, Z, centres = [], [], {}
    for i, p in enumerate(sorted({s[0] for s in SPECS})):
        centres[p] = np.zeros(LD); centres[p][i % LD] = 6.0
    for pat, spec, lvl, na, nr, rl, al in SPECS:
        n = na if which == "atac" else nr
        for j in range(n):
            rows.append((f"{spec}_{which}_{j}", pat, spec, lvl, rl if which == "rna" else al))
        Z.append(centres[pat] + rng.normal(0, 1.0, size=(n, LD)))
    Z = np.vstack(Z)
    names = [r[0] for r in rows]
    obs = pd.DataFrame({"patient_id": [r[1] for r in rows],
                        "specimen": [r[2] for r in rows],
                        "patient_level": [r[3] for r in rows]}, index=names)
    lab = [r[4] for r in rows]
    if which == "rna":
        # 20% of P1 fails mapping QC and carries a DIFFERENT label (see docstring)
        qc = np.array(["Pass"] * len(rows), dtype=object)
        p1 = np.flatnonzero(obs["patient_id"].to_numpy() == "P1")
        fail = p1[: int(0.2 * len(p1))]
        qc[fail] = "Fail"
        lab = np.array(lab, dtype=object); lab[fail] = "Monocyte"
        obs["mapping_error_QC"] = qc
        obs["predicted_CellType_Broad"] = lab
    else:
        obs["granja_predicted_celltype"] = lab
    return obs, Z

obs_r, Zr = build("rna")
obs_a, Za = build("atac")
Xr = (rng.poisson(1.0, size=(len(obs_r), NG))).astype(np.int32)
# Each LINEAGE gets its own block of accessible peaks, so one-vs-rest DARs
# actually exist. Without this the ATAC matrix is structureless and a DAR test
# would pass trivially by finding nothing.
Xa = (rng.poisson(0.25, size=(len(obs_a), NP))).clip(0, 4).astype(np.int32)
_lin_of = {"HSC": "HSPC", "CD14_Mono_1": "Granulocyte_Monocyte", "GMP": "Granulocyte_Monocyte",
           "B": "B_lymphoid", "MadeUpGranja": "unmapped"}
_al = obs_a["granja_predicted_celltype"].to_numpy()
_lins = sorted({_lin_of[x] for x in _al})
for _i, _lin in enumerate(_lins):
    _rows = np.flatnonzero(np.array([_lin_of[x] == _lin for x in _al]))
    _cols = np.arange(_i * 60, _i * 60 + 60)
    Xa[np.ix_(_rows, _cols)] = (rng.poisson(3.0, size=(len(_rows), len(_cols)))
                                .clip(0, 4).astype(np.int32))
# var is built to reproduce the REAL defect found on 2026-12-18: the index is
# Ensembl gene_ids, 'gene_name' appears TWICE and every value is the literal
# string "gene_name" (a header row broadcast into the data), and the usable
# symbols live in gene_name_v44. 'ambiguous_names' is not in the real object; it
# exists so the 1:1 guard has something to refuse.
genes = pd.DataFrame(index=[f"ENSG{i:011d}" for i in range(NG)])
genes["gene_name"] = "gene_name"
genes["gene_name_v44"] = [f"SYM{i}" for i in range(NG)]
genes["ambiguous_names"] = [f"SYM{i // 2}" for i in range(NG)]
genes["gene_source"] = "ensembl_havana"
# The duplicate is injected after writing, below: current anndata REFUSES to
# write a repeated column name, while the real file (written by an older
# version) lists 'gene_name' twice in the var group's column-order attribute and
# so reads back as two identical columns from one dataset.
peaks = pd.DataFrame(index=[f"chr1:{i*1000}-{i*1000+500}" for i in range(NP)])

ad.AnnData(X=Xr, obs=obs_r, var=genes).write_h5ad(D / "rna.h5ad")

# reproduce the real on-disk shape: 'gene_name' listed twice in column-order
import h5py
with h5py.File(D / "rna.h5ad", "r+") as _f:
    _v = _f["var"]
    _order = [x.decode() if isinstance(x, bytes) else str(x)
              for x in _v.attrs["column-order"]]
    _i = _order.index("gene_name")
    _order.insert(_i + 1, "gene_name")
    _v.attrs["column-order"] = np.array(_order, dtype=object)
# ATAC is written SPARSE (CSR), as the real object is: 04_db/characterize_dropped.py
# streams the sparse matrix in row blocks and refuses a dense X outright.
import scipy.sparse as _sp
ad.AnnData(X=_sp.csr_matrix(Xa), obs=obs_a, var=peaks).write_h5ad(D / "atac.h5ad")
pr = rng.permutation(len(obs_r)); pa = rng.permutation(len(obs_a))
ad.AnnData(obs=pd.DataFrame(index=obs_r.index[pr]),
           obsm={"X_glue": Zr[pr]}).write_h5ad(D / "rna_glue.h5ad")
ad.AnnData(obs=pd.DataFrame(index=obs_a.index[pa]),
           obsm={"X_glue": Za[pa]}).write_h5ad(D / "atac_glue.h5ad")
print(f"fixture: RNA {Xr.shape}, ATAC {Xa.shape}, "
      f"{obs_r['patient_id'].nunique()} patients, {obs_r['specimen'].nunique()} specimens")
