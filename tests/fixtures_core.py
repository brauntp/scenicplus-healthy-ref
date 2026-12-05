#!/usr/bin/env python3
"""
Synthetic fixture for the build-2 core tests (tests/test_core.sh).

    fixtures_core.py <root> <code dir> <conda base> <pairing env path> <main env path>

Writes, under <root>/data:
  rna.h5ad          counts (int32 CSR), obs predicted_CellType_Broad / mapping_error_QC /
                    Donor_SampleID, NO X_glue (it lives in rna_glue.h5ad, as on ARC)
  atac.h5ad         counts (int32 CSR), var 'chrN:start-end', obs Sample, NO X_glue
  rna_glue.h5ad, atac_glue.h5ad
                    obsm X_glue only, rows in a SHUFFLED order (the join must be by name)
  v2_atac_transfer.tsv.gz   cell, Sample, Clusters, glue_predicted_CellType_Broad (rows shuffled)
  agreement.tsv     transferred_label, lineage, n_cells, frac_agree
  rna_failcell_labelled.h5ad   variant: one Fail cell carries a label (S2 stop)
  rna_glue_missing1.h5ad       variant: one RNA cell missing from the embedding (S1 stop)
  v2_extra_row.tsv.gz          variant: one extra row (exact-match stop)
  rna_with_glue.h5ad, atac_with_glue_labels.h5ad
                    the build-1 input layout (X_glue in obsm, label in obs) for the
                    equivalence test against the build-1 script
  db/               dummy cisTarget files (make_config only checks existence)
  genome_annotation.tsv, chromsizes.tsv   tiny annotation
and <root>/build2.fixture.env, <root>/build2.fixture_topn20.env (build2.env with fixture values;
DAR_TOP_N 5000 = infeasible here -> S6a refusal path; 20 = feasible).

Groups (RNA Pass / ATAC):  A 400/300, B 300/250, C 200/120, D 60/30 (dropped at MIN_CELLS 50),
plus 20 RNA 'Fail' cells with no label. K 10, OVERSAMPLE 2, FLOOR 30, MIN_CELLS 50:
  A 30 -> 60, B 25 -> 50, C 12 -> 24 raised to the floor 30  => 3 groups, 140 metacells.
Each group has its own block of accessible peaks and expressed genes, so DARs exist.
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse

root = Path(sys.argv[1]).resolve()
code = Path(sys.argv[2]).resolve()
conda_base, pairing_env, main_env = sys.argv[3], sys.argv[4], sys.argv[5]
D = root / "data"
if D.exists():
    sys.exit(f"refusing: {D} exists")
D.mkdir(parents=True)
rng = np.random.default_rng(7)

GROUPS = {"A": (400, 300), "B": (300, 250), "C": (200, 120), "D": (60, 30)}
N_FAIL = 20
N_GENES, N_PEAKS, DIM = 120, 400, 8
peak_block = {g: np.arange(i * 60, i * 60 + 60) for i, g in enumerate(GROUPS)}
gene_block = {g: np.arange(i * 20, i * 20 + 20) for i, g in enumerate(GROUPS)}
centers = {g: rng.normal(0, 3, DIM) for g in GROUPS}


def counts(n, ncol, block, p_on, p_off, lam):
    X = (rng.random((n, ncol)) < p_off).astype(np.int32)
    X[:, block] = (rng.random((n, len(block))) < p_on).astype(np.int32)
    X = X * rng.poisson(lam, size=X.shape).clip(1, None).astype(np.int32)
    return sparse.csr_matrix(X)


rna_rows, atac_rows, Xr_parts, Xa_parts, Zr, Za = [], [], [], [], [], []
for g, (nr, na) in GROUPS.items():
    rna_rows += [(f"rna_{g}_{i}", g, "Pass", f"donor{i % 3}") for i in range(nr)]
    atac_rows += [(f"S{i % 2}#{g}_{i}", f"S{i % 2}", g) for i in range(na)]
    Xr_parts.append(counts(nr, N_GENES, gene_block[g], 0.8, 0.05, 3))
    Xa_parts.append(counts(na, N_PEAKS, peak_block[g], 0.6, 0.03, 1))
    Zr.append(centers[g] + rng.normal(0, 1, (nr, DIM)))
    Za.append(centers[g] + rng.normal(0, 1, (na, DIM)))
rna_rows += [(f"rna_fail_{i}", None, "Fail", "donor0") for i in range(N_FAIL)]
Xr_parts.append(counts(N_FAIL, N_GENES, gene_block["A"], 0.8, 0.05, 3))
Zr.append(centers["A"] + rng.normal(0, 1, (N_FAIL, DIM)))
Xr, Xa = sparse.vstack(Xr_parts).tocsr(), sparse.vstack(Xa_parts).tocsr()
Zr, Za = np.vstack(Zr).astype(np.float32), np.vstack(Za).astype(np.float32)

rna_obs = pd.DataFrame(rna_rows, columns=["cell", "predicted_CellType_Broad", "mapping_error_QC",
                                          "Donor_SampleID"]).set_index("cell")
atac_all = pd.DataFrame(atac_rows, columns=["cell", "Sample", "_g"]).set_index("cell")
atac_obs = atac_all[["Sample"]].copy()
assert Xr.shape[0] == len(rna_obs) and Xa.shape[0] == len(atac_obs)
genes = pd.DataFrame(index=[f"G{i}" for i in range(N_GENES)])
peaks = pd.DataFrame(index=[f"chr{1 + (i // 200)}:{10000 + (i % 200) * 1000}-{10500 + (i % 200) * 1000}"
                            for i in range(N_PEAKS)])

ad.AnnData(X=Xr, obs=rna_obs.copy(), var=genes).write_h5ad(D / "rna.h5ad")
ad.AnnData(X=Xa, obs=atac_obs.copy(), var=peaks).write_h5ad(D / "atac.h5ad")
pr, pa = rng.permutation(len(rna_obs)), rng.permutation(len(atac_obs))
ad.AnnData(obs=pd.DataFrame(index=rna_obs.index[pr]), obsm={"X_glue": Zr[pr]}).write_h5ad(D / "rna_glue.h5ad")
ad.AnnData(obs=pd.DataFrame(index=atac_obs.index[pa]), obsm={"X_glue": Za[pa]}).write_h5ad(D / "atac_glue.h5ad")
v2 = pd.DataFrame({"cell": atac_obs.index, "Sample": atac_obs["Sample"].values, "Clusters": "C1",
                   "glue_predicted_CellType_Broad": atac_all["_g"].values}).iloc[pa]
v2.to_csv(D / "v2_atac_transfer.tsv.gz", sep="\t", index=False, compression="gzip")
pd.DataFrame({"transferred_label": list(GROUPS), "lineage": "L", "n_cells": [300, 250, 120, 30],
              "frac_agree": [0.9, 0.8, 0.7, 0.5]}).to_csv(D / "agreement.tsv", sep="\t", index=False)

# variants
o = rna_obs.copy()
o.loc["rna_fail_0", "predicted_CellType_Broad"] = "A"
ad.AnnData(X=Xr, obs=o, var=genes).write_h5ad(D / "rna_failcell_labelled.h5ad")
keep = pr[1:]
ad.AnnData(obs=pd.DataFrame(index=rna_obs.index[keep]),
           obsm={"X_glue": Zr[keep]}).write_h5ad(D / "rna_glue_missing1.h5ad")
pd.concat([v2, v2.iloc[[0]].assign(cell="EXTRA#cell")]).to_csv(
    D / "v2_extra_row.tsv.gz", sep="\t", index=False, compression="gzip")
# build-1 layout: embeddings in obsm, ATAC label in obs (same name as RNA); RNA Fail cells unlabelled
ad.AnnData(X=Xr, obs=rna_obs.copy(), var=genes, obsm={"X_glue": Zr}).write_h5ad(D / "rna_with_glue.h5ad")
ao = atac_obs.copy()
ao["predicted_CellType_Broad"] = atac_all["_g"].values
ad.AnnData(X=Xa, obs=ao, var=peaks, obsm={"X_glue": Za}).write_h5ad(D / "atac_with_glue_labels.h5ad")

(D / "db").mkdir()
for f in ("fx.regions_vs_motifs.rankings.feather", "fx.regions_vs_motifs.scores.feather",
          "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"):
    (D / "db" / f).write_bytes(b"dummy\n")
pd.DataFrame({"Chromosome": ["chr1", "chr1", "chr1", "chr2"], "Start": [10200, 60000, 150000, 20000],
              "End": [12000, 61000, 151000, 30000], "Strand": ["+", "-", "+", "+"],
              "Gene": ["G0", "G1", "G2", "G3"], "Transcription_Start_Site": [10200, 61000, 150000, 20000],
              "Transcript_type": "protein_coding"}).to_csv(D / "genome_annotation.tsv", sep="\t", index=False)
pd.DataFrame({"Chromosome": ["chr1", "chr2"], "End": [300000, 300000]}).to_csv(
    D / "chromsizes.tsv", sep="\t", index=False)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


env = f"""# fixture build2.env (tests/fixtures_core.py) -- same keys as config/build2.env
B2_CODE_EXPECTED={code}
RUN_DIR={root}/RUN
CONDA_BASE={conda_base}
SCPLUS_ENV={main_env}
PAIRING_ENV={pairing_env}
GLUE_WORK={D}
RNA_H5AD={D}/rna.h5ad
RNA_H5AD_SHA256={sha(D / 'rna.h5ad')}
ATAC_H5AD={D}/atac.h5ad
ATAC_H5AD_SHA256={sha(D / 'atac.h5ad')}
RNA_GLUE_H5AD={D}/rna_glue.h5ad
RNA_GLUE_H5AD_SHA256={sha(D / 'rna_glue.h5ad')}
ATAC_GLUE_H5AD={D}/atac_glue.h5ad
ATAC_GLUE_H5AD_SHA256={sha(D / 'atac_glue.h5ad')}
LATENT_KEY=X_glue
EXPECT_RNA_CELLS={len(rna_obs)}
EXPECT_RNA_GENES={N_GENES}
EXPECT_ATAC_CELLS={len(atac_obs)}
EXPECT_ATAC_PEAKS={N_PEAKS}
RNA_GROUP_KEY=predicted_CellType_Broad
RNA_QC_KEY=mapping_error_QC
RNA_QC_PASS=Pass
RNA_DONOR_KEY=Donor_SampleID
ATAC_LABELS_TSV={D}/v2_atac_transfer.tsv.gz
ATAC_LABELS_SHA256={sha(D / 'v2_atac_transfer.tsv.gz')}
ATAC_LABELS_ID_COL=cell
ATAC_GROUP_KEY=glue_predicted_CellType_Broad
ATAC_DONOR_KEY=Sample
GRANJA_AGREEMENT_TSV={D}/agreement.tsv
GRANJA_AGREEMENT_SHA256={sha(D / 'agreement.tsv')}
H5MU_GROUP_KEY=predicted_CellType_Broad
K=10
OVERSAMPLE=2
FLOOR=30
MIN_CELLS=50
PAIR_SEED=666
EXPECT_GROUPS=3
EXPECT_METACELLS=140
EXPECT_DROPPED_GROUPS="D"
SELFCHECK_PER_GROUP=3
BUILD1_CLONE={D}
CISTARGET_DB_DIR={D}/db
DB_PREFIX=fx
CTX_RANKINGS_BYTES=6
CTX_RANKINGS_SHA256={sha(D / 'db' / 'fx.regions_vs_motifs.rankings.feather')}
PAIRING_PINS_MIN_DISTS=7
STAGE27_H5AD={D}/atac.h5ad
STAGE27_H5AD_SHA256={sha(D / 'atac.h5ad')}
DAR_FDR=0.05
DAR_MIN_INDEPENDENT=5
DAR_TOP_N_REPORT="10 20 40"
DAR_TOP_N=__TOPN__
DAR_PROVISIONAL_BELOW=20
EXPECT_DAR_GROUPS=3
DAR_FAMILY=DARs_cell_type
TOPIC_FAMILY=Topics_ntop_5000
GENOME_ANNOTATION_TSV={D}/genome_annotation.tsv
GENOME_ANNOTATION_SHA256={sha(D / 'genome_annotation.tsv')}
CHROMSIZES_TSV={D}/chromsizes.tsv
CHROMSIZES_SHA256={sha(D / 'chromsizes.tsv')}
CTX_CPUS=2
AUCELL_CPUS=1
D_ENV=00_env_check
D_DB=01_db_audit
D_DB_LOCAL=01_db_audit_local
D_DBCHAR=01_db_characterize
D_ANNOT=01_genome_annotation_check
D_PAIR=02_pairing
D_DAR=03_dar
D_TOPICS=04_topics
D_SCPLUS=05_scenicplus
D_REPORT=06_report
REGION_SET_FOLDER=01_atac/region_sets
PAIRED_H5MU=02_pairing/ACC_GEX.h5mu
"""
(root / "build2.fixture.env").write_text(env.replace("__TOPN__", "5000"))
(root / "build2.fixture_topn20.env").write_text(
    env.replace("__TOPN__", "20").replace(f"RUN_DIR={root}/RUN\n", f"RUN_DIR={root}/RUN2\n"))
print("fixture written:", D)
