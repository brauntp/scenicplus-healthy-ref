#!/usr/bin/env python3
"""
Independent checks for tests/test_core.sh (they do not reuse the code under test).

  outputs   <pairing dir> <h5mu> <rna.h5ad> <atac.h5ad> <k> <n_metacells>
            membership structure (k rows per metacell, exactly one anchor per metacell
            across both files, members drawn from their own group, no Fail cell),
            donor composition sums, diagnostics flags + self-check record, and a
            dense-mean re-aggregation of EVERY metacell compared with the h5mu.
  equal     <h5mu 1> <h5mu 2>          identical obs names and bit-identical X per modality
  links     <links dir> <adjacency tsv> <annotation tsv>
            nearest_tss_any_gene_bp against a brute-force minimum over every TSS
  perturb   <aggregate_atac_sparse.py> <args...>
            runs the script with its FIRST aggregate_sparse call perturbed (+1e-3), so the
            written object no longer matches its membership; the S4 self-check must FAIL
Exit 0 = all checks passed.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def fail(msg):
    print("CHECK FAIL:", msg)
    sys.exit(1)


def outputs(pdir, h5mu, rna_p, atac_p, k, n_mc):
    import anndata as ad
    import mudata as md
    pdir, k, n_mc = Path(pdir), int(k), int(n_mc)
    m = md.read_h5mu(h5mu)
    names = list(m.mod["scRNA"].obs_names)
    if len(names) != n_mc:
        fail(f"{len(names)} metacells, expected {n_mc}")
    mem = {x: pd.read_csv(pdir / f"membership_{x}.tsv.gz", sep="\t", dtype={"cell": str}) for x in ("rna", "atac")}
    for x, df in mem.items():
        if list(df.columns) != ["metacell", "group", "cell", "donor" if x == "rna" else "sample", "is_anchor"]:
            fail(f"{x} membership columns {list(df.columns)}")
        sizes = df.groupby("metacell").size()
        if set(sizes.index) != set(names) or (sizes != k).any():
            fail(f"{x}: not exactly {k} members for every metacell")
        if df["cell"].str.startswith("rna_fail_").any():
            fail("a QC-Fail RNA cell is a metacell member")
        own = df.apply(lambda r: (f"_{r['group']}_" in r["cell"]) if x == "rna"
                       else (f"#{r['group']}_" in r["cell"]), axis=1)
        if not own.all():
            fail(f"{x}: {int((~own).sum())} members outside their metacell's group")
    anchors = pd.concat([mem["rna"], mem["atac"]]).groupby("metacell")["is_anchor"].sum()
    if (anchors != 1).any():
        fail(f"metacells without exactly one anchor: {int((anchors != 1).sum())}")
    for x in ("rna", "atac"):
        comp = pd.read_csv(pdir / f"metacell_donor_composition_{x}.tsv", sep="\t", index_col=0)
        if (comp["n_cells"] != k).any() or list(comp.index) != names:
            fail(f"{x} composition: n_cells != {k} or rows out of order")
    diag = pd.read_csv(pdir / "pairing_diagnostics.csv")
    if "granja_frac_agree" not in diag.columns or diag["granja_frac_agree"].isna().any():
        fail("diagnostics lack the Granja agreement flag columns")
    js = json.loads((pdir / "pairing_diagnostics.json").read_text())
    if not js["membership"]["selfcheck"]["pass"]:
        fail("self-check recorded as failed")
    if js["rna_qc_filter"]["n_excluded"] != 20:
        fail(f"RNA QC filter excluded {js['rna_qc_filter']['n_excluded']}, expected 20")
    if len(js["input_sha256"]) != 6:
        fail(f"{len(js['input_sha256'])} pinned inputs recorded, expected 6")
    # dense-mean re-aggregation of every metacell (independent of aggregate_sparse)
    for x, mod, path in (("rna", "scRNA", rna_p), ("atac", "scATAC", atac_p)):
        a = ad.read_h5ad(path)
        X = np.asarray(a.X.todense(), dtype=np.float64)
        pos = pd.Index(a.obs_names)
        members = mem[x].groupby("metacell", sort=False)["cell"].apply(list)
        M = np.asarray(m.mod[mod].X)
        for i, nm in enumerate(names):
            ref = X[pos.get_indexer(members[nm])].mean(0)
            if not np.allclose(M[i], ref, rtol=1e-5, atol=1e-6):
                fail(f"{x} metacell {nm} differs from the dense mean of its members")
    print(f"outputs OK: {n_mc} metacells, {k} members each, one anchor each, dense re-aggregation equal, "
          f"flags + self-check recorded")


def equal(a, b):
    import mudata as md
    A, B = md.read_h5mu(a), md.read_h5mu(b)
    for mod in ("scRNA", "scATAC"):
        if list(A.mod[mod].obs_names) != list(B.mod[mod].obs_names):
            fail(f"{mod}: obs names differ")
        if not np.array_equal(np.asarray(A.mod[mod].X), np.asarray(B.mod[mod].X)):
            fail(f"{mod}: X differs")
    print(f"equal OK: {A.n_obs} metacells, both modalities bit-identical")


def links(d, adj, annot):
    d = Path(d)
    f = d / "peak_gene_links.parquet"
    out = pd.read_parquet(f) if f.exists() else pd.read_csv(d / "peak_gene_links.csv.gz")
    ann = pd.read_table(annot)
    for _, r in out.drop_duplicates("region").iterrows():
        t = ann[ann["Chromosome"] == r["peak_chrom"]]["Transcription_Start_Site"].to_numpy()
        if not len(t):
            want = -1
        else:
            dd = np.where((t >= r["peak_start"]) & (t < r["peak_end"]), 0,
                          np.minimum(np.abs(t - r["peak_start"]), np.abs(t - (r["peak_end"] - 1))))
            want = int(dd.min())
        if int(r["nearest_tss_any_gene_bp"]) != want:
            fail(f"{r['region']}: nearest TSS {r['nearest_tss_any_gene_bp']} != brute force {want}")
    if len(out) != len(pd.read_table(adj)):
        fail("link rows were dropped or duplicated")
    print(f"links OK: {out['region'].nunique()} peaks, nearest-TSS distances equal brute force, no rows lost")


def perturb(script, *args):
    import runpy
    sys.argv = [script, *args]
    g = runpy.run_path(script, run_name="not_main")
    orig = g["aggregate_sparse"]
    state = {"n": 0}

    def bad(X, idx):
        state["n"] += 1
        out = orig(X, idx)
        return out + np.float32(1e-3) if state["n"] == 1 else out
    g["aggregate_sparse"] = bad
    g["main"].__globals__["aggregate_sparse"] = bad
    try:
        g["main"]()
    except SystemExit as e:
        msg = str(e.code)
        if "self-check FAILED" in msg:
            print("perturb OK: the S4 self-check caught the perturbed metacells")
            sys.exit(0)
        fail(f"script exited without a self-check failure: {msg[:200]}")
    fail("script finished normally on a perturbed object")


if __name__ == "__main__":
    cmd, rest = sys.argv[1], sys.argv[2:]
    {"outputs": outputs, "equal": equal, "links": links, "perturb": perturb}[cmd](*rest)
