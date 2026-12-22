#!/usr/bin/env python3
"""
tests/fixtures_validate_h5mu.py -- paired-MuData fixtures for the validator.

  make --root R [--big]   writes one .h5mu per case into R/, and prints the case
                          names. --big also writes the two sizing fixtures the
                          memory test compares (small_x / large_x), which differ
                          ONLY in the number of rows of X.

Every case is tiny except those two. The point of the set is that each one makes
the validator take a different path: a clean file, every kind of rejection, and
the dtype/layout variants (sparse, dense, integer) of the finiteness check.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.dont_write_bytecode = True
RNA, ACC = "scRNA", "scATAC"
N_OBS, N_GENES, N_REG = 12, 7, 9


def names(n):
    return [f"mc{i:03d}" for i in range(n)]


def genes(n):
    return [f"SYM{i}" for i in range(n)]


def regions(n):
    return [f"chr1:{i * 1000}-{i * 1000 + 500}" for i in range(n)]


def mod(obs_names, var_names, X=None, sparse=True, dtype=float, obs=None):
    if X is None:
        rng = np.random.default_rng(0)
        X = rng.random((len(obs_names), len(var_names)))
        if dtype is int:
            X = (X * 10).astype(np.int32)
    X = sp.csr_matrix(X) if sparse else np.asarray(X)
    a = ad.AnnData(X=X)
    a.obs_names = list(obs_names)
    a.var_names = list(var_names)
    if obs is not None:
        for k, v in obs.items():
            a.obs[k] = v
    return a


def write(path, mods):
    md.MuData(mods).write(str(path))


def make(root: Path, big: bool) -> None:
    root.mkdir(parents=True, exist_ok=True)
    o, g, r = names(N_OBS), genes(N_GENES), regions(N_REG)
    cases = []

    def case(name, mods):
        write(root / f"{name}.h5mu", mods)
        cases.append(name)

    case("clean_sparse", {RNA: mod(o, g), ACC: mod(o, r)})
    case("clean_dense", {RNA: mod(o, g, sparse=False), ACC: mod(o, r, sparse=False)})
    case("clean_int", {RNA: mod(o, g, dtype=int), ACC: mod(o, r, dtype=int)})

    x = np.ones((N_OBS, N_GENES))
    x[3, 2] = np.nan
    case("nan_rna_sparse", {RNA: mod(o, g, X=x), ACC: mod(o, r)})
    case("nan_rna_dense", {RNA: mod(o, g, X=x, sparse=False), ACC: mod(o, r)})
    # the LAST stored value, which a chunk boundary could skip
    xe = np.ones((N_OBS, N_REG))
    xe[N_OBS - 1, N_REG - 1] = np.inf
    case("inf_atac_last", {RNA: mod(o, g), ACC: mod(o, r, X=xe)})

    case("wrong_modality", {"RNA": mod(o, g), ACC: mod(o, r)})
    case("obs_reordered", {RNA: mod(o, g), ACC: mod(list(reversed(o)), r)})
    case("obs_disjoint", {RNA: mod(o, g), ACC: mod([f"x{i}" for i in range(N_OBS)], r)})
    case("dup_regions", {RNA: mod(o, g), ACC: mod(o, [r[0]] + r[1:-1] + [r[0]])})
    case("region_no_colon", {RNA: mod(o, g), ACC: mod(o, ["chr1-100-200"] + r[1:])})
    case("region_bad_coord", {RNA: mod(o, g), ACC: mod(o, ["chr1:abc-200"] + r[1:])})
    case("region_inverted", {RNA: mod(o, g), ACC: mod(o, ["chr1:900-100"] + r[1:])})
    case("ensembl_chroms", {RNA: mod(o, g), ACC: mod(o, [f"{i}:100-200" for i in range(N_REG)])})
    case("dup_genes", {RNA: mod(o, [g[0]] + g[1:-1] + [g[0]]), ACC: mod(o, r)})
    case("empty_gene", {RNA: mod(o, [""] + g[1:]), ACC: mod(o, r)})
    case("obs_nan_and_categorical", {
        RNA: mod(o, g, obs={"score": [np.nan] + [1.0] * (N_OBS - 1),
                            "group": pd.Categorical(["a", "b"] * (N_OBS // 2))}),
        ACC: mod(o, r, obs={"group": pd.Categorical(["a", "b"] * (N_OBS // 2))}),
    })

    # A categorical column with a MISSING level (code -1). Without it, dropping
    # categoricals from the obs reader changes nothing observable and the obs-NaN
    # warning is never exercised.
    case("obs_categorical_with_nan", {
        RNA: mod(o, g, obs={"group": pd.Categorical(["a", None] + ["b"] * (N_OBS - 2))}),
        ACC: mod(o, r),
    })

    # A NAMED index. anndata then stores the index under that name and points the
    # group's _index attribute at it, so a reader that hard-codes "_index" finds
    # nothing. 02_pair/glue_metacells.py is free to name its index, so this is the
    # layout the ARC object may well have.
    rna_named, acc_named = mod(o, g), mod(o, r)
    rna_named.obs.index.name = "metacell"
    rna_named.var.index.name = "gene"
    acc_named.obs.index.name = "metacell"
    acc_named.var.index.name = "region"
    case("named_index", {RNA: rna_named, ACC: acc_named})

    # Names stored as FIXED-WIDTH BYTES, which is how the older anndata that wrote
    # the ARC object stores them. h5py hands those back as bytes, so the reader has
    # to decode; nothing else in this set forces that path.
    import h5py
    src, dst = root / "clean_sparse.h5mu", root / "bytes_index.h5mu"
    dst.write_bytes(src.read_bytes())
    with h5py.File(dst, "r+") as f:
        for m in (RNA, ACC):
            for axis in ("obs", "var"):
                g_ = f[f"mod/{m}/{axis}"]
                key = g_.attrs.get("_index", "_index")
                key = key.decode() if isinstance(key, bytes) else key
                vals = [str(x.decode() if isinstance(x, bytes) else x) for x in g_[key][...]]
                attrs = dict(g_[key].attrs)
                del g_[key]
                d = g_.create_dataset(key, data=np.array(vals, dtype="S32"))
                for k, v in attrs.items():
                    d.attrs[k] = v
    cases.append("bytes_index")

    if big:
        for name, rows in (("small_x", 200), ("large_x", 20000)):
            ob = names(rows)
            write(root / f"{name}.h5mu",
                  {RNA: mod(ob, genes(500), sparse=False),
                   ACC: mod(ob, regions(500), sparse=False)})
            cases.append(name)

    print(" ".join(cases))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make"])
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--big", action="store_true")
    a = ap.parse_args()
    make(a.root, a.big)
