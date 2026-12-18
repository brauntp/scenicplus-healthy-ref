#!/usr/bin/env python3
"""
Aggregate raw sparse ATAC into metacells WITHOUT ever densifying per cell.

WHY THIS EXISTS
---------------
The canonical SCENIC+/pycisTopic route calls `impute_accessibility`, which
returns a DENSE `regions x cells` matrix. For this reference that is

    163,969 cells x 393,832 peaks x 4 bytes = 241 GB
    ... and ~481 GB with the transpose live during pairing.

No sensible partition has that. But the dense matrix is only ever consumed
after aggregation into metacells, and aggregation is a linear operation:

    metacell_profile = MEAN over the cells assigned to it

so it can be applied to the RAW SPARSE counts directly. The result is

    3,279 metacells (k=50) x 393,832 peaks x 4 bytes = 4.8 GB

a ~50x reduction, computed with a single sparse matrix product per cell type.
The averaging over 25-50 cells is itself the denoising that imputation was
providing; what is lost is the topic model's cross-cell smoothing, which is a
real difference and is stated in the pairing caveat rather than hidden.

Topic modelling (stage 4b) is still worth running for its BINARIZED TOPIC
REGION SETS, which pycistarget consumes. That path does not need the dense
imputed matrix -- only `impute_accessibility` does.

Usage
-----
    python aggregate_atac_sparse.py \
        --atac      atac.h5ad \
        --rna       rna.h5ad \
        --latent-key X_glue \
        --group-key  predicted_CellType_Broad \
        --cells-per-metacell 50 \
        --out       ACC_GEX.h5mu \
        --diagnostics pairing_diagnostics

This is a drop-in replacement for the `glue_metacells.py` ATAC input path when
imputation will not fit: it performs the SAME GLUE-anchored pairing, but reads
raw sparse counts instead of a dense imputed matrix.

BUILD 2 ADDITIONS (SPEC_scenicplus_build2.md; config/build2.env; slurm/pairing.sbatch)
---------------------------------------------------------------------------------
All optional; without them the script behaves exactly as in build 1.
  --pin PATH=SHA256 / --require-pins   sha256 every input before anything is read (S1)
  --rna-latent-h5ad / --atac-latent-h5ad
                                       embeddings from separate files, joined to the
                                       counts by EXACT cell name (S1)
  --group-key-atac, --obs-tsv-id-col, --obs-tsv-exact
                                       ATAC label from its own table and column, keyed
                                       by exactly the ATAC cell names (S2)
  --rna-qc-key / --rna-qc-pass         explicit RNA QC filter; STOP if a non-pass cell
                                       carries a label (S2)
  --expect-groups / --expect-metacells gate G4: exit 3 unless the plan reproduces the
                                       approved arithmetic (checked in --dry-run too)
  --membership-dir, --donor-key-rna / --donor-key-atac, --selfcheck-per-group
                                       membership map + donor composition, then an
                                       exact re-aggregation self-check against the
                                       written --out (S4); nonzero exit on mismatch
  --group-flags                        per-group flag columns (Granja agreement) joined
                                       beside the diagnostics; never a filter (S2)
The paired object's obs column is always named --group-key (the RNA key).

AML ADDITIONS (SPEC_aml_scenicplus.md; config/aml.env)
------------------------------------------------------
All optional and OFF by default; without them this script behaves exactly as in
build 2, which is what the healthy fixture tests pin.
  --exclude-obs-values KEY=V1,V2       drop cells by an obs value in BOTH modalities
                                       BEFORE grouping (A3 specimen exclusion)
  --expect-cells-rna / --expect-cells-atac
                                       gate on the in-scope cell counts after exclusions
  --cap-rule median                    A4: cap metacells per group at the MEDIAN of the
                                       per-group counts, keeping the FIRST <cap> anchors
                                       of the maximin order. The cap is COMPUTED here
                                       from this job's own counts, never supplied.
  --expect-cap, --planned-*            compare the computed arithmetic with the planned
                                       figures and STOP on a divergence (A4: this job is
                                       the authority, the planned figures are the estimate,
                                       so a divergence is Ted's decision, not an override)
  --membership-obs KEY                 extra obs column carried into both membership files
                                       (A9: patient and specimen travel with every row)
  --purity-out + --purity-*            per-metacell label purity, REPORTING ONLY (A2)

A2 is the reason the group key and the label keys are separate flags here: in the
AML run the group key is patient_id and NO cell-type label enters the grouping.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import sparse


def _log(m):
    print(f"[aggregate_atac] {m}", flush=True)


def _sha256(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(block), b""):
            h.update(b)
    return h.hexdigest()


def l2_normalize(Z):
    n = np.linalg.norm(Z, axis=1, keepdims=True)
    n[n == 0] = 1.0
    return Z / n


def maximin_anchors(Z, n_anchors, rng):
    """Farthest-point sampling: spread anchors over the manifold."""
    n = Z.shape[0]
    if n_anchors >= n:
        return np.arange(n)
    idx = [int(rng.integers(n))]
    d = np.linalg.norm(Z - Z[idx[0]], axis=1)
    for _ in range(1, n_anchors):
        nxt = int(np.argmax(d))
        idx.append(nxt)
        d = np.minimum(d, np.linalg.norm(Z - Z[nxt], axis=1))
    return np.asarray(idx)


def knn_rows(Z_query, Z_ref, k):
    """Indices of the k nearest Z_ref rows for each Z_query row, in blocks."""
    out = np.empty((Z_query.shape[0], k), dtype=np.int64)
    step = max(1, 2_000_000 // max(Z_ref.shape[0], 1))
    for s in range(0, Z_query.shape[0], step):
        e = min(s + step, Z_query.shape[0])
        d = Z_query[s:e] @ Z_ref.T                     # cosine, both L2-normed
        out[s:e] = np.argpartition(-d, kth=min(k, d.shape[1] - 1),
                                   axis=1)[:, :k]
    return out


def aggregate_sparse(X, member_idx):
    """
    Mean-aggregate rows of a sparse matrix into metacells.

    member_idx: (n_metacells, k) int array of row indices.
    Builds one (n_metacells x n_cells) averaging operator and applies it as a
    single sparse product -- never densifies the cell-level matrix.
    """
    n_mc, k = member_idx.shape
    rows = np.repeat(np.arange(n_mc), k)
    cols = member_idx.ravel()
    vals = np.full(rows.shape[0], 1.0 / k, dtype=np.float32)
    A = sparse.csr_matrix((vals, (rows, cols)), shape=(n_mc, X.shape[0]),
                          dtype=np.float32)
    return np.asarray((A @ X).todense(), dtype=np.float32)


def self_named_columns(df):
    """Columns whose every value equals the column's OWN NAME.

    This is the signature of a header row broadcast into the data during a
    merge, and it is how the AML guidance-graph output carries 'gene_name':
    every row holds the literal string 'gene_name' instead of a symbol
    (glue-integration docs/DECISIONS.md, aml-code 8f2c4b8). It is silent --
    the column looks populated -- so it is detected rather than trusted.
    """
    out = []
    for i, c in enumerate(df.columns):
        col = df.iloc[:, i]
        try:
            if len(col) and bool((col.astype(str) == str(c)).all()):
                out.append((i, str(c)))
        except Exception:
            continue
    return out


def clean_var(df, drop_dups, log=lambda m: None):
    """Drop duplicate-named var columns (keep the first) and self-named ones.

    Upstream recorded that the duplicated 'gene_name' raises pandas
    InvalidIndexError inside scglue metacell_corr, so a paired object that
    inherits it carries that failure forward.
    """
    if not drop_dups:
        return df, {"dropped_duplicate": [], "dropped_self_named": []}
    rec = {"dropped_duplicate": [], "dropped_self_named": []}
    keep = []
    seen = set()
    selfnamed = {i for i, _ in self_named_columns(df)}
    for i, c in enumerate(df.columns):
        if c in seen:
            rec["dropped_duplicate"].append(str(c))
            continue
        if i in selfnamed:
            rec["dropped_self_named"].append(str(c))
            seen.add(c)
            continue
        seen.add(c)
        keep.append(i)
    out = df.iloc[:, keep]
    if rec["dropped_duplicate"] or rec["dropped_self_named"]:
        log(f"var columns dropped -- duplicates {rec['dropped_duplicate']}, "
            f"self-named (header broadcast into data) {rec['dropped_self_named']}")
    return out, rec


def _read_crosswalk(path):
    """side -> {label: lineage}, from config/crosswalk_granja_bmm.tsv."""
    import pandas as pd
    cw = pd.read_csv(path, sep="\t", dtype=str)
    need = {"side", "label", "lineage"}
    if not need.issubset(cw.columns):
        sys.exit(f"ERROR: {path} needs columns {sorted(need)}; has {list(cw.columns)}")
    return {s: dict(zip(d["label"], d["lineage"])) for s, d in cw.groupby("side")}


def _top_share(vals):
    """(top value, its share of the non-missing members, n non-missing)."""
    v = [x for x in vals if x is not None]
    if not v:
        return "NA", float("nan"), 0
    u, c = np.unique(np.asarray(v, dtype=object), return_counts=True)
    j = int(np.argmax(c))
    return str(u[j]), float(c[j]) / len(v), len(v)


def write_purity(args, plan, names, rna, atac):
    """A2: per-metacell label purity -- REPORTING ONLY, never a filter.

    RNA label  = --purity-rna-key, counted ONLY on --purity-rna-qc-pass cells
                 (the QC call restricts this table, not which cells are paired).
    ATAC label = --purity-atac-key, counted on every ATAC cell in scope.
    lineage    = the label mapped through its crosswalk side; a label absent from
                 the crosswalk becomes 'unmapped' and is counted, never dropped.
    """
    import pandas as pd
    if args.purity_out.exists():
        sys.exit(f"ERROR: {args.purity_out} exists; refusing to overwrite")
    for flag, key, ad_, nm in (("--purity-rna-key", args.purity_rna_key, rna, "RNA"),
                               ("--purity-atac-key", args.purity_atac_key, atac, "ATAC")):
        if key is None:
            sys.exit(f"ERROR: --purity-out needs {flag}")
        if key not in ad_.obs.columns:
            sys.exit(f"ERROR: {flag} {key!r} not in {nm} obs")
    if args.purity_crosswalk is None:
        sys.exit("ERROR: --purity-out needs --purity-crosswalk")
    sides = _read_crosswalk(args.purity_crosswalk)
    for flag, side in (("--purity-rna-side", args.purity_rna_side),
                       ("--purity-atac-side", args.purity_atac_side)):
        if side not in sides:
            sys.exit(f"ERROR: {flag} {side!r} absent from the crosswalk "
                     f"(sides present: {sorted(sides)})")
    m_r, m_a = sides[args.purity_rna_side], sides[args.purity_atac_side]

    rl = rna.obs[args.purity_rna_key].astype(str).str.strip().to_numpy().astype(object)
    al = atac.obs[args.purity_atac_key].astype(str).str.strip().to_numpy().astype(object)
    n_qc_excluded = 0
    if args.purity_rna_qc_key is not None:
        if args.purity_rna_qc_pass is None:
            sys.exit("ERROR: --purity-rna-qc-key needs --purity-rna-qc-pass")
        if args.purity_rna_qc_key not in rna.obs.columns:
            sys.exit(f"ERROR: --purity-rna-qc-key {args.purity_rna_qc_key!r} not in RNA obs")
        ok = (rna.obs[args.purity_rna_qc_key].astype(str).str.strip().to_numpy()
              == args.purity_rna_qc_pass)
        n_qc_excluded = int((~ok).sum())
        rl = np.where(ok, rl, None)
        _log(f"purity: {n_qc_excluded:,} of {ok.size:,} RNA cells in the object are not "
             f"{args.purity_rna_qc_key}=={args.purity_rna_qc_pass!r} and do not count "
             "toward purity (they are still paired). The denominator is EVERY cell in "
             "the RNA object, in scope or not: --exclude-obs-values marks cells "
             "unlabelled rather than dropping them, so this count is NOT comparable "
             "to one measured on the in-scope cells alone.")

    rows, row0 = [], 0
    for g, ir, ia, mem_r, mem_a in plan:
        n = mem_r.shape[0]
        mc = names[row0:row0 + n]
        Lr, La = rl[ir[mem_r]], al[ia[mem_a]]
        for i in range(n):
            lr, la = list(Lr[i]), list(La[i])
            tr, pr, nr_lab = _top_share(lr)
            ta, pa, na_lab = _top_share(la)
            gr_l = [None if x is None else m_r.get(x, "unmapped") for x in lr]
            ga_l = [None if x is None else m_a.get(x, "unmapped") for x in la]
            tlr, plr, _ = _top_share(gr_l)
            tla, pla, _ = _top_share(ga_l)
            rows.append({"metacell": mc[i], "group": g,
                         "n_rna_members": len(lr), "n_rna_counted": nr_lab,
                         "rna_top_label": tr, "rna_label_purity": round(pr, 6),
                         "n_atac_members": len(la), "n_atac_counted": na_lab,
                         "atac_top_label": ta, "atac_label_purity": round(pa, 6),
                         "rna_top_lineage": tlr, "rna_lineage_purity": round(plr, 6),
                         "atac_top_lineage": tla, "atac_lineage_purity": round(pla, 6),
                         "lineage_agree": bool(tlr == tla)})
        row0 += n
    df = pd.DataFrame(rows)
    args.purity_out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.purity_out, sep="\t", index=False)
    q = [0.05, 0.25, 0.5, 0.75, 0.95]
    summ = {"file": str(args.purity_out), "sha256": _sha256(args.purity_out),
            "n_metacells": int(len(df)),
            "rna_qc_key": args.purity_rna_qc_key,
            # scope is recorded so the count can be compared to the right figure
            "rna_qc_excluded": n_qc_excluded,
            "rna_qc_denominator": int(rna.n_obs),
            "rna_qc_denominator_scope": "all cells in the RNA object, in scope or not",
            "n_rna_cells_not_counted": n_qc_excluded,
            "lineage_agree_fraction": round(float(df["lineage_agree"].mean()), 6),
            "n_unmapped_rna_top": int((df["rna_top_lineage"] == "unmapped").sum()),
            "n_unmapped_atac_top": int((df["atac_top_lineage"] == "unmapped").sum())}
    for c in ("rna_label_purity", "atac_label_purity",
              "rna_lineage_purity", "atac_lineage_purity"):
        summ[f"{c}_quantiles"] = {str(x): round(float(df[c].quantile(x)), 6) for x in q}
    _log(f"purity: wrote {args.purity_out} ({len(df):,} metacells); "
         f"lineage agreement {summ['lineage_agree_fraction']:.3f}")
    return summ


def write_membership(args, plan, anchors_by_group, rna, atac, X_rna, X_atac,
                     names):
    """S4: persist which cells make up each metacell, keyed by cell NAME, then
    re-aggregate a random sample of metacells FROM THE WRITTEN FILES and require
    exact equality with the rows of the written paired object.

    membership_{rna,atac}.tsv.gz : metacell, group, cell, donor|sample, is_anchor
        one row per (metacell, member cell). is_anchor marks the member that IS
        the metacell's maximin anchor (the anchor is one cell of ONE modality, so
        every metacell has exactly one is_anchor row across the two files).
    metacell_donor_composition_{rna,atac}.tsv : per-metacell member counts by
        donor (RNA) / sample (ATAC) -- descriptive, no filtering.
    The self-check uses its own generator (seed + 1), so it cannot perturb the
    pairing, which is complete before this runs.
    """
    import anndata
    import h5py
    import pandas as pd

    d = args.membership_dir
    d.mkdir(parents=True, exist_ok=True)
    files = {"rna": d / "membership_rna.tsv.gz", "atac": d / "membership_atac.tsv.gz",
             "comp_rna": d / "metacell_donor_composition_rna.tsv",
             "comp_atac": d / "metacell_donor_composition_atac.tsv"}
    for f in files.values():
        if f.exists():
            sys.exit(f"ERROR: {f} exists; refusing to overwrite")
    dcol = {"rna": "donor", "atac": "sample"}
    cells = {"rna": np.asarray(rna.obs_names.astype(str)),
             "atac": np.asarray(atac.obs_names.astype(str))}
    donors = {}
    for mod, ad_, key in (("rna", rna, args.donor_key_rna),
                          ("atac", atac, args.donor_key_atac)):
        donors[mod] = (ad_.obs[key].astype(str).to_numpy() if key
                       else np.full(ad_.n_obs, "NA", dtype=object))
    # AML: extra obs columns travel with EVERY member row (patient, specimen).
    extra = {"rna": {}, "atac": {}}
    for key in (args.membership_obs or []):
        for mod, ad_ in (("rna", rna), ("atac", atac)):
            if key not in ad_.obs.columns:
                sys.exit(f"ERROR: --membership-obs {key!r} not in {mod} obs")
            extra[mod][key] = ad_.obs[key].astype(str).to_numpy()

    frames = {"rna": [], "atac": []}
    row0 = 0
    for g, ir, ia, mem_r, mem_a in plan:
        n = mem_r.shape[0]
        mc = np.asarray(names[row0:row0 + n], dtype=object)
        if not all(x.rsplit("_mc", 1)[0] == g for x in mc):
            sys.exit(f"ERROR: metacell names out of step with the plan at group {g!r}")
        anc = anchors_by_group[g]
        nr = len(ir)
        anc_glob = {"rna": np.where(anc < nr, ir[np.minimum(anc, nr - 1)], -1),
                    "atac": np.where(anc >= nr, ia[np.maximum(anc - nr, 0)], -1)}
        for mod, idx, mem in (("rna", ir, mem_r), ("atac", ia, mem_a)):
            glob = idx[mem]                                  # (n, k) global rows
            k = glob.shape[1]
            flat = glob.ravel()
            cols = {"metacell": np.repeat(mc, k), "group": g,
                    "cell": cells[mod][flat],
                    dcol[mod]: donors[mod][flat]}
            for xk, xv in extra[mod].items():          # empty -> build-2 columns exactly
                cols[xk] = xv[flat]
            cols["is_anchor"] = (glob == anc_glob[mod][:, None]).ravel()
            frames[mod].append(pd.DataFrame(cols))
        row0 += n
    if row0 != len(names):
        sys.exit(f"ERROR: plan covers {row0} metacells, names list has {len(names)}")

    out = {"files": {}, "donor_key_rna": args.donor_key_rna,
           "donor_key_atac": args.donor_key_atac}
    for mod in ("rna", "atac"):
        m = pd.concat(frames[mod], ignore_index=True)
        m.to_csv(files[mod], sep="\t", index=False, compression="gzip")
        comp = (m.groupby(["metacell", dcol[mod]]).size()
                 .unstack(fill_value=0).reindex(names))
        tot = comp.sum(1)
        top = comp.idxmax(1)
        comp.insert(0, "top_fraction", (comp.max(1) / tot).round(6))
        comp.insert(0, f"top_{dcol[mod]}", top)
        comp.insert(0, f"n_{dcol[mod]}s", (comp.iloc[:, 2:] > 0).sum(1))
        comp.insert(0, "n_cells", tot)
        comp.insert(0, "group", [x.rsplit("_mc", 1)[0] for x in comp.index])
        comp.index.name = "metacell"
        comp.to_csv(files[f"comp_{mod}"], sep="\t")
        for key in (mod, f"comp_{mod}"):
            out["files"][files[key].name] = {"sha256": _sha256(files[key]),
                                             "bytes": files[key].stat().st_size}
        out["files"][files[mod].name]["rows"] = int(len(m))
        del m
    n_anchor = (sum(int(f["is_anchor"].sum()) for f in frames["rna"])
                + sum(int(f["is_anchor"].sum()) for f in frames["atac"]))
    out["anchor_rows_total"] = n_anchor
    del frames

    # -- self-check from the files ON DISK -------------------------------------
    rng = np.random.default_rng(args.seed + 1)
    back = {mod: pd.read_csv(files[mod], sep="\t", dtype={"cell": str, "metacell": str})
            for mod in ("rna", "atac")}
    pos = {mod: pd.Index(cells[mod]) for mod in ("rna", "atac")}
    X = {"rna": X_rna, "atac": X_atac}
    mod_key = {"rna": "scRNA", "atac": "scATAC"}
    checked, mismatches = 0, []
    with h5py.File(args.out, "r") as f:
        for mod in ("rna", "atac"):
            obs = anndata.experimental.read_elem(f[f"mod/{mod_key[mod]}/obs"])
            if list(obs.index.astype(str)) != list(names):
                sys.exit(f"ERROR: obs names of {mod_key[mod]} in {args.out} differ "
                         "from the planned metacell names")
        row_of = {x: i for i, x in enumerate(names)}
        bymc = {mod: back[mod].groupby("metacell", sort=False)["cell"].apply(list)
                for mod in ("rna", "atac")}
        for g, ir, ia, mem_r, _ in plan:
            n = mem_r.shape[0]
            g_mcs = [x for x in names if x.rsplit("_mc", 1)[0] == g]
            pick = sorted(rng.choice(len(g_mcs), size=min(args.selfcheck_per_group, n),
                                     replace=False).tolist())
            rows = [row_of[g_mcs[i]] for i in pick]
            for mod, idx in (("rna", ir), ("atac", ia)):
                mem = []
                for i in pick:
                    glob = pos[mod].get_indexer(bymc[mod][g_mcs[i]])
                    if (glob < 0).any():
                        sys.exit(f"ERROR: membership names a cell absent from {mod}")
                    loc = np.searchsorted(idx, glob)
                    if not (idx[np.minimum(loc, len(idx) - 1)] == glob).all():
                        sys.exit(f"ERROR: membership puts a cell outside group {g!r}")
                    mem.append(loc)
                mem = np.vstack(mem)
                again = aggregate_sparse(X[mod][idx], mem)
                stored = np.asarray(f[f"mod/{mod_key[mod]}/X"][sorted(rows)],
                                    dtype=np.float32)
                order = np.argsort(np.argsort(rows))       # rows were sorted for h5py
                stored = stored[order]
                checked += len(rows)
                if not np.array_equal(again, stored):
                    mismatches.append({"group": g, "modality": mod,
                                       "max_abs_diff": float(np.abs(again - stored).max())})
    out["selfcheck"] = {"pass": not mismatches, "metacell_rows_checked": checked,
                        "per_group": args.selfcheck_per_group, "seed": args.seed + 1,
                        "mismatches": mismatches}
    _log(f"S4 self-check: {'PASS' if not mismatches else 'FAIL'} -- {checked} "
         f"metacell-rows re-aggregated from the membership files, "
         f"{len(mismatches)} mismatching")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atac", type=Path, required=True, help="RAW sparse peak matrix")
    ap.add_argument("--rna", type=Path, required=True)
    ap.add_argument("--latent-key", default="X_glue")
    ap.add_argument("--group-key", required=True)
    ap.add_argument("--obs-tsv", type=Path, default=None,
                    help="TSV of per-cell metadata to merge into the ATAC obs, "
                         "keyed by cell id in the first column. This is how the "
                         "transferred labels reach the ATAC object when they live "
                         "in a sidecar file rather than in the .h5ad -- e.g. the "
                         "output of 02_pair/attach_atac_labels.py.")
    ap.add_argument("--obs-tsv-rna", type=Path, default=None,
                    help="same, for the RNA object")
    ap.add_argument("--rna-layer", default=None)
    ap.add_argument("--use-raw", action="store_true")
    ap.add_argument("--cells-per-metacell", type=int, default=50)
    ap.add_argument("--cells-per-metacell-atac", type=int, default=None)
    ap.add_argument("--min-cells-per-group", type=int, default=50)
    ap.add_argument("--oversample", type=float, default=2.0,
                    help="Metacells per group = (cells/k) * OVERSAMPLE. Values >1 "
                         "mean metacells share cells. This improves link RANKING "
                         "(more, better-conditioned observations for the GBM) but "
                         "does NOT add independent information: the diagnostics "
                         "record independent_metacell_equiv, which is the honest "
                         "denominator for judging how well a link is supported. "
                         "See docs/benchmark_oversample.py. "
                         "4-8 is a reasonable range when compute is cheap; the "
                         "returns are largest for small populations. (default: 2)")
    ap.add_argument("--min-metacells-per-group", type=int, default=0,
                    help="Floor on metacells per group, raising the effective "
                         "oversample for SMALL populations only. This is where "
                         "oversampling earns its keep: a 300-cell population at "
                         "k=50 yields 6 non-overlapping metacells, too few for a "
                         "stable regression. 0 disables the floor.")
    ap.add_argument("--max-oversample", type=float, default=16.0,
                    help="Ceiling on the effective oversample the floor may reach. "
                         "Beyond ~16 the added metacells are near-duplicates.")
    ap.add_argument("--seed", type=int, default=666)
    ap.add_argument("--max-dense-gb", type=float, default=0.0,
                    help="Refuse if the metacell matrices would exceed this. Set "
                         "it to roughly 60%% of the job's --mem so the failure is "
                         "an immediate message rather than an OOM kill an hour "
                         "in. 0 disables the check.")
    ap.add_argument("--dry-run", action="store_true",
                    help="Plan the metacells, print the exact output shape and "
                         "memory, then stop without aggregating or writing. Run "
                         "this on a login node before submitting.")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--diagnostics", type=Path, default=None)

    # -- build 2 (SPEC_scenicplus_build2 S1, S2, S3/G4, S4) -------------------
    b2 = ap.add_argument_group("build-2 inputs, gates and records")
    b2.add_argument("--pin", action="append", default=[], metavar="PATH=SHA256",
                    help="sha256 this file BEFORE anything is read and stop on a "
                         "mismatch. Repeatable.")
    b2.add_argument("--require-pins", action="store_true",
                    help="stop unless every input file (--rna, --atac, latent "
                         "h5ads, --obs-tsv, --obs-tsv-rna, --group-flags) is pinned")
    b2.add_argument("--rna-latent-h5ad", type=Path, default=None,
                    help="h5ad whose obsm[--latent-key] is the RNA embedding; joined "
                         "to --rna by EXACT cell name (same set, no duplicates)")
    b2.add_argument("--atac-latent-h5ad", type=Path, default=None,
                    help="same, for --atac")
    b2.add_argument("--obs-tsv-id-col", default=None,
                    help="column of --obs-tsv holding the ATAC cell name "
                         "(default: the first column)")
    b2.add_argument("--obs-tsv-exact", action="store_true",
                    help="require the --obs-tsv cell names to be EXACTLY the ATAC "
                         "obs_names (no extra, no missing, no duplicate rows)")
    b2.add_argument("--group-key-atac", default=None,
                    help="ATAC obs column holding the group label (default: "
                         "--group-key). The paired object's obs column is always "
                         "named --group-key.")
    b2.add_argument("--rna-qc-key", default=None,
                    help="RNA obs column of a QC call; only cells equal to "
                         "--rna-qc-pass are grouped (explicit filter), and the run "
                         "STOPS if any other cell carries a --group-key label")
    b2.add_argument("--rna-qc-pass", default=None)
    b2.add_argument("--donor-key-rna", default=None,
                    help="RNA obs column recorded per cell in the membership map "
                         "and donor composition (descriptive; never a filter)")
    b2.add_argument("--donor-key-atac", default=None, help="same, for ATAC")
    b2.add_argument("--membership-dir", type=Path, default=None,
                    help="write membership_{rna,atac}.tsv.gz and "
                         "metacell_donor_composition_{rna,atac}.tsv here, then "
                         "re-aggregate --selfcheck-per-group random metacells per "
                         "group FROM THOSE FILES and require exact equality with "
                         "the rows of the written --out")
    b2.add_argument("--selfcheck-per-group", type=int, default=3)
    b2.add_argument("--group-flags", type=Path, default=None,
                    help="TSV keyed by its first column = group label; its other "
                         "columns are added to the diagnostics CSV as flags "
                         "(prefixed by --group-flags-prefix). Never a filter.")
    b2.add_argument("--group-flags-prefix", default="granja_")
    b2.add_argument("--expect-groups", type=int, default=None,
                    help="gate: stop (exit 3) unless exactly this many groups are kept")
    b2.add_argument("--expect-metacells", type=int, default=None,
                    help="gate: stop (exit 3) unless exactly this many metacells are planned")
    # -- AML additions (SPEC_aml_scenicplus.md; config/aml.env) ---------------
    am = ap.add_argument_group("AML additions (all optional; absent = build-2 behaviour)")
    am.add_argument("--exclude-obs-values", action="append", default=[],
                    metavar="KEY=V1,V2",
                    help="drop cells whose obs[KEY] is one of these values, in BOTH "
                         "modalities, BEFORE grouping (A3). Repeatable. A value that "
                         "matches no cell is an ERROR, so a typo cannot quietly "
                         "exclude nothing.")
    am.add_argument("--expect-cells-rna", type=int, default=None,
                    help="gate: in-scope RNA cells after exclusions (exit 3 on mismatch)")
    am.add_argument("--expect-cells-atac", type=int, default=None,
                    help="gate: in-scope ATAC cells after exclusions")
    am.add_argument("--cap-rule", choices=["none", "median"], default="none",
                    help="A4. 'median' caps every group at the MEDIAN of the per-group "
                         "metacell counts, keeping the FIRST <cap> anchors of the "
                         "maximin order. The cap is computed from this job's own counts "
                         "and reported; it is never supplied. (default: none)")
    am.add_argument("--expect-cap", type=int, default=None,
                    help="gate: the computed cap must equal this")
    am.add_argument("--planned-metacells-uncapped", type=int, default=None)
    am.add_argument("--planned-metacells-capped", type=int, default=None)
    am.add_argument("--planned-groups-at-cap", type=int, default=None)
    am.add_argument("--membership-obs", action="append", default=[], metavar="KEY",
                    help="obs column copied into BOTH membership files as an extra "
                         "column; must exist in both modalities. Repeatable.")
    am.add_argument("--purity-out", type=Path, default=None,
                    help="write the per-metacell label purity table here (A2; reporting only)")
    am.add_argument("--purity-rna-key", default=None)
    am.add_argument("--purity-rna-qc-key", default=None,
                    help="restricts the PURITY table only -- NOT which cells are paired")
    am.add_argument("--purity-rna-qc-pass", default=None)
    am.add_argument("--purity-atac-key", default=None)
    am.add_argument("--purity-crosswalk", type=Path, default=None)
    am.add_argument("--rna-var-names-from", default=None, metavar="COLUMN",
                    help="set the paired object's RNA gene names from this var "
                         "column instead of the var index (AML: gene_name_v44). "
                         "The index is kept as var 'gene_id', so the Ensembl ID is "
                         "never lost. STOPS if the column is self-named (the broken "
                         "'gene_name'), has blanks, or is not 1:1 -- a silent "
                         "collapse here would build a near-empty SCENIC+ search "
                         "space that still produces output.")
    am.add_argument("--drop-dup-var-columns", action="store_true",
                    help="drop duplicate-named var columns (keep the first) and any "
                         "self-named column, in both modalities")
    am.add_argument("--purity-rna-side", default="bmm_broad")
    am.add_argument("--purity-atac-side", default="granja")

    args = ap.parse_args()

    # -- validate paths BEFORE importing or reading anything -----------------
    # An unset shell variable makes "$REF/rna.h5ad" expand to "/rna.h5ad", which
    # otherwise surfaces as an h5py traceback 20 frames deep. Catch it here and
    # name the likely cause.
    bad = []
    inputs = (("--rna", args.rna), ("--atac", args.atac),
              ("--obs-tsv", args.obs_tsv), ("--obs-tsv-rna", args.obs_tsv_rna),
              ("--rna-latent-h5ad", args.rna_latent_h5ad),
              ("--atac-latent-h5ad", args.atac_latent_h5ad),
              ("--group-flags", args.group_flags))
    for flag, p in inputs:
        if p is None:
            continue
        if not p.exists():
            hint = ""
            # A path whose parent is the filesystem root is almost always an
            # empty variable: "$REF/atac.h5ad" with REF unset.
            if p.parent == Path("/"):
                hint = ("  <-- parent is '/', so an environment variable in this "
                        "path was EMPTY. Did you `export REF=...` in this shell? "
                        "Login shells do not inherit it from a previous session.")
            bad.append(f"  {flag} {p}{hint}")
    if bad:
        sys.exit("ERROR: input file(s) not found:\n" + "\n".join(bad) +
                 "\n\nNothing was read. Fix the paths and re-run; --dry-run is "
                 "free.")

    # -- sha256 pins, BEFORE any read (build 2, S1) ---------------------------
    pins = {}
    for spec in args.pin:
        path, sep, want = spec.rpartition("=")
        if not sep or len(want) != 64 or any(c not in "0123456789abcdef" for c in want):
            sys.exit(f"ERROR: --pin wants PATH=<64 hex sha256>, got {spec!r}")
        pins[Path(path).resolve()] = want
    used = {Path(p).resolve(): f for f, p in inputs if p is not None}
    if args.require_pins:
        unpinned = [f"{used[p]} {p}" for p in used if p not in pins]
        if unpinned:
            sys.exit("ERROR: --require-pins: unpinned input(s):\n  " + "\n  ".join(unpinned))
    stray = [str(p) for p in pins if p not in used]
    if stray:
        sys.exit("ERROR: --pin names file(s) that are not inputs of this run:\n  "
                 + "\n  ".join(stray))
    input_sha256 = {}
    for p, want in pins.items():
        got = _sha256(p)
        if got != want:
            sys.exit(f"ERROR: sha256 MISMATCH {p}\n  got    {got}\n  pinned {want}\n"
                     "Nothing was read.")
        input_sha256[str(p)] = got
        _log(f"sha256 OK {got[:16]} {p}")

    import anndata
    import mudata
    import pandas as pd

    rng = np.random.default_rng(args.seed)
    k_r = args.cells_per_metacell
    k_a = args.cells_per_metacell_atac or k_r

    _log(f"reading {args.rna} (backed)")
    rna = anndata.read_h5ad(args.rna)
    _log(f"reading {args.atac} (backed)")
    atac = anndata.read_h5ad(args.atac)

    # -- sidecar metadata, merged BEFORE the group-key check ------------------
    for nm, ad_, tsv in (("RNA", rna, args.obs_tsv_rna),
                         ("ATAC", atac, args.obs_tsv)):
        if tsv is None:
            continue
        if not tsv.exists():
            sys.exit(f"ERROR: --obs-tsv{'-rna' if nm == 'RNA' else ''} "
                     f"{tsv} does not exist")
        _log(f"merging {nm} metadata from {tsv}")
        if nm == "ATAC" and args.obs_tsv_id_col:
            side = pd.read_csv(tsv, sep="\t", dtype=str)
            if args.obs_tsv_id_col not in side.columns:
                sys.exit(f"ERROR: --obs-tsv-id-col {args.obs_tsv_id_col!r} not in "
                         f"{tsv.name} (columns: {list(side.columns)})")
            side = side.set_index(args.obs_tsv_id_col)
        else:
            side = pd.read_csv(tsv, sep=None, engine="python", index_col=0,
                               dtype=str)
        side.index = side.index.astype(str)
        if nm == "ATAC" and args.obs_tsv_exact:
            # Build 2 (S2): the label table must be keyed by EXACTLY the ATAC cell
            # names -- no extra, no missing, no duplicated rows.
            if not side.index.is_unique:
                sys.exit(f"ERROR: {tsv.name}: {int(side.index.duplicated().sum()):,} "
                         "duplicated cell names")
            extra = side.index.difference(ad_.obs_names)
            if len(extra) or len(side) != ad_.n_obs:
                sys.exit(f"ERROR: {tsv.name} is not keyed by exactly the ATAC "
                         f"cells: {len(side):,} rows vs {ad_.n_obs:,} cells, "
                         f"{len(extra):,} names not in atac obs_names "
                         f"(e.g. {list(extra[:3])})")
            gk = args.group_key_atac or args.group_key
            if gk in side.columns and gk in ad_.obs.columns:
                sys.exit(f"ERROR: ATAC group key {gk!r} is in BOTH the atac obs and "
                         f"{tsv.name}; refusing to guess which one is meant")
        shared = ad_.obs_names.intersection(side.index)
        if len(shared) == 0:
            sys.exit(
                f"ERROR: no cell ids shared between {nm}.obs_names and {tsv}.\n"
                f"  {nm}.obs_names e.g. {list(ad_.obs_names[:3])}\n"
                f"  {tsv.name} index e.g. {list(side.index[:3])}\n"
                "These are different id spaces. Harmonise the ids -- do NOT "
                "drop the non-matching cells.")
        if len(shared) < ad_.n_obs:
            missing = ad_.n_obs - len(shared)
            sys.exit(
                f"ERROR: {missing:,} of {ad_.n_obs:,} {nm} cells are absent from "
                f"{tsv.name} ({len(shared):,} matched). Refusing to proceed on a "
                "partial merge -- silently dropping cells would bias every "
                "group. Regenerate the TSV for all cells, or subset the .h5ad "
                "deliberately.")
        new = [c for c in side.columns if c not in ad_.obs.columns]
        ad_.obs = ad_.obs.join(side.loc[ad_.obs_names, new])
        _log(f"  merged {len(new)} column(s) for all {ad_.n_obs:,} {nm} cells: "
             f"{new[:8]}{' ...' if len(new) > 8 else ''}")

    # -- separate embedding files, joined by EXACT cell name (build 2, S1) ----
    latent_source = {"RNA": f"{args.rna}:obsm[{args.latent_key}]",
                     "ATAC": f"{args.atac}:obsm[{args.latent_key}]"}
    for nm, ad_, lp in (("RNA", rna, args.rna_latent_h5ad),
                        ("ATAC", atac, args.atac_latent_h5ad)):
        if lp is None:
            continue
        if args.latent_key in ad_.obsm:
            sys.exit(f"ERROR: {nm} counts already carry obsm['{args.latent_key}'] "
                     f"AND --{nm.lower()}-latent-h5ad was given; refusing to guess "
                     "which embedding is meant")
        _log(f"reading {nm} embedding from {lp}")
        lat = anndata.read_h5ad(lp)
        if args.latent_key not in lat.obsm:
            sys.exit(f"ERROR: '{args.latent_key}' not in {lp}.obsm "
                     f"(have: {list(lat.obsm.keys())})")
        ln = pd.Index(lat.obs_names.astype(str))
        cn = pd.Index(ad_.obs_names.astype(str))
        if not ln.is_unique or not cn.is_unique:
            sys.exit(f"ERROR: duplicated {nm} cell names (embedding unique: "
                     f"{ln.is_unique}, counts unique: {cn.is_unique})")
        n_miss = int((~cn.isin(ln)).sum())
        n_extra = int((~ln.isin(cn)).sum())
        if n_miss or n_extra or len(ln) != len(cn):
            sys.exit(f"ERROR: {nm} embedding and counts are not the same cells: "
                     f"{len(cn):,} counts cells, {len(ln):,} embedding cells, "
                     f"{n_miss:,} counts cells absent from the embedding, "
                     f"{n_extra:,} embedding cells absent from the counts")
        order = ln.get_indexer(cn)
        same_order = bool((order == np.arange(len(order))).all())
        ad_.obsm[args.latent_key] = np.asarray(lat.obsm[args.latent_key])[order]
        latent_source[nm] = f"{lp}:obsm[{args.latent_key}]"
        _log(f"  {nm}: {len(cn):,} cells joined by exact name "
             f"(order already identical: {same_order}); "
             f"embedding dim {ad_.obsm[args.latent_key].shape[1]}")
        del lat

    gk_rna = args.group_key
    gk_atac = args.group_key_atac or args.group_key
    for nm, ad_, gk in (("RNA", rna, gk_rna), ("ATAC", atac, gk_atac)):
        if args.latent_key not in ad_.obsm:
            sys.exit(f"ERROR: '{args.latent_key}' not in {nm}.obsm "
                     f"(have: {list(ad_.obsm.keys())})")
        if gk not in ad_.obs.columns:
            sys.exit(f"ERROR: '{gk}' not in {nm}.obs")
    for nm, ad_, dk in (("RNA", rna, args.donor_key_rna),
                        ("ATAC", atac, args.donor_key_atac)):
        if dk is not None and dk not in ad_.obs.columns:
            sys.exit(f"ERROR: donor key '{dk}' not in {nm}.obs "
                     f"(have: {list(ad_.obs.columns)[:20]})")

    Zr = l2_normalize(np.asarray(rna.obsm[args.latent_key], dtype=np.float32))
    Za = l2_normalize(np.asarray(atac.obsm[args.latent_key], dtype=np.float32))
    if Zr.shape[1] != Za.shape[1]:
        sys.exit(f"ERROR: latent dims differ ({Zr.shape[1]} vs {Za.shape[1]})")

    # --use-raw is only meaningful when a .raw actually exists. Without this
    # check `rna.raw.X` raises AttributeError on None, 20 lines from any
    # message that would tell you why.
    if args.use_raw:
        if rna.raw is None:
            sys.exit(
                "ERROR: --use-raw was given but rna.h5ad has no .raw layer.\n"
                f"  X is {rna.X.dtype} "
                f"{'(integer -> already raw counts)' if 'int' in str(rna.X.dtype) else ''}\n"
                f"  available layers: {list(rna.layers.keys()) or 'none'}\n"
                "\n"
                "  If X is already raw counts, just drop --use-raw. If the counts\n"
                "  live in a layer, pass --rna-layer <name> instead.")
    if args.rna_layer and args.rna_layer not in rna.layers:
        sys.exit(f"ERROR: --rna-layer '{args.rna_layer}' not in rna.layers "
                 f"(have: {list(rna.layers.keys()) or 'none'})")

    X_rna = (rna.raw.X if args.use_raw else
             rna.layers[args.rna_layer] if args.rna_layer else rna.X)
    rna_var = rna.raw.var.copy() if args.use_raw else rna.var.copy()
    atac_var = atac.var.copy()
    var_record = {"rna_var_names_from": args.rna_var_names_from}
    rna_var, var_record["rna_cleaned"] = clean_var(
        rna_var, args.drop_dup_var_columns, _log)
    atac_var, var_record["atac_cleaned"] = clean_var(
        atac_var, args.drop_dup_var_columns, _log)
    if args.rna_var_names_from is not None:
        col = args.rna_var_names_from
        if col not in rna_var.columns:
            sys.exit(f"ERROR: --rna-var-names-from {col!r} not in RNA var "
                     f"(have: {list(rna_var.columns)[:14]})")
        bad = [c for _, c in self_named_columns(rna_var) if c == col]
        if bad:
            sys.exit(f"ERROR: --rna-var-names-from {col!r} is SELF-NAMED: every "
                     f"value is the literal string {col!r}. That column is a "
                     "header row broadcast into the data, not gene names. STOP.")
        newnames = rna_var[col].astype(str).str.strip()
        blank = int((newnames == "").sum() + newnames.isna().sum())
        if blank:
            sys.exit(f"ERROR: --rna-var-names-from {col!r} has {blank:,} blank "
                     "values; refusing to name genes with blanks")
        if not newnames.is_unique:
            dup = newnames[newnames.duplicated()].unique()[:5].tolist()
            sys.exit(f"ERROR: --rna-var-names-from {col!r} is not 1:1 "
                     f"({len(newnames) - newnames.nunique():,} repeats, e.g. {dup}). "
                     "Collapsing genes here would silently shrink the SCENIC+ "
                     "search space. STOP; a mapping rule is Ted's decision.")
        if "gene_id" not in rna_var.columns:
            rna_var.insert(0, "gene_id", rna_var.index.astype(str))
        rna_var.index = pd.Index(newnames.to_numpy(), name=None)
        var_record["n_renamed"] = int(len(newnames))
        _log(f"RNA gene names set from var {col!r}: {len(newnames):,} unique "
             "names; original index kept as var 'gene_id'")

    # State what is actually being aggregated -- this ends up in the h5mu
    # provenance, and "were these counts or normalized values" is the first
    # question anyone asks of a region-to-gene result.
    _src = ("rna.raw.X" if args.use_raw
            else f"rna.layers['{args.rna_layer}']" if args.rna_layer else "rna.X")
    _log(f"RNA matrix: {_src}, dtype {X_rna.dtype}")
    X_atac = atac.X
    if not sparse.issparse(X_atac):
        _log("WARNING: ATAC X is dense; this script exists to avoid that")
        X_atac = sparse.csr_matrix(X_atac)
    X_rna = sparse.csr_matrix(X_rna) if not sparse.issparse(X_rna) else X_rna.tocsr()
    X_atac = X_atac.tocsr()

    # Coerce labels to strings, but keep MISSING as missing. A bare
    # .astype(str) turns NaN into the literal string "nan", which then looks
    # like a perfectly good cell type: the unlabelled cells get pooled into a
    # junk group, metacelled, and handed to SCENIC+ as if they were a lineage.
    # Empty strings arrive the same way from a TSV with blank fields.
    MISSING = {"nan", "NaN", "NA", "None", "none", "null", "", "unassigned",
               "Unassigned", "unknown", "Unknown", "NULL", "<NA>"}

    def _labels(adata, nm, key):
        s = adata.obs[key]
        arr = s.astype(str).str.strip().to_numpy()
        bad = np.isin(arr, list(MISSING)) | s.isna().to_numpy()
        if bad.any():
            _log(f"{nm}: {bad.sum():,} of {len(arr):,} cells have no "
                 f"'{key}' label -- EXCLUDED "
                 f"(values seen: {sorted(set(arr[bad]))[:5]})")
            arr = arr.copy()
            arr[bad] = "\x00UNLABELLED"          # cannot collide with a real label
        return arr, int(bad.sum())

    gr, n_bad_r = _labels(rna, "RNA", gk_rna)
    ga, n_bad_a = _labels(atac, "ATAC", gk_atac)
    UNL = "\x00UNLABELLED"

    # -- A3 exclusions (AML): drop cells BEFORE grouping ----------------------
    # Marking a cell UNLABELLED is the established idiom here (the RNA QC filter
    # below does the same): an UNLABELLED cell joins no group, so it reaches
    # neither the anchors, the membership files nor the self-check. Doing it this
    # way leaves every row index of X untouched, so nothing downstream shifts.
    exclusions = []
    if args.exclude_obs_values:
        gr, ga = gr.copy(), ga.copy()
        for spec in args.exclude_obs_values:
            if "=" not in spec:
                sys.exit(f"ERROR: --exclude-obs-values wants KEY=V1,V2; got {spec!r}")
            key, raw = spec.split("=", 1)
            vals = [v.strip() for v in raw.split(",") if v.strip()]
            if not vals:
                sys.exit(f"ERROR: --exclude-obs-values {spec!r} lists no value")
            rec = {"key": key, "values": vals}
            for mod, ad_, arr in (("rna", rna, gr), ("atac", atac, ga)):
                if key not in ad_.obs.columns:
                    sys.exit(f"ERROR: --exclude-obs-values key {key!r} not in {mod} obs")
                col = ad_.obs[key].astype(str).str.strip().to_numpy()
                per = {v: int((col == v).sum()) for v in vals}
                missing = sorted(v for v, n in per.items() if n == 0)
                if missing:
                    sys.exit(f"ERROR: --exclude-obs-values {key}={missing} matched no "
                             f"{mod} cell. A value that excludes nothing is a typo, "
                             "not a no-op. STOP.")
                hit = np.isin(col, vals)
                arr[hit] = UNL
                rec[f"n_{mod}"] = int(hit.sum())
                rec[f"per_value_{mod}"] = per
            exclusions.append(rec)
            _log(f"A3 exclusion {key} in {vals}: RNA {rec['n_rna']:,}, "
                 f"ATAC {rec['n_atac']:,} cells marked out of scope")
    if args.expect_cells_rna is not None or args.expect_cells_atac is not None:
        n_r, n_a = int((gr != UNL).sum()), int((ga != UNL).sum())
        ok_r = args.expect_cells_rna is None or n_r == args.expect_cells_rna
        ok_a = args.expect_cells_atac is None or n_a == args.expect_cells_atac
        print(f"GATE in-scope cells {'PASS' if (ok_r and ok_a) else 'FAIL'}: "
              f"RNA {n_r:,} (expected {args.expect_cells_rna}), "
              f"ATAC {n_a:,} (expected {args.expect_cells_atac})", flush=True)
        if not (ok_r and ok_a):
            sys.exit(3)

    # -- explicit RNA QC filter (build 2, S2) ----------------------------------
    # Only --rna-qc-pass cells are grouped. A non-pass cell carrying a label means
    # the label source and the QC call disagree about which cells exist: STOP.
    qc_record = None
    if args.rna_qc_key is not None:
        if args.rna_qc_pass is None:
            sys.exit("ERROR: --rna-qc-key needs --rna-qc-pass")
        if args.rna_qc_key not in rna.obs.columns:
            sys.exit(f"ERROR: --rna-qc-key '{args.rna_qc_key}' not in RNA.obs")
        qc = rna.obs[args.rna_qc_key].astype(str).str.strip().to_numpy()
        not_pass = qc != args.rna_qc_pass
        labelled_fail = int((not_pass & (gr != UNL)).sum())
        vc = {str(k): int(v) for k, v in
              rna.obs[args.rna_qc_key].astype(str).value_counts(dropna=False).items()}
        _log(f"RNA {args.rna_qc_key}: {vc}")
        if labelled_fail:
            sys.exit(f"ERROR: {labelled_fail:,} RNA cells with {args.rna_qc_key} != "
                     f"{args.rna_qc_pass!r} carry a '{gk_rna}' label. STOP (S2): the "
                     "label source and the QC call disagree.")
        gr = gr.copy()
        gr[not_pass] = UNL
        qc_record = {"key": args.rna_qc_key, "pass": args.rna_qc_pass,
                     "counts": vc, "n_excluded": int(not_pass.sum()),
                     "n_excluded_with_label": 0}
        _log(f"RNA QC filter: {int(not_pass.sum()):,} non-{args.rna_qc_pass} cells "
             f"excluded (none carried a label)")
    groups = sorted((set(gr) & set(ga)) - {UNL})
    only_r = sorted(set(gr) - set(ga) - {UNL})
    only_a = sorted(set(ga) - set(gr) - {UNL})
    if n_bad_r or n_bad_a:
        _log(f"unlabelled cells excluded from pairing: "
             f"RNA {n_bad_r:,}, ATAC {n_bad_a:,}")
    if only_r:
        _log(f"RNA-only groups (dropped): {only_r}")
    if only_a:
        _log(f"ATAC-only groups (dropped): {only_a}")

    # ---------------------------------------------------------------------
    # PHASE 1 -- plan only. Choose anchors and metacell memberships for every
    # group WITHOUT aggregating, so the exact output shape is known before any
    # dense memory is touched. Accumulating per-group blocks and np.vstack-ing
    # them at the end would hold two full copies of the dense output at once
    # (91 GB vs 51 GB on this reference); preallocating avoids that.
    # Memberships are tiny: 25k metacells x k x 8 bytes ~ 20 MB.
    # ---------------------------------------------------------------------
    plan, names, diags, dropped = [], [], {}, []
    anchors_by_group = {}

    # -- PASS 1: sizes only. No anchors are drawn and the rng is not touched. --
    # A group's metacell count depends only on its cell counts, so every count is
    # known before any anchor exists. A4's cap is the MEDIAN of those counts, so
    # it cannot be known inside a single pass -- hence the split.
    sizes = []
    for g in groups:
        ir = np.flatnonzero(gr == g)
        ia = np.flatnonzero(ga == g)
        if len(ir) < args.min_cells_per_group or len(ia) < args.min_cells_per_group:
            dropped.append({"group": g, "n_rna": int(len(ir)), "n_atac": int(len(ia))})
            continue
        n_cells_eff = min(len(ir), len(ia))
        base_mc = n_cells_eff / max(k_r, k_a)
        n_mc = max(1, int(base_mc * args.oversample))
        eff_ov = args.oversample
        if args.min_metacells_per_group and n_mc < args.min_metacells_per_group:
            capped_fl = int(base_mc * args.max_oversample)
            n_mc = max(1, min(args.min_metacells_per_group, capped_fl))
            eff_ov = n_mc / max(base_mc, 1e-9)
            _log(f"group {g!r}: small population, raising oversample to "
                 f"{eff_ov:.1f}x to reach {n_mc} metacells")
        sizes.append({"group": g, "ir": ir, "ia": ia, "base_mc": base_mc,
                      "eff_ov": eff_ov, "n_mc_uncapped": n_mc})

    if not sizes:
        sys.exit("ERROR: every group was dropped; lower --min-cells-per-group")

    # -- A4 per-group cap -----------------------------------------------------
    cap = None
    cap_record = {"rule": args.cap_rule, "cap": None,
                  "n_groups": len(sizes),
                  "n_uncapped_total": int(sum(x["n_mc_uncapped"] for x in sizes))}
    if args.cap_rule == "median":
        counts = np.array([x["n_mc_uncapped"] for x in sizes], dtype=np.int64)
        cap = int(np.floor(np.median(counts)))
        cap_record["cap"] = cap
        cap_record["n_groups_reduced"] = int((counts > cap).sum())
        _log(f"A4 cap = median of {len(counts)} per-group counts = {cap:,}; "
             f"{cap_record['n_groups_reduced']} groups strictly reduced")
        if args.expect_cap is not None and cap != args.expect_cap:
            print(f"GATE cap FAIL: computed cap {cap:,} != --expect-cap "
                  f"{args.expect_cap:,}", flush=True)
            sys.exit(3)
    for x in sizes:
        x["n_mc"] = min(x["n_mc_uncapped"], cap) if cap is not None else x["n_mc_uncapped"]
        x["was_capped"] = x["n_mc"] < x["n_mc_uncapped"]
    cap_record["n_capped_total"] = int(sum(x["n_mc"] for x in sizes))
    cap_record["n_groups_at_cap"] = (int(sum(x["n_mc"] == cap for x in sizes))
                                     if cap is not None else 0)

    # -- PASS 2: anchors and memberships, in the SAME group order as build 2. --
    # One rng draw per group, in group order, exactly as before: with --cap-rule
    # none this reproduces the healthy run bit for bit. Under a cap, taking the
    # first <cap> anchors of the maximin order gives the same anchors as drawing
    # <cap> directly, because farthest-point sampling is deterministic once its
    # first point is drawn -- so a capped group keeps the SPREAD of the full run.
    for s in sizes:
        g, ir, ia = s["group"], s["ir"], s["ia"]
        n_mc, eff_ov, base_mc = s["n_mc"], s["eff_ov"], s["base_mc"]
        Zr_g, Za_g = Zr[ir], Za[ia]
        anchors = maximin_anchors(np.vstack([Zr_g, Za_g]), n_mc, rng)
        A = np.vstack([Zr_g, Za_g])[anchors]
        mem_r = knn_rows(A, Zr_g, min(k_r, len(ir)))
        mem_a = knn_rows(A, Za_g, min(k_a, len(ia)))

        plan.append((g, ir, ia, mem_r, mem_a))
        anchors_by_group[g] = anchors          # rows of vstack([Zr_g, Za_g]) (S4 is_anchor)
        names += [f"{g}_mc{i}" for i in range(A.shape[0])]

        d_r = 1.0 - (A * Zr_g[mem_r[:, 0]]).sum(1)
        d_a = 1.0 - (A * Za_g[mem_a[:, 0]]).sum(1)
        diags[g] = {"n_rna_cells": int(len(ir)), "n_atac_cells": int(len(ia)),
                    "n_metacells": int(A.shape[0]),
                    # present ONLY under a cap, so --cap-rule none leaves the
                    # healthy diagnostics byte-identical to build 2
                    **({"n_metacells_uncapped": int(s["n_mc_uncapped"]),
                        "was_capped": bool(s["was_capped"]),
                        "effective_oversample_after_cap":
                            round(float(n_mc / max(base_mc, 1e-9)), 2)}
                       if args.cap_rule != "none" else {}),
                    "effective_oversample": round(float(eff_ov), 2),
                    # Independent-observation equivalent: how many NON-overlapping
                    # metacells this population could support. Use THIS, not
                    # n_metacells, when judging how much a link is really supported.
                    "independent_metacell_equiv": int(max(1, base_mc)),
                    "mean_nn_dist_rna": float(np.mean(d_r)),
                    "mean_nn_dist_atac": float(np.mean(d_a)),
                    "median_crossmodal_gap": float(np.median(np.abs(d_r - d_a))),
                    "rna_cell_reuse_mean": float(mem_r.size / max(len(ir), 1)),
                    "atac_cell_reuse_mean": float(mem_a.size / max(len(ia), 1))}
        _log(f"group {g!r}: RNA {len(ir)}, ATAC {len(ia)} -> {A.shape[0]} metacells"
             + (f" (capped from {s['n_mc_uncapped']:,})" if s["was_capped"] else ""))

    if not plan:
        sys.exit("ERROR: every group was dropped; lower --min-cells-per-group")

    # ---------------------------------------------------------------------
    # PHASE 2 -- allocate once, fill in place.
    # ---------------------------------------------------------------------
    n_mc_total = sum(p[3].shape[0] for p in plan)
    # -- G4 gate (build 2, S3/S10): the plan must reproduce the approved arithmetic
    if args.expect_groups is not None or args.expect_metacells is not None:
        ok_g = args.expect_groups is None or len(plan) == args.expect_groups
        ok_m = args.expect_metacells is None or n_mc_total == args.expect_metacells
        print(f"GATE G4 {'PASS' if (ok_g and ok_m) else 'FAIL'}: groups kept "
              f"{len(plan)} (expected {args.expect_groups}), metacells "
              f"{n_mc_total:,} (expected {args.expect_metacells}); dropped "
              f"{[d['group'] for d in dropped]}", flush=True)
        if not (ok_g and ok_m):
            sys.exit(3)
    # -- A4 planned-vs-actual -------------------------------------------------
    # A4 and the handoff both say: the planned figures are the handoff FORMULA and
    # THIS JOB is the authority. So a divergence is not something to override
    # silently in either direction -- it stops and goes to Ted.
    _planned = [("metacells uncapped", cap_record["n_uncapped_total"],
                 args.planned_metacells_uncapped),
                ("metacells after cap", cap_record["n_capped_total"],
                 args.planned_metacells_capped),
                ("groups at cap", cap_record["n_groups_at_cap"],
                 args.planned_groups_at_cap)]
    _planned = [(nm, got, want) for nm, got, want in _planned if want is not None]
    if _planned:
        for nm, got, want in _planned:
            print(f"PLANNED {nm}: computed {got:,}, planned {want:,} -- "
                  f"{'match' if got == want else 'DIVERGES'}", flush=True)
        if any(got != want for _, got, want in _planned):
            print("GATE planned-arithmetic FAIL: this job's own arithmetic diverges "
                  "from the planned figures above. The job is the authority and the "
                  "planned figures are an estimate, so which one is right is Ted's "
                  "call, not this script's. Stopping.", flush=True)
            sys.exit(3)

    gb = n_mc_total * (X_rna.shape[1] + X_atac.shape[1]) * 4 / 1024**3
    _log(f"allocating {n_mc_total:,} x {X_rna.shape[1]:,} (RNA) and "
         f"{n_mc_total:,} x {X_atac.shape[1]:,} (ATAC) float32 = {gb:.1f} GB")
    if args.max_dense_gb and gb > args.max_dense_gb:
        sys.exit(f"ERROR: the metacell matrices need {gb:.1f} GB, above "
                 f"--max-dense-gb {args.max_dense_gb:.1f}. Lower --oversample "
                 f"(halving it roughly halves this), or raise the limit if the "
                 f"job really has the memory.")
    if args.dry_run:
        print()
        print(f"DRY RUN -- nothing aggregated, nothing written.")
        print(f"  groups kept      : {len(plan)}")
        print(f"  groups dropped   : {len(dropped)}"
              + (f" {[d['group'] for d in dropped]}" if dropped else ""))
        print(f"  metacells        : {n_mc_total:,}")
        if cap_record["cap"] is not None:
            print(f"  A4 cap           : {cap_record['cap']:,} "
                  f"(rule {cap_record['rule']}, computed from this job's counts)")
            print(f"  uncapped total   : {cap_record['n_uncapped_total']:,}")
            print(f"  groups reduced   : {cap_record['n_groups_reduced']} "
                  f"strictly reduced; {cap_record['n_groups_at_cap']} now sit AT the cap")
        if exclusions:
            for e in exclusions:
                print(f"  excluded {e['key']}={','.join(e['values'])}: "
                      f"RNA {e['n_rna']:,}, ATAC {e['n_atac']:,} cells")
        print(f"  dense output     : {gb:.1f} GB")
        sparse_gb = ((X_rna.data.nbytes + X_rna.indices.nbytes + X_rna.indptr.nbytes
                      + X_atac.data.nbytes + X_atac.indices.nbytes
                      + X_atac.indptr.nbytes) / 1024**3)
        print(f"  + sparse inputs  : {sparse_gb:.1f} GB")
        # The sparse inputs stay RESIDENT through aggregation -- aggregate_sparse
        # indexes into X_rna and X_atac on every group -- so a recommendation
        # based on the dense output alone understates the peak. On the AML cohort
        # that was 125G advised against ~142 GB actually needed (dense 82.4 +
        # sparse 59.5), which would have OOM-killed a multi-hour job. It went
        # unnoticed on healthy only because the figures were small enough that
        # the request covered the gap anyway.
        print(f"  -> request --mem at least {int((gb + sparse_gb) * 1.25 + 16)}G"
              f"   (dense {gb:.1f} + sparse {sparse_gb:.1f}, both resident)")
        print()
        if cap_record["cap"] is not None:
            print("  per group: name, rna_cells, atac_cells, metacells, "
                  "uncapped, capped?, indep_equiv")
            by_g = {x["group"]: x for x in sizes}
            for g, ir, ia, mem_r, _ in plan:
                base = min(len(ir), len(ia)) / max(k_r, k_a)
                x = by_g[g]
                print(f"    {g:<26} {len(ir):>7,} {len(ia):>7,} "
                      f"{mem_r.shape[0]:>6,} {x['n_mc_uncapped']:>8,} "
                      f"{'CAP' if x['was_capped'] else '-':>7} "
                      f"{int(max(1, base)):>6}")
        else:
            print("  per group: name, rna_cells, atac_cells, metacells, indep_equiv")
            for g, ir, ia, mem_r, _ in plan:
                base = min(len(ir), len(ia)) / max(k_r, k_a)
                print(f"    {g:<26} {len(ir):>7,} {len(ia):>7,} "
                      f"{mem_r.shape[0]:>6,} {int(max(1, base)):>6}")
        return

    M_rna = np.empty((n_mc_total, X_rna.shape[1]), dtype=np.float32)
    M_atac = np.empty((n_mc_total, X_atac.shape[1]), dtype=np.float32)
    row = 0
    for g, ir, ia, mem_r, mem_a in plan:
        n = mem_r.shape[0]
        M_rna[row:row + n] = aggregate_sparse(X_rna[ir], mem_r)
        M_atac[row:row + n] = aggregate_sparse(X_atac[ia], mem_a)
        row += n
        _log(f"aggregated {g!r} ({row:,}/{n_mc_total:,} metacells)")
    assert row == n_mc_total, (row, n_mc_total)
    _log(f"metacell matrices: RNA {M_rna.shape} "
         f"({M_rna.nbytes/1024**3:.2f} GB), ATAC {M_atac.shape} "
         f"({M_atac.nbytes/1024**3:.2f} GB)")

    obs = pd.DataFrame({"metacell": names,
                        args.group_key: [n.rsplit("_mc", 1)[0] for n in names]}
                       ).set_index("metacell")
    md = mudata.MuData({
        "scRNA": anndata.AnnData(X=M_rna, obs=obs.copy(), var=rna_var),
        "scATAC": anndata.AnnData(X=M_atac, obs=obs.copy(), var=atac_var)})
    md.uns["glue_pairing"] = {
        "method": "GLUE-latent maximin-anchored kNN metacells, RAW SPARSE aggregation",
        "imputation": "NONE -- aggregation over k cells replaces topic imputation",
        "latent_key": args.latent_key, "group_key": args.group_key,
        "cells_per_metacell_rna": k_r, "cells_per_metacell_atac": k_a,
        "seed": args.seed,
        "oversample": args.oversample,
        "min_metacells_per_group": args.min_metacells_per_group,
        "caveat": ("Metacells pair cells by GLUE-latent proximity, not by "
                   "co-measurement. Accessibility is a mean of raw counts over k "
                   "cells, NOT topic-imputed: no cross-cell smoothing beyond the "
                   "averaging itself. Region-to-gene links are manifold-level "
                   "covariation, not single-nucleus co-occurrence."),
        "oversampling_caveat": (
            "With oversample > 1 metacells SHARE cells and are not independent "
            "observations. Measured in docs/benchmark_oversample.py "
            "(docs/oversample_sweep.csv, docs/oversample_null.csv): oversampling "
            "improves true-vs-decoy link RANKING -- at k=50 and noise 2.5, AUROC "
            "0.6698 -> 0.9002 as oversample goes 1 -> 16 -- while median rho on "
            "true links stays flat (0.0471 -> 0.0472), so effect sizes are not "
            "inflated. But under a pure null the naive p<0.05 rate rises from "
            "0.056 to 0.338 and p<0.001 from 0.000 to 0.100 over the same range. "
            "Treat SCENIC+ region-to-gene p-values as ranking scores, not "
            "calibrated significance, and judge support using "
            "independent_metacell_equiv in the diagnostics rather than "
            "n_metacells.")}
    md.uns["glue_pairing"].update({
        "group_key_rna": gk_rna, "group_key_atac": gk_atac,
        "obs_group_column": args.group_key,
        "latent_source_rna": latent_source["RNA"],
        "latent_source_atac": latent_source["ATAC"],
        "rna_qc_filter": json.dumps(qc_record) if qc_record else "none",
        "exclusions": json.dumps(exclusions) if exclusions else "none",
        "cap": json.dumps(cap_record),
        "var_handling": json.dumps(var_record),
        "input_sha256": json.dumps(input_sha256)})
    if args.out.exists():
        sys.exit(f"ERROR: {args.out} exists; refusing to overwrite")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    md.write_h5mu(str(args.out))
    _log(f"wrote {args.out}: {M_rna.shape[0]} metacells, "
         f"{M_rna.shape[1]} genes x {M_atac.shape[1]} regions")

    # -- S4: persisted membership map + in-job self-check ------------------------
    membership = None
    if args.membership_dir is not None:
        del M_rna, M_atac, md                     # free ~37 GB before the check
        membership = write_membership(
            args, plan, anchors_by_group, rna, atac, X_rna, X_atac, names)
        _log(f"membership: {membership}")

    purity = None
    if args.purity_out is not None:
        purity = write_purity(args, plan, names, rna, atac)

    if args.diagnostics:
        stem = str(args.diagnostics)
        payload = {"params": {k: (str(v) if isinstance(v, Path) else v)
                              for k, v in vars(args).items()},
                   "n_metacells_total": int(n_mc_total),
                   "groups_used": list(diags.keys()),
                   "groups_dropped": dropped,
                   "groups_rna_only": only_r, "groups_atac_only": only_a,
                   "per_group": diags,
                   "group_key_rna": gk_rna, "group_key_atac": gk_atac,
                   "latent_source": latent_source,
                   "rna_qc_filter": qc_record,
                   "exclusions": exclusions,
                   "cap": cap_record,
                   "var_handling": var_record,
                   "purity": purity,
                   "input_sha256": input_sha256,
                   "membership": membership}
        with open(f"{stem}.json", "w") as fh:
            json.dump(payload, fh, indent=2, default=str)
        diag_df = pd.DataFrame([{"group": g, **d} for g, d in diags.items()])
        if args.group_flags is not None:
            # Flags beside the diagnostics (S2: Granja agreement) -- never a filter.
            fl = pd.read_csv(args.group_flags, sep="\t", dtype=str)
            key = fl.columns[0]
            fl = fl.set_index(key)
            fl.columns = [args.group_flags_prefix + c for c in fl.columns]
            missing_flags = sorted(set(diag_df["group"]) - set(fl.index))
            if missing_flags:
                _log(f"WARNING: no --group-flags row for {missing_flags}")
            diag_df = diag_df.join(fl, on="group")
        diag_df.to_csv(f"{stem}.csv", index=False)
        _log(f"wrote {stem}.json / {stem}.csv")
        for g, d in sorted(diags.items(),
                           key=lambda kv: -kv[1]["median_crossmodal_gap"])[:3]:
            _log(f"largest cross-modal gap: {g!r} "
                 f"median={d['median_crossmodal_gap']:.4f}")

    if membership is not None and not membership["selfcheck"]["pass"]:
        sys.exit("ERROR: S4 self-check FAILED -- metacells re-aggregated from the "
                 "membership files differ from the written paired object. Do not use "
                 f"{args.out}. Details: {membership['selfcheck']}")


if __name__ == "__main__":
    main()
