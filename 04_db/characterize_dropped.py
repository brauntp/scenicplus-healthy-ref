#!/usr/bin/env python3
"""
Are the peaks the cisTarget database drops real regulatory elements, or noise?

WHY THIS EXISTS
---------------
peak_overlap_audit.py says WHAT FRACTION of your peaks a database can score. It
cannot say whether losing them matters. An 18.8% loss is cheap if the dropped
peaks are weak, ubiquitous, technical peaks; it is expensive if they are the
cell-type-specific distal elements an eGRN analysis exists to find.

SCREEN is a cCRE catalogue, so peaks with ZERO overlap are by definition regions
ENCODE never nominated as candidate regulatory elements. That is not evidence
they are noise -- ENCODE's cCRE set is built from a fixed panel of biosamples and
misses elements specific to cell types outside it. Bone marrow progenitor
subsets are exactly the kind of population that can fall in that gap.

So this script asks your data, not the annotation:

  1. PREVALENCE  -- in how many cells is each peak accessible? Technical peaks
     are accessible in few cells; real elements in many.
  2. STRENGTH    -- mean accessibility. Same logic, continuous.
  3. SPECIFICITY -- max-group mean / mean over groups. A cell-type-restricted
     enhancer scores high; a housekeeping promoter or a noise peak scores low.

Reading 3 is the one that bears on a custom build: if dropped peaks are MORE
cell-type-specific than kept peaks, the database is discarding the informative
tail. But every comparison this script makes is UNMATCHED, and dropped peaks
are systematically less prevalent, so an unmatched specificity effect largely
measures that confound. THIS SCRIPT THEREFORE PRINTS NO VERDICT. It writes the
per-peak table that reanalyze_dropped.py reads, and the prevalence-matched test
there is what the A6 decision rests on.

MEMORY
------
Streams the sparse matrix in row blocks and never materialises it. Peak RSS is a
few GB on a 400k-peak object regardless of cell count -- login-node safe, though
a batch job is politer for the full reference.

Usage
-----
    python 04_db/characterize_dropped.py \\
        --atac        "$REF/atac.h5ad" \\
        --per-peak    audit_screen.per_peak.csv \\
        --obs-tsv     "$LABELS" \\
        --group-key   predicted_CellType_Broad \\
        --out         dropped_characterization
"""
import argparse
import json
import sys
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
    import h5py
except ImportError as e:                                         # pragma: no cover
    sys.exit(f"ERROR: needs numpy, pandas and h5py ({e}).\n"
             f"       interpreter: {sys.executable}\n"
             "       conda activate scplus-pairing")

BLOCK = 2000


def _index_key(grp):
    k = grp.attrs.get("_index", "_index")
    return k.decode() if isinstance(k, bytes) else str(k)


def _strings(dset):
    return np.array([v.decode() if isinstance(v, bytes) else str(v)
                     for v in dset[:]])


def _read_categorical(grp, key):
    g = grp[key]
    if isinstance(g, h5py.Group) and "categories" in g:
        cats = _strings(g["categories"])
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    return _strings(g)


def stream_stats(path, groupings, n_var):
    """Per-peak sum, nonzero count, and per-group sum -- one pass, blocked.

    `groupings` is a LIST of per-cell label arrays. Every grouping is accumulated
    in the SAME pass: A6's AML addition reads specificity by cell type and again
    by patient, and a second pass over a 565,842-peak matrix to get the second
    reading would double the I/O for nothing.
    """
    with h5py.File(path, "r") as f:
        X = f["X"]
        if not isinstance(X, h5py.Group) or "indptr" not in X:
            sys.exit("ERROR: X is not CSR/CSC sparse; this script streams sparse "
                     "input only. A dense object needs a different approach.")
        enc = X.attrs.get("encoding-type", b"")
        enc = enc.decode() if isinstance(enc, bytes) else str(enc)
        if "csr" not in enc.lower():
            sys.exit(f"ERROR: X encoding is '{enc}'; expected csr_matrix "
                     "(cells x peaks). A csc object would need a column pass.")
        indptr = X["indptr"][:]
        n_obs = len(indptr) - 1
        uniqs, gcodes, gsums, gns = [], [], [], []
        for g_arr in groupings:
            u = np.unique(g_arr)
            gi = {g: i for i, g in enumerate(u)}
            code = np.array([gi[g] for g in g_arr], dtype=np.int32)
            uniqs.append(u)
            gcodes.append(code)
            gsums.append(np.zeros((len(u), n_var), dtype=np.float64))
            gns.append(np.bincount(code, minlength=len(u)).astype(np.float64))

        tot = np.zeros(n_var, dtype=np.float64)
        nz = np.zeros(n_var, dtype=np.int64)

        for i0 in range(0, n_obs, BLOCK):
            i1 = min(i0 + BLOCK, n_obs)
            lo, hi = indptr[i0], indptr[i1]
            if hi == lo:
                continue
            cols = X["indices"][lo:hi]
            vals = X["data"][lo:hi].astype(np.float64)
            rows = np.repeat(np.arange(i0, i1),
                            np.diff(indptr[i0:i1 + 1]))
            np.add.at(tot, cols, vals)
            np.add.at(nz, cols, 1)
            # per-group accumulation, one group at a time to keep it vectorised
            for code, gsum_k in zip(gcodes, gsums):
                gr = code[rows]
                for gcode_i in np.unique(gr):
                    m = gr == gcode_i
                    np.add.at(gsum_k[gcode_i], cols[m], vals[m])
            if (i0 // BLOCK) % 10 == 0:
                print(f"  ... {i1:,}/{n_obs:,} cells", flush=True)
    return tot, nz, gsums, gns, uniqs, n_obs


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atac", type=Path, required=True)
    ap.add_argument("--per-peak", type=Path, required=True,
                    help="audit_screen.per_peak.csv from peak_overlap_audit.py")
    ap.add_argument("--obs-tsv", type=Path, default=None,
                    help="sidecar labels, if the object has no group column")
    ap.add_argument("--group-key", default="predicted_CellType_Broad")
    ap.add_argument("--obs-id-col", default=None,
                    help="build 2 (S2): column of --obs-tsv holding cell names. "
                         "When given, labels are joined to the object's "
                         "obs_names BY NAME and the sidecar is used even if the "
                         "object has a column of the same name; the job stops "
                         "unless the two name sets are identical (no missing, "
                         "no extra, no duplicate cell) and no label is empty. "
                         "Without it, build-1 behaviour (row order) is kept.")
    ap.add_argument("--require-complete-audit", action="store_true",
                    help="build 2 (S5): stop unless the --per-peak region ids "
                         "and the object's var_names are the same set (build 1 "
                         "only warned and counted absent peaks as dropped).")
    ap.add_argument("--out", type=Path, required=True, help="output prefix")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--group-key-2", default=None,
                    help="A6 AML addition (Ted, 2026-12-17): a SECOND obs column "
                         "(patient_id) to read specificity by, reported beside the "
                         "cell-type reading, to show whether dropped peaks are "
                         "disproportionately patient-restricted. Must be present in "
                         "the .h5ad obs. If the two readings disagree on the verdict "
                         "the script says so and defers -- A6 sends that back to Ted.")
    args = ap.parse_args()

    for p in (args.atac, args.per_peak):
        if not p.exists():
            sys.exit(f"ERROR: missing input: {p}")

    # ---- representability flag, keyed by region id --------------------------
    pp = pd.read_csv(args.per_peak)
    cols = {c.lower(): c for c in pp.columns}
    flag_col = next((cols[k] for k in ("representable", "is_representable",
                                       "passes", "kept") if k in cols), None)
    if flag_col is None:
        sys.exit(f"ERROR: no representability column in {args.per_peak}. "
                 f"Columns: {list(pp.columns)}")
    id_col = next((cols[k] for k in ("region", "region_id", "peak", "peak_id",
                                     "name") if k in cols), None)
    if id_col is None:
        if {"chrom", "start", "end"} <= set(cols):
            pp["__id"] = (pp[cols["chrom"]].astype(str) + ":"
                          + pp[cols["start"]].astype(str) + "-"
                          + pp[cols["end"]].astype(str))
            id_col = "__id"
        else:
            sys.exit(f"ERROR: cannot key {args.per_peak} by region id. "
                     f"Columns: {list(pp.columns)}")
    flag = pp[flag_col]
    if flag.dtype == object:
        flag = flag.astype(str).str.lower().isin(("true", "yes", "1", "t"))
    rep_map = dict(zip(pp[id_col].astype(str), flag.astype(bool)))

    # ---- peaks and labels from the object ----------------------------------
    with h5py.File(args.atac, "r") as f:
        var = f["var"]
        peaks = _strings(var[_index_key(var)])
        obs = f["obs"]
        obs_names = _strings(obs[_index_key(obs)])
        groups = (_read_categorical(obs, args.group_key)
                  if args.group_key in obs and args.obs_id_col is None
                  else None)

    if args.obs_id_col is not None:
        # build 2 (S2): exact cell-name join, never positional
        if args.obs_tsv is None:
            sys.exit("ERROR: --obs-id-col needs --obs-tsv")
        side = pd.read_csv(args.obs_tsv, sep="\t",
                           dtype={args.obs_id_col: str}, keep_default_na=False)
        for c in (args.obs_id_col, args.group_key):
            if c not in side.columns:
                sys.exit(f"ERROR: '{c}' not in {args.obs_tsv} "
                         f"(columns: {list(side.columns)[:8]})")
        ids = side[args.obs_id_col].astype(str)
        if ids.duplicated().any():
            sys.exit(f"ERROR: {int(ids.duplicated().sum()):,} duplicated cell "
                     f"names in {args.obs_tsv}:{args.obs_id_col}")
        if len(set(obs_names)) != len(obs_names):
            sys.exit("ERROR: duplicated obs_names in the object")
        s_obj, s_side = set(obs_names), set(ids)
        n_miss, n_extra = len(s_obj - s_side), len(s_side - s_obj)
        if n_miss or n_extra:
            ex = sorted(s_obj - s_side)[:3] + sorted(s_side - s_obj)[:3]
            sys.exit(f"ERROR: cell names differ between {args.atac} and "
                     f"{args.obs_tsv}: {n_miss:,} object cells without a label "
                     f"row, {n_extra:,} label rows not in the object "
                     f"(e.g. {ex}). Exact name match is required (S2).")
        lab = side.set_index(ids)[args.group_key].astype(str)
        groups = lab.reindex(obs_names).to_numpy()
        empty = [g for g in groups if g.strip() == "" or g.lower() in ("nan", "na", "none")]
        if empty:
            sys.exit(f"ERROR: {len(empty):,} cells have an empty/NA "
                     f"'{args.group_key}' label in {args.obs_tsv}")
        print(f"[labels] '{args.group_key}' joined by name from {args.obs_tsv}:"
              f"{args.obs_id_col} ({len(groups):,} cells, all matched exactly, "
              f"{len(set(groups))} groups)")

    if groups is None:
        if args.obs_tsv is None:
            sys.exit(f"ERROR: '{args.group_key}' not in obs and no --obs-tsv "
                     "given. The labels live in the sidecar TSV for this "
                     "reference; pass it.")
        side = pd.read_csv(args.obs_tsv, sep="\t")
        if args.group_key not in side.columns:
            sys.exit(f"ERROR: '{args.group_key}' not in {args.obs_tsv} "
                     f"(columns: {list(side.columns)[:8]})")
        if len(side) != len(obs_names):
            sys.exit(f"ERROR: {args.obs_tsv} has {len(side):,} rows but the "
                     f"object has {len(obs_names):,} cells -- refusing to "
                     "assume positional alignment.")
        groups = side[args.group_key].astype(str).to_numpy()
        print(f"[labels] taken from {args.obs_tsv} by row order "
              f"({len(groups):,} rows match cell count)")

    if args.require_complete_audit:
        s_peaks, s_audit = set(peaks), set(rep_map)
        if len(s_peaks) != len(peaks) or s_peaks != s_audit or len(rep_map) != len(pp):
            sys.exit(f"ERROR: --require-complete-audit: {len(s_peaks - s_audit):,} "
                     f"object peaks absent from {args.per_peak}, "
                     f"{len(s_audit - s_peaks):,} audit rows not in the object, "
                     f"{len(pp) - len(rep_map):,} duplicated audit ids, "
                     f"{len(peaks) - len(s_peaks):,} duplicated var_names. The "
                     "audit must have been run on exactly this object's peaks.")
        print(f"[peaks] audit ids == object var_names ({len(peaks):,} peaks)")
    rep = np.array([rep_map.get(p, False) for p in peaks])
    missing = sum(1 for p in peaks if p not in rep_map)
    if missing:
        print(f"WARNING: {missing:,} peaks absent from the audit CSV, counted "
              f"as dropped", file=sys.stderr)
    print(f"[peaks] {len(peaks):,} total | representable {rep.sum():,} "
          f"({rep.mean():.2%}) | dropped {(~rep).sum():,}")

    groupings = [groups]
    group_names = [args.group_key]
    if args.group_key_2 is not None:
        with h5py.File(args.atac, "r") as f:
            obs2 = f["obs"]
            if args.group_key_2 not in obs2:
                sys.exit(f"ERROR: --group-key-2 '{args.group_key_2}' not in "
                         f"{args.atac} obs")
            g2 = _read_categorical(obs2, args.group_key_2)
        if len(g2) != len(groups):
            sys.exit(f"ERROR: --group-key-2 has {len(g2):,} rows, the first "
                     f"grouping has {len(groups):,}")
        groupings.append(np.asarray(g2).astype(str))
        group_names.append(args.group_key_2)
        print(f"[labels] second reading by '{args.group_key_2}': "
              f"{len(np.unique(groupings[1])):,} groups")

    # ---- one streaming pass -------------------------------------------------
    print("[scan] streaming the sparse matrix in row blocks")
    tot, nz, gsums, gns, uniqs, n_obs = stream_stats(args.atac, groupings, len(peaks))

    prevalence = nz / n_obs
    strength = tot / n_obs
    specificities = []
    for gsum_k, gn_k in zip(gsums, gns):
        gmean_k = gsum_k / gn_k[:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            overall_k = gmean_k.mean(0)
            specificities.append(np.where(overall_k > 0,
                                          gmean_k.max(0) / overall_k, np.nan))
    specificity = specificities[0]

    def summarize(mask, label):
        return dict(label=label, n=int(mask.sum()),
                    median_prevalence=float(np.median(prevalence[mask])),
                    median_strength=float(np.median(strength[mask])),
                    median_specificity=float(np.nanmedian(specificity[mask])))

    kept, drop = summarize(rep, "representable"), summarize(~rep, "dropped")
    from scipy.stats import mannwhitneyu
    res = {}
    for nm, arr in (("prevalence", prevalence), ("strength", strength),
                    ("specificity", specificity)):
        a, b = arr[rep], arr[~rep]
        ok_a, ok_b = a[np.isfinite(a)], b[np.isfinite(b)]
        u = mannwhitneyu(ok_b, ok_a, alternative="two-sided")
        # rank-biserial: >0 means dropped peaks score HIGHER
        rb = 2 * u.statistic / (len(ok_a) * len(ok_b)) - 1
        res[nm] = dict(p=float(u.pvalue), effect_dropped_higher=float(rb))

    print("\n" + "=" * 74)
    print("DROPPED-PEAK CHARACTERISATION (UNMATCHED COMPARISONS)")
    print("=" * 74)
    print(f"{'metric':<16}{'representable':>16}{'dropped':>12}"
          f"{'effect':>10}{'p':>12}")
    for nm, k, d in (("prevalence", kept["median_prevalence"],
                      drop["median_prevalence"]),
                     ("strength", kept["median_strength"],
                      drop["median_strength"]),
                     ("specificity", kept["median_specificity"],
                      drop["median_specificity"])):
        e = res[nm]["effect_dropped_higher"]
        print(f"{nm:<16}{k:>16.4f}{d:>12.4f}{e:>+10.3f}"
              f"{res[nm]['p']:>12.2e}")
    print("\neffect is rank-biserial: positive means DROPPED peaks score higher")
    print("these are UNMATCHED: dropped peaks are less prevalent, and prevalence")
    print("and specificity are coupled. The matched test is reanalyze_dropped.py.")

    # ---- A6 AML addition: the same reading, by patient ----------------------
    if len(specificities) > 1:
        spec2 = specificities[1]
        a2, b2 = spec2[rep], spec2[~rep]
        ok_a2, ok_b2 = a2[np.isfinite(a2)], b2[np.isfinite(b2)]
        u2 = mannwhitneyu(ok_b2, ok_a2, alternative="two-sided")
        rb2 = 2 * u2.statistic / (len(ok_a2) * len(ok_b2)) - 1
        res[f"specificity_by_{group_names[1]}"] = dict(
            p=float(u2.pvalue), effect_dropped_higher=float(rb2),
            median_representable=float(np.nanmedian(spec2[rep])),
            median_dropped=float(np.nanmedian(spec2[~rep])),
            n_groups=int(len(uniqs[1])))
        e1 = res["specificity"]["effect_dropped_higher"]
        print()
        print(f"{'specificity by ' + group_names[1]:<16}"
              f"{np.nanmedian(spec2[rep]):>16.4f}{np.nanmedian(spec2[~rep]):>12.4f}"
              f"{rb2:>+10.3f}{u2.pvalue:>12.2e}")
        print(f"  (by {group_names[0]}: {e1:+.3f} | by {group_names[1]}: {rb2:+.3f})")
        agree = (e1 > 0) == (rb2 > 0)
        res["specificity_readings_agree"] = bool(agree)
        if agree:
            print("  the two readings agree in direction.")
        else:
            print("  THE TWO READINGS DISAGREE IN DIRECTION. A6 does not decide this")
            print("  case: which reading governs is Ted's call. Reporting both and")
            print("  taking no verdict from the second one.")

    # NO VERDICT IS PRINTED HERE, BY DESIGN.
    #
    # Every effect above is UNMATCHED: representable and dropped peaks are
    # compared as they fall, and dropped peaks are systematically the less
    # prevalent of the two. Prevalence and specificity are coupled, so an
    # unmatched specificity effect largely measures that confound rather
    # than the thing A6 asks about. This script once printed
    # "CUSTOM DATABASE JUSTIFIED" from an unmatched +0.152 while
    # reanalyze_dropped.py, writing into the SAME output folder, printed
    # "PRECOMPUTED DATABASE IS ADEQUATE" from the prevalence-matched
    # -0.0265 -- two opposite verdicts from one run, with no way for a
    # reader of the folder to tell which governed. The matched reading is
    # the one the A6 decision rests on, so the verdict belongs to that
    # script alone and this one reports its comparisons unlabelled by any.
    print("-" * 74)
    print("NO VERDICT FROM THIS SCRIPT. Every effect above is UNMATCHED, and")
    print("dropped peaks are systematically less prevalent, so an unmatched")
    print("specificity effect largely measures that confound. The verdict on")
    print("the database comes from the prevalence-matched test in")
    print("reanalyze_dropped.py, which reads the per-peak table written below.")
    print("-" * 74)

    out = {"n_peaks": int(len(peaks)), "n_cells": int(n_obs),
           "n_groups": int(len(uniqs[0])),
           "group_keys": group_names,
           "n_groups_per_key": [int(len(u)) for u in uniqs],
           "representable": kept, "dropped": drop, "tests": res,
           "verdict": None,
           "verdict_source": "reanalyze_dropped.py (prevalence-matched); "
                             "this script reports UNMATCHED comparisons only",
           "rationale": None}
    Path(f"{args.out}.summary.json").write_text(json.dumps(out, indent=2))
    _cols = {"region": peaks, "representable": rep,
             "prevalence": prevalence, "strength": strength,
             "specificity": specificity}
    # Carry EVERY specificity reading into the per-peak table, not just the first.
    # reanalyze_dropped.py's prevalence-MATCHED test is the primary one, and it can
    # only run on a column that is here: a reading that reaches the summary but not
    # this table yields only the naive statistic, which is the one this whole
    # analysis exists to distrust.
    for _k, _sp in zip(group_names[1:], specificities[1:]):
        _cols[f"specificity_by_{_k}"] = _sp
    pd.DataFrame(_cols).to_csv(
        f"{args.out}.per_peak.csv", index=False)
    print(f"  summary : {args.out}.summary.json")
    print(f"  per-peak: {args.out}.per_peak.csv")

    if not args.no_plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            plt.rcParams.update({"font.size": 7, "axes.titlesize": 8,
                                 "axes.labelsize": 7, "legend.fontsize": 6,
                                 "xtick.labelsize": 6, "ytick.labelsize": 6})
            fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.6))
            for ax, (nm, arr, xl) in zip(axes, (
                    ("prevalence", prevalence, "fraction of cells accessible"),
                    ("strength", strength, "mean accessibility"),
                    ("specificity", specificity,
                     "max-group mean / mean over groups"))):
                a, b = arr[rep], arr[~rep]
                a, b = a[np.isfinite(a)], b[np.isfinite(b)]
                hi = np.nanpercentile(np.concatenate([a, b]), 99)
                bins = np.linspace(0, hi, 60)
                ax.hist(a, bins=bins, density=True, histtype="step", lw=1.4,
                        color="#3b7dd8", label="in database")
                ax.hist(b, bins=bins, density=True, histtype="step", lw=1.4,
                        color="#c44e52", label="dropped")
                ax.set_xlabel(xl)
                ax.set_title(nm, loc="left")
                for sp in ("top", "right"):
                    ax.spines[sp].set_visible(False)
            axes[0].set_ylabel("density")
            axes[0].legend(frameon=False)
            fig.tight_layout()
            fig.savefig(f"{args.out}.png", dpi=200)
            print(f"  figure  : {args.out}.png")
        except Exception as e:                                # pragma: no cover
            print(f"  (plot skipped: {e})")


if __name__ == "__main__":
    main()
