#!/usr/bin/env python3
"""
A10 C: patient support and within-patient correlation. REPORTING ONLY.

WHY THIS EXISTS
---------------
The eGRN is pooled over every patient's metacells (A1). A link or an eRegulon can
therefore look well supported while resting almost entirely on ONE patient, and a
pooled correlation can be high because it separates patients rather than because
it holds inside any of them. Neither is visible in the SCENIC+ output.

Two readings, both per link and (for support) per eRegulon:

  1. PATIENT SUPPORT -- how many patients contribute supporting metacells, and
     what share the largest single patient contributes. Flagged above
     --flag-share; NEVER dropped. A patient-restricted program is a target of
     this run, so the flag marks something to look at, not something to remove.

  2. WITHIN-PATIENT CORRELATION -- partial Spearman controlling for patient,
     beside the pooled Spearman. A link that holds inside patients keeps its
     correlation here; a link that only separates patients collapses toward 0.

DEFINITIONS (approved by Ted, 2026-12-17)
-----------------------------------------
A metacell SUPPORTS a link when it is above the median for BOTH ends -- the
region's accessibility and the gene's expression, each median taken across
metacells. Non-zero would not do: a metacell is a mean over ~50 cells, so almost
everything is non-zero and every patient would "support" everything. The median
rule is distribution-free, has no tuned threshold, and gives a fixed ~25%
baseline per link under independence, which is what makes the share flag
interpretable.

A metacell SUPPORTS an eRegulon when its AUC is above that eRegulon's own median
AUC across metacells -- the same rule.

WITHIN-PATIENT statistic = partial Spearman controlling for patient: ranks are
taken WITHIN each patient, centred within that patient, then correlated over the
pooled centred ranks. This matches the house statistic approved for D19 rather
than introducing a second convention. Patients with fewer than
--min-metacells-per-patient metacells do not contribute.

Usage
-----
    python 05_report/patient_support.py \\
        --h5mu ACC_GEX.h5mu --patient-key patient_id \\
        --links peak_gene_links.tsv \\
        --auc-h5mu AUCell_direct.h5mu --auc-modality Gene_based \\
        --out-prefix 06_report/patient_support
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


def _log(m):
    print(f"[patient_support] {m}", flush=True)


def _read_index(f, grp):
    idx = f[grp].attrs.get("_index", "_index")
    idx = idx.decode() if isinstance(idx, bytes) else idx
    raw = f[f"{grp}/{idx}"][:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in raw])


def within_patient_partial_spearman(x, y, pat, min_n):
    """Partial Spearman controlling for patient.

    Ranks are taken within each patient and centred there, so a difference
    BETWEEN patients cannot contribute; only covariation inside patients can.
    Returns (rho, n_patients_used, median_per_patient_rho).
    """
    import pandas as pd
    rows_rx, rows_ry, per_patient = [], [], []
    for p in np.unique(pat):
        m = pat == p
        if int(m.sum()) < min_n:
            continue
        xs, ys = x[m], y[m]
        if np.all(xs == xs[0]) or np.all(ys == ys[0]):
            continue                      # no variation inside this patient
        rx = pd.Series(xs).rank().to_numpy()
        ry = pd.Series(ys).rank().to_numpy()
        rx -= rx.mean()
        ry -= ry.mean()
        rows_rx.append(rx)
        rows_ry.append(ry)
        denom = np.sqrt((rx * rx).sum() * (ry * ry).sum())
        per_patient.append(float((rx * ry).sum() / denom) if denom > 0 else np.nan)
    if not rows_rx:
        return np.nan, 0, np.nan
    RX = np.concatenate(rows_rx)
    RY = np.concatenate(rows_ry)
    denom = np.sqrt((RX * RX).sum() * (RY * RY).sum())
    rho = float((RX * RY).sum() / denom) if denom > 0 else np.nan
    return rho, len(rows_rx), float(np.nanmedian(per_patient))


def support_stats(mask, pat, baseline):
    """(n_supporting, n_patients, top_patient, top_share, enrichment, binom_p).

    `top_share` is A10's literal quantity: the largest patient's share of the
    supporting metacells. `enrichment` divides that by the SAME patient's share
    of all metacells, which is what the share would be under no association, and
    `binom_p` is the one-sided binomial tail for that patient's count. Both are
    reported because the raw share alone is not comparable across patients of
    very different size, and at 37 patients it is diluted by the background
    support the other 36 contribute.
    """
    if not mask.any():
        return 0, 0, "NA", float("nan"), float("nan"), float("nan")
    sel = pat[mask]
    u, c = np.unique(sel, return_counts=True)
    j = int(np.argmax(c))
    top, k, n = str(u[j]), int(c[j]), int(mask.sum())
    share = k / n
    base = baseline.get(top, float("nan"))
    enr = share / base if base and base == base and base > 0 else float("nan")
    try:
        from scipy.stats import binomtest
        pv = float(binomtest(k, n, base, alternative="greater").pvalue)
    except Exception:
        pv = float("nan")
    return n, int(len(u)), top, float(share), float(enr), pv


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5mu", type=Path, required=True,
                    help="the paired object (metacells x features), for the link half")
    ap.add_argument("--patient-key", default="patient_id",
                    help="obs column of the paired object holding the patient")
    ap.add_argument("--links", type=Path, default=None,
                    help="peak-gene link table with columns target, region "
                         "(importance and rho carried through if present)")
    ap.add_argument("--auc-h5mu", type=Path, default=None,
                    help="AUCell_direct.h5mu (metacells x eRegulons)")
    ap.add_argument("--auc-modality", default="Gene_based")
    ap.add_argument("--flag-share", type=float, default=0.50,
                    help="flag when one patient contributes more than this share "
                         "of the supporting metacells (A10: flagged, NEVER dropped)")
    ap.add_argument("--min-metacells-per-patient", type=int, default=10,
                    help="a patient with fewer metacells than this does not "
                         "contribute to the within-patient statistic")
    ap.add_argument("--region-block", type=int, default=2000,
                    help="regions held in memory at once")
    ap.add_argument("--max-dense-gb", type=float, default=16.0,
                    help="refuse if the gene columns alone would exceed this")
    ap.add_argument("--out-prefix", type=Path, required=True)
    args = ap.parse_args()

    import h5py
    import pandas as pd

    if args.links is None and args.auc_h5mu is None:
        sys.exit("ERROR: nothing to do -- pass --links and/or --auc-h5mu")

    with h5py.File(args.h5mu, "r") as f:
        mc = _read_index(f, "mod/scRNA/obs")
        pcol = f[f"mod/scRNA/obs/{args.patient_key}"]
        if hasattr(pcol, "keys") and "categories" in pcol:
            cats = np.array([x.decode() if isinstance(x, bytes) else str(x)
                             for x in pcol["categories"][:]])
            pat = cats[pcol["codes"][:]]
        else:
            raw = pcol[:]
            pat = np.array([x.decode() if isinstance(x, bytes) else str(x)
                            for x in raw])
    n_mc = len(mc)
    upat, cpat = np.unique(pat, return_counts=True)
    baseline = {str(p_): float(c_) / len(pat) for p_, c_ in zip(upat, cpat)}
    _log(f"{n_mc:,} metacells, {len(upat)} patients "
         f"({cpat.min():,}-{cpat.max():,} metacells each)")
    eligible = {p for p, c in zip(upat, cpat) if c >= args.min_metacells_per_patient}
    if len(eligible) < len(upat):
        _log(f"{len(upat) - len(eligible)} patient(s) below "
             f"--min-metacells-per-patient={args.min_metacells_per_patient} "
             "will not contribute to the within-patient statistic")

    summary = {"h5mu": str(args.h5mu), "n_metacells": n_mc,
               "n_patients": int(len(upat)),
               "flag_share": args.flag_share,
               "min_metacells_per_patient": args.min_metacells_per_patient,
               "definitions": {
                   "supporting_metacell_link":
                       "above the median for BOTH the region and the gene",
                   "supporting_metacell_eregulon":
                       "AUC above that eRegulon's own median across metacells",
                   "within_patient":
                       "partial Spearman controlling for patient (ranks taken and "
                       "centred within patient, then correlated)"}}

    # ---------------- links ----------------
    if args.links is not None:
        li = pd.read_table(args.links)
        need = {"target", "region"}
        if need - set(li.columns):
            sys.exit(f"ERROR: {args.links} lacks {sorted(need - set(li.columns))}; "
                     f"found {sorted(li.columns)[:12]}")
        li["target"] = li["target"].astype(str)
        li["region"] = li["region"].astype(str)
        with h5py.File(args.h5mu, "r") as f:
            genes = _read_index(f, "mod/scRNA/var")
            regions = _read_index(f, "mod/scATAC/var")
            gpos = {g: i for i, g in enumerate(genes)}
            rpos = {r: i for i, r in enumerate(regions)}
            miss_g = sorted({g for g in li["target"].unique() if g not in gpos})
            miss_r = sorted({r for r in li["region"].unique() if r not in rpos})
            if miss_g or miss_r:
                sys.exit(f"ERROR: the link table names {len(miss_g)} genes and "
                         f"{len(miss_r)} regions absent from {args.h5mu} "
                         f"(e.g. {miss_g[:3]} {miss_r[:3]}). It does not describe "
                         "this object. Refusing to guess.")
            need_g = sorted({gpos[g] for g in li["target"].unique()})
            gb = n_mc * len(need_g) * 4 / 1024 ** 3
            if gb > args.max_dense_gb:
                sys.exit(f"ERROR: the gene columns need {gb:.1f} GB, above "
                         f"--max-dense-gb {args.max_dense_gb:.1f}")
            _log(f"{len(li):,} links | {len(need_g):,} genes ({gb:.2f} GB) | "
                 f"{len(miss_r) == 0 and len(set(li['region'])):,} regions")
            G = np.asarray(f["mod/scRNA/X"][:, need_g], dtype=np.float32)
            gcol = {gi: k for k, gi in enumerate(need_g)}
            gmed = np.median(G, axis=0)

            rows = []
            uregions = sorted({rpos[r] for r in li["region"].unique()})
            by_region = {ri: [] for ri in uregions}
            for k, (t, r) in enumerate(zip(li["target"], li["region"])):
                by_region[rpos[r]].append(k)
            for b0 in range(0, len(uregions), args.region_block):
                blk = uregions[b0:b0 + args.region_block]
                A = np.asarray(f["mod/scATAC/X"][:, blk], dtype=np.float32)
                amed = np.median(A, axis=0)
                for j, ri in enumerate(blk):
                    a = A[:, j]
                    for k in by_region[ri]:
                        gi = gpos[li["target"].iat[k]]
                        g = G[:, gcol[gi]]
                        mask = (a > amed[j]) & (g > gmed[gcol[gi]])
                        (n_sup, n_pat, top_p, top_sh,
                         top_enr, top_p_val) = support_stats(mask, pat, baseline)
                        wr, n_used, med_r = within_patient_partial_spearman(
                            a, g, pat, args.min_metacells_per_patient)
                        pooled = pd.Series(a).corr(pd.Series(g), method="spearman")
                        rows.append({
                            "target": li["target"].iat[k], "region": li["region"].iat[k],
                            "n_supporting_metacells": n_sup,
                            "n_patients_supporting": n_pat,
                            "top_patient": top_p,
                            "top_patient_share": round(top_sh, 6),
                            # A10's literal flag, unchanged.
                            "patient_dominated": bool(top_sh > args.flag_share),
                            "top_patient_baseline_share":
                                round(baseline.get(top_p, float("nan")), 6),
                            "top_patient_enrichment":
                                None if np.isnan(top_enr) else round(top_enr, 4),
                            "top_patient_binom_p":
                                None if np.isnan(top_p_val) else float(f"{top_p_val:.3e}"),
                            "rho_pooled": None if pd.isna(pooled) else round(float(pooled), 6),
                            "rho_within_patient": None if np.isnan(wr) else round(wr, 6),
                            "n_patients_in_within_stat": n_used,
                            "median_per_patient_rho":
                                None if np.isnan(med_r) else round(med_r, 6)})
                _log(f"  links: {min(b0 + args.region_block, len(uregions)):,}"
                     f"/{len(uregions):,} regions")
        out = pd.DataFrame(rows)
        for c in ("importance", "rho"):
            if c in li.columns:
                out[f"scenicplus_{c}"] = li[c].to_numpy()
        p = Path(f"{args.out_prefix}_links.tsv")
        p.parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(p, sep="\t", index=False)
        n_flag = int(out["patient_dominated"].sum())
        summary["links"] = {
            "file": str(p), "n_links": int(len(out)),
            "n_patient_dominated": n_flag,
            "frac_patient_dominated": round(n_flag / max(len(out), 1), 4),
            "median_rho_pooled": round(float(out["rho_pooled"].median(skipna=True)), 6),
            "median_rho_within_patient":
                round(float(out["rho_within_patient"].median(skipna=True)), 6)}
        _log(f"links -> {p} ({len(out):,} rows, {n_flag:,} patient-dominated, "
             f"flagged not dropped)")

    # ---------------- eRegulons ----------------
    if args.auc_h5mu is not None:
        with h5py.File(args.auc_h5mu, "r") as f:
            grp = f"mod/{args.auc_modality}"
            if grp not in f:
                sys.exit(f"ERROR: {args.auc_h5mu} has no modality "
                         f"'{args.auc_modality}' (have: {list(f['mod'])})")
            amc = _read_index(f, f"{grp}/obs")
            names = _read_index(f, f"{grp}/var")
            if list(amc) != list(mc):
                sys.exit("ERROR: the AUC object's metacells are not the paired "
                         f"object's ({len(amc):,} vs {len(mc):,}, same order "
                         "required). Refusing to align by position.")
            X = np.asarray(f[f"{grp}/X"][:], dtype=np.float32)
        med = np.median(X, axis=0)
        rows = []
        for j, nm in enumerate(names):
            mask = X[:, j] > med[j]
            (n_sup, n_pat, top_p, top_sh,
             top_enr, top_p_val) = support_stats(mask, pat, baseline)
            rows.append({"eRegulon_name": nm,
                         "n_supporting_metacells": n_sup,
                         "n_patients_supporting": n_pat,
                         "top_patient": top_p,
                         "top_patient_share": round(top_sh, 6),
                         "patient_dominated": bool(top_sh > args.flag_share),
                         "top_patient_baseline_share":
                             round(baseline.get(top_p, float("nan")), 6),
                         "top_patient_enrichment":
                             None if np.isnan(top_enr) else round(top_enr, 4),
                         "top_patient_binom_p":
                             None if np.isnan(top_p_val) else float(f"{top_p_val:.3e}")})
        out = pd.DataFrame(rows)
        p = Path(f"{args.out_prefix}_eregulons.tsv")
        p.parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(p, sep="\t", index=False)
        n_flag = int(out["patient_dominated"].sum())
        summary["eregulons"] = {"file": str(p), "n_eregulons": int(len(out)),
                                "n_patient_dominated": n_flag,
                                "modality": args.auc_modality}
        _log(f"eRegulons -> {p} ({len(out):,} rows, {n_flag:,} patient-dominated)")

    sp = Path(f"{args.out_prefix}.summary.json")
    sp.write_text(json.dumps(summary, indent=2))
    _log(f"summary -> {sp}")
    _log("NOTHING WAS FILTERED: every flag is a report (A10 C).")


if __name__ == "__main__":
    main()
