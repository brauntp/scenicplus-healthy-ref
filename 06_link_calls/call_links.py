#!/usr/bin/env python3
"""
06_link_calls/call_links.py -- the CALLING job of the SCENIC+ link-call stage.

It applies the six settings Ted made from the calibration run on 2026-12-24
(RESULT_scenicplus_link_calls_calibration_2026-12-24.md, section 3) and writes one
row per candidate pair. Specification: SPEC_scenicplus_link_calls_2026-12-24.md.

THE CALLS ARE RECOMPUTED FROM THE PAIRED OBJECT. Every statistic comes from
calibrate_link_calls.score(), the function the calibration job ran, with the same
seed, null pool and reference/held-out split. The calibration table is read for one
purpose only: to check that this run reproduced its columns (a gate). No call is
taken from it.

THE RULES (each a required argument; none has a default)
  Route W   at least --routew-min-patients supporting patients
            AND median per-patient Spearman > 0
            AND position of that median in the gene's reference null <= --routew-alpha
            supporting patient = its correlation exceeds its own --routew-support-quantile
            null quantile for the gene; a patient under --min-metacells gets no value
  Route B   Spearman over patient averages > 0
            AND position in the gene's reference null       <= --routeb-alpha
            AND weakest leave-one-out position              <= --routeb-loo-alpha
            AND position in the copy-number window null     <= --routeb-cn-alpha
  Only positive pairs can be called. Negative pairs are computed and stored.
  A pair with a NaN in any term of a route is not called by that route.

GATES (a miss stops the job with a non-zero exit; the table is then written as
DIVERGED_candidates_calls.tsv.gz and no result marker is written)
  1. the candidate set reproduces the approved figures (as in the calibration job)
  2. the recomputed columns equal the calibration table's (--calibration-table)
  3. the call counts equal --expect-calls-*

ANNOTATION (never a gate)
  SCENIC+ rho and importance   region_to_gene_adj.tsv of the discovery run
  eRegulon TFs and arm         --eregulon ARM=TABLE, repeatable; a pair is annotated
                               from every table that holds (Region, Gene)
  spine                        the v3.1 H3K27ac spine: the element that holds the
                               peak's centre, its patient count, and whether the
                               element reaches a TSS zone (protein-coding; any)
  largest single-patient share --patient-share-definition, see patient_share()
  distance to the nearest other called peak of the same gene (centre to centre)

PATIENT IDENTIFIERS. As in the calibration job: an arbitrary index in every output;
patient_key.DO_NOT_EXPORT.tsv stays in the run directory. The spine's `sources`
column (specimen ids) is never read.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import linkcalls_lib as L  # noqa: E402
import calibrate_link_calls as CAL  # noqa: E402

CAL.TAG = "call_links"
log, die = CAL.log, CAL.die

# calibration column -> (name in this job's table, kind)
CAL_COLUMNS = {
    "routeW_patients_evaluable": "int", "routeW_patients_positive": "int",
    "routeW_median_rho": "float", "routeW_median_null_position": "float",
    "routeW_median_promoter_controlled_rho": "float",
    "routeB_rho": "float", "routeB_null_position": "float",
    "routeB_weakest_leave_one_out_rho": "float", "routeB_leave_one_out_null_position": "float",
    "routeB_copy_number_window_position": "float", "routeB_copy_number_window_peaks": "int",
    "routeB_promoter_controlled_rho": "float",
}
CAL_TOL = 6e-6            # the calibration table is written with float_format %.5f
SHARE_DEFINITIONS = ("positive_rho_share", "supporting_metacell_share")


def get_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    R = dict(required=True)
    CAL.add_shared_args(ap)
    ap.add_argument("--routew-support-quantile", type=float, **R)
    ap.add_argument("--routew-min-patients", type=int, **R)
    ap.add_argument("--routew-alpha", type=float, **R)
    ap.add_argument("--min-metacells", type=int, **R)
    ap.add_argument("--routeb-alpha", type=float, **R)
    ap.add_argument("--routeb-loo-alpha", type=float, **R)
    ap.add_argument("--routeb-cn-alpha", type=float, **R)
    ap.add_argument("--patient-share-definition", choices=SHARE_DEFINITIONS, **R)
    ap.add_argument("--calibration-table", type=Path, **R, help="candidates_calibration.tsv.gz of the calibration job")
    ap.add_argument("--region-to-gene", type=Path, **R, help="region_to_gene_adj.tsv (target, region, importance, rho)")
    ap.add_argument("--eregulon", action="append", **R, metavar="ARM=TABLE",
                    help="eRegulon table (Region, Gene, TF, eRegulon_name) and the label of its database arm")
    ap.add_argument("--spine", type=Path, **R, help="spine.tsv (element_id, chrom, start, end, n_patients)")
    ap.add_argument("--reference-calls-table", type=Path, default=None,
                    help="candidates_calls.tsv.gz of an earlier run: every gene in both tables must have the "
                         "same pairs, statistics and calls (a gate; ruling 17, Ted 2026-12-30)")
    for k in ("spine-elements", "w-pairs", "w-genes", "b-pairs", "b-genes", "both-pairs",
              "either-pairs", "either-genes", "either-peaks"):
        ap.add_argument(f"--expect-{'calls-' if k != 'spine-elements' else ''}{k}", type=int, **R)
    return ap.parse_args()


def patient_share(Wc, supporting, n_per, definition):
    """Largest single-patient share of a pair's Route W evidence. Reported only; it gates nothing.

    positive_rho_share: over the patients with a positive correlation for the pair,
        max(rho_p) / sum(rho_p). 1/n when n patients carry it equally, 1.0 when one
        patient is the only positive one, NaN when no patient is positive. Every patient
        with a positive value enters, supporting or not, so chance-level values dilute it.
    supporting_metacell_share: over the SUPPORTING patients of the pair, the largest
        patient's metacell count / the supporting patients' metacell total (the A10
        convention: share of supporting metacells from one patient). NaN when no patient
        supports the pair."""
    if definition == "positive_rho_share":
        pos = np.where(np.isfinite(Wc) & (Wc > 0), Wc, 0.0).astype(np.float64)
    elif definition == "supporting_metacell_share":
        pos = supporting.astype(np.float64) * np.asarray(n_per, dtype=np.float64)[None, :]
    else:
        die(f"unknown --patient-share-definition {definition!r}")
    tot = pos.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(tot > 0, pos.max(1) / tot, np.nan)


def le(p, alpha):
    """p <= alpha with NaN counted as not passing."""
    with np.errstate(invalid="ignore"):
        return np.isfinite(p) & (p <= alpha)


def read_region_to_gene(path, pairs):
    """(region, gene) -> (importance, rho) for the pairs asked for. Duplicates stop the job.
    Also returns how many of the pairs are rows of the table, and how many of those rows hold a rho
    (SCENIC+ writes none for a gene that does not vary)."""
    import pandas as pd
    d = pd.read_csv(path, sep="\t", usecols=["target", "region", "importance", "rho"],
                    dtype={"target": str, "region": str})
    d = d[d.target.isin(set(g for _, g in pairs))]
    if d.duplicated(["region", "target"]).any():
        die(f"{path} repeats a (region, target) pair")
    d = d.set_index(["region", "target"])
    idx = pd.MultiIndex.from_tuples(pairs)
    got = d.reindex(idx)
    return got.importance.to_numpy(), got.rho.to_numpy(), int(idx.isin(d.index).sum()), int(got.rho.notna().sum())


def read_eregulons(specs, pairs):
    """For each pair: ';'-joined sorted TFs, eRegulon names and arm labels over every table."""
    import pandas as pd
    want = set(pairs)
    tfs, names, arms = ({k: set() for k in want} for _ in range(3))
    rows = []
    seen = set()
    for spec in specs:
        if "=" not in spec:
            die(f"--eregulon wants ARM=TABLE, got {spec!r}")
        arm, path = spec.split("=", 1)
        if not arm or not Path(path).is_file():
            die(f"--eregulon {spec!r}: empty arm label or missing table")
        seen.add(arm)
        d = pd.read_csv(path, sep="\t", usecols=["Region", "Gene", "TF", "eRegulon_name"], dtype=str)
        n_hit = 0
        for r, g, tf, nm in zip(d.Region, d.Gene, d.TF, d.eRegulon_name):
            k = (r, g)
            if k in want:
                tfs[k].add(tf); names[k].add(nm); arms[k].add(arm); n_hit += 1
        rows.append({"arm": arm, "table": path, "rows": len(d), "rows_on_candidate_pairs": n_hit})
    j = lambda m: np.array([";".join(sorted(m[k])) for k in pairs], dtype=object)  # noqa: E731
    return j(tfs), j(names), j(arms), rows


def read_spine(path, expect_n, tss):
    """Spine elements keyed for a centre lookup. The `sources` column is not read."""
    import pandas as pd
    sp = pd.read_csv(path, sep="\t", usecols=["element_id", "chrom", "start", "end", "n_patients"],
                     dtype={"element_id": str, "chrom": str})
    if len(sp) != expect_n:
        die(f"spine has {len(sp):,} elements, expected {expect_n:,}")
    if sp.element_id.duplicated().any() or (sp.end <= sp.start).any():
        die("spine has duplicate element ids or empty intervals")
    sp = sp.sort_values(["chrom", "start"], kind="stable").reset_index(drop=True)
    same = sp.chrom.to_numpy()[1:] == sp.chrom.to_numpy()[:-1]
    if (same & (sp.start.to_numpy()[1:] < sp.end.to_numpy()[:-1])).any():
        die("spine elements overlap; 'the element that holds the peak centre' would not be unique")
    c, s, e = sp.chrom.to_numpy(dtype=object), sp.start.to_numpy(np.int64), sp.end.to_numpy(np.int64)
    sp["reaches_pc"] = L.in_zone(c, s, e, tss["pc"])
    sp["reaches_any"] = L.in_zone(c, s, e, tss["any"])
    return {ch: g.reset_index(drop=True) for ch, g in sp.groupby("chrom", sort=False)}


def spine_lookup(by_chrom, chrom, centre):
    """Element holding each centre (start <= centre < end). Returns id, n_patients, two flags."""
    n = len(chrom)
    eid = np.full(n, "", dtype=object)
    npat = np.full(n, np.nan)
    rpc, rany = np.full(n, "", dtype=object), np.full(n, "", dtype=object)
    chrom = np.asarray(chrom, dtype=object)
    for ch in set(chrom.tolist()):
        g = by_chrom.get(ch)
        if g is None:
            continue
        k = np.flatnonzero(chrom == ch)
        st, en = g.start.to_numpy(np.int64), g.end.to_numpy(np.int64)
        i = np.searchsorted(st, centre[k], side="right") - 1
        ok = (i >= 0) & (centre[k] < en[np.clip(i, 0, None)])
        kk, ii = k[ok], i[ok]
        eid[kk] = g.element_id.to_numpy(dtype=object)[ii]
        npat[kk] = g.n_patients.to_numpy()[ii]
        rpc[kk] = g.reaches_pc.to_numpy()[ii]
        rany[kk] = g.reaches_any.to_numpy()[ii]
    return eid, npat, rpc, rany


def nearest_other_called(gene, centre, called):
    """Centre-to-centre distance to the nearest OTHER called peak of the same gene; NaN when
    the pair is not called or is the gene's only called pair."""
    out = np.full(len(gene), np.nan)
    idx = np.flatnonzero(called)
    by = {}
    for i in idx:
        by.setdefault(gene[i], []).append(i)
    for g, ii in by.items():
        if len(ii) < 2:
            continue
        ii = np.array(ii)
        c = centre[ii].astype(np.int64)
        o = np.argsort(c, kind="stable")
        cs = c[o]
        gap = np.diff(cs)
        d = np.minimum(np.r_[np.inf, gap], np.r_[gap, np.inf])
        out[ii[o]] = d
    return out


def write_bed(path, T, mask):
    """One line per called peak: chrom, start, end, ';'-joined genes. Sorted."""
    d = T[mask].groupby(["chrom", "start", "end"], sort=True).gene.agg(lambda x: ";".join(sorted(set(x)))).reset_index()
    d.to_csv(path, sep="\t", header=False, index=False)
    return len(d)


def main():
    a = get_args()
    import pandas as pd
    out = a.out_dir
    if not out.is_dir():
        die(f"--out-dir must exist: {out}")
    for p in (a.search_space, a.gene_list, a.gtf, a.h5mu, a.composition, a.calibration_table, a.region_to_gene, a.spine):
        if not p.is_file():
            die(f"missing input: {p}")
    kq = sorted(a.support_quantiles)
    nq = sorted(a.null_quantiles)
    alphas = [a.routew_alpha, a.routeb_alpha, a.routeb_loo_alpha, a.routeb_cn_alpha]
    if not all(0 < q < 1 for q in kq + nq + alphas + [a.routew_support_quantile]):
        die("quantiles and alphas must lie strictly between 0 and 1")
    jq = [j for j, q in enumerate(kq) if q == a.routew_support_quantile]
    if len(jq) != 1:
        die(f"--routew-support-quantile {a.routew_support_quantile:g} is not one of --support-quantiles {kq}; the "
            f"supporting-patient threshold must be one the calibration computed")
    jq = jq[0]
    if a.routew_min_patients < 1 or a.min_metacells < 0:
        die("--routew-min-patients must be at least 1 and --min-metacells at least 0")
    if a.null_pool_size % (2 * a.null_bins):
        die("--null-pool-size must be a multiple of 2 x --null-bins (equal bins, two equal halves)")
    rng = np.random.default_rng(a.seed)

    S = CAL.score(a, out, rng, kq, nq, min_metacells=a.min_metacells)
    cand, NC = S.cand, S.NC
    counted = S.n_per >= a.min_metacells
    k_support = S.c_K[:, jq].astype(np.int64)
    supporting = S.Wc > S.thr[:, jq, :].T[S.cand_g, :]          # pair x patient, as score() counted them
    if not (supporting.sum(1) == k_support).all():
        die("internal: the supporting-patient matrix does not sum to the supporting-patient count")

    # ------------------------------------------------------------------ the calls
    w = (k_support >= a.routew_min_patients) & (S.c_med > 0) & le(S.pW_med_c, a.routew_alpha)
    b = (S.b_c > 0) & le(S.pB_c, a.routeb_alpha) & le(S.pBloo_c, a.routeb_loo_alpha) & le(S.pcn_c, a.routeb_cn_alpha)
    route = np.where(w & b, "both", np.where(w, "W", np.where(b, "B", "none")))
    called = w | b
    centre = ((cand.start.to_numpy(np.int64) + cand.end.to_numpy(np.int64)) // 2)

    # ------------------------------------------------------------------ annotation
    pairs = list(zip(cand.Name, cand.Gene))
    imp, rho, n_r2g, n_rho = read_region_to_gene(a.region_to_gene, pairs)
    if n_r2g != NC:
        die(f"{a.region_to_gene} holds {n_r2g:,} of the {NC:,} candidate pairs; every candidate is a search-space "
            f"pair of the same run and should be there")
    if n_rho != NC:
        # present in the table, no rho: annotation is missing for these pairs; nothing is gated on it
        norho = cand.loc[np.isnan(rho), ["Gene", "list_symbol", "Name"]].rename(columns={"Gene": "gene", "Name": "peak"})
        norho["scenicplus_importance"] = imp[np.isnan(rho)]
        norho.to_csv(out / "pairs_without_scenicplus_rho.tsv", sep="\t", index=False)
        log(f"{NC - n_rho:,} candidate pairs are in {a.region_to_gene} without a rho ({norho.gene.nunique()} genes); "
            f"their SCENIC+ annotation is missing (pairs_without_scenicplus_rho.tsv)")
    e_tf, e_name, e_arm, e_rows = read_eregulons(a.eregulon, pairs)
    tss = L.read_tss(a.gtf)
    s_id, s_n, s_pc, s_any = spine_lookup(read_spine(a.spine, a.expect_spine_elements, tss), cand.chrom.to_numpy(), centre)

    T = pd.DataFrame({
        "gene": cand.Gene, "list_symbol": cand.list_symbol, "peak": cand.Name, "chrom": cand.chrom,
        "start": cand.start, "end": cand.end, "search_space_distance": cand.Distance,
        "route": route, "routeW_call": w, "routeB_call": b,
        "routeW_patients_supporting": k_support, "routeW_patients_evaluable": S.c_neval,
        "routeW_patients_positive": S.c_npos, "routeW_median_rho": S.c_med,
        "routeW_median_null_position": S.pW_med_c,
        "routeW_largest_single_patient_share": patient_share(S.Wc, supporting, S.n_per, a.patient_share_definition),
        "routeW_median_promoter_controlled_rho": S.cp_med,
        "routeB_rho": S.b_c, "routeB_null_position": S.pB_c,
        "routeB_weakest_leave_one_out_rho": S.loo_c, "routeB_leave_one_out_null_position": S.pBloo_c,
        "routeB_copy_number_window_position": S.pcn_c, "routeB_copy_number_window_peaks": S.cn_n[S.cand_g],
        "routeB_promoter_controlled_rho": S.b_part,
        "scenicplus_rho": rho, "scenicplus_importance": imp,
        "eregulon_tfs": e_tf, "eregulon_names": e_name, "eregulon_arms": e_arm,
        "noncoding_tss_flag": cand.noncoding_tss_flag, "noncoding_tss_genes": cand.noncoding_tss_genes,
        "spine_element_id": s_id, "spine_n_patients": s_n,
        "spine_element_reaches_protein_coding_tss_zone": s_pc, "spine_element_reaches_any_tss_zone": s_any,
        "nearest_other_called_peak_same_gene_bp": nearest_other_called(cand.Gene.to_numpy(), centre, called),
    })

    # ------------------------------------------------------------------ gate 2: the calibration's columns
    cal = pd.read_csv(a.calibration_table, sep="\t")
    rep, miss = [], []
    if len(cal) != NC or not ((cal.gene.to_numpy() == T.gene.to_numpy()) & (cal.peak.to_numpy() == T.peak.to_numpy())).all():
        miss.append("the calibration table does not list the same pairs in the same order")
        rep.append({"column": "(gene, peak) order", "kind": "key", "rows_differing": "", "largest_abs_difference": "", "status": "FAIL"})
    else:
        kcol = f"routeW_patients_above_own_null_q{a.routew_support_quantile:g}"
        cols = dict(CAL_COLUMNS)
        cols[kcol] = "int"
        for c_, kind in cols.items():
            if c_ not in cal.columns:
                miss.append(f"calibration table has no column {c_}")
                continue
            mine = (T.routeW_patients_supporting if c_ == kcol else T[c_]).to_numpy(np.float64)
            x = cal[c_].to_numpy(np.float64)
            both_nan = np.isnan(mine) & np.isnan(x)
            with np.errstate(invalid="ignore"):
                dif = np.abs(mine - x)
            badm = ~both_nan & ~(dif <= (0 if kind == "int" else CAL_TOL))
            rep.append({"column": c_, "kind": kind, "rows_differing": int(badm.sum()),
                        "largest_abs_difference": float(np.nanmax(dif)) if np.isfinite(dif).any() else 0.0,
                        "status": "PASS" if not badm.any() else "FAIL"})
            if badm.any():
                miss.append(f"{c_}: {int(badm.sum()):,} rows differ")
    pd.DataFrame(rep).to_csv(out / "calibration_reproduced.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ gate 2b: genes shared with a reference run
    if a.reference_calls_table is not None:
        rcols = dict(CAL_COLUMNS)
        rcols.update({"routeW_patients_supporting": "int", "routeW_call": "bool", "routeB_call": "bool"})
        # a call rests on a tie where a cutoff lies inside the tie band of one of its clauses
        bands = CAL.tie_bands(S)

        def at_tie(col, alpha):
            lo, hi = bands[col]
            with np.errstate(invalid="ignore"):
                return (lo <= alpha) & (alpha < hi)
        tie_w = at_tie("routeW_median_null_position", a.routew_alpha)
        tie_b = (at_tie("routeB_null_position", a.routeb_alpha)
                 | at_tie("routeB_leave_one_out_null_position", a.routeb_loo_alpha)
                 | at_tie("routeB_copy_number_window_position", a.routeb_cn_alpha))
        # only where the other clauses of the route hold can the tie decide the call
        tie_w &= (k_support >= a.routew_min_patients) & (S.c_med > 0)
        tie_b &= S.b_c > 0
        td = T.loc[tie_w | tie_b, ["gene", "list_symbol", "peak", "route", "routeW_call", "routeB_call",
                                   "routeW_median_null_position", "routeB_null_position",
                                   "routeB_leave_one_out_null_position", "routeB_copy_number_window_position"]].copy()
        td.insert(4, "routeW_cutoff_inside_a_tie_band", tie_w[tie_w | tie_b])
        td.insert(5, "routeB_cutoff_inside_a_tie_band", tie_b[tie_w | tie_b])
        for c_ in CAL.TIE_COLUMNS:
            td[c_ + "_band_low"] = bands[c_][0][tie_w | tie_b]
            td[c_ + "_band_high"] = bands[c_][1][tie_w | tie_b]
        td.to_csv(out / "tie_dependent_calls.tsv", sep="\t", index=False, float_format="%.5f")
        miss += CAL.compare_shared(T, a.reference_calls_table, rcols, out / "shared_genes_vs_reference.tsv", tol=CAL_TOL,
                                   bands=bands, tie_rows={"routeW_call": tie_w, "routeB_call": tie_b})

    # ------------------------------------------------------------------ gate 3: the call counts
    either = T.routeW_call | T.routeB_call
    got = {"w_pairs": int(w.sum()), "w_genes": int(T.gene[w].nunique()), "b_pairs": int(b.sum()),
           "b_genes": int(T.gene[b].nunique()), "both_pairs": int((w & b).sum()), "either_pairs": int(either.sum()),
           "either_genes": int(T.gene[either].nunique()), "either_peaks": int(T.peak[either].nunique())}
    rows = []
    for k_, v in got.items():
        wv = getattr(a, f"expect_calls_{k_}")
        rows.append({"quantity": k_, "value": v, "expected": wv, "status": "PASS" if v == wv else "FAIL"})
        if v != wv:
            miss.append(f"{k_}: got {v:,}, expected {wv:,}")
    extra = {"w_only_pairs": int((w & ~b).sum()), "b_only_pairs": int((b & ~w).sum()),
             "candidate_pairs": int(NC), "positive_routeW_median": int((S.c_med > 0).sum()),
             "positive_routeB_rho": int((S.b_c > 0).sum()),
             "routeB_pairs_without_copy_number_window_null": int(np.isnan(S.pcn_c).sum()),
             "called_with_noncoding_tss_flag": int((either & T.noncoding_tss_flag).sum()),
             "called_peak_centre_on_a_spine_element": int((either & (T.spine_element_id != "")).sum()),
             "called_in_an_eregulon": int((either & (T.eregulon_tfs != "")).sum()),
             "patients_counted_for_routeW": int(counted.sum())}
    rows += [{"quantity": k_, "value": v, "expected": "", "status": "reported"} for k_, v in extra.items()]
    pd.DataFrame(rows).to_csv(out / "call_counts.tsv", sep="\t", index=False)
    pd.DataFrame(e_rows).to_csv(out / "eregulon_tables.tsv", sep="\t", index=False)

    name = "candidates_calls.tsv.gz" if not miss else "DIVERGED_candidates_calls.tsv.gz"
    T.to_csv(out / name, sep="\t", index=False, float_format="%.5f")
    if miss:
        die("this run does not reproduce the calibration -- " + "; ".join(miss) + f". The table is {name}; "
            f"no result marker, no BED files. Back to Ted.")

    # ------------------------------------------------------------------ per-set BED files
    beds = {"routeW": write_bed(out / "called_peaks_routeW.bed", T, w),
            "routeB": write_bed(out / "called_peaks_routeB.bed", T, b),
            "either": write_bed(out / "called_peaks_either.bed", T, either)}

    # ------------------------------------------------------------------ the control panel (reported only)
    panel_rows = []
    if a.panel_bed != "none":
        bed = pd.read_csv(a.panel_bed, sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3],
                          names=["chrom", "start", "end", "gene"])
        for r in bed.itertuples():
            m = ((T.gene == r.gene) | (T.list_symbol == r.gene)) & (T.chrom == r.chrom) & (T.start < r.end) & (T.end > r.start)
            h = T[m]
            panel_rows.append({
                "gene": r.gene, "chrom": r.chrom, "start": r.start, "end": r.end,
                "candidate_pairs_overlapping": len(h), "called_routeW": int(h.routeW_call.sum()),
                "called_routeB": int(h.routeB_call.sum()), "recovered": bool((h.routeW_call | h.routeB_call).any()),
                "most_supporting_patients": "" if h.empty else int(h.routeW_patients_supporting.max()),
                "best_routeW_median_null_position": "" if h.empty else float(h.routeW_median_null_position.min()),
                "best_routeB_null_position": "" if h.empty else float(h.routeB_null_position.min()),
                "peaks": ";".join(h.peak)})
    pd.DataFrame(panel_rows, columns=["gene", "chrom", "start", "end", "candidate_pairs_overlapping", "called_routeW",
                                      "called_routeB", "recovered", "most_supporting_patients",
                                      "best_routeW_median_null_position", "best_routeB_null_position", "peaks"]
                 ).to_csv(out / "panel_report.tsv", sep="\t", index=False)

    res = {"marker": "LINK CALLS WRITTEN", "candidate_pairs": int(NC), **got, **extra,
           "bed_peaks": beds, "panel_bed": a.panel_bed, "panel_intervals": len(panel_rows),
           "panel_recovered": int(sum(r["recovered"] for r in panel_rows)),
           "rules": {"routeW": {"support_quantile": a.routew_support_quantile, "min_supporting_patients": a.routew_min_patients,
                                "median_positive": True, "alpha_median_vs_gene_null": a.routew_alpha,
                                "min_metacells": a.min_metacells},
                     "routeB": {"rho_positive": True, "alpha_vs_gene_null": a.routeb_alpha,
                                "alpha_leave_one_out": a.routeb_loo_alpha, "alpha_copy_number_window": a.routeb_cn_alpha}},
           "patient_share_definition": a.patient_share_definition, "seed": a.seed,
           "gene_list_mode": a.gene_list_mode,
           "null_pool_source": "drawn in this run" if a.null_pool_from is None else f"pinned, read from {a.null_pool_from}",
           "reference_calls_table": None if a.reference_calls_table is None else str(a.reference_calls_table),
           "calls_recomputed_from_the_object": True, "calibration_table_used_for": "the reproduction gate only",
           "known_limits": ["mostly blind to pairs on in 3 to 5 of the patients (ruling 6, 2026-12-24)",
                            "the cross-chromosome null predicts about one Route W call in five and one Route B call in seven",
                            "correlation cannot separate a cis enhancer from a co-regulated neighbour",
                            "the metacell floor applies to Route W only"]}
    with open(out / "CALLS_RESULT.txt", "w") as f:
        f.write("LINK CALLS WRITTEN -- recomputed from the paired object; calibration reproduced\n")
        f.write(json.dumps(res, indent=1) + "\n")
    log(f"done: Route W {got['w_pairs']:,}, Route B {got['b_pairs']:,}, both {got['both_pairs']:,}, "
        f"either {got['either_pairs']:,} pairs / {got['either_genes']} genes / {got['either_peaks']:,} peaks")


if __name__ == "__main__":
    main()
