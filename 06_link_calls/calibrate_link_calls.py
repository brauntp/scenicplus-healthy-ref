#!/usr/bin/env python3
"""
06_link_calls/calibrate_link_calls.py -- the CALIBRATION job of the SCENIC+ link-call stage.

IT CALLS NOTHING AND APPLIES NO CUTOFF. It writes the numbers Ted sets k and the
cutoffs from. Specification: SPEC_scenicplus_link_calls_2026-12-24.md, rulings 1-8
and the calibration design approved in its section 7 (Ted, 2026-12-24).

WHAT IS FIXED BY THE SPECIFICATION (section 7)
  normalisation   each metacell scaled to counts per 10,000 (RNA over all genes, ATAC
                  over all peaks); a patient average is the mean of the scaled values
                  over that patient's metacells
  candidates      search-space pairs of the self-renewal genes whose peak is outside
                  every protein-coding TSS zone (linkcalls_lib.py). A list gene is
                  matched to the object by ENSEMBL GENE ID (version stripped), never by
                  symbol: the list, the GTF and the object can each carry a different
                  symbol for one gene (Ted, 2026-12-24)
  cross-chrom null  --null-pool-size peaks, fixed seed, outside protein-coding TSS
                  zones, matched to the candidate peaks' mean accessibility by decile;
                  each gene uses those on other chromosomes
  copy-number null  peaks on the gene's chromosome --cn-min-bp to --cn-max-bp from it
  synthetic control  --syn-pairs random cross-chromosome pairs; in k random patients
                  peak and gene are shifted up by a constant in every metacell
  promoter-controlled correlation  covariate = summed accessibility of the peaks
                  within +/-2.5 kb of the gene's canonical TSS; reported, never a gate
  stored          each patient's correlation for every candidate pair, and that
                  patient's null quantiles per gene

WHAT THIS SCRIPT ADDS SO THAT THE OPEN ITEMS CAN BE SET (none is adopted; each is a
column or a grid axis, and each is listed in CALIBRATION_RESULT.txt)
  * the null pool is split in two halves by decile: REFERENCE peaks define a gene's
    null distribution, HELD-OUT peaks are the 'cross-chromosome pairs' whose call
    rate is reported. Scoring null pairs against the distribution they belong to
    would return the nominal rate by construction and say nothing.
  * two equal-weight Route W summaries are computed side by side: the median and the
    mean of the per-patient Spearman correlations.
  * 'supporting patient' is tabulated as: the patient's correlation exceeds that
    patient's own null quantile for the gene, at each of --support-quantiles.
  * no minimum metacell count is applied; per-patient values and metacell counts are
    stored so that any floor can be applied afterwards.
  * leave-one-patient-out is reported as the weakest of the 37 leave-one-out Route B
    correlations and its position in the gene's reference null.
  * the gene's position for the copy-number window and for the promoter covariate is
    its Ensembl_canonical transcript TSS in the pinned GTF.

PATIENT IDENTIFIERS. Patients appear in every output as an arbitrary index
(P01..Pnn, a seeded permutation). The one file that maps index to patient id is
patient_key.DO_NOT_EXPORT.tsv; it stays in the run directory.

MEMORY. The ATAC block is read in row blocks and never whole. Two passes: the first
gets row totals, per-peak means and per-patient sums over ALL peaks; the second keeps
only the candidate, null and promoter columns.
"""
import argparse
import json
import sys
import time
import types
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import linkcalls_lib as L  # noqa: E402

T0 = time.time()
TAG = "calibrate"            # call_links.py sets this to its own name
GENE_LIST_MODES = ("versioned_ids", "v47_ids_unversioned")
REF_TOL = 6e-6               # a reference table is written with float_format %.5f
TIE_EPS = 1e-6               # two correlations closer than this are a tie (the lattice of a Spearman
#                              over 37 patient averages has steps of about 3e-5 or more)
TIE_COLUMNS = {              # null-position column -> (the candidate statistic, which null)
    "routeW_median_null_position": ("c_med", "W"),
    "routeB_null_position": ("b_c", "B"),
    "routeB_leave_one_out_null_position": ("loo_c", "B"),
    "routeB_copy_number_window_position": ("b_c", "CN"),
}
# the columns a gene shared with a reference calibration must reproduce (as call_links.CAL_COLUMNS)
REFERENCE_COLUMNS = {
    "routeW_patients_evaluable": "int", "routeW_patients_positive": "int",
    "routeW_median_rho": "float", "routeW_median_null_position": "float",
    "routeW_median_promoter_controlled_rho": "float",
    "routeB_rho": "float", "routeB_null_position": "float",
    "routeB_weakest_leave_one_out_rho": "float", "routeB_leave_one_out_null_position": "float",
    "routeB_copy_number_window_position": "float", "routeB_copy_number_window_peaks": "int",
    "routeB_promoter_controlled_rho": "float",
}


def log(m):
    print(f"[{TAG} +{time.time() - T0:7.0f}s] {m}", flush=True)


def die(m):
    sys.exit(f"ERROR [{TAG}]: {m}")


def floats(s):
    return [float(x) for x in str(s).split()]


def ints(s):
    return [int(x) for x in str(s).split()]


def add_shared_args(ap):
    """The arguments score() and build_candidates() read; call_links.py takes the same ones."""
    R = dict(required=True)
    ap.add_argument("--h5mu", type=Path, **R)
    ap.add_argument("--search-space", type=Path, **R)
    ap.add_argument("--gene-list", type=Path, **R, help="TSV with gene_id (GENCODE v47) and gene_name")
    ap.add_argument("--gtf", type=Path, **R)
    ap.add_argument("--composition", type=Path, **R,
                    help="metacell_donor_composition_rna.tsv of the pairing job (metacell, group)")
    ap.add_argument("--out-dir", type=Path, **R, help="existing, empty directory")
    ap.add_argument("--patient-key", **R)
    ap.add_argument("--cells-per-metacell", type=int, **R)
    ap.add_argument("--require-count-means", type=int, choices=[0, 1], **R)
    ap.add_argument("--cp-scale", type=float, **R)
    ap.add_argument("--seed", type=int, **R)
    ap.add_argument("--null-pool-size", type=int, **R)
    ap.add_argument("--null-bins", type=int, **R)
    ap.add_argument("--cn-min-bp", type=int, **R)
    ap.add_argument("--cn-max-bp", type=int, **R)
    ap.add_argument("--support-quantiles", type=floats, **R)
    ap.add_argument("--null-quantiles", type=floats, **R)
    ap.add_argument("--block-rows", type=int, **R)
    ap.add_argument("--panel-bed", **R, help="BED of pinned control intervals (chrom start end gene), or 'none'")
    # --- a second list (ruling 17, Ted 2026-12-30). Each is off unless given, so the
    #     invocation of 2026-12-24 is unchanged.
    ap.add_argument("--gene-list-mode", choices=GENE_LIST_MODES, default=GENE_LIST_MODES[0],
                    help="versioned_ids: gene_id as in the GTF, gene_name unique (the 2026-12-24 list). "
                         "v47_ids_unversioned: gene_id without a version, matched to the GTF record with that "
                         "id (_PAR_Y left out); everything is keyed by id and a symbol may repeat")
    ap.add_argument("--null-pool-from", type=Path, default=None,
                    help="null_pool.tsv.gz of an earlier run: its peaks, bins and halves are used and "
                         "nothing is drawn. Needs --null-pool-bins-from")
    ap.add_argument("--null-pool-bins-from", type=Path, default=None,
                    help="null_pool_bins.tsv of that run (the accessibility bin edges, for the report)")
    for k in ("metacells", "patients", "peaks", "list-genes", "search-space-rows",
              "list-pairs", "list-genes-with-rows", "candidate-pairs", "candidate-peaks"):
        ap.add_argument(f"--expect-{k}", type=int, **R)


def get_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    R = dict(required=True)
    add_shared_args(ap)
    ap.add_argument("--syn-pairs", type=int, **R)
    ap.add_argument("--syn-k", type=ints, **R)
    ap.add_argument("--syn-shift-sd", type=floats, **R)
    ap.add_argument("--alpha-grid", type=floats, **R)
    ap.add_argument("--null-sample-per-gene", type=int, **R)
    ap.add_argument("--panel-genes", **R, help="space-separated gene names")
    ap.add_argument("--per-gene-grid-max-k", type=int, default=0,
                    help="above 0: also write grid_routeW_per_gene.tsv.gz and grid_routeB_per_gene.tsv.gz, the "
                         "grids per gene (Route W: median summary, 1 to this many supporting patients), so "
                         "expected-by-chance counts can be tallied for any group of genes")
    ap.add_argument("--reference-calibration-table", type=Path, default=None,
                    help="candidates_calibration.tsv.gz of an earlier run: every gene in both tables must "
                         "have the same pairs and the same statistics (a gate)")
    ap.add_argument("--stop-after-candidates", action="store_true",
                    help="build the candidate set from the annotation, the search space and "
                         "--peaks-from, check the --expect figures, and stop (no object read)")
    ap.add_argument("--peaks-from", type=Path, default=None,
                    help="with --stop-after-candidates only: a text file of peak names standing "
                         "in for the object's ATAC var_names")
    ap.add_argument("--rna-var-from", type=Path, default=None,
                    help="with --stop-after-candidates only: TSV (name, gene_id) standing in for "
                         "the object's RNA var_names and var gene_id")
    return ap.parse_args()


# ----------------------------------------------------------------------------- candidates
def build_candidates(a, peak_names, rna_names, rna_gene_ids):
    """Everything that needs no matrix: the candidate pairs, the gene mapping, the
    promoter covariate peaks and the copy-number windows. Stops on any --expect miss."""
    import pandas as pd
    tss = L.read_tss(a.gtf)
    log(f"GTF: {sum(len(v) for v in tss['any'].values()):,} distinct TSS, "
        f"{sum(len(v) for v in tss['pc'].values()):,} protein-coding")

    idmode = a.gene_list_mode == "v47_ids_unversioned"
    gl = pd.read_csv(a.gene_list, sep="\t", dtype=str,
                     usecols=lambda c_: c_ in ("gene_id", "gene_name", "hgnc_id"))
    if not {"gene_id", "gene_name"} <= set(gl.columns):
        die("gene list needs the columns gene_id and gene_name")
    if not idmode:
        gl = gl[["gene_id", "gene_name"]]
        if gl.gene_id.duplicated().any() or gl.gene_name.duplicated().any():
            die("gene list has duplicate gene_id or gene_name")
    else:
        # ids as given (D46): each is matched to the GTF record with the same id once the
        # version is removed. Nothing is dropped or remapped; a miss stops the run.
        if gl.gene_id.isna().any() or gl.gene_id.duplicated().any():
            die("gene list has an empty or a repeated gene_id")
        if gl.gene_id.str.contains(".", regex=False).any():
            die("--gene-list-mode v47_ids_unversioned, but a gene_id carries a version")
        uidx = L.unversioned_index(tss["canonical"])
        none_ = [i for i in gl.gene_id if i not in uidx]
        if none_:
            die(f"{len(none_):,} list ids have no gene in the GTF (first: {none_[0]})")
        gl["list_gene_id"] = gl.gene_id
        gl["gene_id"] = [uidx[i] for i in gl.list_gene_id]
        notpc = [i for i, g in zip(gl.list_gene_id, gl.gene_id) if tss["canonical"][g][3] != "protein_coding"]
        if notpc:
            die(f"{len(notpc):,} list ids are not protein-coding in the GTF (first: {notpc[0]})")
        if "hgnc_id" in gl.columns:
            dif = [f"{i} (list {h}, GTF {tss['hgnc'].get(g, '')})" for i, g, h in zip(gl.list_gene_id, gl.gene_id, gl.hgnc_id)
                   if isinstance(h, str) and h and tss["hgnc"].get(g, "") and tss["hgnc"][g] != h]
            if dif:
                die(f"{len(dif):,} list ids carry another hgnc_id than the GTF: " + "; ".join(dif[:5]))
        log(f"gene list by unversioned v47 id: {len(gl):,} ids, {int(gl.gene_name.duplicated(keep=False).sum())} "
            f"rows share a symbol with another row")
    ss = pd.read_csv(a.search_space, sep="\t", usecols=["Name", "Gene", "Distance"], dtype=str)
    if ss.duplicated(["Name", "Gene"]).any():
        die("search space has duplicate (Name, Gene) rows")
    # list gene -> object name, by Ensembl gene id
    rna_names = np.asarray(rna_names, dtype=object)
    gidx = {n: i for i, n in enumerate(rna_names)}
    if len(gidx) != len(rna_names):
        die("RNA var_names are not unique")
    if rna_gene_ids is None:
        die("the object's RNA var has no gene_id column; list genes are matched by Ensembl id and nothing else")
    obj_id = np.array([L.strip_version(x) for x in rna_gene_ids], dtype=object)
    id2name = dict(zip(obj_id, rna_names))
    if len(id2name) != len(obj_id):
        die("the object's RNA gene_id values are not unique")
    name2id = dict(zip(rna_names, obj_id))
    gl["id"] = [L.strip_version(x) for x in gl.gene_id]
    if gl.id.duplicated().any():
        die("gene list repeats an Ensembl gene id once versions are stripped")
    gl["object_name"] = [id2name.get(i, "") for i in gl.id]
    clash = [f"{n} (list {i}, object {name2id[n]})" for n, i, o in zip(gl.gene_name, gl.id, gl.object_name)
             if n in name2id and name2id[n] != i]
    if clash and not idmode:
        die("a list symbol names a DIFFERENT gene in the object: " + "; ".join(clash))
    if clash:
        # by id the symbol is annotation only: the list id is matched (or not) on its own
        log(f"{len(clash):,} list symbols name another id in the object; the list ids stand (gene_mapping.tsv): "
            + "; ".join(clash[:5]))
    list_symbol = dict(zip(gl.object_name[gl.object_name != ""], gl.gene_name[gl.object_name != ""]))
    d = ss[ss.Gene.isin(set(list_symbol))].reset_index(drop=True)
    d["list_symbol"] = d.Gene.map(list_symbol)
    c, s, e = L.parse_regions(d.Name.to_numpy())
    d["chrom"], d["start"], d["end"] = c, s, e
    d["pc_zone"] = L.in_zone(c, s, e, tss["pc"])
    d["any_zone"] = L.in_zone(c, s, e, tss["any"])
    cand = d[~d.pc_zone].reset_index(drop=True)
    cand["noncoding_tss_flag"] = cand.any_zone.to_numpy()
    cand["noncoding_tss_genes"] = ""
    f = cand.noncoding_tss_flag.to_numpy()
    cand.loc[f, "noncoding_tss_genes"] = L.zone_gene_names(
        cand.chrom[f], cand.start[f], cand.end[f], tss["nc"])
    if (cand.noncoding_tss_genes[f] == "").any():
        die("a flagged peak has no non-coding gene name -- zone arithmetic is inconsistent")

    got = {"list_genes": len(gl), "search_space_rows": len(ss), "list_pairs": len(d),
           "list_genes_with_rows": d.Gene.nunique(), "candidate_pairs": len(cand),
           "candidate_peaks": cand.Name.nunique(), "candidate_genes": cand.Gene.nunique(),
           "excluded_protein_coding_zone": int(d.pc_zone.sum()),
           "kept_flagged_noncoding_only": int(cand.noncoding_tss_flag.sum()),
           "kept_outside_any_zone": int((~cand.noncoding_tss_flag).sum())}
    want = {"list_genes": a.expect_list_genes, "search_space_rows": a.expect_search_space_rows,
            "list_pairs": a.expect_list_pairs, "list_genes_with_rows": a.expect_list_genes_with_rows,
            "candidate_pairs": a.expect_candidate_pairs, "candidate_peaks": a.expect_candidate_peaks}
    rows, miss = [], []
    for k, v in got.items():
        w = want.get(k)
        rows.append({"quantity": k, "value": v, "expected": "" if w is None else w,
                     "status": "reported" if w is None else ("PASS" if v == w else "FAIL")})
        if w is not None and v != w:
            miss.append(f"{k}: got {v:,}, expected {w:,}")
    pd.DataFrame(rows).to_csv(a.out_dir / "candidate_counts.tsv", sep="\t", index=False)
    if miss:
        die("candidate set does not reproduce the approved figures -- " + "; ".join(miss))
    log(f"candidates: {len(cand):,} pairs, {cand.Name.nunique():,} peaks, {cand.Gene.nunique()} genes")

    # --- peaks of the object ---------------------------------------------------
    peak_names = np.asarray(peak_names, dtype=object)
    pidx = {n: i for i, n in enumerate(peak_names)}
    if len(pidx) != len(peak_names):
        die("ATAC var_names are not unique")
    absent = [n for n in cand.Name.unique() if n not in pidx]
    if absent:
        die(f"{len(absent):,} candidate peaks are not in the object's ATAC var_names (first: {absent[0]})")
    pc_, ps_, pe_ = L.parse_regions(peak_names)
    peak_pc = L.in_zone(pc_, ps_, pe_, tss["pc"])
    peak_centre = (ps_ + pe_) // 2

    # --- gene mapping, stated per list gene -----------------------------------------
    n_ss = d.groupby("Gene").size()
    n_c = cand.groupby("Gene").size()
    gm = []
    for gid, gn, on in zip(gl.gene_id, gl.gene_name, gl.object_name):
        can = tss["canonical"].get(gid)
        gm.append({"gene_id_v47": gid, "list_symbol": gn, "object_name": on,
                   "id_in_object": on != "", "symbol_agrees": "" if on == "" else (on == gn),
                   "canonical_tss_chrom": "" if can is None else can[0],
                   "canonical_tss0": "" if can is None else can[1],
                   "gtf_name_for_this_id": "" if can is None else can[2],
                   "search_space_rows": int(n_ss.get(on, 0)), "candidate_pairs": int(n_c.get(on, 0))})
    gm = pd.DataFrame(gm)
    if idmode:
        gm.insert(0, "list_gene_id", gl.list_gene_id.to_numpy())
    gm["used"] = gm.candidate_pairs > 0
    gm.to_csv(a.out_dir / "gene_mapping.tsv", sep="\t", index=False)
    used = gm[gm.used].reset_index(drop=True)
    if (used.canonical_tss_chrom == "").any():
        die("no Ensembl_canonical transcript in the GTF for: "
            + ", ".join(used.list_symbol[used.canonical_tss_chrom == ""]))
    log(f"gene mapping by Ensembl id: {len(used)} genes used; {int((~gm.id_in_object).sum())} list genes not in the "
        f"object; {int((gm.id_in_object & ~gm.used).sum())} in the object without candidate pairs; "
        f"{int((used.symbol_agrees == False).sum())} used under a different symbol (gene_mapping.tsv)")  # noqa: E712

    genes = used.object_name.to_numpy()
    g_of = {g: i for i, g in enumerate(genes)}
    g_chrom = used.canonical_tss_chrom.to_numpy()
    g_tss = used.canonical_tss0.to_numpy().astype(np.int64)
    cchrom = cand.groupby("Gene").chrom.agg(lambda x: ";".join(sorted(set(x))))
    wrong = [g for g in genes if cchrom[g] != g_chrom[g_of[g]]]
    if wrong:
        die("candidate peaks are not on the chromosome of the gene's canonical TSS for: " + ", ".join(wrong))

    # --- promoter covariate peaks and copy-number windows, per gene -----------------
    by_chrom = {}
    for cname in set(pc_.tolist()):
        k = np.flatnonzero(pc_ == cname)
        by_chrom[cname] = k[np.argsort(ps_[k], kind="stable")]
    cov_cols, cn_cols = [], []
    for gi in range(len(genes)):
        k = by_chrom.get(g_chrom[gi], np.empty(0, dtype=np.int64))
        t = g_tss[gi]
        cov_cols.append(k[(ps_[k] - L.FLANK <= t) & (t <= pe_[k] + L.FLANK - 1)])
        dist = np.abs(peak_centre[k] - t)
        cn_cols.append(k[(dist >= a.cn_min_bp) & (dist <= a.cn_max_bp) & ~peak_pc[k]])
    gtab = used[["gene_id_v47", "object_name", "list_symbol", "canonical_tss_chrom", "canonical_tss0",
                 "candidate_pairs"]].copy()
    gtab["n_promoter_peaks"] = [len(x) for x in cov_cols]
    gtab["n_copy_number_null_peaks"] = [len(x) for x in cn_cols]
    return dict(cand=cand, genes=genes, g_chrom=g_chrom, g_tss=g_tss, gtab=gtab,
                gene_col=np.array([gidx[g] for g in genes]),
                cand_g=np.array([g_of[g] for g in cand.Gene]),
                cand_p=np.array([pidx[n] for n in cand.Name]),
                peak_chrom=pc_, peak_start=ps_, peak_end=pe_, peak_pc=peak_pc,
                cov_cols=cov_cols, cn_cols=cn_cols, counts=got)


# ----------------------------------------------------------------------------- matrix checks
def count_mean_check(x, k, label):
    """Is x*k integer (a mean of integer counts over k cells)? Returns a report row."""
    v = np.asarray(x, dtype=np.float64).ravel()
    v = v[v != 0]
    if v.size == 0:
        return {"what": label, "n_nonzero": 0, "min": "", "max": "", "frac_noninteger_times_k": 0.0}
    y = v * k
    tol = np.maximum(1e-3, np.abs(y) * 2e-6)        # float32 mean of up to k terms
    bad = np.abs(y - np.rint(y)) > tol
    return {"what": label, "n_nonzero": int(v.size), "min": float(v.min()), "max": float(v.max()),
            "frac_noninteger_times_k": float(bad.mean())}


def dense(x):
    return x.toarray() if hasattr(x, "toarray") else np.asarray(x)


# ----------------------------------------------------------------------------- scoring (shared with call_links.py)
def pinned_null_pool(a, out, peak_names, peak_pc, is_cand, cand_peaks, peak_mean):
    """The null pool of an earlier run, read instead of drawn (ruling 17, decision 3, option B).

    A gene's null then does not depend on which other genes are on the list, so a gene on two
    lists gets the same statistics in both runs. The file is the earlier run's null_pool.tsv.gz
    and its rows are used in file order (peaks, bins, reference / held-out halves). Checked here:
    the size and the bin and half layout the arguments ask for; every peak is in the object and
    outside every protein-coding TSS zone; and the recorded mean accessibility equals this run's,
    which ties the pool to this object and this normalisation. Not required: that a pool peak is
    not a candidate peak of THIS list (it was not one of the list it was drawn for). A gene's
    null uses pool peaks on other chromosomes only, so no pair is its own null; how many pool
    peaks are candidates here, and where this list's candidate peaks fall in the pool's
    accessibility bins, are written to null_pool_bins.tsv. Returns (columns, bin, half)."""
    import pandas as pd
    if a.null_pool_bins_from is None:
        die("--null-pool-from needs --null-pool-bins-from")
    for p in (a.null_pool_from, a.null_pool_bins_from):
        if not p.is_file():
            die(f"missing input: {p}")
    d = pd.read_csv(a.null_pool_from, sep="\t", dtype={"peak": str, "half": str})
    need = {"peak", "accessibility_bin", "half", "mean_scaled_accessibility"}
    if not need <= set(d.columns):
        die(f"{a.null_pool_from} lacks columns {sorted(need - set(d.columns))}")
    if len(d) != a.null_pool_size:
        die(f"pinned null pool has {len(d):,} peaks, --null-pool-size is {a.null_pool_size:,}")
    if d.peak.duplicated().any():
        die("pinned null pool repeats a peak")
    pidx = {n: i for i, n in enumerate(np.asarray(peak_names, dtype=object))}
    absent = [n for n in d.peak if n not in pidx]
    if absent:
        die(f"{len(absent):,} pinned null peaks are not in the object's ATAC var_names (first: {absent[0]})")
    cols = np.array([pidx[n] for n in d.peak], dtype=np.int64)
    if peak_pc[cols].any():
        die("a pinned null peak overlaps a protein-coding TSS zone")
    if not set(d.half) <= {"reference", "held_out"}:
        die("pinned null pool: half must be 'reference' or 'held_out'")
    nbin = d.accessibility_bin.to_numpy(np.int64)
    half = (d.half == "held_out").to_numpy().astype(np.int64)
    per_bin = a.null_pool_size // a.null_bins
    lay = pd.crosstab(nbin, half)
    if (sorted(lay.index) != list(range(1, a.null_bins + 1)) or list(lay.columns) != [0, 1]
            or not (lay.to_numpy() == per_bin // 2).all()):
        die(f"pinned null pool is not {a.null_bins} bins of {per_bin // 2:,} reference and {per_bin // 2:,} held-out peaks")
    rec = d.mean_scaled_accessibility.to_numpy(np.float64)
    got = peak_mean[cols]
    bad = ~(np.abs(got - rec) <= 1e-9 * np.maximum(np.abs(rec), 1e-12))
    if bad.any():
        die(f"{int(bad.sum()):,} pinned null peaks do not have the mean accessibility the pool records "
            f"(largest relative difference {float(np.max(np.abs(got - rec) / np.maximum(np.abs(rec), 1e-300))):.3g}): "
            f"the pool was not made from this object under this normalisation")
    b = pd.read_csv(a.null_pool_bins_from, sep="\t")
    if list(b.bin) != list(range(1, a.null_bins + 1)) or not (b.upper.to_numpy()[:-1] == b.lower.to_numpy()[1:]).all():
        die(f"{a.null_pool_bins_from} does not list {a.null_bins} adjoining bins")
    edges = np.r_[b.lower.to_numpy(np.float64), float(b.upper.iloc[-1])]
    cm = peak_mean[cand_peaks]
    inr = (cm >= edges[0]) & (cm <= edges[-1])
    cb = np.clip(np.searchsorted(edges, cm[inr], side="right") - 1, 0, a.null_bins - 1) + 1
    pool_is_cand = is_cand[cols]
    rows = [{"bin": i + 1, "lower": edges[i], "upper": edges[i + 1],
             "candidate_peaks": int((cb == i + 1).sum()),
             "candidate_peaks_of_the_list_the_pool_was_drawn_for": int(b.candidate_peaks.iloc[i]),
             "pool_peaks": int((nbin == i + 1).sum()),
             "pool_peaks_that_are_candidate_peaks_of_this_list": int((pool_is_cand & (nbin == i + 1)).sum())}
            for i in range(a.null_bins)]
    rows.append({"bin": "below_the_pool_range", "lower": "", "upper": edges[0],
                 "candidate_peaks": int((cm < edges[0]).sum()),
                 "candidate_peaks_of_the_list_the_pool_was_drawn_for": 0, "pool_peaks": 0,
                 "pool_peaks_that_are_candidate_peaks_of_this_list": 0})
    rows.append({"bin": "above_the_pool_range", "lower": edges[-1], "upper": "",
                 "candidate_peaks": int((cm > edges[-1]).sum()),
                 "candidate_peaks_of_the_list_the_pool_was_drawn_for": 0, "pool_peaks": 0,
                 "pool_peaks_that_are_candidate_peaks_of_this_list": 0})
    pd.DataFrame(rows).to_csv(out / "null_pool_bins.tsv", sep="\t", index=False)
    log(f"null pool PINNED from {a.null_pool_from}: {len(cols):,} peaks, {int(pool_is_cand.sum()):,} of them "
        f"candidate peaks of this list; {int((~inr).sum()):,} of {len(cm):,} candidate peaks outside its accessibility range")
    return cols, nbin, half


def tie_bands(S, eps=TIE_EPS):
    """{null-position column: (low, high)} per candidate pair: the position when every reference
    null within eps of the observed value is counted as below it (low) or as at-or-above it
    (high). The position score() reports lies in [low, high]; where low < high it rests on how
    a tie fell in floating point. Used by the shared-gene gates only; nothing is called from it."""
    out = {c: (np.full(S.NC, np.nan), np.full(S.NC, np.nan)) for c in TIE_COLUMNS}
    for gi in range(S.NG):
        m = S.cand_g == gi
        refs = {"CN": S.cn_null_sorted[gi]}
        for k, M in (("W", S.n_med), ("B", S.Bn)):
            r = M[gi, S.is_ref]
            refs[k] = np.sort(r[np.isfinite(r)])
        for c, (stat, which) in TIE_COLUMNS.items():
            obs, ref = np.asarray(getattr(S, stat)[m], dtype=np.float64), refs[which]
            n = len(ref)
            if n == 0:
                continue
            lo = (1.0 + n - np.searchsorted(ref, obs + eps, side="right")) / (1.0 + n)
            hi = (1.0 + n - np.searchsorted(ref, obs - eps, side="left")) / (1.0 + n)
            out[c][0][m] = np.where(np.isnan(obs), np.nan, lo)
            out[c][1][m] = np.where(np.isnan(obs), np.nan, hi)
    return out


def compare_shared(T, ref_path, columns, report_path, tol=REF_TOL, bands=None, tie_rows=None):
    """Genes in both T and a reference table (an earlier run's candidate table) must have the
    same pairs and, within tol, the same values in `columns` ({name: 'int' | 'float' | 'bool'}).
    bands ({column: (low, high)}, rows as T): a value also agrees when the REFERENCE value lies
    inside this run's tie band. tie_rows ({column: bool mask}, rows as T): rows where a
    difference in that column is the fall of a tie; they are counted and are not a miss.
    Writes the report and returns the list of misses (empty = reproduced)."""
    import pandas as pd
    ref = pd.read_csv(ref_path, sep="\t")
    shared = sorted(set(T.gene) & set(ref.gene))
    rep, miss = [], []
    a_ = T.assign(_row=np.arange(len(T)))[T.gene.isin(shared).to_numpy()]
    b_ = ref[ref.gene.isin(shared)]
    bands, tie_rows = bands or {}, tie_rows or {}
    ka, kb = set(zip(a_.gene, a_.peak)), set(zip(b_.gene, b_.peak))
    st = "PASS" if (shared and ka == kb) else "FAIL"
    rep.append({"column": "(genes in both tables)", "kind": "count", "rows_compared": len(shared),
                "rows_differing": "", "rows_agreeing_only_within_the_tie_band": "",
                "largest_abs_difference": "", "status": "PASS" if shared else "FAIL"})
    rep.append({"column": "(gene, peak) pairs of those genes", "kind": "key", "rows_compared": len(ka | kb),
                "rows_differing": len(ka ^ kb), "rows_agreeing_only_within_the_tie_band": "",
                "largest_abs_difference": "", "status": st})
    if not shared:
        miss.append("no gene is in both this run and the reference table")
    elif ka != kb:
        miss.append(f"candidate pairs of the shared genes differ: {len(ka - kb):,} only here, {len(kb - ka):,} only in the reference")
    m = a_.merge(b_, on=["gene", "peak"], suffixes=("", "__ref"))
    for c_, kind in columns.items():
        if c_ not in T.columns or c_ not in ref.columns:
            miss.append(f"column {c_} is not in both tables")
            rep.append({"column": c_, "kind": kind, "rows_compared": 0, "rows_differing": "",
                        "rows_agreeing_only_within_the_tie_band": "", "largest_abs_difference": "", "status": "FAIL"})
            continue
        x = m[c_].to_numpy(np.float64)
        y = m[c_ + "__ref"].to_numpy(np.float64)
        both_nan = np.isnan(x) & np.isnan(y)
        with np.errstate(invalid="ignore"):
            dif = np.abs(x - y)
        badm = ~both_nan & ~(dif <= (tol if kind == "float" else 0))
        tied = np.zeros(len(m), dtype=bool)
        rows_ = m._row.to_numpy()
        if c_ in bands:
            lo, hi = bands[c_][0][rows_], bands[c_][1][rows_]
            with np.errstate(invalid="ignore"):
                tied = badm & (y >= lo - tol) & (y <= hi + tol)
        elif c_ in tie_rows:
            tied = badm & np.asarray(tie_rows[c_], dtype=bool)[rows_]
        badm &= ~tied
        rep.append({"column": c_, "kind": kind, "rows_compared": len(m), "rows_differing": int(badm.sum()),
                    "rows_agreeing_only_within_the_tie_band": int(tied.sum()),
                    "largest_abs_difference": float(np.nanmax(dif)) if np.isfinite(dif).any() else 0.0,
                    "status": "PASS" if not badm.any() else "FAIL"})
        if badm.any():
            miss.append(f"{c_}: {int(badm.sum()):,} of {len(m):,} shared rows differ")
    pd.DataFrame(rep).to_csv(report_path, sep="\t", index=False)
    log(f"reference check against {ref_path}: {len(shared):,} shared genes, {len(m):,} shared pairs, "
        f"{'reproduced' if not miss else 'NOT reproduced'}")
    return miss


def score(a, out, rng, kq, nq, after_route_w=None, min_metacells=0):
    """Read the paired object and compute every statistic of both routes for the candidate
    pairs and for the null pool. Shared by the calibration job and by call_links.py, so that
    the calls are computed by the code the cutoffs were set from. It applies no cutoff.

    rng is drawn from in a fixed order: the patient index, then the null pool. Anything the
    caller draws afterwards comes later in the same stream.
    after_route_w(namespace), if given, runs while the per-patient null matrix is still held.
    min_metacells: a patient with fewer metacells gets no Route W value (NaN for every pair
    and every null peak, so it is neither evaluable nor supporting). 0 = every patient counts.
    Route B is not affected by it. Returns a namespace of the arrays computed here.
    """
    import pandas as pd
    for p in (a.h5mu, a.composition):
        if not p.is_file():
            die(f"missing input: {p}")
    import mudata
    log(f"opening {a.h5mu} (backed)")
    md = mudata.read(str(a.h5mu), backed="r")
    if not {"scRNA", "scATAC"} <= set(md.mod):
        die(f"expected modalities scRNA and scATAC, found {list(md.mod)}")
    Rm, Am = md["scRNA"], md["scATAC"]
    if list(Rm.obs_names) != list(Am.obs_names):
        die("scRNA and scATAC obs_names differ")
    n_mc, n_peaks = Am.shape
    for what, got_, want_ in (("metacells", n_mc, a.expect_metacells), ("peaks", n_peaks, a.expect_peaks)):
        if got_ != want_:
            die(f"object has {got_:,} {what}, expected {want_:,}")
    for mod, name in ((Rm, "scRNA"), (Am, "scATAC")):
        if a.patient_key not in mod.obs.columns:
            die(f"{name}.obs has no column {a.patient_key!r} (have: {list(mod.obs.columns)})")
    pat = Rm.obs[a.patient_key].astype(str).to_numpy()
    if not (pat == Am.obs[a.patient_key].astype(str).to_numpy()).all():
        die("patient column differs between scRNA and scATAC")
    comp = pd.read_csv(a.composition, sep="\t", usecols=["metacell", "group", "n_donors"], dtype=str)
    comp = comp.set_index("metacell").reindex(Rm.obs_names.astype(str))
    if comp.group.isna().any() or not (comp.group.to_numpy() == pat).all():
        die("the pairing composition table does not describe this object (metacell -> patient differs)")
    if not (comp.n_donors == "1").all():
        die("a metacell holds cells of more than one donor; the between/within split assumes one")
    patients = np.unique(pat)
    if len(patients) != a.expect_patients:
        die(f"{len(patients)} patients in the object, expected {a.expect_patients}")
    order = rng.permutation(len(patients))                       # arbitrary index, not id order
    plabel = np.array([f"P{i + 1:02d}" for i in range(len(patients))])
    p_of = {patients[j]: i for i, j in enumerate(order)}          # patient id -> index 0..n-1
    pcode = np.array([p_of[x] for x in pat])
    n_per = np.bincount(pcode, minlength=len(patients))
    pd.DataFrame({"patient_index": plabel, "patient_id": patients[order]}).to_csv(
        out / "patient_key.DO_NOT_EXPORT.tsv", sep="\t", index=False)
    pd.DataFrame({"patient_index": plabel, "n_metacells": n_per}).to_csv(out / "patients.tsv", sep="\t", index=False)
    NP = len(patients)
    log(f"{n_mc:,} metacells, {NP} patients, {n_per.min()}-{n_per.max()} metacells per patient")

    gid_col = Rm.var["gene_id"].astype(str).to_numpy() if "gene_id" in Rm.var.columns else None
    C = build_candidates(a, Am.var_names.to_numpy(), Rm.var_names.to_numpy(), gid_col)
    cand, genes = C["cand"], C["genes"]
    NG, NC = len(genes), len(cand)
    cand_g, cand_p = C["cand_g"], C["cand_p"]

    # ------------------------------------------------------------------ RNA
    K = a.cells_per_metacell
    checks = []
    uns = dict(md.uns.get("glue_pairing", {})) if hasattr(md, "uns") else {}
    for key in ("cells_per_metacell_rna", "cells_per_metacell_atac"):
        if key in uns and int(uns[key]) != K:
            die(f"object records {key}={uns[key]}, config says {K}")
    log("reading scRNA.X whole")
    Xr = dense(Rm.X[:]).astype(np.float32, copy=False)
    if Xr.shape != (n_mc, Rm.shape[1]) or np.isnan(Xr).any() or (Xr < 0).any():
        die("scRNA.X has the wrong shape, NaN, or negative values")
    checks.append(count_mean_check(Xr, K, "scRNA.X (all)"))
    rtot = Xr.sum(1, dtype=np.float64)
    if (rtot <= 0).any():
        die("an RNA metacell has zero total")
    G = (Xr[:, C["gene_col"]].astype(np.float64) / rtot[:, None]) * a.cp_scale
    del Xr

    # ------------------------------------------------------------------ ATAC pass 1
    log("ATAC pass 1: row totals, per-peak means, per-patient sums over all peaks")
    atot = np.zeros(n_mc)
    peak_sum = np.zeros(n_peaks)
    pat_sum = np.zeros((NP, n_peaks))
    blocks = list(range(0, n_mc, a.block_rows))
    for bi, i0 in enumerate(blocks):
        blk = dense(Am.X[i0:i0 + a.block_rows]).astype(np.float32, copy=False)
        if np.isnan(blk).any() or (blk < 0).any():
            die(f"scATAC.X rows {i0}.. hold NaN or negative values")
        if bi % 8 == 0:
            checks.append(count_mean_check(blk, K, f"scATAC.X rows {i0}-{i0 + blk.shape[0] - 1}"))
        t = blk.sum(1, dtype=np.float64)
        if (t <= 0).any():
            die("an ATAC metacell has zero total")
        atot[i0:i0 + blk.shape[0]] = t
        blk = blk * (a.cp_scale / t)[:, None].astype(np.float32)
        peak_sum += blk.sum(0, dtype=np.float64)
        pc_blk = pcode[i0:i0 + blk.shape[0]]
        for p in np.unique(pc_blk):
            pat_sum[p] += blk[pc_blk == p].sum(0, dtype=np.float64)
        if bi % 5 == 0:
            log(f"  pass 1 block {bi + 1}/{len(blocks)}")
    del blk
    pd.DataFrame(checks).to_csv(out / "object_check.tsv", sep="\t", index=False)
    worst = max(c["frac_noninteger_times_k"] for c in checks)
    log(f"matrix content: largest fraction of nonzero values that are not multiples of 1/{K}: {worst:.3g}")
    if a.require_count_means and worst > 1e-6:
        die(f"the object's matrices are not means of integer counts over {K} cells "
            f"(object_check.tsv). The counts-per-10,000 scaling was approved on that reading; back to Ted.")
    peak_mean = peak_sum / n_mc
    Pbar_all = pat_sum / n_per[:, None]
    del pat_sum

    # ------------------------------------------------------------------ null pool
    cand_peaks = np.unique(cand_p)
    is_cand = np.zeros(n_peaks, dtype=bool)
    is_cand[cand_peaks] = True
    if a.null_pool_from is None:
        edges = np.quantile(peak_mean[cand_peaks], np.linspace(0, 1, a.null_bins + 1))
        elig = np.flatnonzero(~C["peak_pc"] & ~is_cand & (peak_mean >= edges[0]) & (peak_mean <= edges[-1]))
        ebin = np.clip(np.searchsorted(edges, peak_mean[elig], side="right") - 1, 0, a.null_bins - 1)
        per_bin = a.null_pool_size // a.null_bins
        null_cols, null_bin, null_half, binrows = [], [], [], []
        for b in range(a.null_bins):
            pool = elig[ebin == b]
            binrows.append({"bin": b + 1, "lower": edges[b], "upper": edges[b + 1],
                            "candidate_peaks": int(((peak_mean[cand_peaks] >= edges[b]) &
                                                    (peak_mean[cand_peaks] <= edges[b + 1])).sum()),
                            "eligible_peaks": len(pool), "drawn": min(per_bin, len(pool))})
            if len(pool) < per_bin:
                pd.DataFrame(binrows).to_csv(out / "null_pool_bins.tsv", sep="\t", index=False)
                die(f"accessibility bin {b + 1} has {len(pool):,} eligible peaks, {per_bin:,} needed")
            pick = rng.choice(pool, per_bin, replace=False)
            null_cols.append(pick)
            null_bin.append(np.full(per_bin, b + 1))
            null_half.append(rng.permutation(np.arange(per_bin) % 2))     # 0 = reference, 1 = held out
        pd.DataFrame(binrows).to_csv(out / "null_pool_bins.tsv", sep="\t", index=False)
        null_cols = np.concatenate(null_cols)
        null_bin = np.concatenate(null_bin)
        null_half = np.concatenate(null_half)
    else:
        # ruling 17, decision 3 (option B): the pool of an earlier run, pinned; nothing is drawn
        null_cols, null_bin, null_half = pinned_null_pool(
            a, out, Am.var_names.to_numpy(), C["peak_pc"], is_cand, cand_peaks, peak_mean)
    NN = len(null_cols)
    is_ref, is_test = null_half == 0, null_half == 1
    pd.DataFrame({"peak": Am.var_names.to_numpy()[null_cols], "accessibility_bin": null_bin,
                  "half": np.where(is_ref, "reference", "held_out"),
                  "mean_scaled_accessibility": peak_mean[null_cols]}).to_csv(
        out / "null_pool.tsv.gz", sep="\t", index=False)
    # other-chromosome mask, gene x null peak
    other = C["g_chrom"][:, None] != C["peak_chrom"][null_cols][None, :]
    log(f"null pool: {NN:,} peaks ({int(is_ref.sum()):,} reference, {int(is_test.sum()):,} held out)")

    # ------------------------------------------------------------------ ATAC pass 2
    cov_all = np.unique(np.concatenate([x for x in C["cov_cols"] if len(x)] or [np.empty(0, dtype=np.int64)]))
    keep = np.unique(np.concatenate([cand_peaks, null_cols, cov_all]))
    kpos = np.full(n_peaks, -1, dtype=np.int64)
    kpos[keep] = np.arange(len(keep))
    log(f"ATAC pass 2: keeping {len(keep):,} of {n_peaks:,} peak columns "
        f"({len(keep) * n_mc * 4 / 1e9:.1f} GB as float32)")
    P = np.empty((n_mc, len(keep)), dtype=np.float32)
    for bi, i0 in enumerate(blocks):
        blk = dense(Am.X[i0:i0 + a.block_rows])
        P[i0:i0 + blk.shape[0]] = blk[:, keep] * (a.cp_scale / atot[i0:i0 + blk.shape[0]])[:, None]
        if bi % 5 == 0:
            log(f"  pass 2 block {bi + 1}/{len(blocks)}")
    del blk
    cand_k, null_k = kpos[cand_p], kpos[null_cols]
    # promoter covariate per gene: summed scaled accessibility of its promoter peaks
    Cov = np.full((n_mc, NG), np.nan)
    for gi in range(NG):
        if len(C["cov_cols"][gi]):
            Cov[:, gi] = P[:, kpos[C["cov_cols"][gi]]].sum(1, dtype=np.float64)
    has_cov = ~np.isnan(Cov[0])

    def pair_mean(Zx, xi, Zy, yi, step=4096):
        """mean over rows of Zx[:, xi] * Zy[:, yi], for aligned index vectors."""
        r = np.empty(len(xi))
        for j in range(0, len(xi), step):
            r[j:j + step] = (Zx[:, xi[j:j + step]] * Zy[:, yi[j:j + step]]).mean(0)
        return r

    # ------------------------------------------------------------------ Route W
    log("Route W: per-patient Spearman, candidates and null pool")
    Wc = np.full((NC, NP), np.nan, dtype=np.float32)            # candidate pair x patient
    Wc_part = np.full((NC, NP), np.nan, dtype=np.float32)
    Wn = np.full((NP, NG, NN), np.nan, dtype=np.float32)        # patient x gene x null peak
    thr = np.full((NP, len(kq), NG), np.nan)                    # support thresholds
    qrows = []
    for p in range(NP):
        rows = np.flatnonzero(pcode == p)
        if len(rows) < min_metacells:
            log(f"  patient {plabel[p]}: {len(rows)} metacells, under the floor of {min_metacells}; no Route W value")
            continue
        Zg = L.rank_z(G[rows])
        Zp = L.rank_z(P[rows])
        Zc = L.rank_z(np.where(np.isnan(Cov[rows]), 0.0, Cov[rows]))
        Zc[:, ~has_cov] = np.nan
        r = pair_mean(Zg, cand_g, Zp, cand_k)
        Wc[:, p] = r
        r_gc = (Zg * Zc).mean(0)
        r_pc = pair_mean(Zc, cand_g, Zp, cand_k)
        Wc_part[:, p] = L.partial_r(r, r_gc[cand_g], r_pc)
        Rn = (Zg.T @ Zp[:, null_k]) / len(rows)
        Rn[~other] = np.nan
        Wn[p] = Rn
        ref = Rn[:, is_ref]
        with np.errstate(all="ignore"):
            thr[p] = np.nanquantile(ref, kq, axis=1)
            qq = np.nanquantile(ref, nq, axis=1)                # (len(nq), NG)
        for gi in range(NG):
            row = {"gene": genes[gi], "patient_index": plabel[p], "n_metacells": len(rows),
                   "n_reference_null": int(np.isfinite(ref[gi]).sum())}
            row.update({f"q{q:g}": qq[j, gi] for j, q in enumerate(nq)})
            qrows.append(row)
        if p % 6 == 0:
            log(f"  patient {p + 1}/{NP}")
    # SD over all metacells of each null-pool peak (the synthetic control's shift unit)
    sd_null = np.empty(NN)
    for j in range(0, NN, 2000):
        sd_null[j:j + 2000] = P[:, null_k[j:j + 2000]].astype(np.float64).std(0)
    del Zg, Zp, Zc, P
    pd.DataFrame(qrows).to_csv(out / "routeW_per_patient_null_quantiles.tsv.gz", sep="\t",
                               index=False, float_format="%.5f")
    del qrows

    summaries = L.nanmedian_mean
    c_med, c_mean = summaries(Wc.astype(np.float64), 1)
    c_neval = np.isfinite(Wc).sum(1)
    c_npos = (Wc > 0).sum(1)
    c_K = np.stack([(Wc > thr[:, j, :].T[cand_g, :]).sum(1) for j in range(len(kq))], 1)   # NC x len(kq)
    cp_med, _ = summaries(Wc_part.astype(np.float64), 1)
    n_med, n_mean = summaries(Wn, 0)                                                       # NG x NN
    n_K = np.stack([(Wn > thr[:, j, :, None]).sum(0) for j in range(len(kq))], 0)          # len(kq) x NG x NN

    def null_positions(c_stat, n_stat):
        """Upper-tail position of candidates and of held-out null pairs in each gene's
        reference null. Returns (p for candidates, p for held-out pairs NG x n_test)."""
        pc_out = np.full(NC, np.nan)
        pt_out = np.full((NG, int(is_test.sum())), np.nan)
        for gi in range(NG):
            ref = n_stat[gi, is_ref]
            ref = np.sort(ref[np.isfinite(ref)])
            m = cand_g == gi
            pc_out[m] = L.upper_tail_p(c_stat[m], ref)
            pt_out[gi] = L.upper_tail_p(n_stat[gi, is_test], ref)
        return pc_out, pt_out

    pW_med_c, pW_med_t = null_positions(c_med, n_med)
    pW_mean_c, pW_mean_t = null_positions(c_mean, n_mean)
    test_valid = other[:, is_test] & np.isfinite(n_med[:, is_test])

    tcols = np.flatnonzero(is_test)
    if after_route_w is not None:
        after_route_w(types.SimpleNamespace(**locals()))
    del Wn, n_K

    # ------------------------------------------------------------------ Route B
    log("Route B: Spearman over patient averages; leave-one-out; copy-number window")
    Gbar = np.stack([G[pcode == p].mean(0) for p in range(NP)])
    Cbar = np.stack([Cov[pcode == p].mean(0) for p in range(NP)])
    Zgb = L.rank_z(Gbar)
    Zall = L.rank_z(Pbar_all).astype(np.float32)
    Zcb = L.rank_z(np.where(np.isnan(Cbar), 0.0, Cbar))
    Zcb[:, ~has_cov] = np.nan
    b_c = pair_mean(Zgb, cand_g, Zall, cand_p)
    b_part = L.partial_r(b_c, (Zgb * Zcb).mean(0)[cand_g], pair_mean(Zcb, cand_g, Zall, cand_p))
    Bn = (Zgb.T @ Zall[:, null_cols]) / NP
    Bn[~other] = np.nan
    pB_c, pB_t = null_positions(b_c, Bn)
    # leave one patient out: the weakest of the NP correlations
    sub = np.unique(np.concatenate([cand_peaks, null_cols]))
    spos = np.full(n_peaks, -1, dtype=np.int64)
    spos[sub] = np.arange(len(sub))
    loo_c = np.full(NC, np.inf)
    loo_n = np.full((NG, NN), np.inf)
    for j in range(NP):
        m = np.arange(NP) != j
        zg, zp = L.rank_z(Gbar[m]), L.rank_z(Pbar_all[m][:, sub])
        loo_c = np.fmin(loo_c, pair_mean(zg, cand_g, zp, spos[cand_p]))
        loo_n = np.fmin(loo_n, (zg.T @ zp[:, spos[null_cols]]) / (NP - 1))
    loo_c[~np.isfinite(b_c)] = np.nan
    loo_n[~other | ~np.isfinite(Bn)] = np.nan
    pBloo_c, pBloo_t = np.full(NC, np.nan), np.full((NG, int(is_test.sum())), np.nan)
    pcn_c, pcn_t = np.full(NC, np.nan), np.full((NG, int(is_test.sum())), np.nan)
    cn_q = np.full((NG, len(nq)), np.nan)
    cn_n = np.zeros(NG, dtype=np.int64)
    cn_null_sorted = []
    for gi in range(NG):
        ref = Bn[gi, is_ref]
        ref = np.sort(ref[np.isfinite(ref)])
        m = cand_g == gi
        pBloo_c[m] = L.upper_tail_p(loo_c[m], ref)
        pBloo_t[gi] = L.upper_tail_p(loo_n[gi, is_test], ref)
        cols = C["cn_cols"][gi]
        cn = (Zgb[:, gi].astype(np.float32) @ Zall[:, cols]) / NP if len(cols) else np.empty(0)
        cn = np.sort(cn[np.isfinite(cn)])
        cn_null_sorted.append(cn)
        cn_n[gi] = len(cn)
        if len(cn):
            cn_q[gi] = np.quantile(cn, nq)
        pcn_c[m] = L.upper_tail_p(b_c[m], cn)
        pcn_t[gi] = L.upper_tail_p(Bn[gi, is_test], cn)
    testB_valid = other[:, is_test] & np.isfinite(Bn[:, is_test])
    return types.SimpleNamespace(**{k_: v_ for k_, v_ in locals().items() if k_ not in ("Wn", "n_K")})


def write_routeW_grid(S, a, out, rng, alphas, kq):
    """Calibration only: the Route W grid, a per-gene sample of held-out null pairs and the
    per-patient values of every candidate pair. Draws from rng (after the null pool)."""
    import pandas as pd
    NP, NG, other, is_test, tcols, test_valid, pW_med_c, pW_med_t, pW_mean_c = S.NP, S.NG, S.other, S.is_test, S.tcols, S.test_valid, S.pW_med_c, S.pW_med_t, S.pW_mean_c
    pW_mean_t, c_med, c_mean, c_K, n_K, Wn, Wc, Wc_part, thr = S.pW_mean_t, S.c_med, S.c_mean, S.c_K, S.n_K, S.Wn, S.Wc, S.Wc_part, S.thr
    genes, plabel, n_per, cand = S.genes, S.plabel, S.n_per, S.cand
    log("Route W grid")
    grid = []
    for sname, c_stat, pc_, pt_ in (("median", c_med, pW_med_c, pW_med_t), ("mean", c_mean, pW_mean_c, pW_mean_t)):
        for al in [None] + alphas:
            ok_c = np.isfinite(pc_) if al is None else (pc_ <= al)
            ok_t = test_valid if al is None else (test_valid & (pt_ <= al))
            for j, q in enumerate(kq):
                Kt = n_K[j][:, is_test]
                for k in range(0, NP + 1):
                    grid.append({"summary": sname, "alpha_summary_vs_gene_null": "none" if al is None else al,
                                 "support_quantile": q, "min_supporting_patients": k,
                                 "held_out_null_pairs": int(test_valid.sum()),
                                 "held_out_null_call_rate": float((ok_t & (Kt >= k)).sum() / test_valid.sum()),
                                 "candidate_pairs_meeting": int((ok_c & (c_K[:, j] >= k)).sum()),
                                 "candidate_pairs_meeting_positive": int((ok_c & (c_K[:, j] >= k) & (c_stat > 0)).sum())})
    pd.DataFrame(grid).to_csv(out / "grid_routeW.tsv", sep="\t", index=False)

    # a per-gene sample of held-out null pairs with every patient's value, so another
    # summary statistic can be tried without a second job
    sg, sp_, sv = [], [], []
    for gi in range(NG):
        okc = tcols[other[gi, tcols]]
        pick = rng.choice(okc, min(a.null_sample_per_gene, len(okc)), replace=False)
        sg.append(np.full(len(pick), gi))
        sp_.append(pick)
        sv.append(Wn[:, gi, pick].T)
    np.savez_compressed(out / "null_held_out_sample_routeW_per_patient.npz",
                        gene=genes[np.concatenate(sg)].astype(str), null_pool_row=np.concatenate(sp_),
                        rho=np.concatenate(sv).astype(np.float32), patient_index=plabel.astype(str), n_metacells=n_per)
    np.savez_compressed(out / "candidates_routeW_per_patient.npz",
                        gene=cand.Gene.to_numpy().astype(str), peak=cand.Name.to_numpy().astype(str),
                        rho=Wc, partial_rho=Wc_part, patient_index=plabel.astype(str), n_metacells=n_per,
                        support_quantiles=np.array(kq), support_threshold=thr.astype(np.float32), genes=genes.astype(str))

    if a.per_gene_grid_max_k > 0:
        # the median rows of the grid above, per gene (no draw from rng)
        cg = S.cand_g
        n_valid = test_valid.sum(1)
        n_cand = np.bincount(cg, minlength=NG)
        rows = []
        for al in alphas:
            ok_c = pW_med_c <= al
            ok_t = test_valid & (pW_med_t <= al)
            for j, q in enumerate(kq):
                Kt = n_K[j][:, is_test]
                for k in range(1, a.per_gene_grid_max_k + 1):
                    mc = ok_c & (c_K[:, j] >= k)
                    rows.append(pd.DataFrame({
                        "gene": genes, "summary": "median", "alpha_summary_vs_gene_null": al,
                        "support_quantile": q, "min_supporting_patients": k,
                        "held_out_null_pairs": n_valid,
                        "held_out_null_pairs_meeting": (ok_t & (Kt >= k)).sum(1),
                        "candidate_pairs": n_cand,
                        "candidate_pairs_meeting": np.bincount(cg[mc], minlength=NG),
                        "candidate_pairs_meeting_positive": np.bincount(cg[mc & (c_med > 0)], minlength=NG)}))
        pd.concat(rows).to_csv(out / "grid_routeW_per_gene.tsv.gz", sep="\t", index=False)


# ----------------------------------------------------------------------------- main
def main():
    a = get_args()
    import pandas as pd
    out = a.out_dir
    if not out.is_dir():
        die(f"--out-dir must exist: {out}")
    for p in (a.search_space, a.gene_list, a.gtf):
        if not p.is_file():
            die(f"missing input: {p}")
    kq = sorted(a.support_quantiles)
    alphas = sorted(a.alpha_grid, reverse=True)
    nq = sorted(a.null_quantiles)
    if not all(0 < q < 1 for q in kq + alphas + nq):
        die("quantiles and alphas must lie strictly between 0 and 1")
    if a.null_pool_size % (2 * a.null_bins):
        die("--null-pool-size must be a multiple of 2 x --null-bins (equal bins, two equal halves)")
    rng = np.random.default_rng(a.seed)

    if a.stop_after_candidates:
        if a.peaks_from is None:
            die("--stop-after-candidates needs --peaks-from")
        if a.rna_var_from is None:
            die("--stop-after-candidates needs --rna-var-from")
        peaks = [x for x in a.peaks_from.read_text().split("\n") if x]
        rv = pd.read_csv(a.rna_var_from, sep="\t", usecols=["name", "gene_id"], dtype=str)
        C = build_candidates(a, peaks, rv.name.to_numpy(), rv.gene_id.to_numpy())
        C["gtab"].to_csv(out / "genes.tsv", sep="\t", index=False)
        log("stopped after candidates, as asked (no object read)")
        return

    S = score(a, out, rng, kq, nq, after_route_w=lambda W: write_routeW_grid(W, a, out, rng, alphas, kq))
    C, cand, genes, NG, NC, NP, n_mc, cand_g = S.C, S.cand, S.genes, S.NG, S.NC, S.NP, S.n_mc, S.cand_g
    cand_peaks, null_cols, NN, keep, has_cov, worst, is_ref = S.cand_peaks, S.null_cols, S.NN, S.keep, S.has_cov, S.worst, S.is_ref
    tcols, G, Gbar, Pbar_all, sd_null, n_med, n_mean, pW_med_c = S.tcols, S.G, S.Gbar, S.Pbar_all, S.sd_null, S.n_med, S.n_mean, S.pW_med_c
    pW_med_t, pW_mean_c, c_med, c_mean, c_neval, c_npos, c_K, cp_med = S.pW_med_t, S.pW_mean_c, S.c_med, S.c_mean, S.c_neval, S.c_npos, S.c_K, S.cp_med
    Bn, b_c, b_part, pB_c, pB_t, loo_c, pBloo_c, pBloo_t = S.Bn, S.b_c, S.b_part, S.pB_c, S.pB_t, S.loo_c, S.pBloo_c, S.pBloo_t
    pcn_c, pcn_t, cn_q, cn_n, cn_null_sorted, testB_valid = S.pcn_c, S.pcn_t, S.cn_q, S.cn_n, S.cn_null_sorted, S.testB_valid
    gridB = []
    for al in alphas:
        for loo in (0, 1):
            for acn in [None] + alphas:
                ok_c = (pB_c <= al) & ((pBloo_c <= al) if loo else True) & ((pcn_c <= acn) if acn else True)
                ok_t = testB_valid & (pB_t <= al) & ((pBloo_t <= al) if loo else True) & ((pcn_t <= acn) if acn else True)
                gridB.append({"alpha_vs_gene_null": al, "leave_one_out_also_at_alpha": bool(loo),
                              "alpha_vs_copy_number_window": "none" if acn is None else acn,
                              "held_out_null_pairs": int(testB_valid.sum()),
                              "held_out_null_call_rate": float(ok_t.sum() / testB_valid.sum()),
                              "candidate_pairs_meeting": int(ok_c.sum()),
                              "candidate_pairs_meeting_positive": int((ok_c & (b_c > 0)).sum())})
    pd.DataFrame(gridB).to_csv(out / "grid_routeB.tsv", sep="\t", index=False)
    if a.per_gene_grid_max_k > 0:
        nB_valid = testB_valid.sum(1)
        n_cand = np.bincount(cand_g, minlength=NG)
        rowsB = []
        for al in alphas:
            for loo in (0, 1):
                for acn in [None] + alphas:
                    ok_c = (pB_c <= al) & ((pBloo_c <= al) if loo else True) & ((pcn_c <= acn) if acn else True)
                    ok_t = testB_valid & (pB_t <= al) & ((pBloo_t <= al) if loo else True) & ((pcn_t <= acn) if acn else True)
                    rowsB.append(pd.DataFrame({
                        "gene": genes, "alpha_vs_gene_null": al, "leave_one_out_also_at_alpha": bool(loo),
                        "alpha_vs_copy_number_window": "none" if acn is None else acn,
                        "held_out_null_pairs": nB_valid, "held_out_null_pairs_meeting": ok_t.sum(1),
                        "candidate_pairs": n_cand,
                        "candidate_pairs_meeting": np.bincount(cand_g[ok_c], minlength=NG),
                        "candidate_pairs_meeting_positive": np.bincount(cand_g[ok_c & (b_c > 0)], minlength=NG)}))
        pd.concat(rowsB).to_csv(out / "grid_routeB_per_gene.tsv.gz", sep="\t", index=False)

    # ------------------------------------------------------------------ null distributions, per gene
    nd = C["gtab"].copy()
    for label, M in (("routeW_median", n_med), ("routeW_mean", n_mean), ("routeB", Bn)):
        ref = np.where(np.isfinite(M[:, is_ref]), M[:, is_ref], np.nan)
        nd[f"{label}_n_reference"] = np.isfinite(ref).sum(1)
        with np.errstate(all="ignore"):
            qq = np.nanquantile(ref, nq, axis=1)
        for j, q in enumerate(nq):
            nd[f"{label}_q{q:g}"] = qq[j]
    for j, q in enumerate(nq):
        nd[f"copy_number_window_routeB_q{q:g}"] = cn_q[:, j]
    nd.to_csv(out / "genes.tsv", sep="\t", index=False, float_format="%.5f")

    # ------------------------------------------------------------------ synthetic subset control
    log("synthetic subset control")
    tg, tn = np.nonzero(testB_valid)
    pick = rng.choice(len(tg), min(a.syn_pairs, len(tg)), replace=False)
    syn_g, syn_t = tg[pick], tn[pick]
    syn_col = null_cols[tcols[syn_t]]
    sd_g = G.std(0)
    sd_p = sd_null[tcols[syn_t]]
    syn_rows, syn_sum = [], []
    base = {"routeW_median_rho": n_med[syn_g, tcols[syn_t]], "routeW_median_null_position": pW_med_t[syn_g, syn_t],
            "routeB_rho_unshifted": Bn[syn_g, tcols[syn_t]]}
    for sh in a.syn_shift_sd:
        for k in a.syn_k:
            rb, pb, pl, pcn = (np.full(len(syn_g), np.nan) for _ in range(4))
            for i in range(len(syn_g)):
                on = np.zeros(NP)
                on[rng.choice(NP, k, replace=False)] = 1.0
                g2 = Gbar[:, syn_g[i]] + sh * sd_g[syn_g[i]] * on
                p2 = Pbar_all[:, syn_col[i]] + sh * sd_p[i] * on
                rb[i] = float((L.rank_z(g2[:, None]) * L.rank_z(p2[:, None])).mean())
                lo = min(float((L.rank_z(g2[m_, None]) * L.rank_z(p2[m_, None])).mean())
                         for m_ in (np.arange(NP) != j for j in range(NP)))
                ref = Bn[syn_g[i], is_ref]
                ref = np.sort(ref[np.isfinite(ref)])
                pb[i] = L.upper_tail_p(np.array([rb[i]]), ref)[0]
                pl[i] = L.upper_tail_p(np.array([lo]), ref)[0]
                pcn[i] = L.upper_tail_p(np.array([rb[i]]), cn_null_sorted[syn_g[i]])[0]
            syn_rows.append(pd.DataFrame({"shift_sd": sh, "k_patients_on": k, "pair": np.arange(len(syn_g)) + 1,
                                          "gene": genes[syn_g], "routeB_rho": rb, "routeB_null_position": pb,
                                          "routeB_leave_one_out_null_position": pl,
                                          "routeB_copy_number_window_position": pcn, **base}))
            for al in alphas:
                syn_sum.append({"shift_sd": sh, "k_patients_on": k, "alpha": al, "pairs": len(syn_g),
                                "routeB_recovered": float((pb <= al).mean()),
                                "routeB_recovered_with_leave_one_out": float(((pb <= al) & (pl <= al)).mean()),
                                "routeB_recovered_and_copy_number_window": float(((pb <= al) & (pcn <= al)).mean()),
                                "routeW_median_recovered": float((base["routeW_median_null_position"] <= al).mean()),
                                "median_routeB_rho": float(np.median(rb))})
    pd.concat(syn_rows).to_csv(out / "synthetic_pairs.tsv.gz", sep="\t", index=False, float_format="%.5f")
    pd.DataFrame(syn_sum).to_csv(out / "synthetic_recovery.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ candidate table
    T = pd.DataFrame({"gene": cand.Gene, "list_symbol": cand.list_symbol, "peak": cand.Name, "chrom": cand.chrom, "start": cand.start,
                      "end": cand.end, "search_space_distance": cand.Distance,
                      "noncoding_tss_flag": cand.noncoding_tss_flag, "noncoding_tss_genes": cand.noncoding_tss_genes,
                      "routeW_patients_evaluable": c_neval, "routeW_patients_positive": c_npos,
                      "routeW_median_rho": c_med, "routeW_mean_rho": c_mean,
                      "routeW_median_null_position": pW_med_c, "routeW_mean_null_position": pW_mean_c})
    for j, q in enumerate(kq):
        T[f"routeW_patients_above_own_null_q{q:g}"] = c_K[:, j]
    T["routeW_median_promoter_controlled_rho"] = cp_med
    T["routeB_rho"] = b_c
    T["routeB_null_position"] = pB_c
    T["routeB_weakest_leave_one_out_rho"] = loo_c
    T["routeB_leave_one_out_null_position"] = pBloo_c
    T["routeB_copy_number_window_position"] = pcn_c
    T["routeB_copy_number_window_peaks"] = cn_n[cand_g]
    T["routeB_promoter_controlled_rho"] = b_part
    ref_miss = []
    if a.reference_calibration_table is not None:
        cols = dict(REFERENCE_COLUMNS)
        cols.update({f"routeW_patients_above_own_null_q{q:g}": "int" for q in kq})
        ref_miss = compare_shared(T, a.reference_calibration_table, cols, out / "shared_genes_vs_reference.tsv",
                                  bands=tie_bands(S))
    tname = "candidates_calibration.tsv.gz" if not ref_miss else "DIVERGED_candidates_calibration.tsv.gz"
    T.to_csv(out / tname, sep="\t", index=False, float_format="%.5f")
    if ref_miss:
        die("genes shared with the reference run do not reproduce it -- " + "; ".join(ref_miss)
            + f". The table is {tname}; no result marker. Back to Ted.")

    # ------------------------------------------------------------------ Route W / Route B split
    split = []
    for al in alphas:
        for sname, pw, cs in (("median", pW_med_c, c_med), ("mean", pW_mean_c, c_mean)):
            w = (pw <= al) & (cs > 0)
            b = (pB_c <= al) & (b_c > 0)
            split.append({"alpha_vs_gene_null": al, "routeW_summary": sname, "candidate_pairs": NC,
                          "routeW_only": int((w & ~b).sum()), "routeB_only": int((b & ~w).sum()),
                          "both": int((w & b).sum()), "neither": int((~w & ~b).sum()),
                          "genes_routeW": int(cand.Gene[w].nunique()), "genes_routeB": int(cand.Gene[b].nunique())})
    pd.DataFrame(split).to_csv(out / "route_split.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ five-locus panel
    pg = a.panel_genes.split()
    panel = T[T.gene.isin(pg) | T.list_symbol.isin(pg)].copy()
    panel["in_pinned_interval"] = ""
    if a.panel_bed != "none":
        bed = pd.read_csv(a.panel_bed, sep="\t", header=None, names=["chrom", "start", "end", "gene"], comment="#",
                          usecols=[0, 1, 2, 3])
        hit = np.zeros(len(panel), dtype=bool)
        for r in bed.itertuples():
            hit |= ((panel.gene == r.gene) & (panel.chrom == r.chrom) & (panel.start < r.end) & (panel.end > r.start)).to_numpy()
        panel["in_pinned_interval"] = hit
    panel.to_csv(out / "panel_gene_pairs.tsv", sep="\t", index=False, float_format="%.5f")
    panel_missing = [g for g in pg if g not in set(genes) and g not in set(cand.list_symbol)]

    res = {"marker": "LINK CALL CALIBRATION REPORTED", "calls_made": 0, "cutoffs_applied": 0,
           "metacells": int(n_mc), "patients": int(NP), "genes_used": int(NG), "candidate_pairs": int(NC),
           "candidate_peaks": int(len(cand_peaks)), "null_pool": int(NN),
           "kept_peak_columns": int(len(keep)), "genes_without_promoter_peaks": int((~has_cov).sum()),
           "genes_with_fewer_than_100_copy_number_window_peaks": int((cn_n < 100).sum()),
           "candidate_pairs_not_evaluable_in_every_patient": int((c_neval < NP).sum()),
           "panel_genes_missing": panel_missing, "panel_bed": a.panel_bed,
           "matrix_fraction_not_count_means": worst, "seed": a.seed,
           "gene_list_mode": a.gene_list_mode,
           "null_pool_source": "drawn in this run" if a.null_pool_from is None else f"pinned, read from {a.null_pool_from}",
           "reference_calibration_table": None if a.reference_calibration_table is None else str(a.reference_calibration_table),
           "per_gene_grid_max_k": a.per_gene_grid_max_k,
           "additions_not_in_the_approved_design": [
               "null pool split into reference and held-out halves",
               "Route W summarised as both median and mean of per-patient correlations",
               "supporting patient tabulated as above the patient's own per-gene null quantile",
               "no minimum metacell count applied",
               "leave-one-out reported as the weakest leave-one-out correlation",
               "gene position = Ensembl_canonical TSS of the pinned GTF"]}
    with open(out / "CALIBRATION_RESULT.txt", "w") as f:
        f.write("LINK CALL CALIBRATION REPORTED -- no call made, no cutoff applied\n")
        f.write(json.dumps(res, indent=1) + "\n")
    log("done")


if __name__ == "__main__":
    main()
