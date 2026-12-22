#!/usr/bin/env python3
"""
01_cistopic/topic_qc.py -- S6b-4 per-topic QC FLAGS for one topic model (build 2).

For every topic of the model, using the per-cell topic weight
(model.cell_topic, topics x cells; each cell's topic proportions):

  F1 specimen dominance  max over Samples of (topic weight from that Sample /
                         total topic weight) >= --f1-specimen (0.80)
  F2 depth               |Spearman rho| between cell topic weight and
                         log10(nFrags) over ALL cells >= --f2-rho (0.5);
                         flagged separately vs TSSEnrichment (same threshold)
  F3 batch               max over Emulsions of the weight share >= --f3-emulsion (0.90)
  F4                     pycisTopic compute_topic_metrics() table, REPORTED, not a flag

All comparisons are inclusive (>=). Each topic's flags are reported beside its
cell-type composition (share of topic weight per ATAC label). FLAGS ONLY:
nothing is excluded here; Ted decides exclusions before the topic BEDs are
written (S6b-4).

Joins (hard stop on any mismatch, S6b-4): the model's cell names must equal the
02 atac.h5ad obs_names exactly (same order); the covariate h5ad (stage-27,
columns Sample, Emulsion, nFrags, TSSEnrichment) and the labels must carry
exactly the same set of cell names (no missing, no extra, no duplicates); they
are then reordered to the model's order.

AML additions (Ted, 2026-12-22); every default leaves the healthy build as it was:
  --exclude-obs-values  the A3 set the model was trained on. The cells it removes
      from --h5ad are removed BY NAME from the covariates and labels too, and
      nothing else is: align_exact then still demands an exact match, so any
      other extra or missing cell stops the job as before.
  --labels-obs-col  read the label from the obs of --h5ad instead of a TSV.
  --patient-col     A7 patient dominance, REPORTED ONLY.
  --f1-report-only  F1 stays in the table but leaves any_flag and `flags`. With
      one specimen per patient, F1 IS patient dominance, which A7 says must not
      flag a topic. Refused unless Sample and patient are one-to-one in scope,
      because otherwise that reasoning does not hold.

F4's Gini index is computed from a sort, not by pycisTopic's loop over all pairs
of cells: same quantity, but about 80 s per topic at 294,474 cells becomes
milliseconds. Checked against pycisTopic's own function on every model.
"""

from __future__ import annotations

import argparse
import pickle
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

sys.dont_write_bytecode = True      # importing run_cistopic must not write __pycache__ into the clone
sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_cistopic import (die, exclusion_text, h5ad_obs_columns,  # noqa: E402
                          h5ad_scope_names, log, parse_exclude_specs, sha256_file)


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="topic_qc.py",
        description="S6b-4 topic QC flags F1-F3 (+F4 report) for one model. Flags only.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--model", required=True, help="Topic<K>.pkl from run_cistopic.py --stage lda")
    ap.add_argument("--model-sha256", default=None,
                    help="refuse unless the model pickle has this sha256")
    ap.add_argument("--h5ad", required=True,
                    help="02 atac.h5ad: obs_names (after --exclude-obs-values) must "
                         "equal the model's cell names exactly")
    ap.add_argument("--exclude-obs-values", action="append", default=[],
                    metavar="KEY=V1,V2",
                    help="A3: the exclusion the model was trained with, read from the "
                         "obs of --h5ad (same contract as run_cistopic.py)")
    ap.add_argument("--expect-cells", type=int, default=None,
                    help="stop unless exactly this many cells are IN SCOPE")
    ap.add_argument("--expect-cells-in-file", type=int, default=None,
                    help="stop unless --h5ad itself holds exactly this many cells")
    ap.add_argument("--covariates-h5ad", required=True,
                    help="stage-27 peak-matrix h5ad; obs supplies the covariates")
    ap.add_argument("--sample-col", default="Sample")
    ap.add_argument("--emulsion-col", default="Emulsion")
    ap.add_argument("--nfrags-col", default="nFrags")
    ap.add_argument("--tss-col", default="TSSEnrichment")
    ap.add_argument("--labels-tsv", default=None,
                    help="ATAC labels table (ATAC_LABELS_TSV; .gz ok); needs "
                         "--labels-id-col and --labels-col")
    ap.add_argument("--labels-id-col", default=None, help="cell-name column (ATAC_LABELS_ID_COL)")
    ap.add_argument("--labels-col", default=None, help="label column (ATAC_GROUP_KEY)")
    ap.add_argument("--labels-obs-col", default=None,
                    help="instead of a TSV: obs column of --h5ad holding the label "
                         "(ATAC_LABELS_OBS_COL)")
    ap.add_argument("--f1-specimen", type=float, required=True, help="TOPIC_QC_F1_SPECIMEN")
    ap.add_argument("--f2-rho", type=float, required=True, help="TOPIC_QC_F2_RHO")
    ap.add_argument("--f3-emulsion", type=float, required=True, help="TOPIC_QC_F3_EMULSION")
    ap.add_argument("--patient-col", default=None,
                    help="AML (A7): covariate column holding the patient. Adds "
                         "AML_top_patient / AML_top_patient_share / "
                         "AML_n_patients_90pct and a per-patient composition table. "
                         "REPORTED ONLY: it never contributes to any_flag, because a "
                         "patient-restricted program is a target of this run.")
    ap.add_argument("--patient-share", type=float, default=None,
                    help="threshold for the reported AML_patient_dominated column "
                         "(TOPIC_PATIENT_DOMINANCE_FLAG). Never excludes a topic.")
    ap.add_argument("--f1-report-only", action="store_true",
                    help="AML (A7): report F1 but keep it out of any_flag and flags. "
                         "Needs --patient-col; refused unless Sample and patient are "
                         "one-to-one among the cells in scope.")
    ap.add_argument("--out-dir", required=True, help="created; must not exist")
    return ap


# ---------------------------------------------------------------------------
# pure functions (unit-tested in tests/fixtures_topics.py)
# ---------------------------------------------------------------------------
def align_exact(model_cells, frame, what: str):
    """Return `frame` reordered to model_cells; stop unless the two name sets are
    identical (no missing, no extra, no duplicates)."""
    idx = list(frame.index)
    if len(set(idx)) != len(idx):
        die(f"{what}: duplicate cell names")
    a, b = set(model_cells), set(idx)
    if a != b:
        miss, extra = sorted(a - b), sorted(b - a)
        die(f"{what}: cell names do not match the model exactly: {len(miss)} model "
            f"cells missing from {what} (e.g. {miss[:3]}), {len(extra)} extra in "
            f"{what} (e.g. {extra[:3]}). S6b-4 requires an exact match; stopping.")
    return frame.loc[list(model_cells)]


def drop_excluded(frame, excluded):
    """Remove exactly the A3-excluded cells, by name. Anything else that does not
    belong is left in place for align_exact to refuse."""
    if not excluded:
        return frame
    return frame.loc[[c not in excluded for c in frame.index]]


def one_to_one(a, b) -> bool:
    """True iff the two per-cell groupings are the same partition."""
    pairs = set(zip(map(str, a), map(str, b)))
    return len(pairs) == len({p[0] for p in pairs}) == len({p[1] for p in pairs})


def gini_sorted(x) -> float:
    """pycisTopic's gini_coefficient, sum_{i<j}|xi-xj| / (n^2 mean), in O(n log n):
    in ascending order the i-th value (1-based) enters that sum 2i-n-1 times."""
    import numpy as np
    s = np.sort(np.asarray(x, dtype=float))
    n = len(s)
    return float(np.dot(2.0 * np.arange(1, n + 1) - n - 1, s) / (n ** 2 * np.mean(s)))


def topic_metrics_fast_gini(model, n_check: int = 2000):
    """pycisTopic compute_topic_metrics with only its Gini loop replaced. The
    replacement is first compared with the installed pycisTopic's own function on
    up to n_check cells of every topic; a difference stops the job."""
    from types import SimpleNamespace
    import numpy as np
    import pycisTopic.topic_qc as ptq
    if not hasattr(ptq, "gini_coefficient"):
        die("installed pycisTopic has no topic_qc.gini_coefficient to replace; "
            "its F4 code changed -- re-check topic_metrics_fast_gini")
    original = ptq.gini_coefficient
    step = max(1, model.cell_topic.shape[1] // n_check)
    for t, row in zip(model.cell_topic.index, model.cell_topic.to_numpy(dtype=float)):
        sub = row[::step][:n_check]
        a, b = float(original(sub)), gini_sorted(sub)
        if not np.isclose(a, b, rtol=1e-9, atol=1e-12, equal_nan=True):
            die(f"Gini check failed on {t}: pycisTopic {a!r} vs sorted {b!r}")
    ptq.gini_coefficient = gini_sorted
    try:
        return ptq.compute_topic_metrics(SimpleNamespace(selected_model=model),
                                         return_metrics=True)
    finally:
        ptq.gini_coefficient = original


def weight_shares(W, groups):
    """W: topics x cells weights; groups: per-cell labels. -> DataFrame topics x
    groups of the share of each topic's total weight carried by each group."""
    import numpy as np
    import pandas as pd
    g = pd.Categorical(np.asarray(groups, dtype=object))
    if pd.isna(np.asarray(groups, dtype=object)).any():
        die("a grouping column has missing values")
    onehot = np.zeros((len(g), len(g.categories)))
    onehot[np.arange(len(g)), g.codes] = 1.0
    sums = W @ onehot
    tot = W.sum(axis=1, keepdims=True)
    return pd.DataFrame(sums / tot, columns=[str(c) for c in g.categories])


def spearman_rows(W, x):
    """Spearman rho of each row of W against x (average ranks); nan for a
    constant row or constant x."""
    import numpy as np
    from scipy.stats import rankdata
    rx = rankdata(x)
    rx = rx - rx.mean()
    R = rankdata(W, axis=1)
    R = R - R.mean(axis=1, keepdims=True)
    num = R @ rx
    den = np.sqrt((R * R).sum(axis=1) * (rx * rx).sum())
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def compute_flags(topics, W, cov, labels, f1: float, f2: float, f3: float,
                  sample_col="Sample", emulsion_col="Emulsion", nfrags_col="nFrags",
                  tss_col="TSSEnrichment", patient_col=None, patient_share=None,
                  f1_report_only=False):
    """topics: names; W: topics x cells (model order); cov: covariates aligned to
    the same cells; labels: per-cell label aligned likewise.
    -> (flags DataFrame, {name: composition DataFrame})"""
    import numpy as np
    import pandas as pd
    nf = pd.to_numeric(pd.Series(cov[nfrags_col]), errors="coerce").to_numpy(float)
    tss = pd.to_numeric(pd.Series(cov[tss_col]), errors="coerce").to_numpy(float)
    if not np.isfinite(nf).all() or (nf <= 0).any():
        die(f"{nfrags_col}: {int((~np.isfinite(nf)).sum())} non-finite and "
            f"{int((nf <= 0).sum())} non-positive values; log10 undefined")
    if not np.isfinite(tss).all():
        die(f"{tss_col}: {int((~np.isfinite(tss)).sum())} non-finite values")
    s_sh = weight_shares(W, cov[sample_col].to_numpy())
    e_sh = weight_shares(W, cov[emulsion_col].to_numpy())
    l_sh = weight_shares(W, np.asarray(labels))
    for d in (s_sh, e_sh, l_sh):
        d.index = list(topics)
    rho_d = spearman_rows(W, np.log10(nf))
    rho_t = spearman_rows(W, tss)
    top3 = []
    for t in topics:
        r = l_sh.loc[t].sort_values(ascending=False).head(3)
        top3.append("; ".join(f"{k} {v:.2f}" for k, v in r.items()))
    df = pd.DataFrame({
        "topic": list(topics),
        "total_weight": W.sum(axis=1),
        "F1_top_sample": s_sh.idxmax(axis=1).values,
        "F1_top_sample_share": s_sh.max(axis=1).values,
        "F2_rho_log10_nFrags": rho_d,
        "F2_rho_TSSEnrichment": rho_t,
        "F3_top_emulsion": e_sh.idxmax(axis=1).values,
        "F3_top_emulsion_share": e_sh.max(axis=1).values,
        "top_celltypes": top3,
    })
    # -- AML addition (A7, Ted 2026-12-17): patient dominance is REPORTED ------
    # A patient-restricted program is a TARGET of this run, not an artefact, so
    # this share never joins `fl` below and so can never raise any_flag. The
    # column exists to be read; Ted decides exclusions, as the header states.
    p_sh = None
    if patient_col is not None:
        p_sh = weight_shares(W, cov[patient_col].to_numpy())
        p_sh.index = list(topics)
        df["AML_top_patient"] = p_sh.idxmax(axis=1).values
        df["AML_top_patient_share"] = p_sh.max(axis=1).values
        df["AML_n_patients_90pct"] = [
            int((p_sh.loc[t].sort_values(ascending=False).cumsum() < 0.90).sum() + 1)
            for t in topics]
        if patient_share is not None:
            # Reported as a column of its own. NOT added to `fl`.
            df["AML_patient_dominated"] = df["AML_top_patient_share"] >= patient_share

    df["F1_specimen"] = df["F1_top_sample_share"] >= f1
    df["F2_depth_nFrags"] = df["F2_rho_log10_nFrags"].abs() >= f2
    df["F2_depth_TSS"] = df["F2_rho_TSSEnrichment"].abs() >= f2
    df["F3_emulsion"] = df["F3_top_emulsion_share"] >= f3
    fl = ["F1_specimen", "F2_depth_nFrags", "F2_depth_TSS", "F3_emulsion"]
    if f1_report_only:                  # F1 column stays; it stops being a flag (A7)
        fl.remove("F1_specimen")
    df["any_flag"] = df[fl].any(axis=1)
    df["flags"] = df[fl].apply(lambda r: ",".join(c for c in fl if r[c]) or "-", axis=1)
    comps = {"celltype": l_sh, "sample": s_sh, "emulsion": e_sh}
    if p_sh is not None:
        comps["patient"] = p_sh
    return df, comps


# ---------------------------------------------------------------------------
def main() -> None:
    import numpy as np
    import pandas as pd

    args = build_parser().parse_args()
    tsv = (args.labels_tsv, args.labels_id_col, args.labels_col)
    if args.labels_obs_col is not None:
        if any(v is not None for v in tsv):
            die("--labels-obs-col and --labels-tsv/--labels-id-col/--labels-col are "
                "two sources for one label; give one")
    elif any(v is None for v in tsv):
        die("labels: give --labels-obs-col, or all of --labels-tsv, "
            "--labels-id-col and --labels-col")
    if args.patient_share is not None:
        if args.patient_col is None:
            die("--patient-share needs --patient-col")
        if not (0 < args.patient_share <= 1):
            die(f"--patient-share must be in (0, 1], got {args.patient_share}")
    if args.f1_report_only and args.patient_col is None:
        die("--f1-report-only needs --patient-col: F1 leaves any_flag only because "
            "it is the patient share, which must then be reported")
    for nm, v in (("--f1-specimen", args.f1_specimen), ("--f3-emulsion", args.f3_emulsion),
                  ("--f2-rho", args.f2_rho)):
        if not (0 < v <= 1):
            die(f"{nm} must be in (0, 1], got {v}")
    out = Path(args.out_dir).expanduser()
    if out.exists():
        die(f"--out-dir {out} exists; refusing to overwrite")

    mp = Path(args.model)
    msha = sha256_file(mp)
    if args.model_sha256 is not None and msha != args.model_sha256:
        die(f"{mp} sha256 {msha} != --model-sha256 {args.model_sha256}")
    with mp.open("rb") as fh:
        model = pickle.load(fh)
    ct = model.cell_topic                         # topics x cells
    cells = list(ct.columns)
    topics = list(ct.index)
    obs, _, excluded, recs = h5ad_scope_names(
        args.h5ad, parse_exclude_specs(args.exclude_obs_values), args.expect_cells,
        args.expect_cells_in_file)
    if obs != cells:
        die(f"model cell names != {args.h5ad} obs_names in scope "
            f"({len(excluded)} excluded; exact order required)")
    log.info("model %s: %d topics x %d cells; names == 02 obs_names (%d excluded)",
             mp, len(topics), len(cells), len(excluded))

    cols = [args.sample_col, args.emulsion_col, args.nfrags_col, args.tss_col]
    if args.patient_col is not None and args.patient_col not in cols:
        cols.append(args.patient_col)
    cov = h5ad_obs_columns(args.covariates_h5ad, cols)
    cov = align_exact(cells, drop_excluded(cov, excluded),
                      f"covariates ({args.covariates_h5ad})")
    if args.labels_obs_col is not None:
        lab_src, lab_col = args.h5ad, args.labels_obs_col
        lab = h5ad_obs_columns(args.h5ad, [lab_col])
    else:
        lab_src, lab_col = args.labels_tsv, args.labels_col
        lab = pd.read_csv(lab_src, sep="\t", dtype={args.labels_id_col: str},
                          low_memory=False)
        for c in (args.labels_id_col, lab_col):
            if c not in lab.columns:
                die(f"{lab_src}: column {c!r} missing; have {list(lab.columns)}")
        lab = lab.set_index(args.labels_id_col)[[lab_col]]
    lab = align_exact(cells, drop_excluded(lab, excluded), f"labels ({lab_src})")
    if lab[lab_col].isna().any():
        die(f"{lab_src}: {int(lab[lab_col].isna().sum())} cells lack a label")
    log.info("covariates and labels joined by exact cell name (%d cells)", len(cells))

    W = ct.to_numpy(dtype=float)
    if args.f1_report_only and not one_to_one(cov[args.sample_col], cov[args.patient_col]):
        die(f"--f1-report-only: {args.sample_col} and {args.patient_col} are not "
            f"one-to-one in scope, so F1 is not the patient share. Back to Ted.")
    flags, comp = compute_flags(topics, W, cov, lab[lab_col].to_numpy(),
                                args.f1_specimen, args.f2_rho, args.f3_emulsion,
                                args.sample_col, args.emulsion_col, args.nfrags_col,
                                args.tss_col,
                                patient_col=args.patient_col,
                                patient_share=args.patient_share,
                                f1_report_only=args.f1_report_only)

    # VERIFIED (787ce42) compute_topic_metrics reads only cistopic_obj.selected_model
    # (coherence, topic_ass, marg_topic, cell_topic).
    log.info("compute_topic_metrics (F4, reported only; sorted Gini)")
    f4 = topic_metrics_fast_gini(model)
    f4 = f4.add_prefix("F4_")
    f4.index = [str(i) for i in f4.index]
    flags = flags.merge(f4, left_on="topic", right_index=True, how="left")

    out.mkdir(parents=True)
    flags.to_csv(out / "topic_qc_flags.tsv", sep="\t", index=False, float_format="%.6g")
    for k, d in comp.items():
        d.to_csv(out / f"topic_{k}_composition.tsv", sep="\t", float_format="%.6g",
                 index_label="topic")
    thr = (f"F1 >= {args.f1_specimen} of weight from one {args.sample_col}; "
           f"F2 |Spearman rho| >= {args.f2_rho} vs log10({args.nfrags_col}) and vs "
           f"{args.tss_col}; F3 >= {args.f3_emulsion} from one {args.emulsion_col}")
    n_fl = int(flags["any_flag"].sum())
    lines = [f"TOPIC QC FLAGS (S6b-4) -- model K={len(topics)}  {mp}",
             f"model sha256 {msha}",
             f"thresholds: {thr} (inclusive)",
             f"cells: {len(cells)} ({len(excluded)} excluded: {exclusion_text(recs)}); "
             f"covariates {args.covariates_h5ad}; labels {lab_src}:{lab_col}",
             "FLAGS ONLY -- nothing is excluded here; Ted decides exclusions (S6b-4).",
             f"{n_fl} of {len(topics)} topics carry at least one flag."]
    pcols = []
    if args.f1_report_only:
        lines.append(f"{int(flags['F1_specimen'].sum())} of {len(topics)} topics meet F1; "
                     f"REPORTED, not counted as a flag (one specimen per patient, A7).")
    if args.patient_col is not None:
        pcols = ["AML_top_patient", "AML_top_patient_share", "AML_n_patients_90pct"]
        if args.patient_share is not None:
            pcols.append("AML_patient_dominated")
            lines.append(f"{int(flags['AML_patient_dominated'].sum())} of {len(topics)} topics "
                         f"have one patient >= {args.patient_share} of weight; REPORTED, "
                         f"never a flag (A7).")
    lines.append("")
    show = flags[["topic", "flags", *pcols, "F1_top_sample", "F1_top_sample_share",
                  "F2_rho_log10_nFrags", "F2_rho_TSSEnrichment", "F3_top_emulsion",
                  "F3_top_emulsion_share", "top_celltypes"]]
    lines.append(show.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    lines += ["", "files: topic_qc_flags.tsv (incl. F4_* pycisTopic metrics), "
                  "topic_celltype_composition.tsv, topic_sample_composition.tsv, "
                  "topic_emulsion_composition.tsv"
                  + (", topic_patient_composition.tsv" if "patient" in comp else "")]
    (out / "topic_qc_report.txt").write_text("\n".join(lines) + "\n")
    (out / "topic_qc_manifest.tsv").write_text(
        "key\tvalue\n" + "".join(f"{a}\t{b}\n" for a, b in [
            ("model", mp), ("model_sha256", msha), ("n_topics", len(topics)),
            ("n_cells", len(cells)), ("n_cells_excluded", len(excluded)),
            ("exclude_obs_values", exclusion_text(recs)), ("h5ad_names", args.h5ad),
            ("covariates_h5ad", args.covariates_h5ad), ("labels_source", lab_src),
            ("labels_col", lab_col), ("patient_col", args.patient_col or "none"),
            ("patient_share", args.patient_share if args.patient_share is not None else "none"),
            ("f1_report_only", args.f1_report_only), ("f1_specimen", args.f1_specimen),
            ("f2_rho", args.f2_rho), ("f3_emulsion", args.f3_emulsion),
            ("flagged_topics", n_fl)]))
    log.info("%d/%d topics flagged -> %s", n_fl, len(topics), out)
    if not np.isfinite(flags["F2_rho_log10_nFrags"]).all():
        log.warning("some topics have an undefined Spearman rho (constant weights)")


if __name__ == "__main__":
    main()
