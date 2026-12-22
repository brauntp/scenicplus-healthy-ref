#!/usr/bin/env python3
"""
01_cistopic/topic_selection.py -- S6b-2 SELECTION CHECKPOINT (build 2).

Loads every grid model written by `run_cistopic.py --stage lda` (one
<models-dir>/K<N>/Topic<N>.pkl per grid value), checks they belong together,
and reports -- for Ted, who chooses K:

  * the four model-selection metrics per K, raw (as stored on each model by
    pycisTopic: Mimno_2011 coherence [evaluate_models spells the key
    'Minmo_2011'], loglikelihood, Cao_Juan_2009, Arun_2010) and rescaled exactly
    as evaluate_models rescales them;
  * pycisTopic evaluate_models()' proposed K (select_model=None) -- the number
    reported as the proposal -- plus this script's re-computation of it as a
    cross-check, and each metric's own best K (they may disagree);
  * a figure of the four raw curves + the rescaled overlay.

It does NOT binarise, add a model to a cisTopic object, or write any region
set. Topic QC flags are 01_cistopic/topic_qc.py (run per model by
slurm/topics_select.sbatch). Exit 0 = report written; any inconsistency
(missing/extra grid value, differing settings or names between models, a
model pickle whose sha256 differs from its lda_manifest.tsv) is a hard stop.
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
from run_cistopic import (die, exclusion_text, h5ad_scope_names, log,  # noqa: E402
                          parse_exclude_specs, sha256_file)

METRICS = ["Minmo_2011", "loglikelihood", "Cao_Juan_2009", "Arun_2010"]
# stored-column name on model.metrics, and the direction pycisTopic optimises
STORED = {"Minmo_2011": "Mimno_2011", "loglikelihood": "loglikelihood",
          "Cao_Juan_2009": "Cao_Juan_2009", "Arun_2010": "Arun_2010"}
BEST = {"Minmo_2011": "max", "loglikelihood": "max", "Cao_Juan_2009": "min",
        "Arun_2010": "min"}
SETTINGS = ["n_iter", "random_state", "alpha", "alpha_by_topic", "eta", "top_topics_coh"]


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="topic_selection.py",
        description="S6b-2 selection checkpoint: metric curves + evaluate_models' "
                    "proposed K over the topic grid. Never binarises.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--models-from", required=True,
                    help="directory holding K<N>/Topic<N>.pkl (+ K<N>/lda_manifest.tsv) "
                         "for every grid value, i.e. $RUN_DIR/04_topics/models")
    ap.add_argument("--expect-grid", type=int, nargs="+", required=True,
                    help="the K grid (TOPIC_GRID); a missing or extra K is a hard stop")
    ap.add_argument("--h5ad", default=None,
                    help="02 atac.h5ad: model cell/region names must equal its "
                         "obs/var names exactly (obs after --exclude-obs-values)")
    ap.add_argument("--exclude-obs-values", action="append", default=[],
                    metavar="KEY=V1,V2",
                    help="A3: the exclusion the models were trained with (same "
                         "contract as run_cistopic.py). Needs --h5ad.")
    ap.add_argument("--expect-cells", type=int, default=None,
                    help="stop unless exactly this many cells are IN SCOPE")
    ap.add_argument("--expect-cells-in-file", type=int, default=None,
                    help="stop unless --h5ad itself holds exactly this many cells")
    ap.add_argument("--out-dir", required=True,
                    help="existing EMPTY directory for the report")
    ap.add_argument("--min-topics-coh", type=int, default=5,
                    help="evaluate_models(min_topics_coh=) (pycisTopic default)")
    return ap


def rescale(v):
    import numpy as np
    v = np.asarray(v, dtype=float)
    rng = v.max() - v.min()
    return (v - v.min()) / rng if rng != 0 else np.full_like(v, np.nan)


def metrics_table(models, min_topics_coh: int):
    """Raw + evaluate_models-style rescaled metrics and the re-computed proposal.
    Mirrors lda_models.evaluate_models @ 787ce42: Arun and Cao_Juan negated
    then min-max rescaled over ALL models; Mimno rescaled over K >= min_topics_coh
    only; loglikelihood rescaled over all; combined = sum over the
    K >= min_topics_coh rows; proposal = argmax (first on ties)."""
    import numpy as np
    import pandas as pd
    models = sorted(models, key=lambda m: int(m.n_topic))
    ks = [int(m.n_topic) for m in models]
    raw = {c: [float(m.metrics.loc["Metric", STORED[c]]) for m in models] for c in METRICS}
    df = pd.DataFrame({"K": ks})
    for c in METRICS:
        df[f"{STORED[c]}_raw"] = raw[c]
    elig = np.array([k >= min_topics_coh for k in ks])
    if not elig.any():
        die(f"no grid value >= min_topics_coh {min_topics_coh}")
    df["Arun_2010_rescaled"] = rescale([-x for x in raw["Arun_2010"]])
    df["Cao_Juan_2009_rescaled"] = rescale([-x for x in raw["Cao_Juan_2009"]])
    df["loglikelihood_rescaled"] = rescale(raw["loglikelihood"])
    mim = np.full(len(ks), np.nan)
    mim[elig] = rescale(np.asarray(raw["Minmo_2011"])[elig])
    df["Mimno_2011_rescaled"] = mim
    comb = np.full(len(ks), np.nan)
    comb[elig] = (df.loc[elig, ["Arun_2010_rescaled", "Cao_Juan_2009_rescaled",
                                "loglikelihood_rescaled", "Mimno_2011_rescaled"]]
                  .sum(axis=1, skipna=False).to_numpy())
    df["combined_rescaled"] = comb
    df["eligible_for_coherence"] = elig
    sub = comb[elig]
    if np.isnan(sub).any():
        recomputed = None
    else:
        recomputed = int(np.asarray(ks)[elig][int(np.argmax(sub))])
    per_metric = {}
    for c in METRICS:
        vals = np.asarray(raw[c], dtype=float)
        kk = np.asarray(ks)
        if c == "Minmo_2011":
            vals, kk = vals[elig], kk[elig]
        i = int(np.argmax(vals) if BEST[c] == "max" else np.argmin(vals))
        per_metric[STORED[c]] = int(kk[i])
    return df, recomputed, per_metric


def plot_curves(df, proposed: int, out_png: Path, out_pdf: Path) -> None:
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 5, figsize=(22, 4.2))
    panels = [("Mimno_2011_raw", "Mimno 2011 coherence (maximise)", df["eligible_for_coherence"]),
              ("loglikelihood_raw", "log-likelihood (maximise)", None),
              ("Cao_Juan_2009_raw", "Cao & Juan 2009 (minimise)", None),
              ("Arun_2010_raw", "Arun 2010 (minimise)", None)]
    for ax, (col, title, mask) in zip(axes[:4], panels):
        d = df if mask is None else df[mask]
        ax.plot(d["K"], d[col], marker="o", color="black")
        ax.axvline(proposed, color="grey", linestyle="--")
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("number of topics K")
        ax.set_xticks(list(df["K"]))
        ax.tick_params(axis="x", labelrotation=90, labelsize=8)
    ax = axes[4]
    for col, lab in (("Mimno_2011_rescaled", "Mimno_2011"),
                     ("loglikelihood_rescaled", "loglikelihood"),
                     ("Cao_Juan_2009_rescaled", "inv Cao_Juan_2009"),
                     ("Arun_2010_rescaled", "inv Arun_2010")):
        ax.plot(df["K"], df[col], marker="o", linestyle="--", label=lab)
    ax.axvline(proposed, color="grey", linestyle="--")
    ax.set_title(f"rescaled (evaluate_models); proposed K = {proposed}", fontsize=10)
    ax.set_xlabel("number of topics K")
    ax.set_xticks(list(df["K"]))
    ax.tick_params(axis="x", labelrotation=90, labelsize=8)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    fig.savefig(out_pdf)
    plt.close(fig)


def read_manifest(p: Path) -> dict:
    out = {}
    for line in p.read_text().splitlines()[1:]:
        if "\t" in line:
            k, v = line.split("\t", 1)
            out[k] = v
    return out


def main() -> None:
    args = build_parser().parse_args()
    src = Path(args.models_from).expanduser()
    out = Path(args.out_dir).expanduser()
    if not src.is_dir():
        die(f"--models-from {src} is not a directory")
    if not out.is_dir():
        die(f"--out-dir {out} does not exist (the sbatch creates it fresh)")
    if any(out.iterdir()):
        die(f"--out-dir {out} is not empty; refusing to overwrite")
    if not args.h5ad and (args.exclude_obs_values or args.expect_cells is not None
                          or args.expect_cells_in_file is not None):
        die("--exclude-obs-values/--expect-cells* need --h5ad")
    grid = list(args.expect_grid)
    if len(set(grid)) != len(grid):
        die(f"--expect-grid has duplicates: {grid}")

    found = sorted(int(p.name[1:]) for p in src.iterdir()
                   if p.is_dir() and p.name.startswith("K") and p.name[1:].isdigit())
    if sorted(grid) != found:
        die(f"{src} holds K dirs {found}; expected exactly the grid {sorted(grid)}")

    import pandas as pd
    models, prov = [], []
    for k in sorted(grid):
        pkl = src / f"K{k}" / f"Topic{k}.pkl"
        man = src / f"K{k}" / "lda_manifest.tsv"
        if not pkl.is_file() or not man.is_file():
            die(f"K={k}: need {pkl} and {man} (an unfinished array task?)")
        mf = read_manifest(man)
        sha = sha256_file(pkl)
        if mf.get(f"model_K{k}_sha256") != sha:
            die(f"K={k}: {pkl} sha256 {sha} != lda_manifest {mf.get(f'model_K{k}_sha256')}")
        with pkl.open("rb") as fh:
            m = pickle.load(fh)
        if int(m.n_topic) != k:
            die(f"{pkl} holds a model with {m.n_topic} topics, not {k}")
        models.append(m)
        prov.append({"K": k, "pkl": str(pkl), "sha256": sha,
                     **{s: str(m.parameters.loc[s, "Parameter"]) for s in SETTINGS}})
    provdf = pd.DataFrame(prov)
    for s in SETTINGS:
        if provdf[s].nunique() != 1:
            die(f"models differ in LDA setting {s}: {provdf[[ 'K', s]].to_dict('records')}")

    ref_cells = list(models[0].cell_topic.columns)
    ref_regions = list(models[0].topic_region.index)
    for m in models[1:]:
        if list(m.cell_topic.columns) != ref_cells or list(m.topic_region.index) != ref_regions:
            die(f"model K={m.n_topic}: cell/region names differ from K={models[0].n_topic}")
    scope_line = []
    if args.h5ad:
        cells, regions, excluded, recs = h5ad_scope_names(
            args.h5ad, parse_exclude_specs(args.exclude_obs_values),
            args.expect_cells, args.expect_cells_in_file)
        if cells != ref_cells or regions != ref_regions:
            die(f"model names differ from {args.h5ad} obs/var names in scope "
                f"({len(excluded)} cells excluded)")
        log.info("model cell/region names == %s obs/var names (%d cells excluded)",
                 args.h5ad, len(excluded))
        scope_line = [f"cells excluded from {args.h5ad}: {len(excluded)} "
                      f"({exclusion_text(recs)})"]

    df, recomputed, per_metric = metrics_table(models, args.min_topics_coh)

    from pycisTopic.lda_models import evaluate_models
    # VERIFIED evaluate_models(models, select_model=None, return_model=True,
    #   metrics=[...4...], min_topics_coh=5, plot=True, ..., save=None) @ 787ce42
    chosen = evaluate_models(models, select_model=None, return_model=True,
                             min_topics_coh=args.min_topics_coh, plot=False,
                             save=str(out / "evaluate_models.pdf"))
    proposed = int(chosen.n_topic)
    agree = (recomputed == proposed)

    df.to_csv(out / "topic_metrics.tsv", sep="\t", index=False, float_format="%.6g")
    provdf.to_csv(out / "models_provenance.tsv", sep="\t", index=False)
    plot_curves(df, proposed, out / "topic_metric_curves.png", out / "topic_metric_curves.pdf")

    lines = [
        "TOPIC MODEL SELECTION CHECKPOINT (S6b-2) -- Ted chooses K; nothing is binarised here",
        f"models: {src}  grid: {' '.join(map(str, sorted(grid)))}",
        "settings (identical across models): " + ", ".join(
            f"{s}={provdf[s].iloc[0]}" for s in SETTINGS),
        f"cells x regions: {len(ref_cells)} x {len(ref_regions)}",
        *scope_line,
        "",
        f"evaluate_models proposed K: {proposed}",
        f"re-computed (this script, same formula): {recomputed}  "
        f"{'(agrees)' if agree else '*** DISAGREES -- trust evaluate_models; table may be wrong ***'}",
        "each metric's own best K: " + ", ".join(f"{k}={v}" for k, v in per_metric.items()),
        ("metrics agree on one K" if len(set(per_metric.values())) == 1 else
         "metrics DISAGREE on the best K -- Ted chooses (S6b-2)"),
        "",
        df.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "files: topic_metrics.tsv, topic_metric_curves.png/.pdf, evaluate_models.pdf, "
        "models_provenance.tsv; per-K topic QC flags under ../topic_qc/K<N>/",
    ]
    (out / "selection_report.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    log.info("selection report -> %s", out / "selection_report.txt")
    if not agree:
        log.warning("re-computed K %s != evaluate_models K %s", recomputed, proposed)


if __name__ == "__main__":
    main()
