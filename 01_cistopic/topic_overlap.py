#!/usr/bin/env python3
"""
01_cistopic/topic_overlap.py -- do the topics of one model repeat each other,
and does a larger K hold programs a smaller K does not?

Written for the AML selection checkpoint (A7). The metric curves name the best K
OF THE GRID; they cannot say whether the extra topics of a larger model are new
programs or one program split into near-copies. This asks that, and nothing else.

It binarises IN MEMORY with the binarise stage's own call --
binarize_topics(target='region', method='ntop', ntop=TOPIC_NTOP) -- so the sets
compared here are the sets that stage would write. It writes NO BED and no region
list, creates no region-set folder, and chooses no K. Ted decides (S6b-2, A7).

OVERLAP is shared regions / the SMALLER of the two sets: "this much of the
smaller topic sits inside the larger one". At a fixed ntop the two sets are the
same size anyway, so this is a monotone transform of the Jaccard index and reads
more directly.

Reported per level (TOPIC_OVERLAP_REPORT), side by side so that no single level
has to be believed:
  within K   each topic's nearest OTHER topic, with the top patient of both; how
             many topics have a partner at the level; and the number of GROUPS
             when topics at or above the level are joined -- the count of
             distinct programs the model actually holds.
  across K   each topic's best match in the other model, and how many topics have
             no match at the level: candidates for programs only that K finds.
Nothing is filtered or excluded here.
"""

from __future__ import annotations

import argparse
import pickle
import sys
from pathlib import Path

sys.dont_write_bytecode = True      # importing run_cistopic must not write __pycache__ into the clone
sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_cistopic import (die, exclusion_text, h5ad_scope_names, log,  # noqa: E402
                          parse_exclude_specs, sha256_file)


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="topic_overlap.py",
        description="Region-set overlap of topics, within and across K. Reports "
                    "only: never writes a region set, never chooses K.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--models-from", required=True,
                    help="directory holding K<N>/Topic<N>.pkl (+ lda_manifest.tsv), "
                         "i.e. $RUN_DIR/04_topics/models")
    ap.add_argument("--ks", type=int, nargs="+", required=True,
                    help="the K values to compare (TOPIC_OVERLAP_KS)")
    ap.add_argument("--ntop", type=int, required=True,
                    help="regions per topic: the binarise stage's TOPIC_NTOP")
    ap.add_argument("--levels", type=float, nargs="+", required=True,
                    help="overlap levels to report at (TOPIC_OVERLAP_REPORT). Each "
                         "is a REPORTING level; none excludes anything.")
    ap.add_argument("--h5ad", required=True,
                    help="02 atac.h5ad: every model's cell/region names must equal "
                         "its obs/var names in scope")
    ap.add_argument("--exclude-obs-values", action="append", default=[],
                    metavar="KEY=V1,V2",
                    help="A3: the exclusion the models were trained with")
    ap.add_argument("--expect-cells", type=int, default=None,
                    help="stop unless exactly this many cells are IN SCOPE")
    ap.add_argument("--expect-cells-in-file", type=int, default=None,
                    help="stop unless --h5ad itself holds exactly this many cells")
    ap.add_argument("--flags-from", required=True,
                    help="selection topic_qc directory (K<N>/topic_qc_flags.tsv): the "
                         "top patient of every topic travels with the overlap, so a "
                         "near-duplicate pair can be read against whose cells it is")
    ap.add_argument("--out-dir", required=True, help="created; must not exist")
    return ap


# ---------------------------------------------------------------------------
# pure functions (unit-tested in tests/fixtures_aml_select.py)
# ---------------------------------------------------------------------------
def overlap(A, B):
    """A, B: regions x topics, true where the topic holds the region.
    -> dense (topics of A) x (topics of B): shared regions / the SMALLER set."""
    import numpy as np
    import scipy.sparse as sp

    def rows(M):                       # -> sparse topics x regions, 0/1
        if sp.issparse(M):
            return sp.csr_matrix(M.T, dtype=np.int32)
        return sp.csr_matrix(np.asarray(M, dtype=bool).T.astype(np.int32))
    Sa, Sb = rows(A), rows(B)
    if Sa.shape[1] != Sb.shape[1]:
        die(f"overlap: {Sa.shape[1]} regions against {Sb.shape[1]}; not the same object")
    inter = np.asarray((Sa @ Sb.T).todense(), dtype=float)
    sa = np.asarray(Sa.sum(axis=1), dtype=float).ravel()
    sb = np.asarray(Sb.sum(axis=1), dtype=float).ravel()
    small = np.minimum(sa[:, None], sb[None, :])
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(small > 0, inter / small, 0.0)


def group_sizes(M, level: float):
    """Topics joined when their overlap reaches `level` (inclusive): the size of
    each group, largest first. Flood fill; no scipy dependency.

    Joining is SINGLE LINKAGE, so one chain of merely-similar topics can swallow
    most of a model at a low level. That is why the size of the largest group is
    reported beside the count: without it the count reads as a number of programs
    when it can be a number of chains."""
    import numpy as np
    A = np.asarray(M) >= level
    n = A.shape[0]
    seen, out = np.zeros(n, dtype=bool), []
    for s in range(n):
        if seen[s]:
            continue
        todo, size = [s], 0
        seen[s] = True
        while todo:
            i = todo.pop()
            size += 1
            for j in np.flatnonzero(A[i] & ~seen):
                seen[j] = True
                todo.append(int(j))
        out.append(size)
    return sorted(out, reverse=True)


def n_groups(M, level: float) -> int:
    """How many groups the square matrix M falls into at `level`."""
    return len(group_sizes(M, level))


def nearest_other(M, names):
    """Each topic's nearest OTHER topic and that overlap (the diagonal, a topic
    with itself, is never the answer)."""
    import numpy as np
    import pandas as pd
    X = np.array(M, dtype=float, copy=True)
    np.fill_diagonal(X, -1.0)
    idx = X.argmax(axis=1)
    return pd.DataFrame({"topic": list(names),
                         "nearest_topic": [names[i] for i in idx],
                         "overlap": X[np.arange(len(names)), idx]})


def binarised_sets(model, ntop: int, regions):
    """The binarise stage's own call, in memory. -> (regions x topics bool,
    topic names). Nothing is written."""
    import numpy as np
    from types import SimpleNamespace
    from pycisTopic.topic_binarization import binarize_topics
    # VERIFIED (787ce42) binarize_topics reads only cistopic_obj.selected_model
    # (topic_region), exactly as run_cistopic.py --stage binarize does.
    out = binarize_topics(SimpleNamespace(selected_model=model), target="region",
                          method="ntop", ntop=ntop, plot=False)
    names = [f"Topic{i}" for i in range(1, int(model.n_topic) + 1)]
    if sorted(out) != sorted(names):
        die(f"binarize_topics returned {sorted(out)[:5]}..., expected Topic1..Topic{len(names)}")
    pos = {r: i for i, r in enumerate(regions)}
    A = np.zeros((len(regions), len(names)), dtype=bool)
    for ti, name in enumerate(names):
        idx = list(out[name].index)
        try:
            A[[pos[r] for r in idx], ti] = True
        except KeyError as exc:                 # a region the object does not hold
            die(f"{name}: binarised region {exc} is not one of the object's regions")
        if not A[:, ti].any():
            die(f"{name}: EMPTY region set at ntop={ntop}")
    return A, names


def load_model(models_from: Path, k: int):
    """One grid model, sha256 checked against its own manifest, as every other
    stage checks it. -> (model, sha256)."""
    d = models_from / f"K{k}"
    pkl, man = d / f"Topic{k}.pkl", d / "lda_manifest.tsv"
    for p in (pkl, man):
        if not p.is_file():
            die(f"K={k}: {p} not found (is the grid complete?)")
    want = None
    for line in man.read_text().splitlines():
        if line.startswith(f"model_K{k}_sha256\t"):
            want = line.split("\t", 1)[1].strip()
    if want is None:
        die(f"K={k}: no model_K{k}_sha256 in {man}")
    got = sha256_file(pkl)
    if got != want:
        die(f"K={k}: {pkl} sha256 {got} != lda_manifest {want}")
    with pkl.open("rb") as fh:
        model = pickle.load(fh)
    if int(model.n_topic) != k:
        die(f"{pkl} holds a model with {model.n_topic} topics, not {k}")
    return model, got


def top_patient(flags_from, k: int, names):
    """The top patient of every topic, from the selection run's flags table.
    Hard stop on a K without one: a silently missing annotation is worse than none."""
    import pandas as pd
    p = Path(flags_from) / f"K{k}" / "topic_qc_flags.tsv"
    if not p.is_file():
        die(f"--flags-from: {p} is missing; every compared K must carry its flags")
    df = pd.read_csv(p, sep="\t")
    for c in ("topic", "AML_top_patient"):
        if c not in df.columns:
            die(f"{p}: column {c!r} missing; have {list(df.columns)}")
    s = df.set_index("topic")["AML_top_patient"]
    missing = [n for n in names if n not in s.index]
    if missing:
        die(f"{p}: no row for {len(missing)} topics, e.g. {missing[:3]}")
    return s.reindex(names)


# ---------------------------------------------------------------------------
def main() -> None:
    import numpy as np
    import pandas as pd

    args = build_parser().parse_args()
    ks = sorted(args.ks)
    if len(set(ks)) != len(ks):
        die(f"--ks has duplicates: {args.ks}")
    if len(ks) < 2:
        die("--ks needs two or more values to compare")
    levels = list(args.levels)
    if not levels or any(not (0 < lv <= 1) for lv in levels):
        die(f"--levels must each be in (0, 1], got {levels}")
    if args.ntop < 1:
        die("--ntop must be >= 1")
    out = Path(args.out_dir).expanduser()
    if out.exists():
        die(f"--out-dir {out} exists; refusing to overwrite")
    models_from = Path(args.models_from).expanduser()
    if not models_from.is_dir():
        die(f"--models-from {models_from} is not a directory")

    cells, regions, excluded, recs = h5ad_scope_names(
        args.h5ad, parse_exclude_specs(args.exclude_obs_values), args.expect_cells,
        args.expect_cells_in_file)
    if args.ntop >= len(regions):
        die(f"--ntop {args.ntop} >= {len(regions)} regions (binarize_topics indexes "
            f"data.iloc[ntop], TRAP 8)")
    log.info("%s: %d cells in scope (%d excluded: %s), %d regions",
             args.h5ad, len(cells), len(excluded), exclusion_text(recs), len(regions))

    sets, names, pat, shas = {}, {}, {}, {}
    for k in ks:
        model, shas[k] = load_model(models_from, k)
        if list(model.cell_topic.columns) != cells:
            die(f"K={k}: model cell names != {args.h5ad} obs_names in scope "
                f"({len(excluded)} excluded)")
        if list(model.topic_region.index) != regions:
            die(f"K={k}: model region names != {args.h5ad} var_names")
        sets[k], names[k] = binarised_sets(model, args.ntop, regions)
        del model                                   # one model resident at a time
        pat[k] = top_patient(args.flags_from, k, names[k])
        log.info("K=%d: %d topics binarised at ntop=%d (sha256 %s)",
                 k, len(names[k]), args.ntop, shas[k][:16])

    out.mkdir(parents=True)
    within, wsum, across, asum = [], [], [], []
    for k in ks:
        M = overlap(sets[k], sets[k])
        pd.DataFrame(M, index=names[k], columns=names[k]).to_csv(
            out / f"overlap_within_K{k}.tsv", sep="\t", float_format="%.6g")
        near = nearest_other(M, names[k])
        near.insert(0, "K", k)
        near["top_patient"] = pat[k].to_numpy()
        near["nearest_top_patient"] = pat[k].reindex(near["nearest_topic"]).to_numpy()
        within.append(near)
        distinct = int(np.asarray(sets[k]).any(axis=1).sum())
        for lv in levels:
            sizes = group_sizes(M, lv)
            wsum.append({"K": k, "level": lv,
                         "topics_with_partner": int((near["overlap"] >= lv).sum()),
                         "groups": len(sizes), "largest_group": sizes[0],
                         "distinct_regions": distinct})
        for other in ks:
            if other == k:
                continue
            X = overlap(sets[k], sets[other])
            best = X.max(axis=1)
            across.append(pd.DataFrame({"K": k, "other_K": other, "topic": names[k],
                                        "overlap": best}))
            for lv in levels:
                asum.append({"K": k, "other_K": other, "level": lv,
                             "topics_without_match": int((best < lv).sum())})
    within_tbl = pd.concat(within, ignore_index=True)
    across_tbl = pd.concat(across, ignore_index=True)
    wsum_tbl, asum_tbl = pd.DataFrame(wsum), pd.DataFrame(asum)
    for df, name in ((within_tbl, "nearest_within_K"), (wsum_tbl, "summary_within_K"),
                     (across_tbl, "best_match_across_K"), (asum_tbl, "summary_across_K")):
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False, float_format="%.6g")

    lines = ["TOPIC OVERLAP REPORTED",
             f"models: {models_from}",
             f"K compared: {' '.join(map(str, ks))}   ntop: {args.ntop}   "
             f"levels: {' '.join(f'{lv:g}' for lv in levels)}",
             f"regions: {len(regions)}; cells in scope {len(cells)} "
             f"({len(excluded)} excluded: {exclusion_text(recs)})",
             "model sha256: " + ", ".join(f"K{k} {shas[k][:16]}" for k in ks),
             "binarise call: binarize_topics(target='region', method='ntop', "
             f"ntop={args.ntop}) -- the binarise stage's own call, in memory",
             "overlap = shared regions / the SMALLER set",
             "",
             "REPORT ONLY -- no region set was written, no topic excluded, no K chosen.",
             "",
             "WITHIN K -- a topic's nearest OTHER topic, and the number of groups when "
             "topics at or above the level are joined:",
             wsum_tbl.to_string(index=False),
             "",
             "nearest-topic overlap, five-number summary per K:",
             within_tbl.groupby("K")["overlap"].describe()[
                 ["min", "25%", "50%", "75%", "max"]].to_string(),
             "",
             "ACROSS K -- topics whose best match in the other model falls BELOW the "
             "level (candidates for programs only one K finds):",
             asum_tbl.to_string(index=False),
             "",
             "How to read this. GROUPS counts what is left when topics at or above "
             "the level are joined, and LARGEST_GROUP says whether that count means "
             "what it looks like: joining is SINGLE LINKAGE, so at a low level one "
             "chain of merely-similar topics can swallow most of the model, and the "
             "count then describes chaining rather than programs. Read groups only "
             "where largest_group is small. A larger K worth taking shows the "
             "nearest-topic overlap NOT rising with K, groups tracking K, and "
             "topics_without_match above zero against the smaller models; a larger K "
             "that only splits shows the nearest-topic overlap climbing and few "
             "topics without a match. The top patient travels beside every pair, "
             "because two topics of one patient repeating each other and two "
             "patients' topics agreeing are different findings.",
             "",
             "files: nearest_within_K.tsv, summary_within_K.tsv, "
             "best_match_across_K.tsv, summary_across_K.tsv, overlap_within_K<N>.tsv"]
    (out / "overlap_report.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    log.info("overlap report -> %s", out / "overlap_report.txt")


if __name__ == "__main__":
    main()
