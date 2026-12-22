#!/usr/bin/env python3
"""
tests/fixtures_aml_select.py -- fixtures and checks for the AML select stage.
Driven by tests/test_aml_select.sh, always inside a FRESH run directory.

  make   --root R --code C   an A1-shaped atac.h5ad (covariates, patient and label
                             in obs), the pycisTopic/MALLET/conda stubs of
                             fixtures_topics.py, RUN_DIR with its gates, and
                             C/config/aml.fixture.env = the REAL config/aml.env
                             with only paths, pins, counts and grid replaced. A key
                             the job needs but aml.env lacks therefore fails here.
  plant  --root R            overwrite two topics of the K=6 model with known answers
  check  --root R            the select job's outputs, recomputed from the h5ad
  check-overlap --root R     the overlap job's outputs, recomputed from the models
  check-binarize --root R    the binarise stage's BEDs, recomputed from the model
  cli    --root R --code C   topic_qc / topic_selection / binarize refusals, Gini

Cohort: five patients. P3 has three specimens; S3b and S3c are the A3 exclusion.
Cells are shuffled, so the excluded ones are not a tail that slicing would hide.
"""
from __future__ import annotations

import argparse
import os
import pickle
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fixtures_topics as ft  # noqa: E402

SPECS = [("P1", "S1", 60), ("P2", "S2", 50), ("P3", "S3a", 40), ("P3", "S3b", 20),
         ("P3", "S3c", 10), ("P4", "S4", 60), ("P5", "S5", 30)]
EXCL = ["S3b", "S3c"]
N_FILE = sum(n for _, _, n in SPECS)
N_SCOPE = N_FILE - 30
LABELS = ["GMP", "HSC", "CD14_Mono_1"]
GRID = [4, 6, 8]


def make(root: Path, code: Path) -> None:
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    root = root.resolve()
    stubs = root / "stubs" / "pycisTopic"
    stubs.mkdir(parents=True)
    for name, text in (("__init__.py", ft.STUB_INIT), ("cistopic_class.py", ft.STUB_CISTOPIC_CLASS),
                       ("lda_models.py", ft.STUB_LDA), ("topic_binarization.py", ft.STUB_BIN),
                       ("topic_qc.py", ft.STUB_QC)):
        (stubs / name).write_text(text)
    env = root / "fake_conda" / "envs" / "scenicplus"
    (env / "bin").mkdir(parents=True)
    (env / "lib").mkdir()
    (env / "bin" / "python").write_text(
        f'#!/bin/bash\nexport PYTHONPATH="{root / "stubs"}${{PYTHONPATH:+:$PYTHONPATH}}"\n'
        f'export PYTHONDONTWRITEBYTECODE=1\nexec "{sys.executable}" "$@"\n')
    (env / "bin" / "mallet").write_text(ft.FAKE_MALLET)
    (env / "bin" / "java").write_text(ft.FAKE_JAVA)
    for f in ("python", "mallet", "java"):
        os.chmod(env / "bin" / f, 0o755)
    hook = root / "fake_conda" / "etc" / "profile.d"
    hook.mkdir(parents=True)
    (hook / "conda.sh").write_text(ft.FAKE_CONDA_SH)

    rng = np.random.default_rng(20261222)
    rows = [(p, s, i) for p, s, n in SPECS for i in range(n)]
    rows = [rows[i] for i in rng.permutation(len(rows))]
    pat = np.array([r[0] for r in rows])
    spec = np.array([r[1] for r in rows])
    num = np.array([r[2] for r in rows])
    # P1 and P2 alternate emulsions; the others sit in one, as 16 of the 37 do
    emul = np.where(np.isin(pat, ["P1", "P2"]) & (num % 2 == 1), "gem2", "gem1")
    obs = pd.DataFrame({
        "Sample": pd.Categorical([f"S{s}" for s in spec]),       # a prefix, as on ARC
        "Emulsion": pd.Categorical(emul),
        "nFrags": rng.integers(2_000, 50_000, len(rows)).astype(np.int64),
        "TSSEnrichment": rng.uniform(4, 30, len(rows)),
        "granja_predicted_celltype": pd.Categorical([LABELS[i % 3] for i in num]),
        "specimen": pd.Categorical(spec), "patient_id": pd.Categorical(pat),
    }, index=[f"S{s}#{e}+{i:04d}" for s, e, i in zip(spec, emul, num)])
    dense = rng.poisson(0.35, size=(len(rows), ft.N_REGIONS)).astype(np.int32)
    dense[np.arange(len(rows)), rng.integers(0, ft.N_REGIONS, len(rows))] += 1
    inscope = np.flatnonzero(~np.isin(spec, EXCL))
    dense[rng.choice(inscope, ft.N_REGIONS), np.arange(ft.N_REGIONS)] += 1   # no peak empties
    data = root / "inputs"
    data.mkdir()
    ad.AnnData(X=sp.csr_matrix(dense), obs=obs,
               var=pd.DataFrame(index=ft.region_names())).write_h5ad(data / "atac.h5ad")

    run = root / "run"
    (run / "jobs").mkdir(parents=True)
    (run / "00_env_check").mkdir()
    (run / "00_env_check" / "G1_RESULT.txt").write_text("G1 PASS\nfixture\n")
    (root / "node_scratch").mkdir()
    pin = ft.sha256(data / "atac.h5ad")
    repl = {
        "B2_CODE_EXPECTED": code.resolve(), "RUN_DIR": run,
        "CONDA_BASE": root / "fake_conda", "SCPLUS_ENV": env,
        "ATAC_H5AD": data / "atac.h5ad", "ATAC_H5AD_SHA256": pin,
        "STAGE27_H5AD": data / "atac.h5ad", "STAGE27_H5AD_SHA256": pin,
        "EXCLUDE_SPECIMENS": '"S3b S3c"',
        "EXPECT_ATAC_CELLS": N_FILE, "EXPECT_ATAC_CELLS_IN_SCOPE": N_SCOPE,
        "EXPECT_ATAC_PEAKS": ft.N_REGIONS,
        "TOPIC_GRID": '"4 6 8"', "TOPIC_GRID_SIGNED_OFF": '"4 6 8"',
        "TOPIC_NTOP": ft.NTOP, "TOPIC_OVERLAP_KS": '"4 6 8"',
        "TOPIC_K_SIGNED_OFF": 6, "TOPIC_EXCLUDE_SIGNED_OFF": "2:5",
        "TOPIC_PILOT_MATRIX": '"6:20:2"', "TOPIC_SCRATCH_MIN_GB": 0,
    }
    out, seen = [], set()
    for line in (code / "config" / "aml.env").read_text().splitlines():
        m = re.match(r"^([A-Z0-9_]+)=", line)
        if m and m.group(1) in repl:
            line = f"{m.group(1)}={repl[m.group(1)]}"
            seen.add(m.group(1))
        out.append(line)
    if set(repl) - seen:
        sys.exit(f"aml.env lacks keys the fixture replaces: {sorted(set(repl) - seen)}")
    (code / "config" / "aml.fixture.env").write_text("\n".join(out) + "\n")
    pd_ = run / "04_topics" / "pilot" / "K6_i20_t2"
    pd_.mkdir(parents=True)
    (pd_ / "pilot_summary.txt").write_text("TOPIC PILOT DONE\n")
    print(f"fixture: {N_FILE} cells in file, {N_SCOPE} in scope")


def _obs(root):
    import anndata as ad
    return ad.read_h5ad(root / "inputs" / "atac.h5ad").obs


def _model(root, k):
    sys.path.insert(0, str(root / "stubs"))
    p = root / "run" / "04_topics" / "models" / f"K{k}" / f"Topic{k}.pkl"
    with p.open("rb") as fh:
        return pickle.load(fh), p


def plant(root: Path) -> None:
    """Topic1 = carried by P2 alone but split over both emulsions (F1, not F3);
    Topic2 = log10 nFrags (F2). In K=8, Topic3's regions = Topic1's (a duplicate).
    Re-records each model's sha256 in its manifest."""
    import numpy as np
    m, p = _model(root, 6)
    o = _obs(root).loc[list(m.cell_topic.columns)]
    m.cell_topic.iloc[0] = np.where(o["patient_id"].astype(str) == "P2", 1.0, 0.0005)
    m.cell_topic.iloc[1] = np.log10(o["nFrags"].to_numpy(float))
    _resave(m, p, 6)
    m, p = _model(root, 8)
    m.topic_region["Topic3"] = m.topic_region["Topic1"].to_numpy()
    _resave(m, p, 8)


def _resave(m, p, k):
    with p.open("wb") as fh:
        pickle.dump(m, fh)
    man = p.parent / "lda_manifest.tsv"
    man.write_text(re.sub(rf"(?m)^model_K{k}_sha256\t.*$", f"model_K{k}_sha256\t{ft.sha256(p)}",
                          man.read_text()))


def top_sets(m, n):
    """Independent of pycisTopic and the stub: smooth, then the n largest."""
    import numpy as np
    b = m.topic_region.to_numpy(float)
    s = b * (np.log(b + 1e-100) - np.log(b + 1e-100).mean(axis=1, keepdims=True))
    r = np.array(m.topic_region.index)
    return {t: set(r[np.argsort(-s[:, i])[:n]]) for i, t in enumerate(m.topic_region.columns)}


def check_overlap(root: Path) -> None:
    import numpy as np
    import pandas as pd
    C = ft.Checks()
    root = root.resolve()
    rep = root / "run" / "04_topics" / "overlap" / "report"
    S = {k: top_sets(_model(root, k)[0], ft.NTOP) for k in GRID}

    def ov(a, b):
        return len(a & b) / min(len(a), len(b))
    near = pd.read_csv(rep / "nearest_within_K.tsv", sep="\t")
    summ = pd.read_csv(rep / "summary_within_K.tsv", sep="\t")
    cross = pd.read_csv(rep / "best_match_across_K.tsv", sep="\t")
    csum = pd.read_csv(rep / "summary_across_K.tsv", sep="\t")
    for k in GRID:
        O = pd.read_csv(rep / f"overlap_within_K{k}.tsv", sep="\t", index_col=0)
        want = pd.DataFrame({b: {a: ov(S[k][a], S[k][b]) for a in S[k]} for b in S[k]})
        C.ok(np.allclose(O, want.loc[O.index, O.columns], atol=1e-4), f"K{k}: pairwise overlap recomputed")
        n = near[near.K == k].set_index("topic")
        w = want.where(~np.eye(k, dtype=bool)).max(axis=1)
        C.ok(np.allclose(n["overlap"], w.loc[n.index], atol=1e-4) and (n["nearest_topic"] != n.index).all(),
             f"K{k}: nearest OTHER topic")
        q = pd.read_csv(root / "run/04_topics/selection/topic_qc" / f"K{k}" / "topic_qc_flags.tsv", sep="\t").set_index("topic")
        C.ok((n["top_patient"] == q.loc[n.index, "AML_top_patient"]).all() and
             (n["nearest_top_patient"].to_numpy() == q.loc[n["nearest_topic"], "AML_top_patient"].to_numpy()).all(),
             f"K{k}: top patients beside both topics")
        for lv in (0.25, 0.5, 0.75):
            r = summ[(summ.K == k) & (summ.level == lv)].iloc[0]
            left, groups, biggest = set(S[k]), 0, 0
            while left:                                 # flood fill, not scipy
                todo, groups, size = [left.pop()], groups + 1, 0
                while todo:
                    a = todo.pop()
                    size += 1
                    hit = {b for b in left if ov(S[k][a], S[k][b]) >= lv}
                    left -= hit
                    todo += hit
                biggest = max(biggest, size)
            C.ok(r.topics_with_partner == (w >= lv).sum() and r.groups == groups and
                 r.largest_group == biggest and
                 r.distinct_regions == len(set().union(*S[k].values())),
                 f"K{k} level {lv}: counts, groups, largest group, regions")
        for b in GRID:
            if b == k:
                continue
            x = cross[(cross.K == k) & (cross.other_K == b)].set_index("topic")["overlap"]
            best = {t: max(ov(S[k][t], u) for u in S[b].values()) for t in S[k]}
            c = csum[(csum.K == k) & (csum.other_K == b) & (csum.level == 0.5)].iloc[0]
            C.ok(np.allclose(x, [best[t] for t in x.index], atol=1e-4) and
                 c.topics_without_match == sum(v < 0.5 for v in best.values()), f"K{k} vs K{b}: best matches")
    d = near[near.K == 8].set_index("topic")
    C.ok(d.loc["Topic1", "nearest_topic"] == "Topic3" and d.loc["Topic3", "nearest_topic"] == "Topic1" and
         d.loc["Topic1", "overlap"] == 1 and summ[(summ.K == 8) & (summ.level == 0.75)].groups.iloc[0] == 7,
         "planted duplicate in K8: found, and joined into one group")
    fam = root / "cli" / "rs0" / "T"
    B = {p.stem: set(p.read_text().split("\n")) - {""} for p in fam.glob("*.bed")}
    O = pd.read_csv(rep / "overlap_within_K6.tsv", sep="\t", index_col=0)
    C.ok(len(B) == 6 and all(abs(O.loc[a, b] - ov(B[a], B[b])) < 1e-4 for a in B for b in B),
         "K6: same overlaps as the BEDs --stage binarize writes")
    txt = (rep / "overlap_report.txt").read_text()
    C.ok(txt.startswith("TOPIC OVERLAP REPORTED\n") and "REPORT ONLY" in txt, "report: marker and scope")
    names = {p.name for p in rep.iterdir()}
    C.ok(names == {"overlap_report.txt", "nearest_within_K.tsv", "summary_within_K.tsv",
                   "best_match_across_K.tsv", "summary_across_K.tsv",
                   *(f"overlap_within_K{k}.tsv" for k in GRID)} and "chr1:" not in
         "".join(p.read_text() for p in rep.iterdir()), "no BED, no region list anywhere in the output")
    C.ok(not list((root / "run").rglob("*.bed")) and not (root / "run" / "01_atac").exists(),
         "run directory still has no region set")
    C.done()


def check_binarize(root: Path) -> None:
    """The BEDs the binarise stage wrote must BE the sets the overlap check
    measured, for exactly the topics the decision kept."""
    import pandas as pd
    C = ft.Checks()
    root = root.resolve()
    out = root / "run" / "04_topics" / "binarize"
    fam = root / "run" / "01_atac" / "region_sets" / "Topics_ntop_5000"
    kept = ["Topic1", "Topic3", "Topic4", "Topic6"]          # K=6 less 2 and 5
    S = top_sets(_model(root, 6)[0], ft.NTOP)
    beds = sorted(p.name for p in fam.iterdir())
    C.ok(beds == [f"{t}.bed" for t in kept], f"family folder holds exactly the kept topics: {beds}")
    for t in kept:
        rows = [l.split("\t") for l in (fam / f"{t}.bed").read_text().splitlines() if l]
        C.ok(all(len(r) == 3 for r in rows), f"{t}.bed: three columns")
        got = {f"{c}:{a}-{b}" for c, a, b in rows}
        C.ok(got == S[t] and len(rows) == ft.NTOP,
             f"{t}.bed: the top-{ft.NTOP} regions of that topic, recomputed")
        C.ok(rows == sorted(rows, key=lambda r: (r[0], int(r[1]), int(r[2]))),
             f"{t}.bed: sorted by chromosome then coordinate (TRAP 10)")
    C.ok((out / "expected_beds.txt").read_text().split() == [f"{t}.bed" for t in kept],
         "expected_beds.txt is the G6 interface list")
    man = (out / "binarize_manifest.tsv").read_text()
    C.ok("exclude_obs_values\tspecimen=S3b,S3c\n" in man and f"n_cells\t{N_SCOPE}\n" in man and
         "n_cells_excluded\t30\n" in man,
         "manifest records the A3 scope the model was trained on")
    C.ok("excluded_topics\tTopic2,Topic5\n" in man, "manifest records the excluded topics")
    dec = (out / "decision.txt").read_text()
    C.ok("K=6\n" in dec and "TOPIC_EXCLUDE=2:5\n" in dec and "TOPIC_K_SIGNED_OFF=6\n" in dec and
         "TOPIC_EXCLUDE_SIGNED_OFF=2:5\n" in dec and "n_kept=4\n" in dec,
         "decision.txt records both the submit values and the signed-off ones")
    summ = pd.read_csv(out / "binarize_summary.tsv", sep="\t")
    C.ok(sorted(summ[summ.status == "excluded"].topic) == ["Topic2", "Topic5"] and
         len(summ[summ.status == "kept"]) == 4, "summary marks the kept and excluded topics")
    C.ok(not (root / "run" / "01_atac" / "cistopic_obj.pkl").exists(), "the cisTopic guard stayed absent")
    C.done()


def pairwise_gini(x):
    import numpy as np
    x = np.asarray(x, float)
    return np.abs(x[:, None] - x[None, :]).sum() / 2 / (len(x) ** 2 * x.mean())


def check(root: Path) -> None:
    import numpy as np
    import pandas as pd
    C = ft.Checks()
    root = root.resolve()
    sel = root / "run" / "04_topics" / "selection"
    obs = _obs(root)
    scope = obs[~obs["specimen"].isin(EXCL)]
    cp = (sel / "SELECTION_CHECKPOINT.txt").read_text()
    C.ok(cp.startswith("TOPIC SELECTION REPORTED\n"), "checkpoint: first line is the binarise gate")
    C.ok("evaluate_models proposed K: 6" in cp, "checkpoint: proposed K (planted 6)")
    C.ok("cells excluded from" in cp and "30 (specimen=S3b,S3c)" in cp, "checkpoint: names the A3 exclusion")
    for k in GRID:
        m, _ = _model(root, k)
        d = sel / "topic_qc" / f"K{k}"
        f = pd.read_csv(d / "topic_qc_flags.tsv", sep="\t").set_index("topic")
        W = m.cell_topic
        C.ok(list(W.columns) == list(scope.index), f"K{k}: the model holds the A3 set, in file order")
        for col, src, name in (("AML_top_patient", "patient_id", "patient"),
                               ("F1_top_sample", "Sample", "sample"),
                               ("F3_top_emulsion", "Emulsion", "emulsion")):
            sh = W.T.groupby(scope[src].astype(str).to_numpy()).sum().T
            sh = sh.div(sh.sum(axis=1), axis=0)
            C.ok((f[col].astype(str) == sh.idxmax(axis=1)).all() and
                 np.allclose(f[col + "_share"], sh.max(axis=1), atol=1e-5),
                 f"K{k}: {col} and its share, recomputed from the h5ad")
            comp = pd.read_csv(d / f"topic_{name}_composition.tsv", sep="\t", index_col=0)
            C.ok(sorted(comp.columns) == sorted(sh.columns) and
                 np.allclose(comp[sh.columns], sh, atol=1e-5), f"K{k}: {name} composition table")
        ct = pd.read_csv(d / "topic_celltype_composition.tsv", sep="\t", index_col=0)
        C.ok(sorted(ct.columns) == sorted(LABELS), f"K{k}: cell types come from the obs label")
        C.ok(np.allclose(f["F4_Gini_index"], [pairwise_gini(r) for r in W.to_numpy()], atol=1e-5),
             f"K{k}: F4 Gini == all-pairs definition")
        C.ok((f["AML_patient_dominated"] == (f["AML_top_patient_share"] >= 0.5)).all(),
             f"K{k}: patient-dominated column at the config threshold")
        other = f[["F2_depth_nFrags", "F2_depth_TSS", "F3_emulsion"]].any(axis=1)
        C.ok((f["any_flag"] == other).all() and not f["flags"].str.contains("F1").any(),
             f"K{k}: any_flag is F2/F3 only")
        rep = (d / "topic_qc_report.txt").read_text()
        C.ok("AML_top_patient_share" in rep and "REPORTED, never a flag (A7)" in rep,
             f"K{k}: the text report shows the patient columns")
        man = (d / "topic_qc_manifest.tsv").read_text()
        C.ok(f"n_cells\t{N_SCOPE}\n" in man and "n_cells_excluded\t30\n" in man and
             "exclude_obs_values\tspecimen=S3b,S3c\n" in man and "f1_report_only\tTrue\n" in man
             and "patient_col\tpatient_id\n" in man, f"K{k}: manifest records scope and settings")
    f = pd.read_csv(sel / "topic_qc" / "K6" / "topic_qc_flags.tsv", sep="\t").set_index("topic")
    t = f.loc["Topic1"]
    C.ok(t["AML_top_patient"] == "P2" and t["AML_top_patient_share"] > 0.99 and
         bool(t["AML_patient_dominated"]) and bool(t["F1_specimen"]),
         "planted single-patient topic: reported as such, and F1 still shown")
    C.ok(not bool(t["any_flag"]) and t["flags"] == "-", "planted single-patient topic: NOT flagged (A7)")
    C.ok(f.loc["Topic2", "flags"] == "F2_depth_nFrags", "planted depth topic: still flagged by F2")
    run = root / "run"
    C.ok(not list(run.rglob("*.bed")) and not (run / "01_atac").exists(), "nothing binarised, no region set")
    C.done()


def cli(root: Path, code: Path) -> None:
    import anndata as ad
    import numpy as np
    import pandas as pd
    C = ft.Checks()
    root, code = root.resolve(), code.resolve()
    d = root / "cli"
    d.mkdir()
    env = {**os.environ, "PYTHONPATH": str(root / "stubs"), "PYTHONDONTWRITEBYTECODE": "1",
           "MPLCONFIGDIR": str(d / "mpl")}
    h5 = root / "inputs" / "atac.h5ad"
    models = root / "run" / "04_topics" / "models"
    A3 = ["--exclude-obs-values", "specimen=S3b,S3c"]
    n = [0]

    def run(script, args):
        p = subprocess.run([sys.executable, str(code / "01_cistopic" / script), *map(str, args)],
                           env=env, capture_output=True, text=True)
        return p.returncode, p.stdout + p.stderr

    def qc(*extra, cov=h5, a3=A3, lab=("--labels-obs-col", "granja_predicted_celltype")):
        n[0] += 1
        out = d / f"qc{n[0]}"
        rc, txt = run("topic_qc.py", ["--model", models / "K6" / "Topic6.pkl", "--h5ad", h5,
                                      "--covariates-h5ad", cov, *a3, *lab, "--f1-specimen", 0.8,
                                      "--f2-rho", 0.5, "--f3-emulsion", 0.9, "--out-dir", out, *extra])
        return rc, txt, out

    def refuses(res, needle, name):
        C.ok(res[0] != 0 and needle in res[1] and not res[2].exists(), name,
             f"rc={res[0]} {res[1][-300:]}")

    PAT = ("--patient-col", "patient_id", "--patient-share", 0.5)
    # -- the exact match is as strict as before ------------------------------
    refuses(qc(a3=[]), "in scope (0 excluded", "qc: without the exclusion, refuses")
    refuses(qc(a3=["--exclude-obs-values", "specimen=S3b"]), "in scope (20 excluded",
            "qc: half the exclusion, refuses")
    refuses(qc(a3=["--exclude-obs-values", "specimen=S3b,S3c,S3x"]), "matched no cell",
            "qc: a misspelt specimen in the exclusion, refuses")
    refuses(qc("--expect-cells", N_SCOPE + 1), "IN SCOPE", "qc: wrong in-scope count, refuses")
    refuses(qc("--expect-cells-in-file", N_FILE + 1), "cells in the file", "qc: wrong file count, refuses")
    a = ad.read_h5ad(h5)
    inscope = ~a.obs["specimen"].isin(EXCL).to_numpy()

    def cov_file(name, obs):
        p = d / name
        ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs).write_h5ad(p)
        return p
    stray = a.obs.iloc[[0]].copy()
    stray.index = ["SS9#gem1+0000"]
    refuses(qc(cov=cov_file("stray.h5ad", pd.concat([a.obs, stray]))),
            "0 model cells missing from covariates", "qc: ONE extra covariate cell beyond A3, refuses")
    refuses(qc(cov=cov_file("short.h5ad", a.obs[np.arange(len(a)) != np.flatnonzero(inscope)[0]])),
            "1 model cells missing from covariates", "qc: one covariate cell missing, refuses")
    rc, txt, _ = qc(cov=cov_file("subset.h5ad", a.obs[inscope].iloc[::-1]))
    C.ok(rc == 0, "qc: covariates already cut to the A3 set and reordered are accepted", txt[-300:])
    # -- labels: either source, never both, never partial --------------------
    tsv = d / "lab.tsv"
    lab = pd.DataFrame({"cell": a.obs_names, "lab": a.obs["granja_predicted_celltype"].astype(str).to_numpy()})
    lab.to_csv(tsv, sep="\t", index=False)
    L = ("--labels-tsv", tsv, "--labels-id-col", "cell", "--labels-col", "lab")
    rc, txt, o1 = qc(lab=L)
    rc2, _, o2 = qc()
    same = rc == rc2 == 0 and (o1 / "topic_celltype_composition.tsv").read_text() == \
        (o2 / "topic_celltype_composition.tsv").read_text()
    C.ok(same, "qc: full-cohort labels TSV gives the same table as the obs column", txt[-300:])
    refuses(qc(*L), "two sources for one label", "qc: both label sources, refuses")
    refuses(qc(lab=L[:4]), "labels: give", "qc: half a labels TSV spec, refuses")
    pd.concat([lab, pd.DataFrame({"cell": ["SS9#gem1+0000"], "lab": ["GMP"]})]).to_csv(
        d / "lab_stray.tsv", sep="\t", index=False)
    refuses(qc(lab=("--labels-tsv", d / "lab_stray.tsv", *L[2:])), "extra in labels",
            "qc: one extra label beyond A3, refuses")
    # -- patient reporting and F1 --------------------------------------------
    rc, txt, o = qc(*PAT)
    f = pd.read_csv(o / "topic_qc_flags.tsv", sep="\t").set_index("topic")
    C.ok(rc == 0 and f.loc["Topic1", "flags"] == "F1_specimen" and bool(f.loc["Topic1", "any_flag"]),
         "qc: WITHOUT --f1-report-only F1 is still a flag (healthy behaviour)")
    refuses(qc("--patient-col", "nosuch"), "obs column 'nosuch' not found", "qc: unknown patient column, refuses")
    refuses(qc("--f1-report-only"), "needs --patient-col", "qc: F1 report-only without the patient, refuses")
    refuses(qc("--patient-share", 0.5), "needs --patient-col", "qc: patient threshold without the column, refuses")
    two = a.obs.copy()
    two["patient_id"] = two["patient_id"].astype(str).replace({"P5": "P4"})
    refuses(qc(*PAT, "--f1-report-only", cov=cov_file("two.h5ad", two)), "not one-to-one",
            "qc: two specimens for one patient in scope, F1 report-only refuses")
    # -- the other two places that compare names -----------------------------
    for name, a3, want in (("without the exclusion, refuses", [], 1), ("with it, passes", A3, 0)):
        out = d / f"sel{want}"
        out.mkdir()
        rc, txt = run("topic_selection.py", ["--models-from", models, "--expect-grid", *GRID,
                                             "--h5ad", h5, "--out-dir", out, *a3])
        C.ok((rc != 0) == bool(want) and (not want or "names differ" in txt), f"selection: {name}", txt[-300:])
        out = d / f"bin{want}"
        out.mkdir()
        rc, txt = run("run_cistopic.py", ["--stage", "binarize", "--h5ad", h5, "--models-from", models / "K6",
                                          "--select-model", 6, "--exclude-topics", "--binarize-methods", "ntop",
                                          "--ntop", 20, "--region-set-folder", d / f"rs{want}", "--topic-family",
                                          "T", "--out-dir", out, "--guard-path", d / "guard.pkl",
                                          "--skip-impute", "--skip-dars", *a3])
        C.ok((rc != 0) == bool(want) and (not want or "in scope (0 excluded" in txt), f"binarize: {name}", txt[-300:])
    C.ok("exclude_obs_values\tspecimen=S3b,S3c\n" in (d / "bin0" / "binarize_manifest.tsv").read_text(),
         "binarize: manifest records the exclusion")
    # -- overlap arithmetic on sets of unequal size (tied weights can cause it) --
    sys.path[:0] = [str(code / "01_cistopic"), str(root / "stubs")]
    import topic_overlap as to
    qdir = root / "run" / "04_topics" / "selection" / "topic_qc"
    want = to.top_patient(qdir, 6, [f"Topic{i}" for i in range(1, 7)])
    shuf = d / "flags_shuffled" / "K6"
    shuf.mkdir(parents=True)
    t = pd.read_csv(qdir / "K6" / "topic_qc_flags.tsv", sep="\t")
    t.iloc[::-1].to_csv(shuf.parent / "K6" / "topic_qc_flags.tsv", sep="\t", index=False)
    got = to.top_patient(shuf.parent, 6, [f"Topic{i}" for i in range(1, 7)])
    C.ok(list(got) == list(want) and len(set(want)) > 1,
         "top_patient: joined by topic NAME, not row order")
    C.ok(ft._expect_exit(to.top_patient, qdir, 6, ["Topic1", "TopicNope"]) == 1,
         "top_patient: a topic with no row stops the job")
    C.ok(ft._expect_exit(to.top_patient, d / "flags_shuffled", 4, ["Topic1"]) == 1,
         "top_patient: a K with no flags table stops the job")
    A = np.zeros((10, 2), bool)
    A[:4, 0] = A[2:10, 1] = True                    # 4 and 8 regions, 2 shared
    C.ok(np.allclose(to.overlap(A, A), [[1, 0.5], [0.5, 1]]), "overlap: shared / SMALLER set")
    C.ok(to.n_groups(to.overlap(A, A), 0.5) == 1 and to.n_groups(to.overlap(A, A), 0.51) == 2,
         "overlap: groups join at the level, inclusive")
    # -- the Gini replacement ------------------------------------------------
    sys.path[:0] = [str(code / "01_cistopic"), str(root / "stubs")]
    import pycisTopic.topic_qc as ptq
    import topic_qc as tq
    rng = np.random.default_rng(0)
    for name, x in (("gamma", rng.gamma(0.3, 1, 501)), ("ties", rng.integers(0, 4, 400) + 0.0),
                    ("constant", np.full(50, 0.2)), ("one cell", np.eye(1, 300)[0])):
        C.ok(np.isclose(tq.gini_sorted(x), ptq.gini_coefficient(x), rtol=1e-12, atol=1e-14) and
             np.isclose(tq.gini_sorted(x), pairwise_gini(x), rtol=1e-9, atol=1e-12),
             f"gini: sorted == pycisTopic == all pairs ({name})")
    m, _ = _model(root, 6)
    real = ptq.gini_coefficient
    tq.topic_metrics_fast_gini(m)
    C.ok(ptq.gini_coefficient is real, "gini: pycisTopic's own function is put back")
    ptq.gini_coefficient = lambda x: real(x) * 1.001
    C.ok(ft._expect_exit(tq.topic_metrics_fast_gini, m) == 1, "gini: a 0.1% disagreement stops the job")
    ptq.gini_coefficient = real
    C.done()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make", "plant", "check", "cli", "check-overlap",
                                    "check-binarize"])
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--code", type=Path)
    a_ = ap.parse_args()
    {"make": lambda: make(a_.root, a_.code), "plant": lambda: plant(a_.root),
     "check": lambda: check(a_.root), "check-overlap": lambda: check_overlap(a_.root),
     "check-binarize": lambda: check_binarize(a_.root),
     "cli": lambda: cli(a_.root, a_.code)}[a_.cmd]()
