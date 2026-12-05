#!/usr/bin/env python3
"""
tests/fixtures_topics.py -- fixtures + unit/functional checks for change 5 (topics, S6b).

Driven by tests/test_topics.sh, always inside a FRESH run directory (never the
repo). Subcommands:

  make  --root R --code C   write into R: a STUB pycisTopic package (stubs/), small
                            synthetic inputs (02-like atac.h5ad, stage-27-like
                            covariates h5ad, labels .tsv.gz), a fake SCPLUS env
                            (bin/python wrapper -> this interpreter with the stubs on
                            PYTHONPATH; bin/java; bin/mallet), a fake conda hook,
                            RUN_DIR with jobs/ and a G1 PASS marker, and
                            fixture.env = C/config/build2.env with paths/pins/grid
                            replaced + the env_additions lines.
  unit  --root R --code C   (ii) h5ad route loader; (iii) topic_qc F1-F3 known
                            answers + exact-name-match stop; env defaults ==
                            run_cistopic.py defaults.
  cli   --root R --code C   (i) guard path; (ii) h5ad route end-to-end with the stub
                            create_cistopic_object; (iv) binarise folder contents and
                            refusals.

The stubs reproduce the pycisTopic 787ce42 behaviour the code depends on
(create_cistopic_object filters incl. the unconditional all-zero-region drop;
binarize_topics ntop; compute_topic_metrics; evaluate_models rescaling) and log
every call to $STUB_CALL_LOG so tests can assert what was (not) called. They are
NOT pycisTopic: MALLET is faked; models are random with planted metrics.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import pickle
import re
import subprocess
import sys
import textwrap
from pathlib import Path

sys.dont_write_bytecode = True

# ---------------------------------------------------------------------------
# synthetic data layout (small, but with the real shapes' structure)
# ---------------------------------------------------------------------------
N_CELLS = 240
N_REGIONS = 300
SAMPLES = ["D1-MNC", "D1-CD34positive", "D2-MNC", "D2-CD34positive"]
EMULSIONS = ["S705P", "S706P"]
LABELS = ["HSC", "GMP", "Erythroid", "B cell", "Monocyte", "CD8 T"]
GRID = [4, 6, 8]          # includes a K below evaluate_models' min_topics_coh (5)
PILOT_K = 6
NTOP = 20

STUB_INIT = '__version__ = "stub-787ce42-behaviour-for-tests"\n'

STUB_COMMON = '''
import json, os, time
def _log(fn, **kw):
    p = os.environ.get("STUB_CALL_LOG")
    if p:
        with open(p, "a") as fh:
            fh.write(json.dumps({"fn": fn, **{k: (v if isinstance(v, (int, float, str, bool, type(None), list)) else repr(type(v))) for k, v in kw.items()}}) + "\\n")
'''

# create_cistopic_object port (787ce42), without pyranges: a blacklist path raises.
STUB_CISTOPIC_CLASS = STUB_COMMON + textwrap.dedent('''
    import numpy as np
    import pandas as pd
    from scipy import sparse


    class CistopicObject:
        def __init__(self, fragment_matrix, binary_matrix, cell_names, region_names,
                     cell_data, region_data, path_to_fragments, project):
            self.fragment_matrix = fragment_matrix
            self.binary_matrix = binary_matrix
            self.cell_names = cell_names
            self.region_names = region_names
            self.cell_data = cell_data
            self.region_data = region_data
            self.path_to_fragments = path_to_fragments
            self.project = project
            self.selected_model = []


    def _binarize(m, threshold):
        m = m.copy()
        m.data = (m.data > threshold).astype(m.dtype)
        m.eliminate_zeros()
        return m


    def _non_zero_rows(matrix):
        matrix.eliminate_zeros()
        return np.nonzero(matrix.getnnz(axis=1))[0]


    def create_cistopic_object(fragment_matrix, cell_names=None, region_names=None,
                               path_to_blacklist=None, min_frag=1, min_cell=1, is_acc=1,
                               path_to_fragments=None, project="cisTopic", tag_cells=True,
                               split_pattern="___"):
        _log("create_cistopic_object", path_to_blacklist=path_to_blacklist,
             min_frag=min_frag, min_cell=min_cell, is_acc=is_acc, tag_cells=tag_cells,
             split_pattern=split_pattern, shape=list(fragment_matrix.shape))
        if tag_cells:
            cell_names = [c + split_pattern + project for c in cell_names]
        if isinstance(path_to_blacklist, str):
            raise NotImplementedError("stub: blacklist branch needs pyranges")
        binary_matrix = _binarize(fragment_matrix, threshold=is_acc - 1)
        sel = _non_zero_rows(binary_matrix)                 # unconditional (TRAP 11)
        fragment_matrix = fragment_matrix[sel, ]
        binary_matrix = binary_matrix[sel, ]
        region_names = [region_names[i] for i in sel]
        nr_frag = np.asarray(fragment_matrix.sum(axis=0)).ravel()
        nr_acc = np.asarray(binary_matrix.sum(axis=0)).ravel()
        cell_data = pd.DataFrame({"cisTopic_nr_frag": nr_frag, "cisTopic_nr_acc": nr_acc,
                                  "sample_id": project}, index=cell_names)
        if min_frag != 1:
            keep = nr_frag >= min_frag
            fragment_matrix = fragment_matrix[:, keep]
            binary_matrix = binary_matrix[:, keep]
            cell_data = cell_data.loc[keep]
            cell_names = cell_data.index.to_list()
        region_data = pd.DataFrame({"cisTopic_nr_acc": np.asarray(binary_matrix.sum(axis=1)).ravel()},
                                   index=region_names)
        if min_cell != 1:
            keep = region_data.cisTopic_nr_acc.to_numpy() >= min_cell
            fragment_matrix = fragment_matrix[keep, :]
            binary_matrix = binary_matrix[keep, :]
            region_data = region_data.loc[keep]
            region_names = region_data.index.to_list()
        return CistopicObject(fragment_matrix, binary_matrix, cell_names, region_names,
                              cell_data, region_data, path_to_fragments or {}, project)
''')

STUB_LDA = STUB_COMMON + textwrap.dedent('''
    import pickle, subprocess
    import numpy as np
    import pandas as pd


    class CistopicLDAModel:
        def __init__(self, metrics, coherence, marg_topic, topic_ass, cell_topic,
                     topic_region, parameters):
            self.metrics = metrics
            self.coherence = coherence
            self.marg_topic = marg_topic
            self.topic_ass = topic_ass
            self.cell_topic = cell_topic
            self.cell_topic_harmony = []
            self.topic_region = topic_region
            self.parameters = parameters
            self.n_cells = cell_topic.shape[1]
            self.n_regions = topic_region.shape[0]
            self.n_topic = cell_topic.shape[0]


    # planted metric curves: combined evaluate_models score peaks at K = 6
    PLANT = {4: (0.30, -1000.0, 0.20, 0.50), 6: (0.90, -900.0, 0.05, 0.10),
             8: (0.60, -950.0, 0.10, 0.30)}


    def make_model(binary_matrix, cell_names, region_names, k, n_iter, random_state,
                   alpha, alpha_by_topic, eta, top_topics_coh, t_full):
        rng = np.random.default_rng(random_state + k)
        doc_topic = rng.dirichlet(np.ones(k) * 0.5, size=len(cell_names))      # cells x K
        topic_word = rng.dirichlet(np.ones(len(region_names)) * 0.3, size=k)   # K x regions
        mim, ll, cao, arun = PLANT.get(k, (0.5, -980.0, 0.1, 0.2))
        metrics = pd.DataFrame([[arun, cao, mim, ll]], index=["Metric"],
                               columns=["Arun_2010", "Cao_Juan_2009", "Mimno_2011", "loglikelihood"])
        coherence = pd.DataFrame({"Topic": range(1, k + 1), "Mimno_2011": rng.normal(size=k)})
        marg = pd.DataFrame({"Topic": range(1, k + 1), "Marg_Topic": doc_topic.mean(axis=0)})
        tass = pd.DataFrame({"Topic": range(1, k + 1), "Assignments": rng.integers(100, 1000, size=k)})
        cell_topic = pd.DataFrame(doc_topic.T, index=[f"Topic{i}" for i in range(1, k + 1)],
                                  columns=list(cell_names))
        topic_region = pd.DataFrame(topic_word, index=[f"Topic{i}" for i in range(1, k + 1)],
                                    columns=list(region_names)).transpose()
        params = pd.DataFrame(["Mallet", k, n_iter, random_state, alpha, alpha_by_topic, eta,
                               top_topics_coh, t_full, t_full],
                              index=["package", "n_topics", "n_iter", "random_state", "alpha",
                                     "alpha_by_topic", "eta", "top_topics_coh", "full_time",
                                     "model_time"], columns=["Parameter"])
        return CistopicLDAModel(metrics, coherence, marg, tass, cell_topic, topic_region, params)


    def run_cgs_models_mallet(cistopic_obj, n_topics, n_cpu=1, n_iter=150, random_state=555,
                              alpha=50.0, alpha_by_topic=True, eta=0.1, eta_by_topic=False,
                              top_topics_coh=5, tmp_path=None, save_path=None,
                              reuse_corpus=False, mallet_path="mallet"):
        _log("run_cgs_models_mallet", n_topics=list(n_topics), n_cpu=n_cpu, n_iter=n_iter,
             random_state=random_state, alpha=alpha, alpha_by_topic=alpha_by_topic, eta=eta,
             eta_by_topic=eta_by_topic, tmp_path=tmp_path, save_path=save_path,
             reuse_corpus=reuse_corpus, mallet_path=mallet_path,
             n_cells=len(cistopic_obj.cell_names), n_regions=len(cistopic_obj.region_names),
             nnz=int(cistopic_obj.binary_matrix.nnz))
        g = os.environ.get("STUB_WRITE_GUARD")
        if g:                                          # simulate a rogue writer
            open(g, "w").write("rogue")
        out = []
        for k in n_topics:
            t = time.time()
            os.makedirs(tmp_path, exist_ok=True)
            open(os.path.join(tmp_path, "corpus.txt"), "w").write("stub corpus\\n")
            subprocess.check_output(args=[mallet_path, "import-file", "--input",
                                          os.path.join(tmp_path, "corpus.txt"), "--output",
                                          os.path.join(tmp_path, "corpus.mallet")],
                                    shell=False, stderr=subprocess.STDOUT)
            subprocess.check_output(args=[mallet_path, "train-topics", "--input",
                                          os.path.join(tmp_path, "corpus.mallet"),
                                          "--num-topics", str(k), "--num-iterations", str(n_iter),
                                          "--num-threads", str(n_cpu)],
                                    shell=False, stderr=subprocess.STDOUT)
            if not alpha_by_topic:
                alpha = alpha * k
            m = make_model(cistopic_obj.binary_matrix, cistopic_obj.cell_names,
                           cistopic_obj.region_names, k, n_iter, random_state, alpha,
                           alpha_by_topic, eta, top_topics_coh, time.time() - t)
            if isinstance(save_path, str):
                if not os.path.exists(save_path):
                    os.mkdir(save_path)
                with open(os.path.join(save_path, f"Topic{k}.pkl"), "wb") as fh:
                    pickle.dump(m, fh)
            out.append(m)
        return out


    def evaluate_models(models, select_model=None, return_model=True,
                        metrics=["Minmo_2011", "loglikelihood", "Cao_Juan_2009", "Arun_2010"],
                        min_topics_coh=5, plot=True, figsize=(6.4, 4.8), plot_metrics=False,
                        save=None):
        _log("evaluate_models", select_model=select_model, n_models=len(models),
             min_topics_coh=min_topics_coh, plot=plot, save=save)
        models = [models[i] for i in np.argsort([m.n_topic for m in models])]
        ks = sorted(m.n_topic for m in models)
        idx = [i for i in range(len(ks)) if ks[i] >= min_topics_coh]
        def resc(v):
            v = np.asarray(v, float); return (v - v.min()) / (v.max() - v.min())
        arun = resc([-m.metrics.loc["Metric", "Arun_2010"] for m in models])[idx]
        cao = resc([-m.metrics.loc["Metric", "Cao_Juan_2009"] for m in models])[idx]
        mim = resc(np.asarray([m.metrics.loc["Metric", "Mimno_2011"] for m in models])[idx])
        ll = resc([m.metrics.loc["Metric", "loglikelihood"] for m in models])[idx]
        comb = arun + cao + mim + ll
        best = [ks[i] for i in idx][int(np.argmax(comb))] if select_model is None else select_model
        if save is not None:
            open(save, "wb").write(b"%PDF-1.4 stub evaluate_models\\n")
        if return_model:
            return models[ks.index(best)]
''')

STUB_BIN = STUB_COMMON + textwrap.dedent('''
    import numpy as np
    import pandas as pd


    def smooth_topics_distributions(d):
        def f(x):
            return x * (np.log(x + 1e-100) - np.sum(np.log(x + 1e-100)) / x.shape[0])
        return pd.DataFrame(np.apply_along_axis(f, 1, d.values), index=d.index, columns=d.columns)


    def binarize_topics(cistopic_obj, target="region", method="otsu", smooth_topics=True,
                        ntop=2000, predefined_thr=None, nbins=100, plot=False,
                        figsize=(6.4, 4.8), num_columns=1, save=None):
        _log("binarize_topics", target=target, method=method, ntop=ntop,
             smooth_topics=smooth_topics, plot=plot)
        if method != "ntop":
            raise NotImplementedError("stub implements method='ntop' only")
        d = cistopic_obj.selected_model.topic_region if target == "region" \\
            else cistopic_obj.selected_model.cell_topic.T
        if smooth_topics:
            d = smooth_topics_distributions(d)
        out = {}
        for i in range(d.shape[1]):
            l = np.asarray(d.iloc[:, i])
            l_norm = (l - np.min(l)) / np.ptp(l)
            data = pd.DataFrame(l_norm).sort_values(0, ascending=False)
            thr = float(data.iloc[ntop, ])
            out["Topic" + str(i + 1)] = pd.DataFrame(d.iloc[l_norm > thr, i]).sort_values(
                "Topic" + str(i + 1), ascending=False)
        if target == "region":
            cistopic_obj.selected_model.topic_ass["Regions_in_binarized_topic"] = [
                out[x].shape[0] for x in out]
        return out
''')

STUB_QC = STUB_COMMON + textwrap.dedent('''
    import numpy as np
    import pandas as pd


    def gini_coefficient(x):
        diffsum = 0
        for i, xi in enumerate(x[:-1], 1):
            diffsum += np.sum(np.abs(xi - x[i:]))
        return diffsum / (len(x) ** 2 * np.mean(x))


    def compute_topic_metrics(cistopic_obj, return_metrics=True):
        _log("compute_topic_metrics")
        model = cistopic_obj.selected_model
        topic_coh = model.coherence["Mimno_2011"]
        topic_ass = model.topic_ass.drop("Topic", axis=1)
        marg = model.marg_topic["Marg_Topic"]
        gini = pd.DataFrame([gini_coefficient(model.cell_topic.iloc[i].to_numpy())
                             for i in range(model.cell_topic.shape[0])])
        q = pd.concat([np.log10(topic_ass["Assignments"]), topic_ass, topic_coh, marg, gini], axis=1)
        q.columns = ["Log10_Assignments"] + topic_ass.columns.tolist() + \\
            ["Coherence", "Marginal_topic_dist", "Gini_index"]
        q.index = ["Topic" + str(i) for i in range(1, model.cell_topic.shape[0] + 1)]
        cistopic_obj.selected_model.topic_qc_metrics = q
        if return_metrics is True:
            return q
''')

FAKE_MALLET = """#!/bin/bash
# fake MALLET launcher for fixtures, shaped like conda-forge mallet 2.0.8's bin/mallet:
# MEMORY is HARD-CODED (MALLET_MEMORY ignored); no args -> usage + exit 1 without java.
MEMORY=1g
if [[ $# -eq 0 ]]; then echo "Mallet 2.0 commands: import-file train-topics ..."; exit 1; fi
JAVA="$(dirname "$0")/java"
case "$1" in
  import-file) "$JAVA" -Xmx$MEMORY fake.Main 2>&1; echo "fake import-file"; out=""
               while [[ $# -gt 0 ]]; do [[ "$1" == --output ]] && out="$2"; shift; done
               [[ -n "$out" ]] && echo "fake corpus" > "$out"; exit 0 ;;
  train-topics) "$JAVA" -Xmx$MEMORY fake.Main 2>&1; echo "<10> LL/token: -9.1"; echo "<20> LL/token: -8.7"
                echo "Total time: 2 seconds"; exit 0 ;;
  *) echo "unknown"; exit 1 ;;
esac
"""

FAKE_JAVA = r"""#!/bin/bash
# fake JVM for fixtures: like HotSpot, _JAVA_OPTIONS is applied AFTER the command line
# (so its -Xmx wins); FAKE_JAVA_IGNORE_OPTS=1 simulates a JVM that ignores it.
args=("$@")
if [[ -n "${_JAVA_OPTIONS:-}" && "${FAKE_JAVA_IGNORE_OPTS:-0}" != 1 ]]; then
  echo "Picked up _JAVA_OPTIONS: $_JAVA_OPTIONS" >&2
  read -r -a jo <<< "$_JAVA_OPTIONS"; args+=("${jo[@]}")
fi
xmx=256m; gclog=""; flags=0
for a in "${args[@]}"; do
  case "$a" in -Xmx*) xmx="${a#-Xmx}" ;; -Xlog:gc:file=*) gclog="${a#-Xlog:gc:file=}" ;; -XX:+PrintFlagsFinal) flags=1 ;; esac
done
n="${xmx%[gGmMkK]}"; u="${xmx: -1}"
case "$u" in g|G) b=$((n*1073741824)) ;; m|M) b=$((n*1048576)) ;; k|K) b=$((n*1024)) ;; *) b=$xmx ;; esac
[[ $flags -eq 1 ]] && echo "   size_t MaxHeapSize                              = $b                                {product} {command line}"
if [[ -n "$gclog" ]]; then
  echo "[0.105s][info][gc] GC(0) Pause Young (Normal) (G1 Evacuation Pause) 300M->120M(512M) 1.234ms" > "${gclog//%p/$$}"
fi
echo 'openjdk version "17.0.0" (fixture fake)' >&2
exit 0
"""

FAKE_CONDA_SH = """# fake conda hook for fixtures
conda() {
  case "$1" in
    activate) export PATH="$2/bin:$PATH" CONDA_PREFIX="$2"; return 0 ;;
    list) echo "# fixture: fake conda list --explicit for $CONDA_PREFIX"; return 0 ;;
    *) echo "fake conda: $*" >&2; return 0 ;;
  esac
}
"""


def sha256(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def cell_names(n=N_CELLS):
    return [f"{SAMPLES[i % 4]}#BC{i:05d}" for i in range(n)]


def region_names(n=N_REGIONS):
    out = []
    for i in range(n):
        c = ["chr1", "chr2", "chr10", "chrX"][i % 4]
        s = 10_000 + 1_000 * i
        out.append(f"{c}:{s}-{s + 500}")
    return out


def write_atac_h5ad(path, cells, regions, mat, layer_counts=False):
    """cells x peaks via anndata (real on-disk encoding of the installed anndata)."""
    import anndata as ad
    import pandas as pd
    a = ad.AnnData(X=mat, obs=pd.DataFrame(index=pd.Index(cells)),
                   var=pd.DataFrame(index=pd.Index(regions)))
    if layer_counts:
        a.layers["counts"] = mat.copy()
    a.write_h5ad(path)


def synth_counts(seed=7):
    import numpy as np
    import scipy.sparse as sp
    rng = np.random.default_rng(seed)
    dense = rng.poisson(0.35, size=(N_CELLS, N_REGIONS)).astype(np.int32)
    dense[np.arange(N_CELLS), rng.integers(0, N_REGIONS, N_CELLS)] += 1   # no empty cell
    dense[rng.integers(0, N_CELLS, N_REGIONS), np.arange(N_REGIONS)] += 2  # no empty peak
    m = sp.csr_matrix(dense)
    # one explicit stored zero, to check binarisation ignores stored zeros
    m.data[0] = 0
    return m


# ---------------------------------------------------------------------------
def cmd_make(root: Path, code: Path) -> None:
    import numpy as np
    import pandas as pd
    import anndata as ad

    root = root.resolve()
    stubs = root / "stubs" / "pycisTopic"
    stubs.mkdir(parents=True)
    (stubs / "__init__.py").write_text(STUB_INIT)
    (stubs / "cistopic_class.py").write_text(STUB_CISTOPIC_CLASS)
    (stubs / "lda_models.py").write_text(STUB_LDA)
    (stubs / "topic_binarization.py").write_text(STUB_BIN)
    (stubs / "topic_qc.py").write_text(STUB_QC)

    data = root / "inputs"
    data.mkdir()
    cells, regions = cell_names(), region_names()
    m = synth_counts()
    write_atac_h5ad(data / "atac.h5ad", cells, regions, m)

    # stage-27-like covariates: SAME names, DIFFERENT order, extra columns, categoricals
    rng = np.random.default_rng(11)
    perm = rng.permutation(N_CELLS)
    obs = pd.DataFrame({
        "Sample": pd.Categorical([SAMPLES[i % 4] for i in perm]),
        "Emulsion": pd.Categorical([EMULSIONS[i % 2] for i in perm]),
        "nFrags": (rng.integers(1_000, 50_000, N_CELLS)).astype(np.int64),
        "TSSEnrichment": rng.uniform(4, 30, N_CELLS),
        "Cell_confidence": rng.uniform(0, 1, N_CELLS),
    }, index=pd.Index([cells[i] for i in perm]))
    import scipy.sparse as sp
    ad.AnnData(X=sp.csr_matrix((N_CELLS, 3), dtype=np.int32), obs=obs,
               var=pd.DataFrame(index=["a", "b", "c"])).write_h5ad(data / "stage27.h5ad")

    lab = pd.DataFrame({"cell": cells,
                        "glue_predicted_CellType_Broad": [LABELS[i % len(LABELS)] for i in range(N_CELLS)],
                        "confidence": rng.uniform(0, 1, N_CELLS)})
    with gzip.open(data / "labels.tsv.gz", "wt") as fh:
        lab.sample(frac=1, random_state=3).to_csv(fh, sep="\t", index=False)

    # fake SCPLUS env + conda hook
    env = root / "fake_conda" / "envs" / "scenicplus"
    (env / "bin").mkdir(parents=True)
    (env / "lib").mkdir()
    py = env / "bin" / "python"
    py.write_text(f'#!/bin/bash\nexport PYTHONPATH="{root / "stubs"}${{PYTHONPATH:+:$PYTHONPATH}}"\n'
                  f'export PYTHONDONTWRITEBYTECODE=1\nexec "{sys.executable}" "$@"\n')
    (env / "bin" / "mallet").write_text(FAKE_MALLET)
    (env / "bin" / "java").write_text(FAKE_JAVA)
    for f in ("python", "mallet", "java"):
        os.chmod(env / "bin" / f, 0o755)
    hook = root / "fake_conda" / "etc" / "profile.d"
    hook.mkdir(parents=True)
    (hook / "conda.sh").write_text(FAKE_CONDA_SH)

    run = root / "run"
    (run / "jobs").mkdir(parents=True)
    (run / "00_env_check").mkdir()
    (run / "00_env_check" / "G1_RESULT.txt").write_text("G1 PASS\nfixture marker\n")
    (root / "node_scratch").mkdir()
    (root / "tmp").mkdir()

    # fixture.env = the REAL config with fixture values substituted line by line
    repl = {
        "B2_CODE_EXPECTED": str(code), "RUN_DIR": str(run),
        "CONDA_BASE": str(root / "fake_conda"), "SCPLUS_ENV": str(env),
        "ATAC_H5AD": str(data / "atac.h5ad"), "ATAC_H5AD_SHA256": sha256(data / "atac.h5ad"),
        "STAGE27_H5AD": str(data / "stage27.h5ad"),
        "STAGE27_H5AD_SHA256": sha256(data / "stage27.h5ad"),
        "ATAC_LABELS_TSV": str(data / "labels.tsv.gz"),
        "ATAC_LABELS_SHA256": sha256(data / "labels.tsv.gz"),
        "EXPECT_ATAC_CELLS": str(N_CELLS), "EXPECT_ATAC_PEAKS": str(N_REGIONS),
        "TOPIC_GRID": '"' + " ".join(map(str, GRID)) + '"',
        "TOPIC_PILOT_K": str(PILOT_K), "TOPIC_PILOT_ITER": "20", "TOPIC_NTOP": str(NTOP),
    }
    src = (code / "config" / "build2.env").read_text().splitlines()
    out, seen = [], set()
    for line in src:
        mm = re.match(r"^([A-Z0-9_]+)=", line)
        if mm and mm.group(1) in repl:
            out.append(f"{mm.group(1)}={repl[mm.group(1)]}")
            seen.add(mm.group(1))
        else:
            out.append(line)
    missing = set(repl) - seen
    if missing:
        sys.exit(f"build2.env lacks keys the fixture replaces: {sorted(missing)}")
    adds = [l for l in ENV_ADDITIONS if l.split("=", 1)[0] not in
            {re.match(r"^([A-Z0-9_]+)=", x).group(1) for x in src if re.match(r"^([A-Z0-9_]+)=", x)}]
    out += ["", "# --- fixture: env_additions requested by change 5 (not yet in build2.env) ---"]
    out += adds
    out = [l if not l.startswith("TOPIC_SCRATCH_MIN_GB=") else "TOPIC_SCRATCH_MIN_GB=1" for l in out]
    (root / "fixture.env").write_text("\n".join(out) + "\n")
    print(f"fixtures written under {root}")


ENV_ADDITIONS = [
    "CISTOPIC_OBJ_GUARD_REL=01_atac/cistopic_obj.pkl     # = config.template.yaml cisTopic_obj_fname with ABS_PATH=RUN_DIR; must stay ABSENT (S6b)",
    "TOPIC_MALLET_MEMORY=32G                             # MALLET JVM max heap, applied via _JAVA_OPTIONS=-Xmx (conda launcher hard-codes 1g); pilot value, array value set from the pilot's heap-after-GC",
    "TOPIC_PY_RESERVE_GB=48                              # python-side headroom required beside the MALLET heap within --mem",
    "TOPIC_SCRATCH_MIN_GB=60                             # refuse a node whose scratch has less free space (MALLET corpus/state)",
]


# ---------------------------------------------------------------------------
class Checks:
    def __init__(self):
        self.n_ok = 0
        self.fails = []

    def ok(self, cond, name, detail=""):
        if cond:
            self.n_ok += 1
            print(f"PASS  {name}")
        else:
            self.fails.append(name)
            print(f"FAIL  {name}  {detail}")

    def done(self):
        print(f"--- {self.n_ok} passed, {len(self.fails)} failed ---")
        sys.exit(1 if self.fails else 0)


def _import_code(code: Path):
    sys.path.insert(0, str(code / "01_cistopic"))
    import run_cistopic
    import topic_qc
    return run_cistopic, topic_qc


def _expect_exit(fn, *a, **kw):
    try:
        fn(*a, **kw)
    except SystemExit as e:
        return e.code
    return None


def cmd_unit(root: Path, code: Path) -> None:
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    C = Checks()
    rc, tq = _import_code(code)
    root = root.resolve()
    d = root / "unit"
    d.mkdir()

    # ---- (ii) route-B loader: exact binarised matrix, nothing dropped ----
    cells, regions = cell_names(), region_names()
    m = synth_counts()
    b, c2, r2, st = rc.load_h5ad_binary(root / "inputs" / "atac.h5ad", "X", N_CELLS, N_REGIONS)
    want = (m.toarray() > 0).astype(np.int32).T
    C.ok(b.shape == (N_REGIONS, N_CELLS), "ii.loader shape regions x cells")
    C.ok(np.array_equal(b.toarray(), want), "ii.loader matrix == (counts > 0).T exactly")
    C.ok(b.dtype == np.int32 and set(np.unique(b.data)) == {1}, "ii.loader int32 ones only")
    C.ok(c2 == cells and r2 == regions, "ii.loader names and order preserved")
    C.ok(st["explicit_zeros_in_source"] in (0, 1) and st["nnz_binary"] == int((m.toarray() > 0).sum()),
         "ii.loader nnz_binary == count of entries > 0 (a stored zero is not accessible)", str(st))
    # layer route + csc source
    write_atac_h5ad(d / "layer.h5ad", cells, regions, sp.csc_matrix(m.astype(np.float32)), layer_counts=True)
    b2_, _, _, st2 = rc.load_h5ad_binary(d / "layer.h5ad", "counts")
    C.ok(np.array_equal(b2_.toarray(), want) and st2["source_encoding"] == "csc_matrix",
         "ii.loader layers/counts csc float -> same binary matrix")
    # refusals
    z = m.toarray(); z[:, 5] = 0
    write_atac_h5ad(d / "zero_peak.h5ad", cells, regions, sp.csr_matrix(z))
    C.ok(_expect_exit(rc.load_h5ad_binary, d / "zero_peak.h5ad") == 1,
         "ii.loader stops on an all-zero peak (create_cistopic_object would drop it)")
    z = m.toarray(); z[7, :] = 0
    write_atac_h5ad(d / "zero_cell.h5ad", cells, regions, sp.csr_matrix(z))
    C.ok(_expect_exit(rc.load_h5ad_binary, d / "zero_cell.h5ad") == 1, "ii.loader stops on an all-zero cell")
    C.ok(_expect_exit(rc.load_h5ad_binary, root / "inputs" / "atac.h5ad", "X", N_CELLS + 1) == 1,
         "ii.loader stops on --expect-cells mismatch")
    bad = list(regions); bad[3] = "chr1_10000_10500"
    write_atac_h5ad(d / "badname.h5ad", cells, bad, m)
    C.ok(_expect_exit(rc.load_h5ad_binary, d / "badname.h5ad") == 1, "ii.loader stops on a non chr:start-end name")
    neg = m.copy().astype(np.float32); neg.data[2] = -1
    write_atac_h5ad(d / "neg.h5ad", cells, regions, neg)
    C.ok(_expect_exit(rc.load_h5ad_binary, d / "neg.h5ad") == 1, "ii.loader stops on negative values")
    write_atac_h5ad(d / "dense.h5ad", cells, regions, m.toarray())
    C.ok(_expect_exit(rc.load_h5ad_binary, d / "dense.h5ad") == 1, "ii.loader stops on a dense X")

    # stub create_cistopic_object with the route-B arguments keeps everything
    sys.path.insert(0, str(root / "stubs"))
    from pycisTopic.cistopic_class import create_cistopic_object
    obj = create_cistopic_object(b, cell_names=c2, region_names=r2, path_to_blacklist=None,
                                 min_frag=1, min_cell=1, is_acc=1, tag_cells=False)
    rc.assert_object_matches(obj, cells, regions, st["nnz_binary"])
    C.ok(True, "ii.assert_object_matches passes on the stub object (no drop)")
    obj_t = create_cistopic_object(b, cell_names=c2, region_names=r2, tag_cells=True)
    C.ok(_expect_exit(rc.assert_object_matches, obj_t, cells, regions, st["nnz_binary"]) == 1,
         "ii.assert_object_matches catches tag_cells renaming")
    zz = b.tolil(); zz[10, :] = 0; zz = zz.tocsr()
    obj_z = create_cistopic_object(zz, cell_names=c2, region_names=r2, tag_cells=False)
    C.ok(_expect_exit(rc.assert_object_matches, obj_z, cells, regions, st["nnz_binary"]) == 1,
         "ii.assert_object_matches catches a dropped region")

    # obs column reader on the anndata-written stage-27 fixture
    cov = rc.h5ad_obs_columns(root / "inputs" / "stage27.h5ad",
                              ["Sample", "Emulsion", "nFrags", "TSSEnrichment"])
    import anndata as ad
    ref = ad.read_h5ad(root / "inputs" / "stage27.h5ad").obs
    C.ok(list(cov.index) == list(ref.index) and
         (cov["Sample"].astype(str).values == ref["Sample"].astype(str).values).all() and
         np.allclose(cov["TSSEnrichment"].astype(float), ref["TSSEnrichment"]) and
         (cov["nFrags"].astype(np.int64).values == ref["nFrags"].values).all(),
         "h5ad_obs_columns == anndata.read_h5ad obs (categorical, int, float)")
    C.ok(_expect_exit(rc.h5ad_obs_columns, root / "inputs" / "stage27.h5ad", ["NoSuchCol"]) == 1,
         "h5ad_obs_columns stops on a missing column")

    # ---- (iii) topic QC F1-F3 on planted weights ----
    n = 400
    ids = [f"c{i}" for i in range(n)]
    samples = np.array(["A", "B", "C", "D"] * (n // 4))
    emul = np.array((["E1"] * 4 + ["E2"] * 4) * (n // 8))   # each sample split 50/50 across emulsions
    rng = np.random.default_rng(5)
    nfr = rng.permutation(np.arange(1000, 1000 + n)).astype(float)
    tss = rng.permutation(np.linspace(5, 25, n))
    labels = np.array(["HSC", "GMP"] * (n // 2))
    base = np.full(n, 0.01)
    T = {}
    T["T_spec"] = np.where(samples == "A", 1.0, 0.0) + 1e-9            # F1 share ~1.0
    T["T_flat"] = rng.uniform(0.9, 1.1, n)                             # nothing
    w = np.where(samples == "A", 0.85 / (n / 4), 0.15 / (3 * n / 4))   # F1 share exactly-ish 0.85
    T["T_spec85"] = w
    w = np.where(samples == "A", 0.75 / (n / 4), 0.25 / (3 * n / 4))   # F1 share 0.75 -> no flag
    T["T_spec75"] = w
    T["T_depth"] = np.log10(nfr)                                       # rho = +1 vs log10 nFrags
    T["T_tss_neg"] = -tss + 30                                         # rho = -1 vs TSS
    T["T_emul95"] = np.where(emul == "E1", 0.95 / (n / 2), 0.05 / (n / 2))  # F3 0.95
    T["T_emul85"] = np.where(emul == "E1", 0.85 / (n / 2), 0.15 / (n / 2))  # F3 0.85 -> no flag
    names = list(T)
    W = np.vstack([T[k] + base * 0 for k in names])
    cov = pd.DataFrame({"Sample": samples, "Emulsion": emul, "nFrags": nfr, "TSSEnrichment": tss},
                       index=ids)
    fl, comp = tq.compute_flags(names, W, cov, labels, 0.80, 0.5, 0.90)
    f = fl.set_index("topic")
    exp = {"T_spec": "F1_specimen", "T_flat": "-", "T_spec85": "F1_specimen", "T_spec75": "-",
           "T_depth": "F2_depth_nFrags", "T_tss_neg": "F2_depth_TSS", "T_emul95": "F3_emulsion",
           "T_emul85": "-"}
    for t, e in exp.items():
        got = f.loc[t, "flags"]
        # T_spec is also emulsion-balanced? sample A cells alternate emulsions -> 0.5, fine
        C.ok(got == e, f"iii.flags {t} == {e}", f"got {got}")
    C.ok(abs(f.loc["T_spec85", "F1_top_sample_share"] - 0.85) < 1e-9 and
         f.loc["T_spec85", "F1_top_sample"] == "A", "iii.F1 share value 0.85 from sample A")
    C.ok(abs(f.loc["T_depth", "F2_rho_log10_nFrags"] - 1.0) < 1e-12, "iii.F2 rho = +1")
    C.ok(abs(f.loc["T_tss_neg", "F2_rho_TSSEnrichment"] + 1.0) < 1e-12, "iii.F2 rho = -1 flagged by |rho|")
    C.ok(abs(f.loc["T_emul95", "F3_top_emulsion_share"] - 0.95) < 1e-9, "iii.F3 share 0.95")
    C.ok(np.allclose(comp["celltype"].sum(axis=1), 1.0), "iii.cell-type composition rows sum to 1")
    # inclusive thresholds at exactly representable values
    W2 = np.array([[3.0, 1.0, 0.0, 0.0]])          # share 0.75 from sample A
    cov2 = pd.DataFrame({"Sample": ["A", "B", "C", "D"], "Emulsion": ["E1"] * 4,
                         "nFrags": [10.0, 20.0, 30.0, 40.0], "TSSEnrichment": [1.0, 2.0, 3.0, 4.0]},
                        index=list("wxyz"))
    fl2, _ = tq.compute_flags(["t"], W2, cov2, ["L"] * 4, 0.75, 0.5, 1.0)
    C.ok(bool(fl2["F1_specimen"].iloc[0]) and bool(fl2["F3_emulsion"].iloc[0]),
         "iii.thresholds inclusive (share == threshold flags)")
    # Spearman vs scipy
    from scipy.stats import spearmanr
    r = tq.spearman_rows(W[[1]], nfr)[0]
    C.ok(abs(r - spearmanr(W[1], nfr).correlation) < 1e-12, "iii.spearman_rows == scipy.spearmanr")
    # exact-name-match stop
    C.ok(_expect_exit(tq.align_exact, ids, cov.drop(index="c3"), "covariates") == 1,
         "iii.align_exact stops on a missing cell")
    extra = pd.concat([cov, cov.iloc[[0]].rename(index={"c0": "zz"})])
    C.ok(_expect_exit(tq.align_exact, ids, extra, "covariates") == 1, "iii.align_exact stops on an extra cell")
    dup = pd.concat([cov.iloc[1:], cov.iloc[[1]]])
    C.ok(_expect_exit(tq.align_exact, ids, dup, "covariates") == 1, "iii.align_exact stops on duplicate names")
    al = tq.align_exact(ids, cov.iloc[::-1], "covariates")
    C.ok(list(al.index) == ids, "iii.align_exact reorders a permuted but identical set")
    bn = cov.copy(); bn.loc["c0", "nFrags"] = 0
    C.ok(_expect_exit(tq.compute_flags, names, W, bn, labels, 0.8, 0.5, 0.9) == 1,
         "iii.compute_flags stops on nFrags <= 0")

    # ---- LDA settings in build2.env == run_cistopic.py defaults (S6b-2) ----
    env = {}
    for line in (code / "config" / "build2.env").read_text().splitlines():
        mm = re.match(r'^([A-Z0-9_]+)=("[^"]*"|\S*)', line)
        if mm:
            env[mm.group(1)] = mm.group(2).strip('"')
    a = rc.build_parser().parse_args(["--h5ad", "x", "--out-dir", "x"])   # parse only; nothing runs
    C.ok(a.n_iter == int(env["TOPIC_N_ITER"]) == 500, "env TOPIC_N_ITER == run_cistopic default 500")
    C.ok(a.alpha == float(env["TOPIC_ALPHA"]) == 50.0, "env TOPIC_ALPHA == default 50")
    C.ok(str(a.alpha_by_topic) == env["TOPIC_ALPHA_BY_TOPIC"] == "True", "env TOPIC_ALPHA_BY_TOPIC == default True")
    C.ok(a.eta == float(env["TOPIC_ETA"]) == 0.1, "env TOPIC_ETA == default 0.1")
    C.ok(str(a.eta_by_topic) == env["TOPIC_ETA_BY_TOPIC"] == "False", "env TOPIC_ETA_BY_TOPIC == default False")
    C.ok(a.random_state == int(env["TOPIC_SEED"]) == 555, "env TOPIC_SEED == default 555")
    C.ok(env["TOPIC_GRID"].split() == "10 20 30 40 50 60 80 100 125 150".split(),
         "env TOPIC_GRID == the approved 10-value grid")
    C.ok((env["TOPIC_PILOT_K"], env["TOPIC_PILOT_ITER"], env["TOPIC_NTOP"]) == ("50", "20", "5000"),
         "env pilot K 50 / 20 iterations / ntop 5000")
    C.done()


# ---------------------------------------------------------------------------
def _run(cmd, env, cwd=None):
    p = subprocess.run(cmd, env=env, cwd=cwd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def cmd_cli(root: Path, code: Path) -> None:
    import numpy as np
    import pandas as pd
    C = Checks()
    root = root.resolve()
    d = root / "cli"
    d.mkdir()
    env = dict(os.environ)
    env.update(PYTHONPATH=str(root / "stubs"), PYTHONDONTWRITEBYTECODE="1",
               TMPDIR=str(root / "tmp"), MPLCONFIGDIR=str(root / "tmp" / "mpl"),
               PATH=str(root / "fake_conda" / "envs" / "scenicplus" / "bin") + os.pathsep + env["PATH"],
               STUB_CALL_LOG=str(d / "stub_calls.jsonl"))
    rcpy = [sys.executable, str(code / "01_cistopic" / "run_cistopic.py")]
    h5 = str(root / "inputs" / "atac.h5ad")
    mallet = str(root / "fake_conda" / "envs" / "scenicplus" / "bin" / "mallet")
    ga = d / "RUN" / "01_atac"
    ga.mkdir(parents=True)
    guard = ga / "cistopic_obj.pkl"

    def lda(out, extra=(), tmp=None, g=guard, k=("4",)):
        return [*rcpy, "--stage", "lda", "--h5ad", h5, "--expect-cells", str(N_CELLS),
                "--expect-regions", str(N_REGIONS), "--out-dir", str(out), "--save-path", str(out),
                "--n-topics", *k, "--n-iter", "20", "--random-state", "555", "--alpha", "50",
                "--alpha-by-topic", "--eta", "0.1", "--no-eta-by-topic", "--n-cpu", "2",
                "--mallet-path", mallet, "--mallet-memory", "4G",
                "--tmp-path", str(tmp or (d / "scr" / out.name)), "--guard-path", str(g),
                "--skip-impute", "--skip-dars", "--no-object-pickle", *extra]

    # ---- (i) guard ----
    guard.write_text("pre-existing")
    rcode, txt = _run(lda(d / "g_exists"), env)
    C.ok(rcode == 1 and "GUARD" in txt and not (d / "g_exists").exists(),
         "i.refuses to start when the guard path exists (nothing written)", txt[-400:])
    os.rename(guard, ga / "moved_aside.pkl")          # test-owned file, renamed not deleted
    rcode, txt = _run(lda(d / "g_log", extra=("--mallet-log", str(guard))), env)
    C.ok(rcode == 1 and "resolves to the guarded path" in txt and not guard.exists(),
         "i.refuses when an output (--mallet-log) IS the guard path", txt[-400:])
    link = d / "link_to_01_atac"
    os.symlink(ga, link)
    rcode, txt = _run(lda(d / "g_sym", extra=("--mallet-log", str(link / "cistopic_obj.pkl"))), env)
    C.ok(rcode == 1 and "resolves to the guarded path" in txt and not guard.exists(),
         "i.refuses when an output resolves to the guard path through a symlink", txt[-400:])
    rcode, txt = _run(lda(ga, extra=()), env)            # --out-dir/--save-path = guard's dir is fine...
    C.ok(rcode == 0 and not guard.exists(), "i.output dir == guard's parent is allowed; guard still absent", txt[-400:])
    rcode, txt = _run([*rcpy, "--stage", "lda", "--h5ad", h5, "--out-dir", str(d / "g_noguard"),
                       "--n-topics", "4", "--tmp-path", str(d / "scr" / "ng"), "--skip-impute",
                       "--skip-dars"], env)
    C.ok(rcode == 1 and "--guard-path is required" in txt, "i.route B refuses without --guard-path")
    # legacy route A full stage writes out_dir/cistopic_obj.pkl -> guard catches it at start
    for f in ("m.mtx", "b.tsv", "r.txt", "meta.tsv", "bl.bed"):
        (d / f).write_text("x\n")
    rcode, txt = _run([*rcpy, "--matrix", str(d / "m.mtx"), "--barcodes", str(d / "b.tsv"),
                       "--regions", str(d / "r.txt"), "--cell-metadata", str(d / "meta.tsv"),
                       "--blacklist", str(d / "bl.bed"), "--out-dir", str(ga),
                       "--tmp-path", str(d / "scr" / "legacy"), "--guard-path", str(guard)], env)
    C.ok(rcode == 1 and "cisTopic object" in txt and "resolves to the guarded path" in txt
         and not guard.exists(), "i.route A --stage full into 01_atac refused before any write", txt[-400:])
    # a rogue write DURING the run is caught at the end (exit != 0)
    env_r = dict(env, STUB_WRITE_GUARD=str(guard))
    rcode, txt = _run(lda(d / "g_rogue"), env_r)
    C.ok(rcode != 0 and "GUARD" in txt, "i.guard re-checked at the end: a write during the run fails the job",
         f"rc={rcode} {txt[-300:]}")
    if guard.exists():
        os.rename(guard, ga / "rogue_written.pkl")

    # ---- (ii) route B end-to-end through the stub object ----
    out = d / "lda_ok"
    rcode, txt = _run(lda(out, extra=("--mallet-log", str(d / "lda_ok.mallet.log")), k=("4", "6")), env)
    C.ok(rcode == 0, "ii.--stage lda exit 0", txt[-800:])
    calls = [json.loads(l) for l in (d / "stub_calls.jsonl").read_text().splitlines()]
    cc = [c for c in calls if c["fn"] == "create_cistopic_object"][-1]
    C.ok(cc["path_to_blacklist"] is None and cc["min_frag"] == 1 and cc["min_cell"] == 1 and
         cc["is_acc"] == 1 and cc["tag_cells"] is False and cc["shape"] == [N_REGIONS, N_CELLS],
         "ii.create_cistopic_object called with no blacklist, min_frag=min_cell=is_acc=1, tag_cells=False", str(cc))
    lc = [c for c in calls if c["fn"] == "run_cgs_models_mallet"][-1]
    C.ok(lc["n_cells"] == N_CELLS and lc["n_regions"] == N_REGIONS and lc["n_iter"] == 20 and
         lc["alpha"] == 50.0 and lc["alpha_by_topic"] is True and lc["eta"] == 0.1 and
         lc["eta_by_topic"] is False and lc["random_state"] == 555 and lc["n_cpu"] == 2 and
         lc["reuse_corpus"] is False, "ii.LDA got all cells/peaks and the explicit settings", str(lc))
    man = dict(l.split("\t", 1) for l in (out / "lda_manifest.tsv").read_text().splitlines()[1:])
    m = synth_counts()
    C.ok(man["n_cells"] == str(N_CELLS) and man["n_regions"] == str(N_REGIONS) and
         man["nnz_binary"] == str(int((m.toarray() > 0).sum())), "ii.lda_manifest dims and nnz")
    C.ok(all((out / f"Topic{k}.pkl").is_file() and man[f"model_K{k}_sha256"] == sha256(out / f"Topic{k}.pkl")
             for k in (4, 6)), "ii.Topic<N>.pkl written with sha256 in the manifest")
    C.ok("mallet_cmd2_train-topics_s" in man and man["mallet_cmd2_train-topics_total_time"] == "2 seconds",
         "ii.MALLET command timing + MALLET 'Total time' captured (TRAP 12)", str([k for k in man if "mallet" in k]))
    C.ok("Total time: 2 seconds" in (d / "lda_ok.mallet.log").read_text(), "ii.MALLET own log text written")
    # TRAP 1b: launcher hard-codes -Xmx1g; _JAVA_OPTIONS must lift the effective heap to the request
    C.ok(man.get("mallet_launcher_xmx") == "1g" and "-Xmx4G" in man.get("_JAVA_OPTIONS", "") and
         man.get("mallet_effective_max_heap_bytes") == str(4 * 1024 ** 3),
         "1b.launcher -Xmx1g detected; _JAVA_OPTIONS -Xmx4G; effective MaxHeapSize = 4 GiB",
         str({k: man.get(k) for k in ("mallet_launcher_xmx", "_JAVA_OPTIONS", "mallet_effective_max_heap_bytes")}))
    C.ok((d / "lda_ok.mallet.log").read_text().count("Picked up _JAVA_OPTIONS: -Xmx4G") == 4,
         "1b.every MALLET JVM (2 models x import+train) picked up _JAVA_OPTIONS -Xmx4G")
    env_i = dict(env, FAKE_JAVA_IGNORE_OPTS="1")
    rcode, txt = _run(lda(d / "lda_heap_ignored", k=("4",)), env_i)
    C.ok(rcode == 1 and "did not override the launcher" in txt and not (d / "lda_heap_ignored" / "Topic4.pkl").exists(),
         "1b.stops before LDA when the JVM would keep the launcher's 1 GB heap", txt[-300:])
    rcode, txt = _run(lda(d / "lda_gc", k=("4",), extra=("--jvm-gc-log", str(d / "lda_gc" / "gc_%p.log"))), env)
    gcs = list((d / "lda_gc").glob("gc_*.log"))
    C.ok(rcode == 0 and len(gcs) >= 2 and all("->120M(512M)" in g.read_text() for g in gcs),
         "1b.--jvm-gc-log gives one -Xlog:gc file per MALLET JVM", f"rc={rcode} files={len(gcs)}")
    rcode, txt = _run(lda(d / "lda_gcg", k=("4",), extra=("--jvm-gc-log", str(guard))), env)
    C.ok(rcode == 1 and "resolves to the guarded path" in txt and not guard.exists(),
         "i.refuses a --jvm-gc-log at the guard path")
    C.ok(not list(out.glob("cistopic_obj*.pkl")), "ii.no cisTopic object pickle written on route B")
    rcode, txt = _run(lda(out, k=("4",), tmp=d / "scr" / "again"), env)
    C.ok(rcode == 1 and "refusing to overwrite" in txt, "ii.refuses to overwrite an existing Topic<N>.pkl")
    rcode, txt = _run([*lda(d / "lda_filter", k=("4",))[:-1], "--no-object-pickle", "--min-cell", "2"], env)
    C.ok(rcode == 1 and "no filters" in txt, "ii.route B refuses a peak-frequency filter (--min-cell 2)")
    rcode, txt = _run([*lda(d / "lda_bl", k=("4",)), "--blacklist", str(d / "bl.bed")], env)
    C.ok(rcode == 1 and "cannot be combined" in txt, "ii.route B refuses --blacklist")

    # ---- (iv) binarise ----
    fam_root = d / "RUN" / "01_atac" / "region_sets"
    bout = d / "bin_out"
    bout.mkdir()

    def binz(excl, fam="Topics_ntop_20", outdir=bout, methods=("ntop",), extra=()):
        return [*rcpy, "--stage", "binarize", "--h5ad", h5, "--models-from", str(out),
                "--select-model", "6", "--exclude-topics", *map(str, excl),
                "--binarize-methods", *methods, "--ntop", str(NTOP),
                "--region-set-folder", str(fam_root), "--topic-family", fam,
                "--out-dir", str(outdir), "--guard-path", str(guard), "--skip-impute", "--skip-dars", *extra]
    rcode, txt = _run(binz([2, 5], extra=("--model-sha256", man["model_K6_sha256"])), env)
    C.ok(rcode == 0, "iv.--stage binarize exit 0", txt[-800:])
    fam = fam_root / "Topics_ntop_20"
    on = sorted(os.listdir(fam))
    exp = sorted(f"Topic{t}.bed" for t in (1, 3, 4, 6))
    C.ok(on == exp, "iv.family folder holds exactly the kept topics' BEDs", str(on))
    C.ok((bout / "expected_beds.txt").read_text() == "".join(f"{n}\n" for n in exp),
         "iv.expected_beds.txt = bare names, sorted, no header")
    sums = (bout / "SHA256SUMS").read_text().splitlines()
    C.ok([l.split("  ")[1] for l in sums] == exp and
         all(l.split("  ")[0] == sha256(fam / l.split("  ")[1]) for l in sums),
         "iv.SHA256SUMS matches the BEDs (sha256sum format, same order)")
    # BED content: 3 columns, sorted, = top-ntop regions of the smoothed topic (independent recompute)
    sys.path.insert(0, str(root / "stubs"))          # the pickle references pycisTopic.lda_models (stub)
    with open(out / "Topic6.pkl", "rb") as fh:
        model = pickle.load(fh)
    tr = model.topic_region
    sm = tr.values * (np.log(tr.values + 1e-100) - np.log(tr.values + 1e-100).sum(axis=1, keepdims=True) / tr.shape[1])
    ok_all = True
    for t in (1, 3, 4, 6):
        col = sm[:, t - 1]
        top = set(np.asarray(tr.index)[np.argsort(-col)[:NTOP]])
        bed = pd.read_csv(fam / f"Topic{t}.bed", sep="\t", header=None)
        names = {f"{a}:{b}-{c}" for a, b, c in bed.itertuples(index=False)}
        srt = bed.sort_values([0, 1, 2], kind="mergesort").reset_index(drop=True)
        ok_all &= (bed.shape[1] == 3 and len(bed) == NTOP and names == top and srt.equals(bed))
    C.ok(ok_all, "iv.each BED = top-ntop regions of the smoothed topic, 3 columns, sorted")
    summ = pd.read_csv(bout / "binarize_summary.tsv", sep="\t")
    C.ok(list(summ.loc[summ.status == "excluded", "topic"]) == ["Topic2", "Topic5"],
         "iv.summary records the exclusions")
    C.ok(not guard.exists() and not list((d / "RUN").rglob("cistopic_obj.pkl")),
         "iv.no cisTopic object written; guard absent")
    calls = [json.loads(l) for l in (d / "stub_calls.jsonl").read_text().splitlines()]
    bc = [c for c in calls if c["fn"] == "binarize_topics"]
    C.ok(len(bc) == 1 and bc[0]["method"] == "ntop" and bc[0]["ntop"] == NTOP and bc[0]["target"] == "region",
         "iv.binarize_topics called once, method ntop, ntop as given")
    # refusals
    out2 = d / "bin_out2"; out2.mkdir()
    rcode, txt = _run(binz([], outdir=out2), env)
    C.ok(rcode == 1 and "already exists" in txt and sorted(os.listdir(fam)) == exp and not any(out2.iterdir()),
         "iv.refuses when the family folder exists (folder untouched, nothing written)", txt[-300:])
    rcode, txt = _run(binz([], fam="F_otsu", outdir=out2, methods=("ntop", "otsu")), env)
    C.ok(rcode == 1 and "ntop' ONLY" in txt and not (fam_root / "F_otsu").exists(), "iv.refuses any method but ntop")
    rcode, txt = _run([a for a in binz([], fam="F_noexcl", outdir=out2) if a != "--exclude-topics"], env)
    C.ok(rcode == 1 and "needs --exclude-topics" in txt, "iv.refuses without an explicit exclusion list")
    rcode, txt = _run(binz([7], fam="F_badex", outdir=out2), env)
    C.ok(rcode == 1 and "outside 1..6" in txt, "iv.refuses an exclusion outside 1..K")
    rcode, txt = _run(binz([], fam="F_sha", outdir=out2, extra=("--model-sha256", "0" * 64)), env)
    C.ok(rcode == 1 and "sha256" in txt and not (fam_root / "F_sha").exists(), "iv.refuses a model sha256 mismatch")
    rcode, txt = _run(binz([], fam="F_empty", outdir=out2), env)
    C.ok(rcode == 0 and sorted(os.listdir(fam_root / "F_empty")) == sorted(f"Topic{t}.bed" for t in range(1, 7)),
         "iv.empty exclusion list -> all K topics written")
    C.done()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make", "unit", "cli"])
    ap.add_argument("--root", required=True)
    ap.add_argument("--code", required=True)
    a = ap.parse_args()
    root, code = Path(a.root), Path(a.code).resolve()
    {"make": cmd_make, "unit": cmd_unit, "cli": cmd_cli}[a.cmd](root, code)


if __name__ == "__main__":
    main()
