#!/usr/bin/env python3
"""
01_cistopic/run_cistopic.py -- canonical pycisTopic path for an unpaired
ArchR-derived hematopoietic reference.

Consumes the output of 01_cistopic/export_from_archr.R and runs, in order:

  1. create_cistopic_object()     count matrix + region/cell names + blacklist
  2. add_cell_data()              ArchR cellColData
  3. run_cgs_models_mallet()      LDA via MALLET, one model per --n-topics value
  4. evaluate_models()            model selection (or forced with --select-model)
  5. add_LDA_model()              attach the winner to the object
  6. compute_topic_metrics()      per-topic QC table
  7. impute_accessibility()       topic-imputed accessibility -> .h5ad for GLUE
  8. binarize_topics()            per-topic region sets -> BED
  9. find_highly_variable_features() + find_diff_features()
                                  per-cell-type DAR region sets -> BED

Every pycisTopic name and keyword below was checked against the cloned source at
./src/pycisTopic (commit 787ce42, pyproject version "2.0a"). Deviations from the
published tutorial are called out inline with "TUTORIAL MISMATCH".


=============================== THE TRAPS ===============================

TRAP 1 -- MALLET IS NOT CONFIGURED BY ARGUMENTS ALONE.
  There are two independent requirements and only one of them is a function
  keyword.
    (a) mallet_path=  is a real keyword on run_cgs_models_mallet(). It must
        point at the mallet *launcher script*, e.g.
        /path/Mallet-202108/bin/mallet -- not the directory, not the jar.
    (b) Heap size is NOT a keyword anywhere in pycisTopic. The bin/mallet shell
        script reads the environment variable MALLET_MEMORY and passes it to
        java as -Xmx. pycisTopic's own CLI does exactly
        `os.environ["MALLET_MEMORY"] = f"{gb}G"` (cli/subcommand/topic_modeling.py
        line 121) before calling run_cgs_models_mallet, and nothing inside
        lda_models.py ever touches it. So this script sets os.environ itself,
        before the import that matters, from --mallet-memory. Forget it and
        MALLET runs on the JVM default heap (~256 MB-1 GB) and dies with a Java
        OutOfMemoryError surfaced as an opaque
        `RuntimeError: command '[...]' return with error (code 1)`.
    (b2) TRAP 1b, build 2: the conda-forge mallet 2.0.8 launcher (ARC scenicplus
        env) HARD-CODES MEMORY=1g and ignores MALLET_MEMORY (measured by the
        build-2 env-check track). configure_mallet therefore also exports
        _JAVA_OPTIONS=-Xmx<mem>, which the JVM applies after the launcher's
        -Xmx1g, probes the effective MaxHeapSize with the launcher's own -Xmx and
        stops if it is below the request. Manifest: mallet_effective_max_heap_bytes.
    Also: MALLET is Java. `module load java`/a JDK on PATH is a third
    requirement that neither pycisTopic nor this script can satisfy for you; we
    check for it and refuse early.

TRAP 2 -- MALLET TEMP FILES ARE HUGE AND DEFAULT TO /tmp.
  LDAMallet.__init__ does `self.tmp_dir = tmp_dir if tmp_dir else
  tempfile.gettempdir()`. The corpus text file it writes is one line per cell
  listing every accessible region id; for 100k cells x 300k peaks that is tens
  of GB. On a shared SLURM node /tmp is small and shared, and filling it takes
  down other people's jobs. Always pass --tmp-path to node-local scratch
  ($SLURM_TMPDIR / $TMPDIR). This script requires it to exist and be writable.
  Note the corpus lands at <tmp_path>/corpus.mallet with a FIXED name (no
  per-model randomisation -- only state/doctopics/inferencer/topickeys get a
  random label), so two concurrent runs sharing one --tmp-path will corrupt
  each other. Use a per-job directory.

TRAP 3 -- MODEL SCAN COST IS NOT WHAT run_cgs_models_mallet's n_cpu SUGGESTS.
  Despite the docstring for the non-MALLET sibling ("parallelization is done
  per model"), run_cgs_models_mallet builds its model list with a plain list
  comprehension -- the models run STRICTLY SEQUENTIALLY in this process, and
  n_cpu is forwarded to MALLET's own --num-threads, i.e. it parallelises
  *within* each model. So scanning 11 topic counts costs 11 sequential MALLET
  runs. Budget wall time accordingly, use --save-path so completed models are
  pickled as they finish (Topic<N>.pkl), and consider splitting the scan across
  SLURM array tasks with one --n-topics value each, then a final pass with
  --models-from to select.

TRAP 4 -- create_cistopic_object() RENAMES YOUR CELLS BY DEFAULT.
  tag_cells=True (the default) rewrites every cell name to
  f"{cell}{split_pattern}{project}". Our barcodes are already ArchR's
  "Sample#Barcode" and our metadata is keyed on exactly that, so this script
  passes tag_cells=False and split_pattern="___" (the pycisTopic default, kept
  so add_cell_data's prepare_tag_cells() fallback never fires -- with
  split_pattern="-" that helper applies barcode-shaped regexes that would
  mangle "Sample#Barcode").

TRAP 5 -- create_cistopic_object() SILENTLY DROPS REGIONS AND ITS OWN
  path_to_blacklist BRANCH IS ORDER-SENSITIVE. It (i) removes blacklist
  overlaps via pyranges, (ii) drops regions with zero accessible cells, and
  (iii) rebuilds region_names from pyranges output -- which is re-sorted
  relative to your input. That is fine, but it means cistopic_obj.region_names
  is NOT your regions.txt, and any file you wrote earlier keyed on input order
  is no longer aligned. Always read names back off the object. This script does,
  and logs how many regions were lost at each step.

TRAP 6 -- impute_accessibility() RETURNS AN OBJECT, NOT AN AnnData, AND ITS
  MATRIX IS REGIONS x CELLS. It returns CistopicImputedFeatures with
  .mtx (features x cells), .feature_names, .cell_names. pycisTopic has no h5ad
  writer at all (grep: anndata appears only in label_transfer.py). AnnData is
  cells x vars, so we transpose exactly once, on write, and set
  var_names = feature_names so region names travel to the GLUE pairing step.
  Also: with the default scale_factor=10**6 the returned matrix is DENSE int32,
  regions x cells. For 250k regions x 100k cells that is 100 GB. This script
  refuses to proceed past a --max-impute-gb guard and offers
  --impute-on-variable-regions to impute only the HVF subset, plus
  --impute-scale-factor 1 to get float32 instead.

TRAP 7 -- find_diff_features() USES RAY, AND RAY ON SLURM NEEDS A TEMP DIR.
  find_diff_features(..., n_cpu>1) calls ray.init(num_cpus=n_cpu, **kwargs) and
  forwards **kwargs straight to ray.init. The tutorial passes
  _temp_dir='/scratch/...' -- that is a ray.init argument, not a pycisTopic one,
  which is why it does not appear in the signature. Ray's default temp path is
  /tmp/ray and will exhaust a shared node. This script forwards
  _temp_dir=<--ray-temp-dir or --tmp-path>. With --dar-n-cpu 1 ray is never
  initialised at all, which on a contended cluster is often the safer choice.

TRAP 8 -- binarize_topics() MUTATES THE MODEL AND ITS 'ntop' THRESHOLD IS AN
  INDEX. It writes selected_model.topic_ass["Regions_in_binarized_topic"] (or
  "Cells_in_..."), so call it before pickling if you want those counts stored.
  With method="ntop" the threshold is `data.iloc[ntop]` on the sorted
  normalised distribution, so you get *approximately* ntop regions, and asking
  for ntop >= n_regions raises IndexError. Keys of the returned dict are
  "Topic1".."TopicN", 1-based.

TRAP 9 -- matplotlib MUST BE HEADLESS AND PLOTTING MUST BE OFF.
  evaluate_models(plot=True) and binarize_topics(plot=True) call plt.show().
  Under SLURM with no display that is at best a warning and at worst a hang.
  This script forces the Agg backend before importing pycisTopic and passes
  plot=False everywhere, using the functions' own save= arguments to get PDFs.

TRAP 10 -- REGION-SET BEDs FOR SCENIC+ MUST BE 3-COLUMN AND SORTED.
  region_names_to_coordinates() returns a DataFrame indexed by region name with
  Chromosome/Start/End columns. pycistarget wants headerless, index-less,
  coordinate-sorted BED. We sort by (Chromosome, Start, End) and write
  header=False, index=False. An empty region set is written as a 0-byte file and
  logged loudly rather than skipped -- a missing file downstream looks like a
  pipeline bug, an empty one looks like what it is.

TRAP 11 -- create_cistopic_object() ALWAYS DROPS ALL-ZERO REGIONS.
  Even with path_to_blacklist=None, min_frag=1 and min_cell=1 (the settings
  under which nothing else is filtered), it calls non_zero_rows() on the
  binarised matrix unconditionally (cistopic_class.py @ 787ce42). A peak with
  no accessible cell would vanish silently. The h5ad route therefore counts
  all-zero peaks and all-zero cells BEFORE building the object and stops if
  there are any, then asserts the object's names/dims equal the input's.

TRAP 12 -- pycisTopic SWALLOWS MALLET'S OWN OUTPUT.
  LDAMallet runs `mallet import-file` / `mallet train-topics` through
  subprocess.check_output(stderr=STDOUT) and discards the text unless the call
  fails. --mallet-log wraps check_output for commands whose argv[0] is the
  mallet binary only, and writes each command, its wall time and MALLET's own
  log text to that file (the timing pilot reads it).


===================== BUILD 2 (S6b, DECISIONS_scenicplus_build2.md) =====================

  Route B, --h5ad: the GLUE 02 atac.h5ad (cells x peaks, obs_names = cell names,
  var_names 'chrN:start-end'), read with h5py (no anndata version coupling),
  binarised (>0 -> 1), ALL cells x ALL peaks: no label/pairing filter, no
  blacklist, no min_frag/min_cell filter, no peak-frequency filter (S6b-1).
  Route B runs only as one of two stages:

    --stage lda       build the object, run MALLET for each --n-topics value,
                      save each model as <save-path>/Topic<N>.pkl, write
                      <out-dir>/lda_manifest.tsv (dims, settings, timings,
                      model sha256). No selection, no binarisation, no
                      imputation, no DARs. (Timing pilot and the K-grid array.)
    --stage binarize  load ONE saved model (--models-from, --select-model K),
                      check its cell/region names against the h5ad exactly,
                      binarize_topics(method='ntop', ntop) ONLY, write one
                      3-column BED per KEPT topic (all topics minus
                      --exclude-topics) into a NEW folder
                      <region-set-folder>/<topic-family>/ (Topic<N>.bed,
                      N 1-based, nothing else in it); summaries, the exact
                      expected_beds.txt and SHA256SUMS go to --out-dir.

  Model selection (four metric curves + evaluate_models' proposed K) is
  01_cistopic/topic_selection.py; per-topic QC flags are 01_cistopic/topic_qc.py.

  GUARD (--guard-path, required on route B): the SCENIC+ config's
  input_data.cisTopic_obj_fname must stay ABSENT (RUNBOOK 'The absent cisTopic
  object is a safety guard'). The script refuses to start if it exists or if
  any path it would write resolves to it, re-checks it on exit (exit 3 if it
  appeared), and never writes a cisTopic object pickle on route B.

  The default --stage full is the original ArchR-export pipeline, unchanged
  except for the optional --guard-path and --skip-impute.


=========================== TYPICAL INVOCATION ==========================

  export MALLET_HOME=/path/Mallet-202108        # optional, for your own sanity
  module load java

  python 01_cistopic/run_cistopic.py \
    --matrix         archr_export/peak_matrix.mtx \
    --barcodes       archr_export/barcodes.tsv \
    --regions        archr_export/regions.txt \
    --cell-metadata  archr_export/cell_metadata.tsv \
    --blacklist      resources/hg38-blacklist.v2.bed \
    --out-dir        01_cistopic/out \
    --group-col      CellType \
    --n-topics       2 5 10 15 20 25 30 35 40 45 50 \
    --n-iter         500 \
    --mallet-path    /path/Mallet-202108/bin/mallet \
    --mallet-memory  200G \
    --tmp-path       "$SLURM_TMPDIR/mallet" \
    --n-cpu          "$SLURM_CPUS_PER_TASK"

  hg38-blacklist.v2.bed ships inside the pycisTopic repo at blacklist/.

Exit 0 on success. Any missing input, unwritable path, absent MALLET/java, or
absent --group-col is a hard exit 1 with a "FATAL:" line on stderr. There are no
silent fallbacks.
"""

from __future__ import annotations

import argparse
import logging
import os
import pickle
import shutil
import subprocess
import sys
import time
from pathlib import Path

# --- headless before anything imports pyplot (TRAP 9) -----------------------
import matplotlib

matplotlib.use("Agg")

LOG_FMT = "[%(asctime)s] %(levelname)-7s %(message)s"
logging.basicConfig(
    level=logging.INFO, format=LOG_FMT, datefmt="%Y-%m-%d %H:%M:%S",
    stream=sys.stderr,
)
log = logging.getLogger("run_cistopic")


def die(msg: str, code: int = 1) -> None:
    """Hard stop with a greppable prefix. Never returns."""
    print(f"FATAL: {msg}", file=sys.stderr, flush=True)
    sys.exit(code)


def need_file(path: str | None, what: str) -> Path:
    if path is None:
        die(f"{what} not given")
    p = Path(path).expanduser()
    if not p.exists():
        die(f"{what} does not exist: {p}")
    if not p.is_file():
        die(f"{what} is not a file: {p}")
    if p.stat().st_size == 0:
        die(f"{what} is empty: {p}")
    return p


def need_dir(path: str, what: str, create: bool = False) -> Path:
    p = Path(path).expanduser()
    if create:
        p.mkdir(parents=True, exist_ok=True)
    if not p.is_dir():
        die(f"{what} is not an existing directory: {p}")
    if not os.access(p, os.W_OK):
        die(f"{what} is not writable: {p}")
    return p


# ===========================================================================
# arguments
# ===========================================================================
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="run_cistopic.py",
        description="LDA topic modelling on an ArchR-exported peak matrix (pycisTopic 2.0a).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    g = ap.add_argument_group(
        "inputs, route A (from export_from_archr.R; --stage full). All five are "
        "required on this route (checked after parsing).")
    g.add_argument("--matrix", default=None,
                   help="Matrix Market .mtx, regions(rows) x cells(cols).")
    g.add_argument("--barcodes", default=None,
                   help="one cell name per line, in .mtx column order.")
    g.add_argument("--regions", default=None,
                   help="one region name 'chr:start-end' per line, in .mtx row order. "
                        "peaks.bed also accepted (column 4 is used).")
    g.add_argument("--cell-metadata", default=None,
                   help="TSV of cellColData; first column is the cell id.")
    g.add_argument("--blacklist", default=None,
                   help="ENCODE blacklist BED, e.g. hg38-blacklist.v2.bed. Passed to "
                        "create_cistopic_object(path_to_blacklist=...). Required "
                        "explicitly on route A so it is never skipped by accident.")

    g = ap.add_argument_group(
        "inputs, route B (build 2, S6b-1; --stage lda | binarize)")
    g.add_argument("--h5ad", default=None,
                   help="AnnData .h5ad, cells x peaks (GLUE 02 atac.h5ad): obs_names = "
                        "cell names, var_names 'chrN:start-end'. Binarised >0 -> 1; "
                        "every cell and every peak kept (no blacklist, no frequency "
                        "filter). Mutually exclusive with route A.")
    g.add_argument("--h5ad-layer", default="X",
                   help="matrix inside --h5ad: 'X' or the name of a layers/<name> entry. "
                        "Must be sparse (csr/csc).")
    g.add_argument("--expect-cells", type=int, default=None,
                   help="route B: stop unless exactly this many cells are IN SCOPE, "
                        "i.e. after --exclude-obs-values. With no exclusion this is "
                        "the h5ad's own cell count, as before.")
    g.add_argument("--expect-cells-in-file", type=int, default=None,
                   help="route B: stop unless the h5ad itself holds exactly this many "
                        "cells, checked BEFORE any exclusion. Pair it with "
                        "--expect-cells so a wrong input file and a wrong exclusion "
                        "fail differently.")
    g.add_argument("--exclude-obs-values", action="append", default=[],
                   metavar="KEY=V1,V2",
                   help="A3: drop cells whose obs[KEY] is one of V1,V2 BEFORE the "
                        "object is built, so no excluded cell reaches the topic model. "
                        "Repeatable. A value matching no cell is a hard error, not a "
                        "no-op -- same contract as 02_pair/aggregate_atac_sparse.py.")
    g.add_argument("--expect-regions", type=int, default=None,
                   help="route B: stop unless the h5ad has exactly this many peaks.")

    g = ap.add_argument_group("build-2 controls")
    g.add_argument("--stage", choices=["full", "lda", "binarize"], default="full",
                   help="full = original route-A pipeline. lda = object + MALLET + "
                        "Topic<N>.pkl only. binarize = ntop BEDs from one saved model. "
                        "lda/binarize require --h5ad.")
    g.add_argument("--guard-path", default=None,
                   help="absolute path that must stay ABSENT (the SCENIC+ config's "
                        "input_data.cisTopic_obj_fname, i.e. $RUN_DIR/01_atac/"
                        "cistopic_obj.pkl). Refuse at start if it exists or if any "
                        "output resolves to it; re-checked on exit. Required with --h5ad.")
    g.add_argument("--skip-impute", action="store_true",
                   help="do not run impute_accessibility / write the imputed h5ad "
                        "(~229 GB dense on build 2). Requires --skip-dars (DARs need "
                        "the imputed matrix). Must be given explicitly on route B, "
                        "which never imputes.")
    g.add_argument("--no-object-pickle", action="store_true",
                   help="--stage lda: do not write cistopic_obj_premodel.pkl "
                        "(~10 GB on build 2; rebuildable from the h5ad).")
    g.add_argument("--mallet-log", default=None,
                   help="write every MALLET command, its wall time and MALLET's own "
                        "output (swallowed by pycisTopic, TRAP 12) to this file.")
    g.add_argument("--jvm-gc-log", default=None,
                   help="--stage lda: add -Xlog:gc:file=<this> to _JAVA_OPTIONS so every "
                        "MALLET JVM logs heap use after each GC (use %%p in the name: one "
                        "file per JVM). No spaces allowed (_JAVA_OPTIONS splits on them).")
    g.add_argument("--exclude-topics", type=int, nargs="*", default=None,
                   help="--stage binarize: 1-based topic numbers NOT written as BEDs. "
                        "Required on that stage; give the flag with no values for an "
                        "empty list (recorded either way).")
    g.add_argument("--topic-family", default=None,
                   help="--stage binarize: family folder name under "
                        "--region-set-folder (e.g. Topics_ntop_5000). Must not exist.")
    g.add_argument("--model-sha256", default=None,
                   help="--stage binarize: refuse unless the loaded Topic<K>.pkl has "
                        "this sha256 (the value recorded by the lda stage).")

    g = ap.add_argument_group("output")
    g.add_argument("--out-dir", required=True)
    g.add_argument("--region-set-folder", default=None,
                   help="where per-topic and per-cell-type BEDs go. "
                        "Default: <out-dir>/region_sets")
    g.add_argument("--project", default="cisTopic_hema",
                   help="cisTopic project name (stored on the object).")

    g = ap.add_argument_group("object construction")
    g.add_argument("--group-col", default=None,
                   help="cell_metadata column with the cell-type label. Required for "
                        "per-cell-type DARs; omit to skip that step.")
    g.add_argument("--min-frag", type=int, default=1,
                   help="create_cistopic_object(min_frag=). Cells were already QC'd in "
                        "ArchR; leave at 1 unless you mean it.")
    g.add_argument("--min-cell", type=int, default=1,
                   help="create_cistopic_object(min_cell=).")
    g.add_argument("--is-acc", type=int, default=1,
                   help="create_cistopic_object(is_acc=): fragments needed for a region "
                        "to count as accessible when binarising.")
    g.add_argument("--split-pattern", default="___",
                   help="pycisTopic barcode/sample separator. Keep the default: our "
                        "cell names are ArchR 'Sample#Barcode' and '-' triggers "
                        "prepare_tag_cells' barcode regexes (TRAP 4).")

    g = ap.add_argument_group("LDA / MALLET")
    g.add_argument("--n-topics", type=int, nargs="+",
                   default=[2, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50],
                   help="topic counts to scan. Each is a separate sequential MALLET run "
                        "(TRAP 3).")
    g.add_argument("--n-iter", type=int, default=500,
                   help="Gibbs iterations (pycisTopic default is 150; the tutorial uses 500).")
    g.add_argument("--random-state", type=int, default=555)
    g.add_argument("--alpha", type=float, default=50.0)
    g.add_argument("--alpha-by-topic", dest="alpha_by_topic",
                   action="store_true", default=True)
    g.add_argument("--no-alpha-by-topic", dest="alpha_by_topic", action="store_false")
    g.add_argument("--eta", type=float, default=0.1)
    g.add_argument("--eta-by-topic", dest="eta_by_topic",
                   action="store_true", default=False)
    g.add_argument("--no-eta-by-topic", dest="eta_by_topic", action="store_false",
                   help="explicit form of the default (build 2 passes every LDA "
                        "setting explicitly from config/build2.env).")
    g.add_argument("--top-topics-coh", type=int, default=5,
                   help="topics averaged for the coherence metric.")
    g.add_argument("--n-cpu", type=int, default=1,
                   help="forwarded to run_cgs_models_mallet(n_cpu=) -> MALLET "
                        "--num-threads, i.e. threads WITHIN one model (TRAP 3).")
    g.add_argument("--mallet-path", default="mallet",
                   help="path to the mallet launcher script, e.g. "
                        "/path/Mallet-202108/bin/mallet.")
    g.add_argument("--mallet-memory", default="200G",
                   help="JVM heap for MALLET. Exported as MALLET_MEMORY; NOT a "
                        "pycisTopic keyword (TRAP 1). Accepts '200G' or '200'.")
    g.add_argument("--tmp-path", default=None,
                   help="node-local scratch for the MALLET corpus. Tens of GB "
                        "(TRAP 2). Must be per-job. Required for --stage full and "
                        "--stage lda (checked after parsing).")
    g.add_argument("--save-path", default=None,
                   help="directory where each finished model is pickled as "
                        "Topic<N>.pkl. Default: <out-dir>/models. Strongly "
                        "recommended for long scans.")
    g.add_argument("--reuse-corpus", action="store_true",
                   help="reuse <tmp-path>/corpus.mallet if present. Only safe if the "
                        "cisTopic object is byte-identical to the previous run.")
    g.add_argument("--select-model", type=int, default=None,
                   help="force the model with this many topics instead of letting "
                        "evaluate_models pick.")
    g.add_argument("--models-from", default=None,
                   help="skip LDA: load a pickled list of models (or a directory of "
                        "Topic<N>.pkl) and go straight to selection.")

    g = ap.add_argument_group("imputation / h5ad")
    g.add_argument("--impute-scale-factor", type=int, default=10 ** 6,
                   help="impute_accessibility(scale_factor=). An int != 1 gives an "
                        "int32 matrix; pass 1 for float32 (TRAP 6).")
    g.add_argument("--impute-chunk-size", type=int, default=20000,
                   help="impute_accessibility(chunk_size=), in regions.")
    g.add_argument("--impute-on-variable-regions", action="store_true",
                   help="impute only highly variable regions. Cuts the dense matrix "
                        "down hard; costs a first pass over all regions.")
    g.add_argument("--max-impute-gb", type=float, default=64.0,
                   help="refuse to build a dense imputed matrix larger than this.")
    g.add_argument("--h5ad-out", default=None,
                   help="Default: <out-dir>/topic_imputed_accessibility.h5ad")

    g = ap.add_argument_group("binarization / DARs")
    g.add_argument("--binarize-methods", nargs="+", default=["otsu", "ntop"],
                   choices=["otsu", "yen", "li", "aucell", "ntop"],
                   help="region-topic binarization methods; one BED folder each.")
    g.add_argument("--ntop", type=int, default=3000,
                   help="regions per topic for method 'ntop'.")
    g.add_argument("--binarize-cells", action="store_true",
                   help="also binarize the cell-topic distribution (method 'li'), "
                        "written as TSV not BED.")
    g.add_argument("--skip-dars", action="store_true")
    g.add_argument("--dar-n-cpu", type=int, default=1,
                   help="find_diff_features(n_cpu=). >1 initialises ray (TRAP 7).")
    g.add_argument("--dar-adjpval", type=float, default=0.05)
    g.add_argument("--dar-log2fc", type=float, default=None,
                   help="Default: log2(1.5), matching pycisTopic's own default.")
    g.add_argument("--hvf-min-disp", type=float, default=0.05)
    g.add_argument("--hvf-min-mean", type=float, default=0.0125)
    g.add_argument("--hvf-max-mean", type=float, default=3.0)
    g.add_argument("--hvf-n-top", type=int, default=None,
                   help="find_highly_variable_features(n_top_features=). If set, the "
                        "dispersion/mean thresholds are ignored by pycisTopic.")
    g.add_argument("--ray-temp-dir", default=None,
                   help="ray _temp_dir for find_diff_features. Default: <tmp-path>/ray")

    ap.add_argument("--skip-mallet-check", action="store_true",
                    help="do not probe the mallet binary/java before running. Only for "
                         "environments where the probe itself is the problem.")
    return ap


# ===========================================================================
# MALLET environment (TRAP 1)
# ===========================================================================
MALLET_HEAP: dict = {}      # filled by configure_mallet; written to the lda manifest


def _launcher_xmx(launcher: Path) -> str:
    """The -Xmx a bin/mallet launcher passes on its own (conda-forge mallet 2.0.8
    hard-codes MEMORY=1g). '' if not found."""
    import re
    try:
        txt = launcher.read_text(errors="replace")
    except OSError:
        return ""
    m = re.search(r"^\s*MEMORY\s*=\s*['\"]?([0-9]+[gGmMkK])", txt, re.M)
    return m.group(1) if m else ""


def configure_mallet(mallet_path: str, mallet_memory: str, tmp_path: Path,
                     skip_check: bool, gc_log: str | None = None) -> str:
    """Give MALLET its heap, verify the binary + a JVM exist, and prove the heap
    actually takes effect.

    Nothing in run_cgs_models_mallet's signature controls memory; pycisTopic runs
    [mallet, 'train-topics', ...] with no heap argument (787ce42). Upstream
    Mallet's bin/mallet reads MALLET_MEMORY, but the conda-forge mallet 2.0.8
    launcher (the ARC scenicplus env's) HARD-CODES MEMORY=1g and ignores it
    (measured by the build-2 env-check track). So we also export
    _JAVA_OPTIONS=-Xmx<mem>: the JVM applies _JAVA_OPTIONS AFTER the command-line
    options, so it overrides the launcher's -Xmx1g. The effective MaxHeapSize is
    probed with the launcher's own -Xmx on the command line and must reach the
    request (TRAP 1b). --jvm-gc-log adds -Xlog:gc to the same variable.
    """
    import re
    mem = mallet_memory.strip()
    if not mem:
        die("--mallet-memory is empty")
    if mem[-1].isdigit():
        mem = f"{mem}G"
        log.info("--mallet-memory had no unit; interpreting as %s", mem)
    if mem[-1].upper() not in ("G", "M"):
        die(f"--mallet-memory must end in G or M (or be a bare number of GB), got {mallet_memory!r}")
    os.environ["MALLET_MEMORY"] = mem
    prev = os.environ.get("_JAVA_OPTIONS", "").strip()
    jopts = (prev + " " if prev else "") + f"-Xmx{mem}"   # last -Xmx wins inside the JVM
    os.environ["_JAVA_OPTIONS"] = jopts + (f" -Xlog:gc:file={gc_log}" if gc_log else "")
    want = int(mem[:-1]) * (1024 ** 3 if mem[-1].upper() == "G" else 1024 ** 2)
    MALLET_HEAP.update(requested=mem, requested_bytes=want,
                       java_options=os.environ["_JAVA_OPTIONS"], gc_log=gc_log or "")
    log.info("MALLET_MEMORY=%s and _JAVA_OPTIONS=%r exported (TRAP 1b: the conda "
             "launcher ignores MALLET_MEMORY)", mem, os.environ["_JAVA_OPTIONS"])

    resolved = mallet_path
    if os.sep in mallet_path or mallet_path.startswith("."):
        p = Path(mallet_path).expanduser()
        if not p.exists():
            die(f"--mallet-path does not exist: {p}\n"
                f"  Download a release from https://github.com/mimno/Mallet/releases and "
                f"point at <dir>/bin/mallet.")
        if p.is_dir():
            die(f"--mallet-path is a directory: {p}\n"
                f"  Point at the launcher script itself, probably {p / 'bin' / 'mallet'}")
        if not os.access(p, os.X_OK):
            die(f"--mallet-path is not executable: {p}  (chmod +x it)")
        resolved = str(p.resolve())
    else:
        found = shutil.which(mallet_path)
        if found is None:
            die(f"--mallet-path {mallet_path!r} is not on PATH and is not a path. "
                f"Give the full path to bin/mallet.")
        resolved = found
    log.info("mallet binary: %s", resolved)

    if not skip_check:
        if shutil.which("java") is None:
            die("no 'java' on PATH. MALLET is a Java program; pycisTopic cannot "
                "supply a JVM. On ARC: module load java (or openjdk), then re-run. "
                "Use --skip-mallet-check only if you know java is resolved "
                "some other way inside bin/mallet.")
        # bin/mallet with no subcommand prints usage and exits non-zero; we only
        # care that it executes at all and that the JVM starts.
        try:
            proc = subprocess.run([resolved], capture_output=True, text=True, timeout=180)
        except (OSError, subprocess.TimeoutExpired) as exc:
            die(f"could not execute the mallet binary ({exc}). Check the shebang and "
                f"that MALLET's lib/*.jar are present next to bin/.")
        blob = (proc.stdout or "") + (proc.stderr or "")
        # Only patterns the JVM emits when it cannot reserve the heap. Do not
        # broaden to a bare "heap" match: MALLET's own usage text is printed here
        # and a substring hit would fail a working setup.
        heap_fail = (
            "OutOfMemoryError" in blob
            or "Unable to allocate" in blob
            or "Could not reserve enough space" in blob
            or "Invalid maximum heap size" in blob
            or "Too small maximum heap" in blob
        )
        if heap_fail:
            die(f"the JVM refused MALLET_MEMORY={mem} at startup. Lower "
                f"--mallet-memory below the SLURM allocation for this job.\n"
                f"  mallet said: {blob.strip()[:500]}")
        if "Error occurred during initialization" in blob or "ClassNotFound" in blob:
            die(f"mallet started but the JVM failed:\n  {blob.strip()[:800]}")
        log.info("mallet + java probe ok")

    # TRAP 1b: what heap will the JVM really get when the launcher runs it?
    lx = _launcher_xmx(Path(resolved))
    MALLET_HEAP["launcher_xmx"] = lx or "not found"
    log.info("launcher %s passes -Xmx%s on its own", resolved, lx or "? (no MEMORY= line)")
    if not skip_check:
        java = shutil.which("java")
        penv = dict(os.environ, _JAVA_OPTIONS=jopts)      # probe without the gc-log option
        cmd = [java, f"-Xmx{lx or '1g'}", "-XX:+PrintFlagsFinal", "-version"]
        try:
            pr = subprocess.run(cmd, capture_output=True, text=True, timeout=180, env=penv)
        except (OSError, subprocess.TimeoutExpired) as exc:
            die(f"heap probe {' '.join(cmd)} failed to run: {exc}")
        mh = re.search(r"\bMaxHeapSize\s*[:=]+\s*([0-9]+)", (pr.stdout or "") + (pr.stderr or ""))
        if not mh:
            die(f"heap probe did not report MaxHeapSize (rc {pr.returncode}): "
                f"{((pr.stdout or '') + (pr.stderr or '')).strip()[:400]}")
        eff = int(mh.group(1))
        MALLET_HEAP["effective_max_heap_bytes"] = eff
        log.info("effective MaxHeapSize with the launcher's -Xmx%s + _JAVA_OPTIONS: "
                 "%.2f GB (requested %s)", lx or "1g", eff / 1024 ** 3, mem)
        if eff < 0.95 * want:
            die(f"the JVM would give MALLET only {eff / 1024 ** 3:.2f} GB, not the requested "
                f"{mem}: _JAVA_OPTIONS did not override the launcher's -Xmx (TRAP 1b)")
    else:
        MALLET_HEAP["effective_max_heap_bytes"] = "not probed (--skip-mallet-check)"

    need_dir(str(tmp_path), "--tmp-path", create=True)
    corpus = tmp_path / "corpus.mallet"
    if corpus.exists():
        log.warning("%s already exists. run_cgs_models_mallet uses a FIXED corpus "
                    "filename, so a concurrent job sharing this --tmp-path will "
                    "corrupt it (TRAP 2). %s", corpus,
                    "It will be reused (--reuse-corpus)." if
                    "--reuse-corpus" in sys.argv else "It will be overwritten.")
    free_gb = shutil.disk_usage(tmp_path).free / 1024 ** 3
    log.info("--tmp-path %s has %.1f GB free", tmp_path, free_gb)
    if free_gb < 20:
        log.warning("under 20 GB free on --tmp-path; the MALLET corpus for a "
                    "100k-cell object will not fit (TRAP 2)")
    return resolved


# ===========================================================================
# input loading
# ===========================================================================
def read_region_names(path: Path) -> list[str]:
    """regions.txt (one name per line) or peaks.bed (col 4, else built from 1-3)."""
    names: list[str] = []
    with path.open() as fh:
        for ln, raw in enumerate(fh, 1):
            line = raw.rstrip("\n")
            if not line or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) == 1:
                names.append(parts[0].strip())
            elif len(parts) >= 4 and ":" in parts[3]:
                names.append(parts[3].strip())
            elif len(parts) >= 3:
                names.append(f"{parts[0]}:{parts[1]}-{parts[2]}")
            else:
                die(f"{path}:{ln}: cannot parse a region name from {line!r}")
    if not names:
        die(f"no region names read from {path}")
    bad = [n for n in names[:1000] if ":" not in n or "-" not in n.split(":", 1)[1]]
    if bad:
        die(f"region names must be 'chr:start-end' for pycisTopic "
            f"(region_names_to_coordinates splits on the first ':' then '-'). "
            f"Offenders: {bad[:3]}")
    return names


def write_region_set_bed(region_names, out_path: Path, label: str) -> int:
    """3-column sorted BED from region names (TRAP 10)."""
    from pycisTopic.utils import region_names_to_coordinates

    names = list(region_names)
    if not names:
        out_path.write_text("")
        log.warning("region set %r is EMPTY; wrote a 0-byte %s so the file exists",
                    label, out_path.name)
        return 0
    df = region_names_to_coordinates(names)
    df = df.sort_values(["Chromosome", "Start", "End"])
    df.to_csv(out_path, sep="\t", header=False, index=False)
    return len(df)


# ===========================================================================
# build 2 helpers (no pycisTopic import; unit-testable on their own)
# ===========================================================================
REGION_NAME_RE = r"^[^:\s]+:[0-9]+-[0-9]+$"


def sha256_file(path, bufsize: int = 1 << 24) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(bufsize)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


class Guard:
    """The SCENIC+ config's cisTopic_obj_fname must stay ABSENT (S6b, RUNBOOK
    'The absent cisTopic object is a safety guard'). Checked at start, before
    every planned write, and again at interpreter exit (exit 3 if it appeared,
    whoever wrote it)."""

    def __init__(self, path: str):
        p = Path(path).expanduser()
        if not p.is_absolute():
            die(f"--guard-path must be absolute, got {path!r}")
        self.raw = Path(os.path.abspath(str(p)))
        self.target = Path(os.path.realpath(str(p)))
        self._armed = False

    def exists(self) -> bool:
        return os.path.lexists(self.raw) or os.path.lexists(self.target)

    def check_absent(self, when: str) -> None:
        if self.exists():
            die(f"GUARD: {self.raw} EXISTS ({when}). It must stay absent: a cisTopic "
                f"object at the SCENIC+ config's cisTopic_obj_fname would let "
                f"snakemake regenerate the paired object by random pairing "
                f"(RUNBOOK 'The absent cisTopic object is a safety guard'). "
                f"Find out who wrote it; do not delete it blindly.")
        log.info("guard: %s absent (%s)", self.raw, when)

    def check_path(self, p, what: str) -> None:
        ap_ = Path(os.path.abspath(str(Path(p).expanduser())))
        rp = Path(os.path.realpath(str(ap_)))
        if ap_ == self.raw or rp == self.target or rp == self.raw:
            die(f"GUARD: {what} {p} resolves to the guarded path {self.raw}; "
                f"refusing to write there")

    def check_paths(self, items) -> None:
        for what, p in items:
            if p is not None:
                self.check_path(p, what)
        log.info("guard: %d planned output paths checked, none resolve to %s",
                 len([1 for _, p in items if p is not None]), self.raw)

    def arm_exit_check(self) -> None:
        import atexit
        if self._armed:
            return
        self._armed = True

        def _at_exit():
            if self.exists():
                print(f"FATAL: GUARD: {self.raw} exists at exit. It must stay absent.",
                      file=sys.stderr, flush=True)
                os._exit(3)
        atexit.register(_at_exit)


def _h5_decode(x) -> str:
    return x.decode("utf-8") if isinstance(x, bytes) else str(x)


def _h5_strings(ds) -> list:
    """A 1-D h5py string dataset -> list[str] (vlen str, fixed bytes, object)."""
    import h5py
    if h5py.check_string_dtype(ds.dtype) is not None:
        return [_h5_decode(x) for x in ds.asstr()[...]] if hasattr(ds, "asstr") \
            else [_h5_decode(x) for x in ds[...]]
    arr = ds[...]
    if arr.dtype.kind in ("S", "O", "U"):
        return [_h5_decode(x) for x in arr]
    die(f"{ds.name}: expected strings, found dtype {arr.dtype}")


def h5ad_axis_names(f, axis: str) -> list:
    """obs_names / var_names of an open h5py File (anndata >= 0.7 group layout)."""
    import h5py
    if axis not in f:
        die(f"{f.filename}: no /{axis}")
    grp = f[axis]
    if not isinstance(grp, h5py.Group):
        die(f"{f.filename}: /{axis} is a compound dataset (anndata < 0.7 layout); "
            f"not supported")
    idx = _h5_decode(grp.attrs.get("_index", "_index"))
    if idx not in grp:
        die(f"{f.filename}: /{axis} has no index dataset {idx!r}")
    return _h5_strings(grp[idx])


def h5ad_obs_columns(path, columns):
    """Read named obs columns (+ index) with h5py. Handles categorical (group or
    legacy dataset + 'categories' attr), plain numeric/string datasets and
    nullable-* groups. Missing values become NaN/None. Stops on a missing column."""
    import h5py
    import numpy as np
    import pandas as pd
    out = {}
    with h5py.File(path, "r") as f:
        names = h5ad_axis_names(f, "obs")
        grp = f["obs"]
        for col in columns:
            if col not in grp:
                avail = sorted(k for k in grp.keys() if not k.startswith("__"))
                die(f"{path}: obs column {col!r} not found; available: {avail}")
            node = grp[col]
            if isinstance(node, h5py.Group):
                enc = _h5_decode(node.attrs.get("encoding-type", ""))
                if enc == "categorical":
                    codes = node["codes"][...].astype(np.int64)
                    cats_node = node["categories"]
                    cats = (_h5_strings(cats_node)
                            if cats_node.dtype.kind in ("S", "O", "U")
                            else list(cats_node[...]))
                    vals = np.array(cats + [None], dtype=object)[
                        np.where(codes < 0, len(cats), codes)]
                elif enc.startswith("nullable-"):
                    vals = node["values"][...]
                    mask = node["mask"][...].astype(bool) if "mask" in node \
                        else np.zeros(len(vals), bool)
                    if vals.dtype.kind in ("S", "O", "U"):
                        vals = np.array([_h5_decode(v) for v in vals], dtype=object)
                        vals[mask] = None
                    else:
                        vals = vals.astype(float)
                        vals[mask] = np.nan
                else:
                    die(f"{path}: obs/{col} has unsupported encoding {enc!r}")
            else:
                if "categories" in node.attrs:      # anndata 0.7 categorical
                    cats_ref = node.attrs["categories"]
                    cats = _h5_strings(f[cats_ref])
                    codes = node[...].astype(np.int64)
                    vals = np.array(cats + [None], dtype=object)[
                        np.where(codes < 0, len(cats), codes)]
                elif node.dtype.kind in ("S", "O", "U") or \
                        h5py.check_string_dtype(node.dtype) is not None:
                    vals = np.array(_h5_strings(node), dtype=object)
                else:
                    vals = node[...]
            if len(vals) != len(names):
                die(f"{path}: obs/{col} has {len(vals)} values for {len(names)} cells")
            out[col] = vals
    return pd.DataFrame(out, index=pd.Index(names, name="cell"))


def parse_exclude_specs(specs):
    """['KEY=V1,V2', ...] -> [(key, [v1, v2]), ...]. Empty/None -> []."""
    out = []
    for spec in specs or []:
        if "=" not in spec:
            die(f"--exclude-obs-values wants KEY=V1,V2; got {spec!r}")
        key, raw = spec.split("=", 1)
        vals = [v.strip() for v in raw.split(",") if v.strip()]
        if not vals:
            die(f"--exclude-obs-values {spec!r} lists no value")
        out.append((key.strip(), vals))
    return out


def exclusion_mask(path, exclude_specs):
    """A3: (boolean keep-mask over the h5ad's cells, per-spec records).

    The ONE implementation of --exclude-obs-values in 01_cistopic: the LDA
    loader, topic_selection.py, topic_qc.py and --stage binarize all come here,
    so the cells a model was trained on and the cells it is checked against are
    decided by the same code. A value that matches no cell is a typo and stops."""
    import numpy as np
    obs = h5ad_obs_columns(path, sorted({k for k, _ in exclude_specs}))
    keep_mask = np.ones(len(obs), dtype=bool)
    records = []
    for key, vals in exclude_specs:
        col = obs[key].astype(str).str.strip().to_numpy()
        per = {v: int((col == v).sum()) for v in vals}
        missing = sorted(v for v, n in per.items() if n == 0)
        if missing:
            die(f"{path}: --exclude-obs-values {key}={missing} matched no cell. "
                f"A value that excludes nothing is a typo, not a no-op. STOP.")
        hit = np.isin(col, vals)
        keep_mask &= ~hit
        records.append({"key": key, "values": list(vals), "n_cells": int(hit.sum()),
                        "per_value": per})
    if not keep_mask.any():
        die(f"{path}: the exclusion removed every cell.")
    return keep_mask, records


def h5ad_scope_names(path, exclude_specs=None, expect_cells=None,
                     expect_cells_in_file=None):
    """Names only, no matrix: what a model trained on `path` with these
    exclusions must carry. -> (cells in scope in file order, regions,
    set of excluded cell names, records)."""
    import h5py
    with h5py.File(path, "r") as f:
        cells = h5ad_axis_names(f, "obs")
        regions = h5ad_axis_names(f, "var")
    if expect_cells_in_file is not None and len(cells) != expect_cells_in_file:
        die(f"{path}: {len(cells)} cells in the file, expected exactly "
            f"{expect_cells_in_file} (gate on the FILE, before any exclusion)")
    excluded, records = set(), []
    if exclude_specs:
        keep, records = exclusion_mask(path, exclude_specs)
        excluded = {c for c, k in zip(cells, keep) if not k}
        cells = [c for c, k in zip(cells, keep) if k]
    if expect_cells is not None and len(cells) != expect_cells:
        die(f"{path}: {len(cells)} cells IN SCOPE after excluding {len(excluded)}, "
            f"expected exactly {expect_cells}")
    return cells, regions, excluded, records


def exclusion_text(records) -> str:
    """The manifests' spelling of an exclusion: KEY=V1,V2;... or 'none'."""
    return ";".join(f"{r['key']}={','.join(r['values'])}" for r in records) or "none"


def load_h5ad_binary(path, layer: str = "X", expect_cells=None,
                     expect_regions=None, exclude_specs=None,
                     expect_cells_in_file=None):
    """Route B reader (S6b-1). Returns (binary regions x cells CSR int32,
    cell_names, region_names, stats). Nothing is dropped: all-zero cells or
    peaks are a hard stop (TRAP 11), as are negative/non-finite values,
    duplicate names and region names pycisTopic cannot parse."""
    import re
    import h5py
    import numpy as np
    import scipy.sparse as sp

    stats = {}
    with h5py.File(path, "r") as f:
        cells = h5ad_axis_names(f, "obs")
        regions = h5ad_axis_names(f, "var")
        if layer == "X":
            if "X" not in f:
                die(f"{path}: no /X")
            node = f["X"]
        else:
            if "layers" not in f or layer not in f["layers"]:
                die(f"{path}: no layers/{layer}")
            node = f["layers"][layer]
        if isinstance(node, h5py.Dataset):
            die(f"{path}: {layer} is a dense dataset {node.shape}; route B needs a "
                f"sparse (csr/csc) matrix")
        enc = _h5_decode(node.attrs.get("encoding-type",
                                        node.attrs.get("h5sparse_format", "")))
        enc = {"csr": "csr_matrix", "csc": "csc_matrix"}.get(enc, enc)
        if "shape" in node.attrs:
            shape = tuple(int(x) for x in node.attrs["shape"])
        elif "h5sparse_shape" in node.attrs:
            shape = tuple(int(x) for x in node.attrs["h5sparse_shape"])
        else:
            die(f"{path}: {layer} has no shape attribute")
        data = node["data"][...]
        indices = node["indices"][...]
        indptr = node["indptr"][...]
    stats["source_dtype"] = str(data.dtype)
    stats["source_encoding"] = enc
    if enc == "csr_matrix":
        M = sp.csr_matrix((data, indices, indptr), shape=shape)
    elif enc == "csc_matrix":
        M = sp.csc_matrix((data, indices, indptr), shape=shape).tocsr()
    else:
        die(f"{path}: {layer} encoding {enc!r} is not csr_matrix/csc_matrix")
    del data, indices, indptr

    n_cells, n_regions = len(cells), len(regions)
    if M.shape != (n_cells, n_regions):
        die(f"{path}: {layer} shape {M.shape} != (n_obs {n_cells}, n_var {n_regions}); "
            f"route B expects cells x peaks")
    if expect_cells_in_file is not None and n_cells != expect_cells_in_file:
        die(f"{path}: {n_cells} cells in the file, expected exactly "
            f"{expect_cells_in_file}. This gate is on the FILE, before any "
            f"exclusion: a mismatch means the wrong input, not a wrong exclusion.")
    if expect_regions is not None and n_regions != expect_regions:
        die(f"{path}: {n_regions} peaks, expected exactly {expect_regions}")
    if len(set(cells)) != n_cells:
        die(f"{path}: duplicate obs_names")

    # -- A3 exclusion, BEFORE any statistic is taken --------------------------
    # Same contract as 02_pair/aggregate_atac_sparse.py --exclude-obs-values, and
    # deliberately so: both implement A3, and two spellings of one decision is how
    # they drift apart. A value that matches no cell is a typo, not a no-op.
    stats["n_cells_in_file"] = n_cells
    stats["exclusions"] = []
    per_region_in_file = None
    if exclude_specs:
        keep_mask, stats["exclusions"] = exclusion_mask(path, exclude_specs)
        per_region_in_file = np.bincount(M.indices, minlength=n_regions)
        M = M[keep_mask]
        cells = [c for c, k in zip(cells, keep_mask) if k]
        n_cells = len(cells)
        if M.shape[0] != n_cells:
            die("exclusion left the matrix and the cell names out of step")
    n_excluded = stats["n_cells_in_file"] - n_cells
    stats["n_cells_excluded"] = n_excluded

    if expect_cells is not None and n_cells != expect_cells:
        die(f"{path}: {n_cells} cells IN SCOPE after excluding {n_excluded}, "
            f"expected exactly {expect_cells}")
    if len(set(regions)) != n_regions:
        die(f"{path}: duplicate var_names")
    rx = re.compile(REGION_NAME_RE)
    bad = [r for r in regions if not rx.match(r)]
    if bad:
        die(f"{path}: {len(bad)} var_names are not 'chr:start-end' "
            f"(pycisTopic splits on ':' then '-'); e.g. {bad[:3]}")
    bad = [r for r in regions
           if int(r.rsplit(":", 1)[1].split("-")[0]) >= int(r.rsplit("-", 1)[1])]
    if bad:
        die(f"{path}: {len(bad)} regions with start >= end; e.g. {bad[:3]}")

    if M.data.dtype.kind == "f" and not np.isfinite(M.data).all():
        die(f"{path}: {layer} has non-finite values")
    if (M.data < 0).any():
        die(f"{path}: {layer} has negative values; not a count/accessibility matrix")
    stats["explicit_zeros_in_source"] = int((M.data == 0).sum())
    stats["nnz_source"] = int(M.nnz)
    M.data = (M.data > 0).astype(np.int32)        # binarise: accessible / not
    M.eliminate_zeros()
    stats["nnz_binary"] = int(M.nnz)

    per_cell = np.diff(M.indptr)
    per_region = np.bincount(M.indices, minlength=n_regions)
    zc = np.flatnonzero(per_cell == 0)
    zr = np.flatnonzero(per_region == 0)
    if len(zc) or len(zr):
        # With an A3 exclusion in force, a peak can be all-zero IN SCOPE while
        # being accessible in the file -- i.e. the excluded specimens were its
        # only support. That is a different fact from a peak that is empty in the
        # file, and it is a decision for Ted (A7 says topics run on ALL peaks),
        # not something to filter away here. Say which kind, and how many.
        extra = ""
        if per_region_in_file is not None and len(zr):
            caused = int((per_region_in_file[zr] > 0).sum())
            extra = (f" Of the {len(zr)} empty peaks, {caused} ARE accessible in the "
                     f"file and lost all support to the exclusion; "
                     f"{len(zr) - caused} are empty in the file too.")
        die(f"{path}: {len(zc)} cells and {len(zr)} peaks have NO accessible entry "
            f"in the {n_cells:,} cells in scope. "
            f"S6b-1 is 'no filters' and create_cistopic_object would silently drop "
            f"all-zero peaks (TRAP 11); stopping for a decision instead.{extra} "
            f"cells e.g. {[cells[i] for i in zc[:3]]}, "
            f"peaks e.g. {[regions[i] for i in zr[:3]]}")
    stats["min_peaks_per_cell"] = int(per_cell.min())
    stats["min_cells_per_peak"] = int(per_region.min())
    binary_rc = M.T.tocsr()                       # regions x cells (pycisTopic layout)
    del M
    binary_rc.sort_indices()
    if binary_rc.dtype != np.int32:
        binary_rc = binary_rc.astype(np.int32)
    return binary_rc, cells, regions, stats


def assert_object_matches(cistopic_obj, cells, regions, nnz) -> None:
    """S6b-1: the cisTopic object must carry exactly the input cells and peaks,
    in input order, with the same accessible entries."""
    oc, orr = list(cistopic_obj.cell_names), list(cistopic_obj.region_names)
    if len(oc) != len(cells) or len(orr) != len(regions):
        die(f"cisTopic object is {len(orr)} regions x {len(oc)} cells but the input "
            f"is {len(regions)} x {len(cells)}: something was dropped (S6b-1 forbids it)")
    if oc != list(cells):
        die("cisTopic object cell names differ from the h5ad obs_names (renamed or "
            "reordered; tag_cells must be False)")
    if orr != list(regions):
        die("cisTopic object region names differ from the h5ad var_names (reordered "
            "or renamed)")
    shp = tuple(cistopic_obj.binary_matrix.shape)
    if shp != (len(regions), len(cells)):
        die(f"binary_matrix shape {shp} != ({len(regions)}, {len(cells)})")
    if int(cistopic_obj.binary_matrix.nnz) != int(nnz):
        die(f"binary_matrix nnz {cistopic_obj.binary_matrix.nnz} != input {nnz}")
    log.info("cisTopic object == input: %d regions x %d cells, nnz %s, names and "
             "order identical", len(regions), len(cells), f"{nnz:,}")


def names_to_bed_frame(region_names):
    """'chr:start-end' -> DataFrame[Chromosome, Start, End] sorted as TRAP 10
    (same parsing as pycisTopic.utils.region_names_to_coordinates)."""
    import pandas as pd
    rows = []
    for n in region_names:
        chrom, rest = str(n).split(":", 1)
        s, e = rest.split("-", 1)
        rows.append((chrom, int(s), int(e)))
    df = pd.DataFrame(rows, columns=["Chromosome", "Start", "End"])
    return df.sort_values(["Chromosome", "Start", "End"], kind="mergesort")


def install_mallet_logger(log_path: Path, mallet_bin: str) -> list:
    """TRAP 12: wrap subprocess.check_output for MALLET commands only; record
    each call's subcommand, wall time, exit code and MALLET's own output."""
    import re
    real = subprocess.check_output
    target = os.path.realpath(mallet_bin)
    records: list = []
    log_path = Path(log_path)
    if log_path.exists():
        die(f"--mallet-log {log_path} exists; refusing to overwrite")
    log_path.write_text(f"# MALLET commands run by run_cistopic.py; mallet={mallet_bin}\n")

    def wrapped(*a, **kw):
        cmd = kw.get("args", a[0] if a else None)
        if not (isinstance(cmd, (list, tuple)) and cmd
                and os.path.realpath(str(cmd[0])) == target):
            return real(*a, **kw)
        sub = str(cmd[1]) if len(cmd) > 1 else ""
        t = time.time()
        rc, out = 0, b""
        try:
            out = real(*a, **kw)
            return out
        except subprocess.CalledProcessError as exc:
            rc, out = exc.returncode, exc.output or b""
            raise
        finally:
            el = time.time() - t
            text = out.decode("utf-8", "replace") if isinstance(out, bytes) else str(out)
            m = re.findall(r"Total time:\s*([^\n]+)", text)
            rec = {"subcommand": sub, "seconds": round(el, 3), "rc": rc,
                   "mallet_total_time": m[-1].strip() if m else ""}
            records.append(rec)
            with log_path.open("a") as fh:
                fh.write(f"\n### {sub} rc={rc} wall_seconds={el:.3f}\n"
                         f"### cmd: {' '.join(map(str, cmd))}\n{text}\n")
    subprocess.check_output = wrapped
    log.info("MALLET output and timing -> %s", log_path)
    return records


def _model_param(model, key):
    try:
        return model.parameters.loc[key, "Parameter"]
    except Exception:  # noqa: BLE001 - a missing parameter row is reported as ''
        return ""


def _route_b_common_checks(args) -> None:
    route_a = [args.matrix, args.barcodes, args.regions, args.cell_metadata,
               args.blacklist]
    if any(x is not None for x in route_a):
        die("--h5ad (route B) cannot be combined with --matrix/--barcodes/--regions/"
            "--cell-metadata/--blacklist (route A)")
    if args.group_col is not None:
        die("--group-col is a route-A DAR option; build-2 DARs come from S6a")
    if args.guard_path is None:
        die("--guard-path is required with --h5ad (S6b guard)")
    if not (args.skip_impute and args.skip_dars):
        die("route B never imputes or makes DARs; pass --skip-impute --skip-dars "
            "explicitly so the record says so")
    if (args.min_frag, args.min_cell, args.is_acc) != (1, 1, 1):
        die("route B is 'no filters' (S6b-1): --min-frag/--min-cell/--is-acc must stay 1")


# ===========================================================================
# --stage lda (route B)
# ===========================================================================
def stage_lda(args, guard: Guard, t0: float) -> None:
    if any(n < 2 for n in args.n_topics):
        die(f"--n-topics values must be >= 2, got {args.n_topics}")
    if len(set(args.n_topics)) != len(args.n_topics):
        die(f"--n-topics has duplicates: {args.n_topics}")
    if args.select_model is not None or args.models_from is not None:
        die("--stage lda trains models only; --select-model/--models-from belong to "
            "topic_selection.py / --stage binarize")
    if args.tmp_path is None:
        die("--tmp-path is required for --stage lda (node-local scratch, TRAP 2)")
    if args.reuse_corpus:
        die("--reuse-corpus is not allowed on --stage lda (one fresh corpus per job)")
    f_h5 = need_file(args.h5ad, "--h5ad")
    out_dir = Path(args.out_dir).expanduser()     # created only after the guard check below
    save_path = Path(args.save_path).expanduser() if args.save_path else out_dir / "models"
    tmp_path = Path(args.tmp_path).expanduser()
    f_manifest = out_dir / "lda_manifest.tsv"
    f_premodel = out_dir / "cistopic_obj_premodel.pkl"
    mallet_log = Path(args.mallet_log).expanduser() if args.mallet_log else None

    planned = [("--out-dir", out_dir), ("lda manifest", f_manifest),
               ("--save-path", save_path), ("--tmp-path", tmp_path),
               ("MALLET corpus", tmp_path / "corpus.txt"),
               ("MALLET corpus", tmp_path / "corpus.mallet"),
               ("--mallet-log", mallet_log)]
    planned += [(f"model K={n}", save_path / f"Topic{n}.pkl") for n in args.n_topics]
    if not args.no_object_pickle:
        planned.append(("premodel object", f_premodel))
    guard.check_paths(planned)
    for what, p in planned:
        if what in ("lda manifest", "premodel object", "--mallet-log") or \
                what.startswith("model K="):
            if p is not None and os.path.lexists(p):
                die(f"{what} {p} already exists; refusing to overwrite")
    for p in (tmp_path / "corpus.txt", tmp_path / "corpus.mallet"):
        if os.path.lexists(p):
            die(f"{p} exists: --tmp-path must be a fresh per-job directory (TRAP 2)")
    gc_log = None
    if args.jvm_gc_log:
        gc_log = os.path.abspath(os.path.expanduser(args.jvm_gc_log))
        if any(c.isspace() for c in gc_log):
            die(f"--jvm-gc-log {gc_log!r} contains whitespace (_JAVA_OPTIONS splits on it)")
        for probe in (gc_log, gc_log.replace("%p", "0")):
            guard.check_path(probe, "--jvm-gc-log")
    out_dir = need_dir(str(out_dir), "--out-dir", create=True)

    mallet_bin = configure_mallet(args.mallet_path, args.mallet_memory,
                                  tmp_path, args.skip_mallet_check, gc_log=gc_log)
    records = install_mallet_logger(mallet_log, mallet_bin) if mallet_log else []

    from pycisTopic.cistopic_class import create_cistopic_object
    from pycisTopic.lda_models import run_cgs_models_mallet

    t = time.time()
    log.info("reading %s (layer %s) with h5py", f_h5, args.h5ad_layer)
    binary_rc, cells, regions, st = load_h5ad_binary(
        f_h5, args.h5ad_layer, args.expect_cells, args.expect_regions,
        exclude_specs=parse_exclude_specs(args.exclude_obs_values),
        expect_cells_in_file=args.expect_cells_in_file)
    t_read = time.time() - t
    for rec in st["exclusions"]:
        log.info("A3 exclusion %s in %s: %s cells dropped %s",
                 rec["key"], rec["values"], f"{rec['n_cells']:,}", rec["per_value"])
    log.info("h5ad: %d cells in the file, %d excluded, %d IN SCOPE x %d peaks, "
             "nnz %s (source %s, %s); binarised; min peaks/cell %d, "
             "min cells/peak %d; no peak or cell filter",
             st["n_cells_in_file"], st["n_cells_excluded"], len(cells), len(regions),
             f"{st['nnz_binary']:,}", st["source_encoding"],
             st["source_dtype"], st["min_peaks_per_cell"], st["min_cells_per_peak"])

    # VERIFIED (787ce42) create_cistopic_object: blacklist only if a str is given;
    # cells filtered only if min_frag != 1; regions only if min_cell != 1, plus the
    # unconditional non_zero_rows() drop (ruled out above, TRAP 11).
    t = time.time()
    cistopic_obj = create_cistopic_object(
        fragment_matrix=binary_rc, cell_names=list(cells), region_names=list(regions),
        path_to_blacklist=None, min_frag=1, min_cell=1, is_acc=1,
        project=args.project, tag_cells=False, split_pattern=args.split_pattern,
    )
    del binary_rc
    t_obj = time.time() - t
    assert_object_matches(cistopic_obj, cells, regions, st["nnz_binary"])

    if not args.no_object_pickle:
        guard.check_path(f_premodel, "premodel object")
        with open(f_premodel, "wb") as fh:
            pickle.dump(cistopic_obj, fh)
        log.info("wrote %s", f_premodel)

    log.info("run_cgs_models_mallet(): K=%s n_iter=%d alpha=%g alpha_by_topic=%s "
             "eta=%g eta_by_topic=%s random_state=%d n_cpu=%d (MALLET threads)",
             args.n_topics, args.n_iter, args.alpha, args.alpha_by_topic, args.eta,
             args.eta_by_topic, args.random_state, args.n_cpu)
    t = time.time()
    try:
        models = run_cgs_models_mallet(
            cistopic_obj, n_topics=list(args.n_topics), n_cpu=args.n_cpu,
            n_iter=args.n_iter, random_state=args.random_state, alpha=args.alpha,
            alpha_by_topic=args.alpha_by_topic, eta=args.eta,
            eta_by_topic=args.eta_by_topic, top_topics_coh=args.top_topics_coh,
            tmp_path=str(tmp_path), save_path=str(save_path), reuse_corpus=False,
            mallet_path=mallet_bin,
        )
    except RuntimeError as exc:
        die(f"MALLET failed (pycisTopic wraps the Java message):\n  {exc}\n"
            f"  MALLET_MEMORY={os.environ.get('MALLET_MEMORY')}; tmp {tmp_path}. "
            f"See TRAP 1/2.")
    t_lda = time.time() - t

    rows = [("stage", "lda"), ("route", "h5ad"), ("script", "01_cistopic/run_cistopic.py"),
            ("h5ad", str(f_h5)), ("h5ad_layer", args.h5ad_layer),
            ("n_cells", len(cells)), ("n_regions", len(regions)),
            ("n_cells_in_file", st["n_cells_in_file"]),
            ("n_cells_excluded", st["n_cells_excluded"]),
            ("exclude_obs_values", exclusion_text(st["exclusions"])),
            ("nnz_binary", st["nnz_binary"]), ("nnz_source", st["nnz_source"]),
            ("source_dtype", st["source_dtype"]),
            ("source_encoding", st["source_encoding"]),
            ("explicit_zeros_in_source", st["explicit_zeros_in_source"]),
            ("filters", "none (no blacklist, min_frag=1, min_cell=1, is_acc=1)"),
            ("n_topics", ",".join(map(str, args.n_topics))), ("n_iter", args.n_iter),
            ("alpha", args.alpha), ("alpha_by_topic", args.alpha_by_topic),
            ("eta", args.eta), ("eta_by_topic", args.eta_by_topic),
            ("random_state", args.random_state),
            ("top_topics_coh", args.top_topics_coh), ("n_cpu", args.n_cpu),
            ("mallet_binary", mallet_bin),
            ("MALLET_MEMORY", os.environ.get("MALLET_MEMORY")),
            ("_JAVA_OPTIONS", MALLET_HEAP.get("java_options", "")),
            ("mallet_launcher_xmx", MALLET_HEAP.get("launcher_xmx", "")),
            ("mallet_effective_max_heap_bytes", MALLET_HEAP.get("effective_max_heap_bytes", "")),
            ("jvm_gc_log", MALLET_HEAP.get("gc_log", "")),
            ("tmp_path", str(tmp_path)), ("guard_path", str(guard.raw)),
            ("t_read_h5ad_s", f"{t_read:.1f}"), ("t_create_object_s", f"{t_obj:.1f}"),
            ("t_lda_all_models_s", f"{t_lda:.1f}")]
    by_k = {int(m.n_topic): m for m in models}
    for n in args.n_topics:
        m = by_k.get(int(n))
        pkl = save_path / f"Topic{n}.pkl"
        if m is None or not pkl.is_file():
            die(f"model K={n} missing after LDA (returned: {sorted(by_k)}; {pkl})")
        if list(m.cell_topic.columns) != list(cells) or \
                list(m.topic_region.index) != list(regions):
            die(f"model K={n}: cell/region names differ from the input")
        rows += [(f"model_K{n}_pkl", str(pkl)),
                 (f"model_K{n}_sha256", sha256_file(pkl)),
                 (f"model_K{n}_full_time_s", _model_param(m, "full_time")),
                 (f"model_K{n}_model_time_s", _model_param(m, "model_time"))]
    for i, r in enumerate(records, 1):
        rows += [(f"mallet_cmd{i}_{r['subcommand']}_s", r["seconds"]),
                 (f"mallet_cmd{i}_{r['subcommand']}_rc", r["rc"]),
                 (f"mallet_cmd{i}_{r['subcommand']}_total_time",
                  r["mallet_total_time"] or "not printed")]
    rows.append(("runtime_s", f"{time.time() - t0:.1f}"))
    guard.check_path(f_manifest, "lda manifest")
    f_manifest.write_text("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in rows))
    log.info("wrote %s", f_manifest)
    guard.check_absent("end of --stage lda")
    log.info("DONE --stage lda in %.1f min", (time.time() - t0) / 60)


# ===========================================================================
# --stage binarize (route B)
# ===========================================================================
def load_selected_model(models_from: str, k: int):
    src = Path(models_from).expanduser()
    if src.is_dir():
        p = src / f"Topic{k}.pkl"
        if not p.is_file():
            die(f"--models-from {src} has no Topic{k}.pkl")
    else:
        p = need_file(str(src), "--models-from")
    with p.open("rb") as fh:
        obj = pickle.load(fh)
    cands = obj if isinstance(obj, list) else [obj]
    hits = [m for m in cands if int(getattr(m, "n_topic", -1)) == int(k)]
    if len(hits) != 1:
        die(f"{p}: expected exactly one model with {k} topics, found "
            f"{[getattr(m, 'n_topic', None) for m in cands]}")
    return hits[0], p


def stage_binarize(args, guard: Guard, t0: float) -> None:
    import numpy as np
    import pandas as pd

    k = args.select_model
    if k is None or args.models_from is None:
        die("--stage binarize needs --select-model K and --models-from")
    if args.exclude_topics is None:
        die("--stage binarize needs --exclude-topics (give the flag with no values "
            "for an empty list) -- the exclusion decision is always recorded")
    if args.binarize_methods != ["ntop"]:
        die(f"S6b-3: binarisation method 'ntop' ONLY; got {args.binarize_methods}")
    if args.ntop < 1:
        die("--ntop must be >= 1")
    if args.region_set_folder is None or args.topic_family is None:
        die("--stage binarize needs --region-set-folder and --topic-family")
    if args.binarize_cells:
        die("--binarize-cells is not part of S6b-3")
    excl = list(args.exclude_topics)
    if len(set(excl)) != len(excl):
        die(f"--exclude-topics has duplicates: {excl}")
    bad = [t for t in excl if t < 1 or t > k]
    if bad:
        die(f"--exclude-topics {bad} outside 1..{k}")

    f_h5 = need_file(args.h5ad, "--h5ad")
    out_dir = need_dir(args.out_dir, "--out-dir", create=False)
    fam = Path(args.region_set_folder).expanduser() / args.topic_family
    outs = {n: out_dir / n for n in ("expected_beds.txt", "SHA256SUMS",
                                     "binarize_summary.tsv", "binarize_manifest.tsv",
                                     "exclusions.tsv")}
    kept = [t for t in range(1, k + 1) if t not in set(excl)]
    planned = [("--out-dir", out_dir), ("family folder", fam)]
    planned += [(n, p) for n, p in outs.items()]
    planned += [(f"BED Topic{t}", fam / f"Topic{t}.bed") for t in kept]
    guard.check_paths(planned)
    if os.path.lexists(fam):
        die(f"family folder {fam} already exists; refusing (S6b-3: it must hold only "
            f"this run's kept-topic BEDs; move it aside yourself)")
    for n, p in outs.items():
        if os.path.lexists(p):
            die(f"{p} exists; refusing to overwrite")

    model, model_path = load_selected_model(args.models_from, k)
    model_sha = sha256_file(model_path)
    if args.model_sha256 is not None and model_sha != args.model_sha256:
        die(f"{model_path} sha256 {model_sha} != --model-sha256 {args.model_sha256}")
    cells, regions, excluded, exclusions = h5ad_scope_names(
        f_h5, parse_exclude_specs(args.exclude_obs_values), args.expect_cells,
        args.expect_cells_in_file)
    if list(model.cell_topic.columns) != cells:
        die(f"model K={k} cell names != {f_h5} obs_names in scope "
            f"({len(excluded)} excluded; exact order required)")
    if list(model.topic_region.index) != regions:
        die(f"model K={k} region names != {f_h5} var_names (exact order required)")
    if args.ntop >= len(regions):
        die(f"--ntop {args.ntop} >= {len(regions)} regions (binarize_topics indexes "
            f"data.iloc[ntop], TRAP 8)")
    log.info("model %s: K=%d, names identical to %s; sha256 %s", model_path, k,
             f_h5, model_sha)

    from types import SimpleNamespace
    from pycisTopic.topic_binarization import binarize_topics
    # VERIFIED (787ce42) binarize_topics reads only cistopic_obj.selected_model
    # (topic_region; writes topic_ass['Regions_in_binarized_topic']), so a
    # namespace carrying the model is enough -- no cisTopic object is built or
    # written. smooth_topics left at its default (True).
    log.info("binarize_topics(target='region', method='ntop', ntop=%d)", args.ntop)
    binarized = binarize_topics(SimpleNamespace(selected_model=model),
                                target="region", method="ntop", ntop=args.ntop,
                                plot=False)
    want = [f"Topic{t}" for t in range(1, k + 1)]
    if sorted(binarized) != sorted(want):
        die(f"binarize_topics returned {sorted(binarized)[:5]}..., expected Topic1..Topic{k}")

    fam.parent.mkdir(parents=True, exist_ok=True)
    fam.mkdir()                                    # must be new (checked above)
    rows, sums, expected = [], [], []
    for t in range(1, k + 1):
        name = f"Topic{t}"
        n_bin = int(binarized[name].shape[0])
        if t in set(excl):
            rows.append((name, "excluded", n_bin, 0, "", ""))
            continue
        bed = fam / f"{name}.bed"
        guard.check_path(bed, "BED")
        df = names_to_bed_frame(list(binarized[name].index))
        if df.empty:
            bed.write_text("")
            log.warning("%s: EMPTY region set; wrote a 0-byte BED", name)
        else:
            df.to_csv(bed, sep="\t", header=False, index=False)
        sha = sha256_file(bed)
        rows.append((name, "kept", n_bin, len(df), bed.name, sha))
        expected.append(bed.name)
        sums.append((bed.name, sha))
    on_disk = sorted(os.listdir(fam))
    if on_disk != sorted(expected):
        die(f"family folder {fam} holds {on_disk}, expected exactly {sorted(expected)}")
    exp_sorted = sorted(expected)            # Python str order = C-locale byte order
    sha_of = dict(sums)
    outs["expected_beds.txt"].write_text("".join(f"{n}\n" for n in exp_sorted))
    outs["SHA256SUMS"].write_text("".join(f"{sha_of[n]}  {n}\n" for n in exp_sorted))
    pd.DataFrame(rows, columns=["topic", "status", "regions_binarized",
                                "regions_in_bed", "bed", "sha256"]).to_csv(
        outs["binarize_summary.tsv"], sep="\t", index=False)
    pd.DataFrame({"topic": [f"Topic{t}" for t in excl]}).to_csv(
        outs["exclusions.tsv"], sep="\t", index=False)
    man = [("stage", "binarize"), ("model", str(model_path)), ("model_sha256", model_sha),
           ("n_topics", k), ("method", "ntop"), ("ntop", args.ntop),
           ("smooth_topics", "True (pycisTopic default)"),
           ("excluded_topics", ",".join(f"Topic{t}" for t in excl) or "none"),
           ("n_kept", len(kept)), ("family_folder", str(fam)),
           ("h5ad_names_checked", str(f_h5)), ("n_cells", len(cells)),
           ("n_cells_excluded", len(excluded)),
           ("exclude_obs_values", exclusion_text(exclusions)),
           ("guard_path", str(guard.raw)),
           ("runtime_s", f"{time.time() - t0:.1f}")]
    outs["binarize_manifest.tsv"].write_text(
        "key\tvalue\n" + "".join(f"{a}\t{b}\n" for a, b in man))
    log.info("wrote %d BEDs to %s (excluded %s); summaries in %s", len(expected), fam,
             excl or "none", out_dir)
    if np.any([r[3] == 0 for r in rows if r[1] == "kept"]):
        log.warning("at least one kept topic BED is empty -- see binarize_summary.tsv")
    guard.check_absent("end of --stage binarize")
    log.info("DONE --stage binarize in %.1f min", (time.time() - t0) / 60)


# ===========================================================================
# main
# ===========================================================================
def main() -> None:
    t0 = time.time()
    args = build_parser().parse_args()

    log.info("run_cistopic.py starting; python %s; --stage %s",
             sys.version.split()[0], args.stage)

    # -- guard first: nothing (not even a mkdir) happens before it is checked --
    guard = Guard(args.guard_path) if args.guard_path else None
    if guard is not None:
        guard.check_absent("start")
        guard.arm_exit_check()

    if args.h5ad is not None:
        _route_b_common_checks(args)
        if args.stage == "lda":
            return stage_lda(args, guard, t0)
        if args.stage == "binarize":
            return stage_binarize(args, guard, t0)
        die("--h5ad (route B) runs only as --stage lda or --stage binarize")
    if args.stage != "full":
        die(f"--stage {args.stage} requires --h5ad (route B)")

    # ---------------- route A, --stage full (original pipeline) ----------------
    missing = [f for f, v in (("--matrix", args.matrix), ("--barcodes", args.barcodes),
                              ("--regions", args.regions),
                              ("--cell-metadata", args.cell_metadata),
                              ("--blacklist", args.blacklist)) if v is None]
    if missing:
        die(f"route A (--stage full) requires {', '.join(missing)} "
            f"(or use --h5ad with --stage lda/binarize)")
    if args.tmp_path is None:
        die("--tmp-path is required for --stage full (node-local scratch, TRAP 2)")
    for flag, val in (("--exclude-topics", args.exclude_topics),
                      ("--topic-family", args.topic_family),
                      ("--model-sha256", args.model_sha256),
                      ("--mallet-log", args.mallet_log)):
        if val is not None:
            die(f"{flag} is a route-B option (--stage lda/binarize)")
    if args.skip_impute and not args.skip_dars and args.group_col is not None:
        die("--skip-impute needs --skip-dars (or no --group-col): find_diff_features "
            "uses the imputed matrix")

    f_mtx = need_file(args.matrix, "--matrix")
    f_bc = need_file(args.barcodes, "--barcodes")
    f_reg = need_file(args.regions, "--regions")
    f_meta = need_file(args.cell_metadata, "--cell-metadata")
    f_bl = need_file(args.blacklist, "--blacklist")

    _od = Path(args.out_dir).expanduser()
    if guard is not None:
        _planned = [("--out-dir", _od),
                    ("--region-set-folder", Path(args.region_set_folder or _od / "region_sets")),
                    ("--save-path", Path(args.save_path or _od / "models")),
                    ("--tmp-path", Path(args.tmp_path)),
                    ("--h5ad-out", Path(args.h5ad_out or _od / "topic_imputed_accessibility.h5ad")),
                    ("cisTopic object", _od / "cistopic_obj.pkl"),
                    ("premodel object", _od / "cistopic_obj_premodel.pkl"),
                    ("models.pkl", _od / "models.pkl"),
                    ("manifest", _od / "run_manifest.tsv"),
                    ("topic QC", _od / "topic_qc_metrics.tsv")]
        _planned += [(f"model K={n}", Path(args.save_path or _od / "models") / f"Topic{n}.pkl")
                     for n in args.n_topics]
        guard.check_paths(_planned)

    out_dir = need_dir(args.out_dir, "--out-dir", create=True)
    rs_dir = need_dir(args.region_set_folder or str(out_dir / "region_sets"),
                      "--region-set-folder", create=True)
    save_path = need_dir(args.save_path or str(out_dir / "models"),
                         "--save-path", create=True)
    tmp_path = Path(args.tmp_path).expanduser()
    h5ad_out = Path(args.h5ad_out) if args.h5ad_out else out_dir / "topic_imputed_accessibility.h5ad"
    f_obj = out_dir / "cistopic_obj.pkl"

    if args.min_frag < 1 or args.min_cell < 1 or args.is_acc < 1:
        die("--min-frag/--min-cell/--is-acc must all be >= 1")
    if any(n < 2 for n in args.n_topics):
        die(f"--n-topics values must be >= 2, got {args.n_topics}")
    if len(set(args.n_topics)) != len(args.n_topics):
        die(f"--n-topics has duplicates: {args.n_topics}")
    if args.select_model is not None and args.select_model not in args.n_topics:
        die(f"--select-model {args.select_model} is not among --n-topics {args.n_topics}. "
            f"evaluate_models does `models[all_topics.index(select_model)]` and "
            f"would raise ValueError.")
    # Two ways an automatic evaluate_models selection blows up, both worth
    # catching here rather than after hours of MALLET:
    #   1. every scanned topic count below min_topics_coh (default 5) leaves the
    #      Minmo_2011 index list empty, and the rescale divides by an empty range;
    #   2. a single model gives max()==min() in every rescale -> nan metrics.
    if args.select_model is None:
        if max(args.n_topics) < 5:
            die(f"--n-topics {args.n_topics} are all below evaluate_models' "
                f"min_topics_coh default of 5, so the coherence metric has no "
                f"eligible models and selection fails. Scan at least one value "
                f">= 5, or pass --select-model to skip metric-based selection.")
        if len(args.n_topics) == 1:
            die(f"--n-topics has a single value ({args.n_topics[0]}) and no "
                f"--select-model. evaluate_models rescales each metric by "
                f"(max - min) across models, which is 0 here. Either scan "
                f"several topic counts or pass --select-model {args.n_topics[0]}.")

    mallet_bin = configure_mallet(args.mallet_path, args.mallet_memory,
                                  tmp_path, args.skip_mallet_check)

    # -- imports AFTER matplotlib.use and MALLET_MEMORY are settled ---------
    import numpy as np
    import pandas as pd
    import scipy.io
    import scipy.sparse as sp

    from pycisTopic.cistopic_class import create_cistopic_object
    from pycisTopic.lda_models import evaluate_models, run_cgs_models_mallet
    from pycisTopic.topic_binarization import binarize_topics
    from pycisTopic.topic_qc import compute_topic_metrics
    from pycisTopic.diff_features import (
        impute_accessibility,
        normalize_scores,
        find_highly_variable_features,
        find_diff_features,
    )

    try:
        import pycisTopic
        log.info("pycisTopic %s", getattr(pycisTopic, "__version__", "unknown"))
    except Exception:  # noqa: BLE001 - version reporting must never be fatal
        pass

    # =====================================================================
    # 1. matrix + names
    # =====================================================================
    log.info("reading %s", f_mtx)
    mtx = scipy.io.mmread(str(f_mtx))
    # create_cistopic_object indexes rows (fragment_matrix[index,]) and columns,
    # and hands the matrix to sklearn.preprocessing.binarize. COO supports
    # neither cleanly, so convert to CSR up front.
    frag_matrix = sp.csr_matrix(mtx, dtype=np.int32)
    del mtx

    cell_names = [l.strip() for l in f_bc.read_text().splitlines() if l.strip()]
    region_names = read_region_names(f_reg)
    log.info("matrix %d regions x %d cells, %s nonzeros",
             frag_matrix.shape[0], frag_matrix.shape[1],
             f"{frag_matrix.nnz:,}")

    if frag_matrix.shape[0] != len(region_names):
        die(f"--matrix has {frag_matrix.shape[0]} rows but --regions has "
            f"{len(region_names)} names. The exporter writes regions as ROWS; "
            f"if this file is cells x regions, transpose it -- do not swap the "
            f"name lists.")
    if frag_matrix.shape[1] != len(cell_names):
        die(f"--matrix has {frag_matrix.shape[1]} columns but --barcodes has "
            f"{len(cell_names)} names.")
    if len(set(cell_names)) != len(cell_names):
        die("duplicate cell names in --barcodes")
    if len(set(region_names)) != len(region_names):
        die("duplicate region names in --regions")

    # =====================================================================
    # 2. metadata
    # =====================================================================
    log.info("reading %s", f_meta)
    cell_data = pd.read_table(f_meta, index_col=0, low_memory=False)
    log.info("metadata: %d rows x %d columns", *cell_data.shape)

    if args.group_col is not None and args.group_col not in cell_data.columns:
        print(f"FATAL: --group-col {args.group_col!r} not in {f_meta}", file=sys.stderr)
        print(f"Available columns ({len(cell_data.columns)}):", file=sys.stderr)
        for c in cell_data.columns:
            print(f"  - {c}", file=sys.stderr)
        sys.exit(1)

    overlap = len(set(cell_names) & set(cell_data.index))
    log.info("%d/%d matrix cells found in the metadata index", overlap, len(cell_names))
    if overlap == 0:
        die(f"no overlap between --barcodes and the --cell-metadata index.\n"
            f"  barcode example : {cell_names[0]!r}\n"
            f"  metadata example: {str(cell_data.index[0])!r}\n"
            f"  add_cell_data would fill every column with NaN.")
    if overlap < len(cell_names):
        log.warning("%d matrix cells have no metadata row; add_cell_data fills "
                    "them with NaN and find_diff_features drops them",
                    len(cell_names) - overlap)

    # =====================================================================
    # 3. CistopicObject
    # =====================================================================
    # VERIFIED create_cistopic_object(fragment_matrix, cell_names=None,
    #   region_names=None, path_to_blacklist=None, min_frag=1, min_cell=1,
    #   is_acc=1, path_to_fragments=None, project='cisTopic', tag_cells=True,
    #   split_pattern='___')
    # tag_cells=False keeps ArchR's "Sample#Barcode" intact (TRAP 4).
    log.info("create_cistopic_object(); blacklist=%s", f_bl)
    n_regions_in = len(region_names)
    cistopic_obj = create_cistopic_object(
        fragment_matrix=frag_matrix,
        cell_names=cell_names,
        region_names=region_names,
        path_to_blacklist=str(f_bl),
        min_frag=args.min_frag,
        min_cell=args.min_cell,
        is_acc=args.is_acc,
        project=args.project,
        tag_cells=False,
        split_pattern=args.split_pattern,
    )
    log.info("%s", cistopic_obj)
    log.info("regions: %d in -> %d kept (%d dropped by blacklist overlap + "
             "zero-accessibility filtering; region order is now pyranges' order, "
             "NOT regions.txt order -- TRAP 5)",
             n_regions_in, len(cistopic_obj.region_names),
             n_regions_in - len(cistopic_obj.region_names))
    if len(cistopic_obj.region_names) == 0:
        die("all regions were filtered out. Check that --blacklist and the peak "
            "set use the same chromosome naming ('chr1' vs '1').")
    if len(cistopic_obj.cell_names) == 0:
        die("all cells were filtered out (--min-frag too high?)")
    del frag_matrix

    # VERIFIED CistopicObject.add_cell_data(cell_data, split_pattern='___')
    # In-place; returns None. Overlapping columns are overwritten with a printed
    # notice. Index must be cell names.
    log.info("add_cell_data()")
    cistopic_obj.add_cell_data(cell_data, split_pattern=args.split_pattern)
    if args.group_col is not None:
        if args.group_col not in cistopic_obj.cell_data.columns:
            die(f"{args.group_col!r} did not survive add_cell_data; "
                f"cell_data columns are {list(cistopic_obj.cell_data.columns)}")
        n_lab = int(cistopic_obj.cell_data[args.group_col].notna().sum())
        log.info("group column %r attached: %d/%d cells labelled, %d levels",
                 args.group_col, n_lab, len(cistopic_obj.cell_names),
                 cistopic_obj.cell_data[args.group_col].nunique(dropna=True))
        if n_lab == 0:
            die(f"{args.group_col!r} is all-NaN on the object after add_cell_data; "
                f"the metadata index does not match the object's cell names")

    with open(out_dir / "cistopic_obj_premodel.pkl", "wb") as fh:
        pickle.dump(cistopic_obj, fh)
    log.info("wrote cistopic_obj_premodel.pkl (restart point: pass it to "
             "--models-from workflows or reuse it for a wider --n-topics scan)")

    # =====================================================================
    # 4. LDA
    # =====================================================================
    if args.models_from:
        src = Path(args.models_from).expanduser()
        if src.is_dir():
            pkls = sorted(src.glob("Topic*.pkl"))
            if not pkls:
                die(f"--models-from {src} contains no Topic*.pkl")
            models = []
            for p in pkls:
                with p.open("rb") as fh:
                    models.append(pickle.load(fh))
            log.info("loaded %d models from %s", len(models), src)
        else:
            with need_file(str(src), "--models-from").open("rb") as fh:
                models = pickle.load(fh)
            if not isinstance(models, list):
                models = [models]
            log.info("loaded %d models from %s", len(models), src)
    else:
        # VERIFIED run_cgs_models_mallet(cistopic_obj, n_topics, n_cpu=1,
        #   n_iter=150, random_state=555, alpha=50.0, alpha_by_topic=True,
        #   eta=0.1, eta_by_topic=False, top_topics_coh=5, tmp_path=None,
        #   save_path=None, reuse_corpus=False, mallet_path='mallet')
        # -> list[CistopicLDAModel]. NOTE: there is no memory keyword; heap comes
        # from MALLET_MEMORY (TRAP 1). Models run sequentially (TRAP 3).
        log.info("run_cgs_models_mallet(): %d models %s, %d iterations, "
                 "n_cpu=%d (MALLET --num-threads)",
                 len(args.n_topics), args.n_topics, args.n_iter, args.n_cpu)
        log.info("models are trained SEQUENTIALLY; each finished model is "
                 "pickled to %s/Topic<N>.pkl", save_path)
        t_lda = time.time()
        try:
            models = run_cgs_models_mallet(
                cistopic_obj,
                n_topics=list(args.n_topics),
                n_cpu=args.n_cpu,
                n_iter=args.n_iter,
                random_state=args.random_state,
                alpha=args.alpha,
                alpha_by_topic=args.alpha_by_topic,
                eta=args.eta,
                eta_by_topic=args.eta_by_topic,
                top_topics_coh=args.top_topics_coh,
                tmp_path=str(tmp_path),
                save_path=str(save_path),
                reuse_corpus=args.reuse_corpus,
                mallet_path=mallet_bin,
            )
        except RuntimeError as exc:
            die(f"MALLET failed. pycisTopic wraps the subprocess error, so the "
                f"Java message is inside this text:\n  {exc}\n"
                f"  Most common causes: (1) MALLET_MEMORY={os.environ.get('MALLET_MEMORY')} "
                f"exceeds the SLURM memory allocation, so the JVM cannot reserve "
                f"the heap; (2) --tmp-path {tmp_path} filled up; (3) java not on "
                f"PATH inside the job. See TRAP 1/TRAP 2 in this file's docstring.")
        log.info("LDA finished in %.1f min", (time.time() - t_lda) / 60)

        with open(out_dir / "models.pkl", "wb") as fh:
            pickle.dump(models, fh)

    if not models:
        die("no models to select from")

    # =====================================================================
    # 5. model selection
    # =====================================================================
    # VERIFIED evaluate_models(models, select_model=None, return_model=True,
    #   metrics=['Minmo_2011','loglikelihood','Cao_Juan_2009','Arun_2010'],
    #   min_topics_coh=5, plot=True, figsize=(6.4,4.8), plot_metrics=False,
    #   save=None)
    # NOTE the misspelling 'Minmo_2011' in the metrics default -- the coherence
    # metric key really is spelled that way in the parameter list (the per-topic
    # coherence column is 'Mimno_2011'). Do not "fix" it when passing metrics=.
    # plot=False to avoid plt.show() under SLURM (TRAP 9); save= still writes a PDF.
    log.info("evaluate_models(select_model=%s)", args.select_model)
    model = evaluate_models(
        models,
        select_model=args.select_model,
        return_model=True,
        plot=False,
        save=str(out_dir / "model_selection.pdf"),
    )
    if model is None:
        die("evaluate_models returned None (return_model=True should prevent this)")
    log.info("selected model: %s", model)

    # VERIFIED CistopicObject.add_LDA_model(model) -- in place. It also sets
    # model.region_topic = model.topic_region.loc[self.region_names], which will
    # KeyError if the model was trained on a different object than this one.
    try:
        cistopic_obj.add_LDA_model(model)
    except KeyError as exc:
        die(f"add_LDA_model could not align the model's regions to this object "
            f"({exc}). The models were trained on a different cisTopic object; "
            f"re-run LDA or pass the matching --models-from.")

    # VERIFIED compute_topic_metrics(cistopic_obj, return_metrics=True)
    # -> pd.DataFrame, also stored at selected_model.topic_qc_metrics.
    topic_qc = compute_topic_metrics(cistopic_obj, return_metrics=True)
    topic_qc.to_csv(out_dir / "topic_qc_metrics.tsv", sep="\t")
    log.info("wrote topic_qc_metrics.tsv (%d topics)", topic_qc.shape[0])

    # =====================================================================
    # 6. binarization (before pickling, so topic_ass counts are stored -- TRAP 8)
    # =====================================================================
    # VERIFIED binarize_topics(cistopic_obj, target='region', method='otsu',
    #   smooth_topics=True, ntop=2000, predefined_thr=None, nbins=100,
    #   plot=False, figsize=(6.4,4.8), num_columns=1, save=None)
    # -> dict {'Topic1': DataFrame indexed by region name}
    n_regions_obj = len(cistopic_obj.region_names)
    binarized: dict[str, dict] = {}
    for method in args.binarize_methods:
        kw = {}
        if method == "ntop":
            if args.ntop >= n_regions_obj:
                die(f"--ntop {args.ntop} >= {n_regions_obj} regions on the object; "
                    f"binarize_topics indexes data.iloc[ntop] and will raise "
                    f"IndexError")
            kw["ntop"] = args.ntop
        label = f"Topics_{method}" + (f"_{args.ntop}" if method == "ntop" else "")
        log.info("binarize_topics(target='region', method=%r)%s", method,
                 f" ntop={args.ntop}" if method == "ntop" else "")
        binarized[label] = binarize_topics(
            cistopic_obj, target="region", method=method,
            plot=False, num_columns=5,
            save=str(out_dir / f"binarization_{label}.pdf"),
            **kw,
        )
        folder = rs_dir / label
        folder.mkdir(parents=True, exist_ok=True)
        total = 0
        for topic, df in binarized[label].items():
            total += write_region_set_bed(df.index, folder / f"{topic}.bed",
                                          f"{label}/{topic}")
        log.info("  %s: %d topics, %d regions total -> %s",
                 label, len(binarized[label]), total, folder)

    if args.binarize_cells:
        log.info("binarize_topics(target='cell', method='li')")
        cell_bin = binarize_topics(cistopic_obj, target="cell", method="li",
                                   plot=False, num_columns=5, nbins=100,
                                   save=str(out_dir / "binarization_cells_li.pdf"))
        cdir = out_dir / "binarized_cell_topic"
        cdir.mkdir(exist_ok=True)
        for topic, df in cell_bin.items():
            df.to_csv(cdir / f"{topic}.tsv", sep="\t")
        log.info("  wrote %d binarized cell-topic tables to %s", len(cell_bin), cdir)

    with open(f_obj, "wb") as fh:
        pickle.dump(cistopic_obj, fh)
    log.info("wrote %s (model + topic QC + binarization counts attached)", f_obj)

    # =====================================================================
    # 7. imputed accessibility -> h5ad for the GLUE pairing step
    # =====================================================================
    if args.skip_impute:
        log.info("--skip-impute set: no impute_accessibility, no imputed h5ad")
        h5ad_out = "skipped (--skip-impute)"
    else:
        n_cells_obj = len(cistopic_obj.cell_names)
        itemsize = 4  # int32 when scale_factor is an int != 1, else float32
        dense_gb = n_regions_obj * n_cells_obj * itemsize / 1024 ** 3
        log.info("imputed matrix would be %d regions x %d cells dense = %.1f GB",
                 n_regions_obj, n_cells_obj, dense_gb)

        selected_regions = None
        if args.impute_on_variable_regions:
            # First pass on all regions purely to rank them, then impute the subset.
            log.info("--impute-on-variable-regions: first pass to rank regions")
            if dense_gb > args.max_impute_gb:
                die(f"even the ranking pass needs {dense_gb:.1f} GB > "
                    f"--max-impute-gb {args.max_impute_gb}. Raise the guard on a "
                    f"high-memory partition, or drop this flag and subset regions "
                    f"yourself before this script.")
            probe = impute_accessibility(
                cistopic_obj, selected_cells=None, selected_regions=None,
                scale_factor=args.impute_scale_factor,
                chunk_size=args.impute_chunk_size,
            )
            probe_norm = normalize_scores(probe, scale_factor=10 ** 4)
            selected_regions = find_highly_variable_features(
                probe_norm,
                min_disp=args.hvf_min_disp, min_mean=args.hvf_min_mean,
                max_mean=args.hvf_max_mean, max_disp=np.inf,
                n_bins=20, n_top_features=args.hvf_n_top, plot=False,
                save=str(out_dir / "hvf_dispersion_probe.pdf"),
            )
            log.info("  %d variable regions retained", len(selected_regions))
            del probe, probe_norm
            dense_gb = len(selected_regions) * n_cells_obj * itemsize / 1024 ** 3

        if dense_gb > args.max_impute_gb:
            die(f"imputed accessibility would need {dense_gb:.1f} GB of dense memory, "
                f"over --max-impute-gb {args.max_impute_gb}. impute_accessibility "
                f"allocates np.empty((n_regions, n_cells)) up front -- there is no "
                f"sparse path (TRAP 6). Options: --impute-on-variable-regions, "
                f"a subset of cells, or a high-memory partition with a raised guard.")

        # VERIFIED impute_accessibility(cistopic_obj, selected_cells=None,
        #   selected_regions=None, scale_factor=10**6, chunk_size=20000,
        #   project='cisTopic_Impute') -> CistopicImputedFeatures
        #   (.mtx = features x cells dense ndarray, .feature_names, .cell_names)
        # Regions whose whole imputed row is zero are DROPPED, so feature_names is
        # not necessarily the object's region_names.
        log.info("impute_accessibility(scale_factor=%d, chunk_size=%d)",
                 args.impute_scale_factor, args.impute_chunk_size)
        imputed = impute_accessibility(
            cistopic_obj,
            selected_cells=None,
            selected_regions=selected_regions,
            scale_factor=args.impute_scale_factor,
            chunk_size=args.impute_chunk_size,
        )
        log.info("%s", imputed)

        # -- write h5ad -------------------------------------------------------
        # pycisTopic has no h5ad writer (anndata appears only in label_transfer.py),
        # so this is ours. AnnData is cells x vars; imputed.mtx is regions x cells.
        try:
            import anndata as ad
        except ImportError:
            die("anndata is not installed, so the .h5ad for the GLUE pairing step "
                "cannot be written. pip install anndata. The cisTopic object and "
                "region sets above are already saved, so re-running with "
                "--models-from will skip LDA.")

        log.info("writing %s (cells x regions, var_names = region names)", h5ad_out)
        X = imputed.mtx
        X = X.T.tocsr() if sp.issparse(X) else np.asarray(X).T
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame(index=pd.Index(list(imputed.cell_names), name="cell_id")),
            var=pd.DataFrame(index=pd.Index(list(imputed.feature_names), name="region")),
        )
        if adata.shape != (len(imputed.cell_names), len(imputed.feature_names)):
            die(f"AnnData shape {adata.shape} does not match "
                f"({len(imputed.cell_names)}, {len(imputed.feature_names)}) after "
                f"transpose; refusing to write a mislabelled h5ad")

        # Carry the metadata across so the GLUE step does not have to re-join.
        meta_aligned = cistopic_obj.cell_data.reindex(adata.obs_names)
        for col in meta_aligned.columns:
            s = meta_aligned[col]
            if s.dtype == object:
                adata.obs[col] = s.astype(str).values
            else:
                adata.obs[col] = s.values
        coords = None
        try:
            from pycisTopic.utils import region_names_to_coordinates
            coords = region_names_to_coordinates(list(adata.var_names))
            adata.var["Chromosome"] = coords["Chromosome"].astype(str).values
            adata.var["Start"] = coords["Start"].values
            adata.var["End"] = coords["End"].values
        except Exception as exc:  # noqa: BLE001
            log.warning("could not annotate var with coordinates (%s); var_names "
                        "still carry chr:start-end", exc)
        adata.uns["cistopic"] = {
            "project": args.project,
            "n_topics": int(model.n_topic),
            "scale_factor": int(args.impute_scale_factor),
            "imputed_on_variable_regions": bool(args.impute_on_variable_regions),
            "source_matrix": str(f_mtx),
            "blacklist": str(f_bl),
        }
        adata.write_h5ad(h5ad_out, compression="gzip")
        log.info("wrote %s: %d cells x %d regions", h5ad_out, *adata.shape)
        del adata

    # =====================================================================
    # 8. per-cell-type DARs
    # =====================================================================
    if args.skip_dars:
        log.info("--skip-dars set: no DAR region sets")
    elif args.group_col is None:
        log.info("no --group-col given: skipping per-cell-type DARs (topic region "
                 "sets above are unaffected)")
    else:
        log.info("normalize_scores() then find_highly_variable_features()")
        # VERIFIED normalize_scores(imputed_acc, scale_factor=10**4)
        #   -> same class as input. NOTE it densifies (mtx.toarray()) if sparse.
        norm = normalize_scores(imputed, scale_factor=10 ** 4)
        # VERIFIED find_highly_variable_features(input_mat, min_disp=0.05,
        #   min_mean=0.0125, max_disp=np.inf, max_mean=3, n_bins=20,
        #   n_top_features=None, plot=True, save=None) -> list of feature names.
        #   Argument ORDER is (min_disp, min_mean, max_disp, max_mean) -- the
        #   tutorial passes them as keywords, and so must we: positional use
        #   would swap max_disp and max_mean.
        var_features = find_highly_variable_features(
            norm,
            min_disp=args.hvf_min_disp,
            min_mean=args.hvf_min_mean,
            max_mean=args.hvf_max_mean,
            max_disp=np.inf,
            n_bins=20,
            n_top_features=args.hvf_n_top,
            plot=False,
            save=str(out_dir / "hvf_dispersion.pdf"),
        )
        log.info("  %d variable regions", len(var_features))
        if len(var_features) == 0:
            die("find_highly_variable_features returned nothing; loosen "
                "--hvf-min-disp/--hvf-min-mean or set --hvf-n-top")
        (out_dir / "variable_regions.txt").write_text(
            "\n".join(map(str, var_features)) + "\n")

        log2fc = args.dar_log2fc if args.dar_log2fc is not None else float(np.log2(1.5))
        ray_tmp = Path(args.ray_temp_dir) if args.ray_temp_dir else tmp_path / "ray"
        # VERIFIED find_diff_features(cistopic_obj, imputed_features_obj, variable,
        #   var_features=None, contrasts=None, adjpval_thr=0.05,
        #   log2fc_thr=np.log2(1.5), split_pattern='___', n_cpu=1, **kwargs)
        #   -> dict {group_name: DataFrame[Log2FC, Adjusted_pval, Contrast]}
        # **kwargs goes to ray.init(); _temp_dir is a ray argument (TRAP 7).
        # With contrasts=None it builds one-vs-rest per level of `variable`.
        extra = {}
        if args.dar_n_cpu > 1:
            ray_tmp.mkdir(parents=True, exist_ok=True)
            extra["_temp_dir"] = str(ray_tmp)
            log.info("find_diff_features with n_cpu=%d -> ray.init(_temp_dir=%s)",
                     args.dar_n_cpu, ray_tmp)
        else:
            log.info("find_diff_features with n_cpu=1 -> ray is not initialised")

        log.info("find_diff_features(variable=%r, adjpval_thr=%g, log2fc_thr=%g)",
                 args.group_col, args.dar_adjpval, log2fc)
        try:
            markers_dict = find_diff_features(
                cistopic_obj,
                imputed,
                variable=args.group_col,
                var_features=var_features,
                contrasts=None,
                adjpval_thr=args.dar_adjpval,
                log2fc_thr=log2fc,
                n_cpu=args.dar_n_cpu,
                split_pattern=args.split_pattern,
                **extra,
            )
        except Exception as exc:  # noqa: BLE001
            die(f"find_diff_features failed: {type(exc).__name__}: {exc}\n"
                f"  If this mentions ray, retry with --dar-n-cpu 1 (serial, no "
                f"ray) or point --ray-temp-dir at node-local scratch.")

        dar_dir = rs_dir / f"DARs_{args.group_col}"
        dar_dir.mkdir(parents=True, exist_ok=True)
        summary = []
        for group, df in markers_dict.items():
            safe = "".join(c if (c.isalnum() or c in "._-") else "_" for c in str(group))
            n = write_region_set_bed(df.index, dar_dir / f"{safe}.bed",
                                     f"DARs/{group}")
            df.to_csv(dar_dir / f"{safe}.tsv", sep="\t")
            summary.append({"group": group, "file_stem": safe, "n_dars": n})
            log.info("  %-30s %6d DARs", str(group), n)
        pd.DataFrame(summary).to_csv(dar_dir / "dar_summary.tsv",
                                     sep="\t", index=False)
        log.info("wrote %d DAR region sets to %s", len(summary), dar_dir)
        del norm

    # =====================================================================
    # 9. manifest
    # =====================================================================
    lines = [
        "key\tvalue",
        "script\t01_cistopic/run_cistopic.py",
        "pycisTopic_source\tsrc/pycisTopic @ 787ce42 (version 2.0a)",
        f"project\t{args.project}",
        f"n_cells\t{len(cistopic_obj.cell_names)}",
        f"n_regions\t{len(cistopic_obj.region_names)}",
        f"n_topics_scanned\t{','.join(map(str, args.n_topics))}",
        f"n_topics_selected\t{model.n_topic}",
        f"n_iter\t{args.n_iter}",
        f"mallet_binary\t{mallet_bin}",
        f"MALLET_MEMORY\t{os.environ.get('MALLET_MEMORY')}",
        f"mallet_tmp_path\t{tmp_path}",
        f"blacklist\t{f_bl}",
        f"group_col\t{args.group_col}",
        f"impute_scale_factor\t{args.impute_scale_factor}",
        f"h5ad\t{h5ad_out}",
        f"cistopic_obj\t{f_obj}",
        f"region_set_folder\t{rs_dir}",
        f"runtime_min\t{(time.time() - t0) / 60:.1f}",
    ]
    (out_dir / "run_manifest.tsv").write_text("\n".join(lines) + "\n")

    log.info("DONE in %.1f min", (time.time() - t0) / 60)
    log.info("cisTopic object : %s", f_obj)
    log.info("h5ad for GLUE   : %s", h5ad_out)
    log.info("region sets     : %s", rs_dir)
    if guard is not None:
        guard.check_absent("end of --stage full")


if __name__ == "__main__":
    main()
