# HANDOFF — AML SCENIC+, from the topic grid onward

Written 2026-12-21 at `38900ef`, the tip of branch `aml` of
`brauntp/scenicplus-healthy-ref` and what `origin/aml` now holds.
`main` is untouched at `34def4fb` and must stay there.

Read `DECISIONS_aml_scenicplus.md` and `SPEC_aml_scenicplus.md` in the session
folder first; they are still current. `docs/HANDOFF_aml_topics.md` is the
PREVIOUS handoff and is now superseded on every point below — the two A6 output
defects it lists are cleared, and the topics stage it describes as unstarted is
built.

## Where things stand

| stage | state |
|---|---|
| pairing, qc_paired, nine DAR region sets, both cisTarget arms | done and verified on ARC |
| the two A6 output defects | cleared (`5ef5da9`), verified independently |
| A3 cell exclusion in `run_cistopic.py` | built, 26 fixture assertions, 5 mutants caught |
| topic timing/heap pilot | DONE — array job 11800724, four tasks, all COMPLETED |
| `TOPIC_MALLET_MEMORY`, `TOPIC_GRID_SIGNED_OFF` | decided from the pilot, in `config/aml.env` |
| topic K-grid array | **SUBMITTED AND RUNNING** (Ted, 2026-12-21 ~12:15 PT) |
| select, binarize, scenicplus | still healthy-shaped, NOT started |

The grid was submitted on 2026-12-21 and was running at the time of writing.
Its array job id is not recorded here -- get it, and the current state, from:

    cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
    sacct -S 2026-12-21 -u $USER --format=JobID%-18,JobName%-18,State,Elapsed | grep -i topics
    ls 04_topics/models 2>/dev/null

Expect ten K<N> directories when it finishes. Conservative projection put the
worst task (K=100) at 25.7 h, so allow for a long wait; `sacct` is the
authoritative status, not an empty `squeue`.

## What the pilot measured, and why it was worth four tasks

A naive single-config read -- healthy's own method, train-topics wall divided by
the iteration count -- gives 295.6 s/iter at K=50, i.e. ~41 h for ONE model and
a grid that does not fit the 36 h cap. It is **5.1x over**. The grid would have
been cut for nothing.

Separating fixed from marginal needs two iteration counts at one K, which is why
`TOPIC_PILOT_MATRIX` carries four configurations. MEASURED, 32 threads, K=50:

- **marginal 57.96 s/iter, fixed 4,753 s (79 min)** -- the fixed part is JVM
  start, corpus load and the state write, and at 20 iterations it dominates.
- K=50 at 500 iterations is therefore **9.8 h**, not 41 h.
- 32 threads buys **1.45x on the marginal term** (parallel efficiency 0.73) over
  16, saving 3.6 h/task at K=50. On the 20-iteration wall that looks like only
  1.09x, because fixed dominates there. The four tasks ran on four different
  nodes, but single-threaded import-file took 487 s on the 16-thread node
  against 544 s on the 32-thread one, so the thread gain is a conservative read.
- Heap in use after GC: 19.8-23.0 GB at K=50, **34.2 GB at K=150** (max
  committed 54.1 GB). Hence `TOPIC_MALLET_MEMORY=96G`.
- Peak RSS ~158 GB (GNU time). `sacct` MaxRSS said 135-141 GB -- lower, because
  it misses transient peaks. Size off the data, not off `sacct`.
- Scratch 42.2 GB at K=150, against `TOPIC_SCRATCH_MIN_GB=60`.
- In-scope corpus: **294,474 cells of 313,016, 18,542 excluded, nnz
  2,137,553,859** = 3.618x the healthy corpus.

STATED LIMIT: K=150 ran at one iteration count only, so its fixed and marginal
are NOT separable. Two readings bracket it at 16.1 h and 24.9 h. The grid is
signed off against the conservative one, under which the worst task (K=100) is
25.7 h against the 36 h cap.

## The A3 set, and the thing that will bite at select

`run_cistopic.py` now takes `--exclude-obs-values KEY=V1,V2`, the same contract
as `02_pair/aggregate_atac_sparse.py`. The exclusion runs BEFORE any statistic,
so nnz and the per-cell minima describe what is modelled; the file's own count
survives as `n_cells_in_file`. `--expect-cells` gates the IN-SCOPE count and
`--expect-cells-in-file` gates the file, so a wrong input and a wrong exclusion
fail differently.

**`topic_qc.align_exact` requires the covariates to match the model's cells
EXACTLY -- no missing, no extra.** The model now has 294,474 cells, so any
covariate or labels file covering all 313,016 arrives with 18,542 extras and
stops the job. It fails loudly, which is right, but it has to be handled. The
consistent fix is to give `topic_qc.py` the same `--exclude-obs-values` and
apply it to the covariates and labels before aligning -- one decision, one
spelling. The alternative is pre-subset files, which creates derived files with
their own provenance. Do not weaken `align_exact`; that check exists for a
reason. **OPEN: Ted had not settled this at the time of writing.**

## Blocked: six config values `aml_topics_select` needs

All six name files on ARC that could not be seen from the authoring session.
Two are already present-but-empty in `config/aml.env`; four are absent.

- `STAGE27_H5AD` + `STAGE27_H5AD_SHA256` -- the covariate file. Its obs must
  carry `Sample`, `Emulsion`, `nFrags`, `TSSEnrichment`, plus a patient column
  for the A7 reporting. Healthy used its stage-27 peak matrix; the AML
  equivalent is presumably from the `aml_combined` ArchR run, but that is a
  guess and must not be written into the config as fact.
- `ATAC_LABELS_TSV` + `ATAC_LABELS_SHA256`, `ATAC_LABELS_ID_COL`,
  `ATAC_GROUP_KEY` -- the ATAC labels table for the F1/F3 groupings. Healthy's
  came from its glue-integration `04_` folder.

Good news: the A7 patient-dominance reporting is ALREADY implemented in
`01_cistopic/topic_qc.py` (`--patient-col`, `--patient-share`, giving
`AML_top_patient`, `_share`, `_n_patients_90pct` and a per-patient composition
table). It is reported-only and never contributes to `any_flag`, as A7 requires.
`aml_topics_select.sbatch` must pass `TOPIC_PATIENT_DOMINANCE_FLAG` to it.

## Gates on the grid array, so they are not mistaken for obstacles

`slurm/aml_topics_array.sbatch` refuses unless: G1 PASS; EVERY task named in
`TOPIC_PILOT_MATRIX` has a `pilot_summary.txt` starting `TOPIC PILOT DONE`;
and `TOPIC_GRID_SIGNED_OFF` is non-empty AND equal to `TOPIC_GRID`. The last
is how Ted signs the grid off as a recorded config decision; editing
`TOPIC_GRID` afterwards stops the job rather than silently running ten tasks
nobody approved.

**The pilot can no longer run**, by design: it refuses while
`TOPIC_MALLET_MEMORY` is set, because that is the value it measures. To run a
further pilot configuration, clear that key first.

## Suites, and the failures that are NOT yours

    tests/test_aml.sh <newdir> <env prefix>          69/0
    tests/test_aml_sbatch.sh <newdir> <env prefix>   38/0
    tests/test_core.sh <newdir> <pairing env> <main env>
    tests/test_topics.sh <newdir> <PYTHON BINARY>    <- a binary, not a prefix

`test_core.sh` has a documented 3-failure baseline (pyflakes on three files
nobody has touched). In a sandbox VM it shows 81/4 and `test_topics.sh` 141/1,
the extra one being `./.git/index` rewritten when the harness runs `git status`
against its copied tree. That was A/B'd against the pre-change commit and is
identical there, so it is environmental, not a regression. BOTH suites also
refuse a dirty working tree -- commit before running them or everything
cascades.

## Workflow

Ted runs every ARC transfer and submission himself; hand him the line to paste
and never attempt to log in. Pushes go from a CLOUD session via `add_repo` with
`access: "push"` -- a push from the Mac's shell is blocked by the proxy, which
is not an auth failure. Before pushing, sha256 every tracked file against the
SSD working copy. Paste blocks get one command per line and no backslash
continuations.
