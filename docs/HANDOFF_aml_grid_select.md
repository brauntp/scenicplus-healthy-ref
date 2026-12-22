# HANDOFF — AML SCENIC+, from the topic grid onward

Written 2026-12-21 at `38900ef`, the tip of branch `aml` of
`brauntp/scenicplus-healthy-ref` and what `origin/aml` now holds.
`main` is untouched at `34def4fb` and must stay there.

> **Update 2026-12-22.** The select stage is BUILT and RUN (job 11809216): K=150 is
> proposed, Ted's choice is PROVISIONAL at K=150 with no exclusions, pending the
> overlap check, which has since RUN (job 11809287) and confirmed K=150 with no
> exclusions. Every result and decision is in `DECISIONS_aml_scenicplus.md`; the
> overlap report's guidance on `groups` carries a correction note beside its output. The two blockers below are
> settled; each section says how.
> Ted confirmed all ten models on ARC the same day: `04_topics/models/K{N}/Topic{N}.pkl`,
> 4.85 GB in total, every manifest on the same A3 input.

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
| topic K-grid array | **COMPLETE** -- job 11802798, ten tasks, all COMPLETED |
| select | **DONE** -- job 11809216 at f94e7b1; proposed K=150, metrics disagree (Arun says 10); 9 of 150 flagged, all F3 |
| topic overlap check | **DONE** -- job 11809287 at d5a1a2b; no near-duplicates at any K, nearest-topic overlap flat across K |
| binarize | built 2026-12-22 (`aml_topics_binarize.sbatch`), NOT run; K=150 / no exclusions signed off in `config/aml.env` |
| scenicplus | sbatch still healthy-shaped, NOT started |

MEASURED, job 11802798, ten tasks all COMPLETED, no timeouts. Elapsed by K:

    K=10   5.37 h     K=40   8.38 h     K=80   11.63 h    K=150  15.46 h
    K=20   6.64 h     K=50   9.30 h     K=100  12.36 h
    K=30   7.84 h     K=60   9.90 h     K=125  14.11 h

Worst task K=150 at 15.46 h against the 36 h cap -- 43% of the limit, 20.5 h
headroom. 101 task-hours in total, 32 CPUs each. Elapsed is MONOTONIC in K
across all ten.

Every one of the ten manifests reports the same input: n_cells 294,474,
n_cells_in_file 313,016, n_cells_excluded 18,542, nnz_binary 2,137,553,859.
Ten tasks reading one pinned h5ad must agree exactly, and they do, so A3 held
across the whole grid.

## What the projection got right, and where it did not

This is the only direct test of the pilot's fixed/marginal method, so it is
worth recording rather than rediscovering.

| K | actual | projected | error |
|---|---|---|---|
| 10 | 5.37 h | 5.7 | +6% |
| 20 | 6.64 | 7.2 | +8% |
| 30 | 7.84 | 8.3 | +6% |
| 40 | 8.38 | 9.0 | +7% |
| 50 | 9.30 | 9.8 | +5% |
| 60 | 9.90 | 10.7 | +8% |
| 80 | 11.63 | 14.6 | **+25%** |
| 100 | 12.36 | 16.3 | **+32%** |
| 125 | 14.11 | 14.4 | +2% |
| 150 | 15.46 | 15.8 | +2% |

1. **The method transfers.** Outside K=80 and K=100 the projection was +2% to
   +8% and always slightly conservative, from two pilot tasks differing only in
   iteration count. Fit fixed and marginal at one K, scale the healthy K-shape,
   project: that is a reusable recipe, and it is what made keeping the full
   ten-value grid defensible.

2. **The K=150 bracket resolved to the honest end, not the cautious one.**
   The pilot could not separate fixed from marginal at K=150 and gave 16.1 h
   (healthy K-shape) and 24.9 h (conservative). Actual 15.46 h. So the fixed
   cost DOES grow with K, roughly 6,070 s at K=150 against 4,753 s at K=50.
   Planning against the conservative figure was right; believing it would have
   been wrong.

3. **Healthy's per-K curve has about 15% scatter at individual points.** The
   +25% and +32% misses at K=80 and K=100 trace to healthy's own measurements:
   its K=100 marginal (53.65 s/iter) sits ABOVE its K=125 (46.56), an inversion
   flagged as node variance when the curve was fitted. The AML grid is cleanly
   monotonic in K, so that inversion was noise in the healthy numbers and not
   behaviour of MALLET. Use healthy's curve for SHAPE; do not trust an
   individual point to better than ~15%.

Practical consequence: there is far more headroom than the conservative reading
suggested. A future grid with more K values, or more iterations, has room.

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

STATED LIMIT AT THE TIME, NOW RESOLVED: K=150 ran at one iteration count only,
so its fixed and marginal were not separable, and two readings bracketed it at
16.1 h and 24.9 h. The grid was signed off against the conservative one. The
grid itself then came in at 15.46 h for K=150 -- see the projection section
below, which is the evidence for reusing this method.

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
reason.

**SETTLED (Ted, 2026-12-22): the flag, everywhere names are compared.** The
paragraph above understated it. `align_exact` was not the first thing to stop:
`topic_selection.py`, `topic_qc.py` and `--stage binarize` each compared the
model's cells with the FULL `atac.h5ad` before that. All three now take
`--exclude-obs-values` with both cell gates, through one function
(`run_cistopic.exclusion_mask`) that the LDA loader also uses. `align_exact` is
unchanged: only the A3 cells are removed, by name, and one other extra or missing
cell still stops the job.

## SETTLED: the six config values `aml_topics_select` needed

**Ted, 2026-12-22: none of them needs a new file.** The pinned A1 `atac.h5ad`
carries every column in obs (ARC job 11745472, `checks.tsv`, gate S2), so
`STAGE27_H5AD` repeats its path and pin, and the four labels keys are replaced by
`ATAC_LABELS_OBS_COL=granja_predicted_celltype`. What follows is the original
text, kept for the record.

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

CORRECTION 2026-12-22: the paragraph below was wrong in two ways, both fixed.
(1) `main()` never loaded the patient column, so `--patient-col` always stopped
the job; no test covered it. (2) After A3 there is one specimen per patient, so
the F1 specimen flag IS patient dominance and did reach `any_flag`. For AML, F1
is now reported but not a flag (`TOPIC_QC_F1_REPORT_ONLY=1`). F3 stays a flag; a
single-patient topic can still trip it, because some patients sit in one emulsion.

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

    tests/test_aml.sh <newdir> <env prefix>          72/0
    tests/test_aml_select.sh <newdir> <PYTHON BINARY>  53/0  <- array, select, overlap, binarise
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
