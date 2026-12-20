# HANDOFF — AML SCENIC+, topics stage

Written 2026-12-20 at repo commit `6080655` (branch `aml` of
`brauntp/scenicplus-healthy-ref`, cut from build2 `8ea5ea2`).
`main` is untouched at `34def4fb` and must stay there.

Read `DECISIONS_aml_scenicplus.md` and `SPEC_aml_scenicplus.md` in this
folder first. They are still current; this file records only what has
happened since the build handoff and what the next session must decide.

## Where things stand

Everything up to and including the cisTarget databases is finished and
verified on ARC. Topics is the next stage and nothing in it has been
written yet.

| stage | job | state |
|---|---|---|
| pairing | 11754292 | 37,903 metacells from 47,100; cap 1,302; 19 at cap |
| qc_paired | 11755983 | 9 groups; marker specificity 100%; locus linkage 34/65 = 10.46x chance, p=4.2e-27 |
| DAR region sets | 11763197 | nine BEDs x 5,000 regions |
| genome verification | 11797410 | 0 of 565,842 peaks differ from the index FASTA |
| custom db, scores | 11797522 | scores feathers written; the job then FAILED at rankings on a 64G cap |
| custom db, rankings | 11799652 | COMPLETED 00:04:55 |

Both database arms now exist, in the roles Ted set:

- `hg38_screen_v10_clust` (prebuilt, SCREEN cCRE) = **healthy_comparison**
- `hg38_aml565k_v10nr_clust_shared` (custom, our 565,842 peaks) = **discovery**

Custom db verified after the build: 565,842 regions x 3,730 motifs in the
scores feather; `regions_vs_motifs.rankings.feather` has 565,843 columns
(565,842 regions + the `motifs` name column) and opens through the same
pyarrow reader as the prebuilt. SHA256SUMS over all three feathers is in
`01_db_custom/`.

## Both A6 output defects are CLEARED (commit `5ef5da9`)

1. **`characterize_dropped.py` no longer prints a verdict.** It printed
   "CUSTOM DATABASE JUSTIFIED" from the unmatched +0.152 while
   `reanalyze_dropped.py` printed "PRECOMPUTED DATABASE IS ADEQUATE" from
   the prevalence-matched -0.0265 into the same folder. It now labels its
   table as UNMATCHED and names `reanalyze_dropped.py` as the verdict's
   source; `summary.json` carries `verdict: null` plus `verdict_source`.
   `tests/check_aml_chardropped.py` fails if a verdict line returns.
   The log already on ARC is hash-pinned in `SHA256SUMS` and was not
   edited; `04_db/CORRECTION_characterize_verdict.md` goes beside it.

2. **`04_db/region_arm_coverage.py` writes the per-region flag.** One row
   per distinct region with `healthy_arm`: `measurable`,
   `unmeasurable_in_prebuilt_db` (never "absent"), or `not_in_audit`,
   which is fatal rather than defaulting to measurable. Joins on
   COORDINATES; the BED name column is a within-set rank id (`NK_187`)
   and differs for the same region in every set.

   Run against the nine DAR sets and the sha-pinned audit it reproduces
   every documented figure: 45,000 slots, 36,714 representable, 0.8159,
   cDC worst at 0.748, 7,580 distinct unusable regions, 40,268 distinct
   regions, 0 not in the audit. Slot counts and distinct-region counts
   are reported separately and must never be quoted as one: 8,286
   unusable slots are 7,580 distinct regions.

   **Still to do:** wire the `healthy_arm` column into the enrichment
   report. That belongs with the SCENIC+ stage, and must exist before
   anyone reads the first enrichment output.

## Where the DAR region sets actually are, and which is which

The DAR stage writes TWO levels, both at the same timestamp, and only one
matches the checksums of record:

- `03_dar/staging/DARs_lineage/` -- the candidate pool, **20,000 regions per
  lineage**.
- `01_atac/region_sets/DARs_lineage/` -- the final **top 5,000 by effect
  size**, re-sorted by coordinate. These nine match
  `03_dar/DARs_lineage.SHA256SUMS` and the SSD copy. **This is the set A7
  specifies and the one every documented figure rests on.**

Tell them apart by line count or checksum, never by the directory name:
`03_dar/staging/` reads like the DAR stage's own output and is the one that
does NOT match. Their rank ids differ too (staging cDC starts at cDC_135,
the final set at cDC_617), because the 5,000 are chosen by effect size and
then re-sorted.

The 20,000-region pool is a legitimate intermediate, not debris. Three
quarters of each lineage's differential regions are discarded at the cut, so
that pool may be the better input for some later questions. Using it would
be a change to A7 and is Ted's call, but a future session should not have to
find out it exists.

## Region-arm coverage: run and verified on ARC

`01_db_region_arm/dar_lineage.{per_region.csv,by_set.csv,summary.json}` in
the run directory, from the sha-pinned audit at
`01_db_audit_local/peak_overlap_audit.per_peak.csv`
(`207283886f...`) and `01_atac/region_sets/DARs_lineage`.

Reproduces every documented figure: 45,000 slots, 36,714 representable,
0.8159, cDC worst at 0.748, 40,268 distinct regions, 7,580 distinct
unusable, 0 not in the audit.

## One stray path in the run directory

`01_db_characterize_celltype_only/01_db_characterize/` holds authoritative
characterize content at a path that reads like the superseded run's child.
It carries the correction note; it should not be cited, and could be removed
once confirmed to duplicate the top-level `01_db_characterize/`.

## What the topics stage needs

Five scripts are still healthy-shaped and have had no AML pass:
`topics_pilot.sbatch`, `topics_array.sbatch`, `topics_select.sbatch`,
`topics_binarize.sbatch`, `scenicplus.sbatch`.

Two config values in `config/aml.env` are deliberately unset:

- `TOPIC_MALLET_MEMORY=` — needs the AML timing pilot. **G1 confirmed the
  MALLET launcher hard-codes `MEMORY=1g` and ignores `MALLET_MEMORY`**, so
  whatever the pilot measures must be driven through `_JAVA_OPTIONS`, as
  the healthy build did. Healthy used 32G; AML is 37,903 metacells
  against healthy's smaller set, so do not assume 32G carries over.
- `STAGE27_H5AD=` / `STAGE27_H5AD_SHA256=` — unpinned on purpose.

`TOPIC_PATIENT_AUTO_EXCLUDE=0` must stay 0 (A7). Patients are flagged,
never dropped.

## Still undecided (Ted deferred)

**The patient-support flag.** The approved ">50% of supporting metacells
from one patient" rule provably cannot fire at this cohort size: one
patient holds at most 1,302 of 37,903 metacells = 3.4%, and a fully
patient-driven link reaches only about 14%. The rule as written is dead
code. My recommendation is enrichment over that patient's baseline share
rather than an absolute fraction, but this is Ted's call and he has not
made it.

## Standing rules that bit us on this stage

- **Memory.** `ulimit -v` is **unlimited** on these nodes (measured, job
  11799651, 754 GB node) — address space is never the ceiling, the
  cgroup `--mem` is. `sacct` MaxRSS misses transient peaks: job 11797522
  died of OOM at `--mem=64G` while MaxRSS recorded only 20.09G. Size
  topics jobs off the data, not off a previous MaxRSS.
- **Feather orientation.** The toolkit names a file `A_vs_B` when the
  array is **B rows x A columns**, and the trailing name column is named
  after the **rows**. This reads backwards from the filename and has
  already cost one job.
- **conda env contamination.** `activate.d` hooks prepend
  `LD_LIBRARY_PATH` with no `deactivate.d`, so pollution survives
  `conda deactivate`; spack python can sit ahead of conda on `PATH`, and
  `--export=ALL` carries the submitting shell's PATH into the job. Call
  `b2_clean_env` (now in `slurm/build2_lib.sh`) in every new sbatch.
- **`b2_sha256_check` dies internally** — a trailing `|| b2_die` is dead
  code and `|| true` cannot catch it.
- Config is sourced **after** the environment in `b2_init`, so env-var
  overrides of config values are silently ignored. Refusal tests must
  use variant config files, not env overrides.
- `tests/check_b2_functions_defined.sh` statically checks that every
  `b2_*` call in `slurm/aml_*.sbatch` resolves to a definition in the
  library. Add new AML scripts to it.

## Housekeeping

- `conda env remove -p /home/groups/MaxsonLab/braun/miniconda3/envs/ctdb`
  — the `ctdb` env was a wrong turn (latest packages instead of the
  proven stack) and is superseded by `scplus-ctdb`, a clone of
  `scenicplus` plus `python-flatbuffers`.
- Each AML script's usage line should gain the required `cd $RUN_DIR`.
  `b2_init` already enforces it; only the documentation is missing.

## Paths

- repo on ARC: `/home/groups/MaxsonLab/braun/analysis/scenicplus-aml`
- RUN_DIR: `/home/groups/MaxsonBraunScratch/braunt/scenicplus_aml`
- SSD working copy: this folder's `repo/`
- test venv: `$HOME/fxenv`; pristine build2 copy: `$HOME/pristine`
- suites: `tests/test_aml_sbatch.sh` (31/0), `tests/test_aml.sh` (39/0),
  core (82/3 baseline)

Ted runs every ARC transfer and submission himself. Hand him the rsync
or sbatch line to paste; never attempt to log in.
