# RUNBOOK -- SCENIC+ build 2 (branch `build2`)

Build 1 (August 2026, worme's GLUE reference) is tag `build1` = 34def4f; its RUNBOOK.md and setenv.sh are kept
unchanged as the record. Build 2 re-runs SCENIC+ on the GLUE build-2 healthy adult marrow reference under an
approved spec (SPEC_scenicplus_build2.md / DECISIONS_scenicplus_build2.md, plus the build-session addendum B0-B8;
they live in the analysis session folder, not in this repo). This file is the operating order.

## Layout
* Code: a fresh clone of `build2` at `/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2`.
  No job writes into it (every job checks `git status --porcelain --ignored` at start and end).
* Config: `config/build2.env` -- every path, sha256 pin, parameter, expected count and RUN_DIR sub-directory.
* Outputs: `RUN_DIR=/home/groups/MaxsonBraunScratch/braunt/scenicplus_build2`. Every step writes ONE fresh
  directory and refuses if it exists; to re-run a step, move its directory aside yourself.
* Jobs: submit FROM RUN_DIR with the full path of the sbatch (logs land in `RUN_DIR/jobs/`):
  `cd $RUN_DIR && sbatch [resources] $CODE/slurm/<job>.sbatch [args]`. Every sbatch carries
  `--partition=batch --exclude=cnode-07-[5-29],cnode-08-[1-35]`. Resources at submit are confirmed by Ted.
* Shared preamble: `slurm/build2_lib.sh` (code/config agreement, submit-from-RUN_DIR check, env by FULL path,
  sha256 pins before any read, fresh output dirs, env provenance = conda list --explicit + pip freeze, gate markers).

## Order and gates (spec section 8)
| # | job | writes | gate / stop |
|---|---|---|---|
| 1 | `b2_env_check.sbatch` | 00_env_check/ | **G1**: `G1_RESULT.txt` first line `G1 PASS`; every data job refuses without it |
| 2a | `b2_db_regions.sbatch` | 01_db_audit/ (region list, rankings-feather sha256) | rsync back |
| 2b | local: `scripts/10_local_db_audit.py` (session folder) | outputs on the Mac | cross-check DIFFER stops S5 (B5) |
| 2c | `b2_characterize_dropped.sbatch` (after Ted rsyncs the local audit to 01_db_audit_local/) | 01_db_characterize/ | |
| 2d | local: `04_db/db_decision_rule.py` | G2 decision | **G2**: KEEP / BACK-TO-TED (S5 rule) |
| 2e | commit `CTX_RANKINGS_SHA256` into build2.env (reviewed push) | | SCENIC+ config stage refuses while empty (B5) |
| 3 | `bash b2_g3_fetch_login.sh` on a LOGIN node (compute nodes have no HTTPS to UCSC, B10), then `b2_genome_annotation_check.sbatch prebuilt` | 01_genome_annotation_check_fresh/, 01_genome_annotation_check/ | **G3**: `G3 PASS` / DIFFER / ERROR -> Ted |
| 4 | `topics_pilot.sbatch` (parallel with 2-3) | 04_topics/pilot/ | s/iteration, heap, RSS -> Ted sets the array resources |
| 5 | `pairing.sbatch dry-run` | 02_pairing_dryrun/ | **G4**: exactly 23 groups / 24,108 metacells (exit 3 otherwise) |
| 6 | `pairing.sbatch run` | 02_pairing/ (ACC_GEX.h5mu, diagnostics + Granja flags, membership, donor composition) | S4 self-check exact; validate_h5mu |
| 7 | `qc_paired.sbatch` | 02_pairing_qc/ | **G5**: peek + qc_paired.md + validate + symbol overlap (B3) -> Ted |
| 8 | `region_sets.sbatch` | 03_dar/, 01_atac/region_sets/DARs_cell_type/ | S6a: written only if all 22 groups have >= 5,000 FDR-passing regions AND no selected log2FC <= 0 (B4); exit 4 -> Ted |
| 9 | `topics_array.sbatch --array=0-9` | 04_topics/models/K{N}/ | |
| 10 | `topics_select.sbatch` | 04_topics/selection/ | SELECTION CHECKPOINT: Ted chooses K + exclusions (QC flags for every K, B8) |
| 11 | `TOPIC_K=.. TOPIC_EXCLUDE=.. topics_binarize.sbatch` | 01_atac/region_sets/Topics_ntop_5000/, 04_topics/binarize/ | expected_beds.txt + SHA256SUMS |
| 12 | `scenicplus.sbatch config` | 05_scenicplus/config.yaml (+ staged pinned annotation) | needs G1, G3, feather pin; records the diff vs the template |
| 13 | `scenicplus.sbatch dryrun` | 05_scenicplus_jobs/ | **G6**: prepare_GEX_ACC absent; exact BED list; guard paths absent |
| 14 | `scenicplus.sbatch ctx` (`--cpus-per-task=2`) | ctx_results.hdf5 | refuses at any other width |
| 15 | `scenicplus.sbatch main` | up to the eRegulon tables | |
| 16 | `scenicplus.sbatch aucell` (`--cpus-per-task=1`) | AUCell_*.h5mu | refuses at any other width |
| 17 | `scenicplus.sbatch final` | scplusmdata.h5mu | |
| 18 | `scenicplus.sbatch export` | 06_report/links/ | links + nearest TSS of any gene (no cutoff) |
Then (scoped after the run): positive control B (pass iff P(>= observed | chance) < 1e-6, printed beside build 1's
30/32, P = 8.4e-24), the descriptive build-1 comparison C, and records D.
**Before B:** `05_report/summarize_eregulons.py` still prints build-1 constants (DROPPED, RETENTION, POOR_PAIRING) in
its caveat section; they must be replaced with build-2 values before its report is used.

## The guards that matter
* `RUN_DIR/01_atac/cistopic_obj.pkl` and `.../00_rna/rna_processed.h5ad` must stay ABSENT (RUNBOOK 'The absent
  cisTopic object is a safety guard'); checked by make_config, check_g6 and run_cistopic --guard-path.
* `region_set_folder` holds ONLY `DARs_cell_type/` and `Topics_ntop_5000/`, with exactly the expected BEDs.
* The pairing join is by exact cell name, from separately pinned embedding files (GLUE build-2 seed 0).

## Testing (local, before any push)
`tests/test_core.sh` (pairing, DAR, config, G6, link export), `tests/test_topics.sh`, `tests/test_checks.sh` -- each
copies the repo into a fresh run dir, builds synthetic fixtures and runs the real sbatch scripts with bash.
