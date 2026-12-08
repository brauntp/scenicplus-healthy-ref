#!/usr/bin/env bash
# =============================================================================
# SCENIC+ (v1.0a2 snakemake) -- BUILD 2 (SPEC_scenicplus_build2 S7, S9, S10 G6)
# =============================================================================
# One script, one STAGE per submission (first argument). Build 1 learned that the
# DAG cannot run at one width (RUNBOOK: 'cisTarget succeeded at --cpus-per-task 2',
# 'AUCell failed at fork -- run it at --cpus-per-task 1'), so the stages encode it:
#
#   config  render RUN_DIR/05_scenicplus/config.yaml (make_config.sh, ABS_PATH =
#           RUN_DIR), stage the pinned genome annotation + chromsizes into the
#           snakemake workdir. Needs G1 PASS and G3 PASS.
#   dryrun  snakemake -n + gate G6 (check_g6.py): prepare_GEX_ACC absent, exact BED
#           list in region_set_folder, guard paths absent -> 05_scenicplus_jobs/G6_RESULT.txt
#   ctx     motif_enrichment_cistarget alone, at --cpus-per-task=CTX_CPUS (2)
#   main    everything up to the eRegulon tables, full width
#   aucell  AUCell_direct + AUCell_extended, at --cpus-per-task=AUCELL_CPUS (1)
#   final   the remaining DAG (scplus_mudata), full width
#   export  peak-gene links with nearest-TSS-of-any-gene (S7 item 2) -> 06_report/links
#
# Submit FROM RUN_DIR, e.g.
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   C=/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2
#   sbatch --cpus-per-task=2 --mem=16G --time=00:30:00 $C/slurm/scenicplus.sbatch config
#   sbatch --cpus-per-task=2 --mem=96G --time=01:00:00 $C/slurm/scenicplus.sbatch dryrun
#     (96G: run_pipeline.sh runs validate_h5mu.py on the 38 GB paired object even in a dry run;
#      16G was OOM-killed, job 11621221, B13)
#   sbatch --cpus-per-task=2 --mem=128G --time=12:00:00 $C/slurm/scenicplus.sbatch ctx
#   sbatch $C/slurm/scenicplus.sbatch main
#   sbatch --cpus-per-task=1 $C/slurm/scenicplus.sbatch aucell
#   sbatch $C/slurm/scenicplus.sbatch final
#   sbatch --cpus-per-task=2 --mem=64G --time=02:00:00 $C/slurm/scenicplus.sbatch export
# Resources at each paste block are proposals Ted confirms. Every parameter is the
# unedited template value build 1 ran; only paths, RUN_DIR and key_to_group_by are
# re-rendered (the config stage records the diff against the template).
# =============================================================================
#SBATCH --job-name=b2_scenicplus
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=192G
#SBATCH --time=24:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
STAGE="${1:-}"
case "$STAGE" in config|dryrun|ctx|main|aucell|final|export) ;;
    *) echo "usage: sbatch scenicplus.sbatch config|dryrun|ctx|main|aucell|final|export" >&2; exit 2 ;;
esac

B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init "scenicplus-$STAGE"
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

WD="$RUN_DIR/$D_SCPLUS"                       # snakemake --directory (relative output_data resolve here)
CFG="$WD/config.yaml"
JOBS="$RUN_DIR/${D_SCPLUS}_jobs"              # per-stage logs + env provenance (kept out of the workdir)
SDIR="$JOBS/${STAGE}-${SLURM_JOB_ID:-local$$}"
CORES="${SLURM_CPUS_PER_TASK:-1}"

# ---------------------------------------------------------------------- config
if [[ "$STAGE" == config ]]; then
    if [[ "${B2_G3_TED_CHOSE_BUILD1:-0}" == 1 ]]; then
        echo "G3: Ted chose the pinned build-1 annotation despite a difference (B2_G3_TED_CHOSE_BUILD1=1)"
    else
        b2_require_gate "$RUN_DIR/$D_ANNOT/G3_RESULT.txt" "G3 PASS"
    fi
    [[ -f "$RUN_DIR/$PAIRED_H5MU" ]] || b2_die "paired object missing: $RUN_DIR/$PAIRED_H5MU"
    [[ -d "$RUN_DIR/$REGION_SET_FOLDER" ]] || b2_die "region_set_folder missing: $RUN_DIR/$REGION_SET_FOLDER"
    b2_fresh_dir "$WD"
    mkdir -p "$JOBS"; b2_fresh_dir "$SDIR"
    b2_sha256_check "$GENOME_ANNOTATION_TSV" "$GENOME_ANNOTATION_SHA256"
    b2_sha256_check "$CHROMSIZES_TSV" "$CHROMSIZES_SHA256"
    # B5: the motif database is pinned like every other input (sha recorded by the S5 job, committed to build2.env)
    [[ -n "${CTX_RANKINGS_SHA256:-}" ]] || b2_die "CTX_RANKINGS_SHA256 is empty in build2.env -- pin it from the S5 job's record first (B5)"
    b2_sha256_check "$CISTARGET_DB_DIR/$DB_PREFIX.regions_vs_motifs.rankings.feather" "$CTX_RANKINGS_SHA256"
    # output_data.genome_annotation / chromsizes are relative names in the workdir; present
    # files satisfy download_genome_annotations (no BioMart call -- it failed in build 1).
    cp -p "$GENOME_ANNOTATION_TSV" "$WD/genome_annotation.tsv" && cp -p "$CHROMSIZES_TSV" "$WD/chromsizes.tsv" \
        || b2_die "cannot stage the genome annotation"
    b2_sha256_check "$WD/genome_annotation.tsv" "$GENOME_ANNOTATION_SHA256"
    b2_sha256_check "$WD/chromsizes.tsv" "$CHROMSIZES_SHA256"
    b2_activate "$SCPLUS_ENV"
    b2_env_record "$SDIR"
    # make_config renders through mktemp; keep that temp file in this stage's own folder
    TMPDIR="$SDIR" bash "$B2_CODE/03_pipeline/make_config.sh" --out "$CFG" 2>&1 | tee "$SDIR/make_config.log"
    RC=${PIPESTATUS[0]}
    if [[ $RC -eq 0 ]]; then
        diff "$B2_CODE/03_pipeline/config.template.yaml" "$CFG" > "$SDIR/config_vs_template.diff"
        echo "config vs template: $(grep -c '^>' "$SDIR/config_vs_template.diff") rendered line(s); read $SDIR/config_vs_template.diff"
        sha256sum "$CFG" > "$SDIR/config.sha256"
    fi
    b2_finish "$RC"
fi

# ---------------------------------------------------------------- other stages
[[ -f "$CFG" ]] || b2_die "config not found: $CFG (run the config stage first)"
mkdir -p "$JOBS"; b2_fresh_dir "$SDIR"
b2_activate "$SCPLUS_ENV"
b2_env_record "$SDIR"
command -v scenicplus >/dev/null || b2_die "'scenicplus' not on PATH in $SCPLUS_ENV"

if [[ "$STAGE" == export ]]; then
    ADJ="$WD/region_to_gene_adj.tsv"
    [[ -f "$ADJ" ]] || b2_die "region_to_gene adjacency missing: $ADJ"
    OUT="$RUN_DIR/$D_REPORT/links"
    mkdir -p "$RUN_DIR/$D_REPORT"; b2_fresh_dir "$OUT"
    # B15 (Ted 2026-12-08): no filter -- the script's 'high' subset and BEDPE default to
    # |rho| >= 0.05 + top 20 peaks/gene (build-1 defaults, not approved for build 2). 0 disables
    # both, so 'high' and the BEDPE carry every link; any filter is a separate later decision.
    python "$B2_CODE/05_report/export_peak_gene_links.py" --adj "$ADJ" --out-dir "$OUT" \
        --genome-annotation "$WD/genome_annotation.tsv" \
        --min-abs-rho 0 --top-n-per-gene 0 2>&1 | tee "$SDIR/export.log"
    b2_finish "${PIPESTATUS[0]}"
fi

# node-local scratch for joblib/numba temp (build 1 lesson); fallback is RUN_DIR, never the repo
SCRATCH_ROOT=""
for cand in "/scratch/${SLURM_JOB_ID:-}" "/lscratch/${SLURM_JOB_ID:-}" "/local/${USER:-}" "${TMPDIR:-}"; do
    if [[ -n "$cand" && -d "$cand" && -w "$cand" ]]; then SCRATCH_ROOT="$cand"; break; fi
done
if [[ -z "$SCRATCH_ROOT" ]]; then
    SCRATCH_ROOT="$RUN_DIR/.scratch"; mkdir -p "$SCRATCH_ROOT"
    echo "WARNING: no node-local scratch; using $SCRATCH_ROOT (shared storage, slower region_to_gene)" >&2
fi
export TMPDIR="$SCRATCH_ROOT/scenicplus.${SLURM_JOB_ID:-$$}"
mkdir -p "$TMPDIR" "$TMPDIR/numba" "$TMPDIR/mpl"
export TMP="$TMPDIR" TEMP="$TMPDIR" JOBLIB_TEMP_FOLDER="$TMPDIR"
export NUMBA_CACHE_DIR="$TMPDIR/numba" MPLCONFIGDIR="$TMPDIR/mpl"
# the job's OWN temp dir only (pattern-checked), as in build 1
trap 'if [[ "$TMPDIR" == *"/scenicplus."* && -d "$TMPDIR" ]]; then du -sh "$TMPDIR"; rm -rf "$TMPDIR"; fi' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
echo "TMPDIR    : $TMPDIR"

RP=("$B2_CODE/03_pipeline/run_pipeline.sh" --config "$CFG" --cores "$CORES")
case "$STAGE" in
    dryrun)
        "${RP[@]}" -n 2>&1 | tee "$SDIR/snakemake_dryrun.log"
        DRC=${PIPESTATUS[0]}
        python "$B2_CODE/03_pipeline/check_g6.py" --config "$CFG" --dryrun-log "$SDIR/snakemake_dryrun.log" \
            --dar-summary "$RUN_DIR/$D_DAR/$DAR_FAMILY.summary.json" --dar-family "$DAR_FAMILY" \
            --expect-dar "$EXPECT_DAR_GROUPS" \
            --topic-expected "$RUN_DIR/$D_TOPICS/binarize/expected_beds.txt" --topic-family "$TOPIC_FAMILY" \
            | tee "$SDIR/G6.txt"
        GRC=${PIPESTATUS[0]}
        [[ $DRC -ne 0 ]] && GRC=1
        # The marker later stages read ($JOBS/G6_RESULT.txt) is written only when G6 passed
        # and is never overwritten; every attempt keeps its own copy in $SDIR/G6.txt.
        if [[ $GRC -eq 0 && ! -e "$JOBS/G6_RESULT.txt" ]]; then cp "$SDIR/G6.txt" "$JOBS/G6_RESULT.txt"; fi
        echo "snakemake -n exit $DRC; G6 exit $GRC"
        b2_finish "$GRC" ;;
    ctx)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        [[ "$CORES" == "$CTX_CPUS" ]] || b2_die "ctx must run at --cpus-per-task=$CTX_CPUS (got $CORES) -- build-1 OOM lesson"
        "${RP[@]}" --target ctx_results.hdf5 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
    main)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        [[ -f "$WD/ctx_results.hdf5" ]] || b2_die "run the ctx stage first (ctx_results.hdf5 missing)"
        "${RP[@]}" --target eRegulon_direct.tsv --target eRegulons_extended.tsv 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
    aucell)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        [[ "$CORES" == "$AUCELL_CPUS" ]] || b2_die "aucell must run at --cpus-per-task=$AUCELL_CPUS (got $CORES) -- fork lesson"
        "${RP[@]}" --target AUCell_direct.h5mu --target AUCell_extended.h5mu 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
    final)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        for f in AUCell_direct.h5mu AUCell_extended.h5mu; do [[ -f "$WD/$f" ]] || b2_die "run the aucell stage first ($f missing)"; done
        "${RP[@]}" 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
esac
echo "stage $STAGE exit $RC.  sacct -j ${SLURM_JOB_ID:-<id>} --units=G --format=JobID%-16,JobName%-14,State,Elapsed,ReqMem,MaxRSS,AllocCPUS"
b2_finish "$RC"
