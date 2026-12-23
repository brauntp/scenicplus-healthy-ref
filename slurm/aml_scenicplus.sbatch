#!/usr/bin/env bash
# =============================================================================
# SCENIC+ for the AML build -- ONE ARM per submission (A8, A10; Ted 2026-12-22)
# =============================================================================
# Separate from the healthy slurm/scenicplus.sbatch, which is untouched.
#
#   sbatch ... aml_scenicplus.sbatch <arm> <stage>
#
# ARMS (A6 roles, fixed before any enrichment existed; both run -- Ted 2026-12-22)
#   discovery   the custom database built on our own 565,842 peaks: every region
#               assessable, 3,730 motifs.
#   comparison  the SAME prebuilt SCREEN database and pin healthy build 2 ran on,
#               which is what makes the healthy comparison direct. It represents
#               72.78% of our peaks, so its per-region output MUST be read against
#               the healthy_arm flag -- hence the gate on the ctx stage below.
# Each arm has its own workdir, config, G6 marker and log folder. Neither can
# overwrite the other. The two arms' eRegulons are NOT comparable WITH EACH OTHER:
# different motif collections and different assessable regions.
#
# STAGES, the healthy split unchanged (build 1 proved the DAG cannot run at one width)
#   config  render <arm workdir>/config.yaml and stage the pinned annotation
#   dryrun  snakemake -n + gate G6 (exactly the 159 approved BEDs, prepare_GEX_ACC
#           absent, guard paths absent) -> <arm jobs>/G6_RESULT.txt
#   ctx     motif_enrichment_cistarget alone, at --cpus-per-task=CTX_CPUS
#   main    through the eRegulon tables, full width
#   aucell  AUCell_direct + AUCell_extended, at --cpus-per-task=AUCELL_CPUS (fork lesson)
#   final   the remaining DAG (scplus_mudata), full width
#   export  peak-gene links with nearest-TSS-of-any-gene -> 06_report/links_<arm>
#
# Submit FROM RUN_DIR. Resources are PROPOSALS Ted confirms at each paste block;
# healthy's MEASURED figures are a FLOOR here, not an estimate -- this cohort is
# 37,903 metacells x 565,842 peaks against healthy's 24,108 x 379,552, and the two
# arms differ by 5.4x in database size (6.5 GB custom, 35 GB prebuilt), so they do
# not have the same memory profile. Size from 03_pipeline/size_cistarget_memory.py
# and probe_region_to_gene_memory.py before the expensive stages.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   A=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml
#   sbatch --cpus-per-task=2 --mem=16G --time=00:30:00 --export=ALL,B2_CODE=$A,B2_ENV=$A/config/aml.env $A/slurm/aml_scenicplus.sbatch discovery config
# =============================================================================
# MEASURED RESOURCES, this build, both arms (2026-12-22/23). Healthy's figures
# were wrong in BOTH directions, so these are what to submit, not those.
#
#   stage    cpus  --mem  elapsed D / C      MaxRSS D / C      jobs D / C
#   config     2    16G   17 s / 47 s        under 0.1 G       11811022 / 11811023
#   dryrun     2    16G   1m24 / 1m22        0.32 G / 0.32 G   11814309 / 11814310
#   ctx        2   128G   23m18 / 58m47      5.78 G / 17.24 G  11814425 / 11814426
#   main      16   192G   6h58 / 8h43        168.7 G / 170.6 G 11821073 / 11821074
#   aucell     1   192G   1h09 / 1h20        167.1 G / 170.5 G 11827646 / 11827647
#   final     16   192G   3m18 / 3m12        84.1 G / 84.3 G   11827871 / 11827872
#   export     2    64G   33 s / 32 s        under 0.1 G       11827883 / 11827884
#
# D = discovery (custom database), C = comparison (prebuilt). sacct polls, so the
# sub-minute MaxRSS figures mean "small", not a measured peak.
#
# main, aucell and final sit at 167-171 G against the 192 G default: an 11% margin
# that has held four times. The comparison arm is the heavier of the two at every
# stage, as the prebuilt database carries more motifs and TFs.
#
# dryrun was OOM-killed twice BEFORE commit 70026f1 -- at 16 G (11811146, 11811147)
# and at 96 G (11812750, 11812751, peaking 67.7 and 81.9 G) -- because
# run_pipeline.sh validated the 83 G paired MuData by reading it whole. That
# validator now streams, which is why the stage costs 0.32 G today. If a future
# dryrun wants tens of gigabytes again, suspect that read has come back.
#
#SBATCH --job-name=aml_scenicplus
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
ARM="${1:-}"
STAGE="${2:-}"
case "$STAGE" in config|dryrun|ctx|main|aucell|final|export) ;;
    *) echo "usage: sbatch aml_scenicplus.sbatch <arm> config|dryrun|ctx|main|aucell|final|export" >&2; exit 2 ;;
esac
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init "aml_scenicplus-$ARM-$STAGE"
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

# --- which arm, and everything that follows from it --------------------------
known=0; for a in $SCPLUS_ARMS; do [[ "$a" == "$ARM" ]] && known=1; done
(( known )) || b2_die "unknown arm '$ARM'; SCPLUS_ARMS is '$SCPLUS_ARMS'"
U="$(echo "$ARM" | tr '[:lower:]' '[:upper:]')"
armval() {   # armval KEY -- the arm's value of SCPLUS_ARM_KEY (both filled in), or stop
    # TWO lines, not one: `local a=X b=${!a}` expands every word BEFORE the
    # builtin assigns, so the indirect read sees an EMPTY name and bash dies
    # with "invalid indirect expansion" -- for every arm, not just a bad one.
    local n="SCPLUS_${U}_$1"
    local v="${!n:-}"
    [[ -n "$v" ]] || b2_die "$n is empty in $B2_ENV"
    printf '%s' "$v"
}
ARM_DIR="$(armval DIR)" || exit 1
DB_DIR="$(armval DB_DIR)" || exit 1
DB_PREFIX_ARM="$(armval DB_PREFIX)" || exit 1
DB_SHA="$(armval RANKINGS_SHA256)" || exit 1
DB_BYTES="$(armval RANKINGS_BYTES)" || exit 1
WD="$RUN_DIR/$ARM_DIR"
JOBS="$RUN_DIR/${ARM_DIR}_jobs"
CFG="$WD/config.yaml"
SDIR="$JOBS/${STAGE}-${SLURM_JOB_ID:-local$$}"
CORES="${SLURM_CPUS_PER_TASK:-1}"
RANKINGS="$DB_DIR/$DB_PREFIX_ARM.regions_vs_motifs.rankings.feather"
echo "arm       : $ARM  ($DB_PREFIX_ARM in $DB_DIR)"
echo "workdir   : $WD"

# ---------------------------------------------------------------------- config
if [[ "$STAGE" == config ]]; then
    b2_require_gate "$RUN_DIR/$D_ANNOT/G3_RESULT.txt" "G3 PASS"
    [[ -f "$RUN_DIR/$PAIRED_H5MU" ]] || b2_die "paired object missing: $RUN_DIR/$PAIRED_H5MU"
    [[ -d "$RUN_DIR/$REGION_SET_FOLDER" ]] || b2_die "region_set_folder missing: $RUN_DIR/$REGION_SET_FOLDER"
    # the 159 approved BEDs must already be there; G6 checks them exactly, but a
    # config rendered against a half-built region set folder wastes a dry run
    for F in $REGION_ARM_FAMILIES; do
        [[ -d "$RUN_DIR/$REGION_SET_FOLDER/$F" ]] || b2_die "region-set family missing: $F"
    done
    # EVERY pin is verified BEFORE a single directory is made. The other order
    # was shipped once and the tests caught it: a run that refused on a bad hash
    # still left 05_scenicplus_<arm>/ behind, so the next attempt died on
    # "output exists" and the real complaint scrolled away.
    b2_sha256_check "$GENOME_ANNOTATION_TSV" "$GENOME_ANNOTATION_SHA256"
    b2_sha256_check "$CHROMSIZES_TSV" "$CHROMSIZES_SHA256"
    # the arm's database is pinned exactly as every other input is. The byte size
    # is checked too: a truncated 6.5 GB feather can still carry the right name.
    b2_sha256_check "$RANKINGS" "$DB_SHA"
    got_bytes="$(wc -c < "$RANKINGS" | tr -d ' ')"
    [[ "$got_bytes" == "$DB_BYTES" ]] || b2_die "$RANKINGS is $got_bytes bytes, pinned at $DB_BYTES"
    [[ -f "$DB_DIR/$DB_PREFIX_ARM.regions_vs_motifs.scores.feather" ]] || \
        b2_die "DEM scores feather missing beside the rankings: $DB_DIR/$DB_PREFIX_ARM.regions_vs_motifs.scores.feather"
    # both arms share one motif-to-TF annotation, so every TF assignment in either
    # arm rests on this file: pin it.
    b2_sha256_check "$MOTIF_ANNOTATIONS_TBL" "$MOTIF_ANNOTATIONS_SHA256"

    b2_fresh_dir "$WD"
    mkdir -p "$JOBS"; b2_fresh_dir "$SDIR"
    cp -p "$GENOME_ANNOTATION_TSV" "$WD/genome_annotation.tsv" && cp -p "$CHROMSIZES_TSV" "$WD/chromsizes.tsv" \
        || b2_die "cannot stage the genome annotation"
    b2_sha256_check "$WD/genome_annotation.tsv" "$GENOME_ANNOTATION_SHA256"
    b2_sha256_check "$WD/chromsizes.tsv" "$CHROMSIZES_SHA256"
    b2_clean_env "$SCPLUS_ENV"
    b2_activate "$SCPLUS_ENV"
    b2_env_record "$SDIR"
    TMPDIR="$SDIR" bash "$B2_CODE/03_pipeline/make_config.sh" --out "$CFG" \
        --db-dir "$DB_DIR" --db-prefix "$DB_PREFIX_ARM" \
        --motif-annotations "$MOTIF_ANNOTATIONS_TBL" 2>&1 | tee "$SDIR/make_config.log"
    RC=${PIPESTATUS[0]}
    if [[ $RC -eq 0 ]]; then
        # the rendered config must name THIS arm's database and nothing else
        grep -q "ctx_db_fname: \"$RANKINGS\"" "$CFG" || { echo "config does not name $RANKINGS" >&2; RC=5; }
        for other in $SCPLUS_ARMS; do
            [[ "$other" == "$ARM" ]] && continue
            o="SCPLUS_$(echo "$other" | tr '[:lower:]' '[:upper:]')_DB_PREFIX"
            if grep -q "${!o}" "$CFG"; then echo "config names the OTHER arm's database (${!o})" >&2; RC=5; fi
        done
        diff "$B2_CODE/03_pipeline/config.template.yaml" "$CFG" > "$SDIR/config_vs_template.diff"
        echo "config vs template: $(grep -c '^>' "$SDIR/config_vs_template.diff") rendered line(s)"
        sha256sum "$CFG" > "$SDIR/config.sha256"
    fi
    b2_finish "$RC"
fi

# ---------------------------------------------------------------- other stages
[[ -f "$CFG" ]] || b2_die "config not found: $CFG (run '$ARM config' first)"
mkdir -p "$JOBS"; b2_fresh_dir "$SDIR"
b2_clean_env "$SCPLUS_ENV"
b2_activate "$SCPLUS_ENV"
b2_env_record "$SDIR"
command -v scenicplus >/dev/null || b2_die "'scenicplus' not on PATH in $SCPLUS_ENV"

if [[ "$STAGE" == export ]]; then
    ADJ="$WD/region_to_gene_adj.tsv"
    [[ -f "$ADJ" ]] || b2_die "region_to_gene adjacency missing: $ADJ"
    OUT="$RUN_DIR/$D_REPORT/links_$ARM"
    mkdir -p "$RUN_DIR/$D_REPORT"; b2_fresh_dir "$OUT"
    python "$B2_CODE/05_report/export_peak_gene_links.py" --adj "$ADJ" --out-dir "$OUT" \
        --genome-annotation "$WD/genome_annotation.tsv" \
        --min-abs-rho 0 --top-n-per-gene 0 2>&1 | tee "$SDIR/export.log"
    b2_finish "${PIPESTATUS[0]}"
fi

SCRATCH_ROOT=""
for cand in "/scratch/${SLURM_JOB_ID:-}" "/lscratch/${SLURM_JOB_ID:-}" "/local/${USER:-}" "${TMPDIR:-}"; do
    if [[ -n "$cand" && -d "$cand" && -w "$cand" ]]; then SCRATCH_ROOT="$cand"; break; fi
done
if [[ -z "$SCRATCH_ROOT" ]]; then
    SCRATCH_ROOT="$RUN_DIR/.scratch"; mkdir -p "$SCRATCH_ROOT"
    echo "WARNING: no node-local scratch; using $SCRATCH_ROOT (shared storage, slower region_to_gene)" >&2
fi
export TMPDIR="$SCRATCH_ROOT/scenicplus.$ARM.${SLURM_JOB_ID:-$$}"
mkdir -p "$TMPDIR" "$TMPDIR/numba" "$TMPDIR/mpl"
export TMP="$TMPDIR" TEMP="$TMPDIR" JOBLIB_TEMP_FOLDER="$TMPDIR"
export NUMBA_CACHE_DIR="$TMPDIR/numba" MPLCONFIGDIR="$TMPDIR/mpl"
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
        if [[ $GRC -eq 0 && ! -e "$JOBS/G6_RESULT.txt" ]]; then cp "$SDIR/G6.txt" "$JOBS/G6_RESULT.txt"; fi
        echo "snakemake -n exit $DRC; G6 exit $GRC"
        b2_finish "$GRC" ;;
    ctx)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        # The comparison arm cannot see 27% of our peaks, so its enrichment output
        # is unreadable without the per-region healthy_arm flag. Enforce it here,
        # where enrichment is first produced, rather than rely on remembering.
        if [[ "$ARM" == comparison ]]; then
            b2_require_gate "$RUN_DIR/$D_REGION_ARM/REGION_ARM_RESULT.txt" "REGION ARM COVERAGE REPORTED"
        fi
        [[ "$CORES" == "$CTX_CPUS" ]] || b2_die "ctx must run at --cpus-per-task=$CTX_CPUS (got $CORES) -- build-1 OOM lesson"
        "${RP[@]}" --target ctx_results.hdf5 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
    main)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        [[ -f "$WD/ctx_results.hdf5" ]] || b2_die "run '$ARM ctx' first (ctx_results.hdf5 missing)"
        "${RP[@]}" --target eRegulon_direct.tsv --target eRegulons_extended.tsv 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
    aucell)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        [[ "$CORES" == "$AUCELL_CPUS" ]] || b2_die "aucell must run at --cpus-per-task=$AUCELL_CPUS (got $CORES) -- fork lesson"
        "${RP[@]}" --target AUCell_direct.h5mu --target AUCell_extended.h5mu 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
    final)
        b2_require_gate "$JOBS/G6_RESULT.txt" "GATE G6 PASS"
        for f in AUCell_direct.h5mu AUCell_extended.h5mu; do [[ -f "$WD/$f" ]] || b2_die "run '$ARM aucell' first ($f missing)"; done
        "${RP[@]}" 2>&1 | tee "$SDIR/run.log"; RC=${PIPESTATUS[0]} ;;
esac
echo "arm $ARM stage $STAGE exit $RC.  sacct -j ${SLURM_JOB_ID:-<id>} --units=G --format=JobID%-16,JobName%-14,State,Elapsed,ReqMem,MaxRSS,AllocCPUS"
b2_finish "$RC"
