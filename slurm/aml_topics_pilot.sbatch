#!/usr/bin/env bash
# =============================================================================
# AML topic-model TIMING AND HEAP PILOT (A7) -- a 4-task array
# =============================================================================
# Separate from the healthy slurm/topics_pilot.sbatch, which is untouched.
#
# WHAT THIS MEASURES, AND WHY IT IS AN ARRAY
# ------------------------------------------
# The healthy pilot ran ONE configuration and reported seconds/iteration as
# train-topics wall / n_iter. That number is an upper bound and a bad one: the
# wall includes JVM start, corpus load and the state write, which are FIXED, and
# at 20 iterations they dominate. Healthy's pilot read 121.61 s/iter at K=50;
# its own 500-iteration run (array job 11615003) implies 29.71 s/iter marginal
# plus 1,838 s fixed -- the pilot overstated the marginal cost by 4.1x. Carried
# into AML that error is the difference between a grid that fits the 36 h cap
# and a grid we would have cut for no reason.
#
# One iteration count cannot separate fixed from marginal, so this runs several:
#   TOPIC_PILOT_MATRIX = K:iterations:threads, one entry per array task.
#   two tasks at the same K and threads, different iteration counts -> subtract
#   two tasks at the same K and iterations, different threads    -> thread effect
#   one task at the grid's largest K                             -> heap ceiling
# The matrix and the reasoning behind each entry are in config/aml.env.
#
# THE A3 SET
# ----------
# A7 says topics run on the A3 set. run_cistopic.py now takes
# --exclude-obs-values, and this job passes EXCLUDE_SPECIMENS with
# --expect-cells EXPECT_ATAC_CELLS_IN_SCOPE and --expect-cells-in-file
# EXPECT_ATAC_CELLS, so a wrong input file and a wrong exclusion fail with
# different messages. Without the exclusion the model would train on all
# EXPECT_ATAC_CELLS cells, post-treatment specimens included, and nothing would
# fail -- the only sign would be a cell count nobody was reading.
#
# Each task writes ONE fresh directory $RUN_DIR/$D_TOPICS/pilot/<K>_<iter>_<thr>/
# with the same contents the healthy pilot wrote (pilot_summary.txt first line
# 'TOPIC PILOT DONE' or 'TOPIC PILOT FAILED rc=N', lda_manifest.tsv,
# mallet_commands.log, time_v.txt, rss_kb_samples.txt, mallet_gc_PID.log,
# models/, run_cistopic.log, conda_list_explicit.txt, pip_freeze.txt,
# provenance.txt).
#
# HEAP: TOPIC_MALLET_MEMORY is what this pilot MEASURES and is deliberately
# empty in the config, so the job runs at TOPIC_PILOT_MALLET_MEMORY instead.
# It must come from the config, never --export: b2_init sources the config AFTER
# the environment, so an env override is read and then silently overwritten.
#
# All tasks are allocated --cpus-per-task=32 and the per-task thread count is
# passed to MALLET; a 16-thread task simply leaves 16 cores idle. Idle cores do
# not change MALLET's timing, and keeping one node shape across tasks keeps the
# 16-vs-32 comparison honest.
#
# Usage (resources are PROPOSALS; Ted confirms at submit):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --array=0-3 --cpus-per-task=32 --mem=320G --time=08:00:00 \
#     --export=ALL,B2_CODE=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml,\
# B2_ENV=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml/config/aml.env \
#     /home/groups/MaxsonLab/braun/analysis/scenicplus-aml/slurm/aml_topics_pilot.sbatch
# Optional at submit: TOPIC_SCRATCH_ROOT=/path/to/node/scratch
# =============================================================================
#SBATCH --job-name=aml_topics_pilot
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=320G
#SBATCH --time=08:00:00
#SBATCH --array=0-3
#SBATCH --output=jobs/%x-%A_%a.out
#SBATCH --error=jobs/%x-%A_%a.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_topics_pilot
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

# --- guard path = config.template.yaml cisTopic_obj_fname rendered with ABS_PATH=RUN_DIR ---
TPL="$B2_CODE/03_pipeline/config.template.yaml"
n_tpl=$(grep -cE '^[[:space:]]*cisTopic_obj_fname:' "$TPL")
[[ "$n_tpl" -eq 1 ]] || b2_die "expected exactly one cisTopic_obj_fname line in $TPL, found $n_tpl"
tpl_val="$(grep -E '^[[:space:]]*cisTopic_obj_fname:' "$TPL" | sed -E 's/^[^:]*:[[:space:]]*"?([^"]*)"?.*$/\1/')"
[[ "$tpl_val" == *"ABS_PATH>/$CISTOPIC_OBJ_GUARD_REL" ]] || \
    b2_die "template cisTopic_obj_fname '$tpl_val' disagrees with CISTOPIC_OBJ_GUARD_REL=$CISTOPIC_OBJ_GUARD_REL"
GUARD="$RUN_DIR/$CISTOPIC_OBJ_GUARD_REL"
[[ -e "$GUARD" || -L "$GUARD" ]] && b2_die "GUARD: $GUARD exists -- it must stay absent (RUNBOOK 'The absent cisTopic object is a safety guard')"
echo "guard     : $GUARD (absent)"

# --- this task's K / iterations / threads from TOPIC_PILOT_MATRIX ------------
TASK="${SLURM_ARRAY_TASK_ID:-0}"
read -ra PILOT_CFGS <<< "$TOPIC_PILOT_MATRIX"
(( ${#PILOT_CFGS[@]} > 0 )) || b2_die "TOPIC_PILOT_MATRIX is empty"
(( TASK < ${#PILOT_CFGS[@]} )) || b2_die \
    "array task $TASK but TOPIC_PILOT_MATRIX has only ${#PILOT_CFGS[@]} entries; submit --array=0-$(( ${#PILOT_CFGS[@]} - 1 ))"
IFS=: read -r PK PI PTHR <<< "${PILOT_CFGS[$TASK]}"
for v in PK PI PTHR; do
    [[ "${!v}" =~ ^[0-9]+$ ]] || b2_die "TOPIC_PILOT_MATRIX entry '${PILOT_CFGS[$TASK]}' is not K:iterations:threads"
done
TAG="K${PK}_i${PI}_t${PTHR}"
echo "task      : $TASK of ${#PILOT_CFGS[@]} -- K=$PK, $PI iterations, $PTHR MALLET threads ($TAG)"

# --- LDA booleans from build2.env -> explicit flags ---
case "$TOPIC_ALPHA_BY_TOPIC" in True) ALPHA_FLAG=--alpha-by-topic ;; False) ALPHA_FLAG=--no-alpha-by-topic ;;
    *) b2_die "TOPIC_ALPHA_BY_TOPIC must be True/False, got '$TOPIC_ALPHA_BY_TOPIC'" ;; esac
case "$TOPIC_ETA_BY_TOPIC" in True) ETA_FLAG=--eta-by-topic ;; False) ETA_FLAG=--no-eta-by-topic ;;
    *) b2_die "TOPIC_ETA_BY_TOPIC must be True/False, got '$TOPIC_ETA_BY_TOPIC'" ;; esac

# --- memory sanity: MALLET heap + python headroom must fit the allocation ---
# TOPIC_MALLET_MEMORY is the OPEN value this pilot exists to measure; it must
# stay empty here, or the pilot would be reading the answer it is computing.
[[ -z "${TOPIC_MALLET_MEMORY:-}" ]] || b2_die \
    "TOPIC_MALLET_MEMORY is set to '$TOPIC_MALLET_MEMORY'; the pilot measures it and must not read it"
mm="$TOPIC_PILOT_MALLET_MEMORY"
[[ "$mm" =~ ^[0-9]+[Gg]$ ]] || b2_die "TOPIC_PILOT_MALLET_MEMORY must look like 96G, got '$mm'"
mm_gb="${mm%[Gg]}"
if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
    alloc_gb=$(( SLURM_MEM_PER_NODE / 1024 ))
    (( mm_gb + TOPIC_PY_RESERVE_GB <= alloc_gb )) || \
        b2_die "MALLET heap ${mm_gb}G + python reserve ${TOPIC_PY_RESERVE_GB}G > --mem ${alloc_gb}G"
    echo "memory    : --mem ${alloc_gb}G >= MALLET ${mm_gb}G + python reserve ${TOPIC_PY_RESERVE_GB}G"
else
    echo "memory    : SLURM_MEM_PER_NODE unset (not a SLURM job?) -- heap check skipped"
fi
NCPU="$PTHR"   # MALLET threads come from the matrix, not the allocation
ALLOC_CPU="${SLURM_CPUS_PER_TASK:-?}"

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
OUT="$RUN_DIR/$D_TOPICS/pilot/$TAG"
b2_fresh_dir "$OUT"
b2_clean_env "$SCPLUS_ENV"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
MALLET_BIN="$SCPLUS_ENV/bin/mallet"
[[ -x "$MALLET_BIN" ]] || b2_die "no executable mallet at $MALLET_BIN"
[[ "$(command -v java || true)" == "$SCPLUS_ENV/bin/java" ]] || b2_die "java resolves to '$(command -v java || echo none)', not $SCPLUS_ENV/bin/java"

# --- node-local scratch for the MALLET corpus (TRAP 2); never RUN_DIR, never the repo ---
SCR_ROOT=""
run_real="$(cd "$RUN_DIR" && pwd -P)"
for cand in "${TOPIC_SCRATCH_ROOT:-}" "/mnt/scratch" "/scratch/${SLURM_JOB_ID:-}" "/lscratch/${SLURM_JOB_ID:-}" "/local/${USER:-}" "${TMPDIR:-}"; do
    [[ -n "$cand" && -d "$cand" && -w "$cand" ]] || continue
    case "$cand" in /tmp|/tmp/|/var/tmp|/var/tmp/) continue ;; esac
    real="$(cd "$cand" && pwd -P)"
    case "$real/" in "$run_real/"*|"$B2_CODE/"*) continue ;; esac
    SCR_ROOT="$cand"; break
done
[[ -n "$SCR_ROOT" ]] || b2_die "no node-local scratch found; resubmit with --export=ALL,TOPIC_SCRATCH_ROOT=/a/node-local/dir"
free_gb=$(df -Pk "$SCR_ROOT" | awk 'NR==2 {printf "%d", $4/1048576}')
(( free_gb >= TOPIC_SCRATCH_MIN_GB )) || b2_die "scratch $SCR_ROOT has ${free_gb} GB free < TOPIC_SCRATCH_MIN_GB=$TOPIC_SCRATCH_MIN_GB"
SCR="$SCR_ROOT/amltopics.${SLURM_JOB_ID:-$$}"
mkdir "$SCR" || b2_die "cannot create a NEW scratch dir $SCR"
mkdir "$SCR/mpl"
export TMPDIR="$SCR" TMP="$SCR" TEMP="$SCR" MPLCONFIGDIR="$SCR/mpl"
echo "scratch   : $SCR (${free_gb} GB free on $SCR_ROOT)"

SAMPLER=""
cleanup() {
    [[ -n "$SAMPLER" ]] && kill "$SAMPLER" 2>/dev/null
    if [[ "${TOPIC_KEEP_SCRATCH:-0}" == "1" ]]; then
        echo "scratch kept (TOPIC_KEEP_SCRATCH=1): $SCR"
    elif [[ "$SCR" == */amltopics.* && -d "$SCR" ]]; then
        du -sh "$SCR" 2>/dev/null; rm -rf "$SCR"        # this job's own scratch dir only
    fi
}
trap cleanup EXIT

rss_sampler() {      # sum RSS (kB) of this job's process group: python + java together
    local pg; pg="$(ps -o pgid= -p $$ | tr -d ' ')"
    while :; do ps -eo pgid=,rss= | awk -v g="$pg" '$1==g {s+=$2} END {print s+0}' >> "$1"; sleep 15; done
}
rss_sampler "$OUT/rss_kb_samples.txt" &
SAMPLER=$!

TIMECMD=()
if /usr/bin/time -v true >/dev/null 2>&1; then TIMECMD=(/usr/bin/time -v -o "$OUT/time_v.txt"); fi

EXCL_CSV="$(echo "$EXCLUDE_SPECIMENS" | tr -s ' ' ',' | sed 's/^,//; s/,$//')"
[[ -n "$EXCL_CSV" ]] || b2_die "EXCLUDE_SPECIMENS is empty; A3 excludes two specimens"
echo "A3        : excluding $SPECIMEN_KEY in $EXCL_CSV; expecting $EXPECT_ATAC_CELLS_IN_SCOPE of $EXPECT_ATAC_CELLS cells in scope"
echo "=== pilot $TAG: K=$PK, $PI iterations, $NCPU MALLET threads (alloc $ALLOC_CPU) ==="
${TIMECMD[@]+"${TIMECMD[@]}"} python "$B2_CODE/01_cistopic/run_cistopic.py" --stage lda \
    --h5ad "$ATAC_H5AD" --expect-cells "$EXPECT_ATAC_CELLS_IN_SCOPE" \
    --expect-cells-in-file "$EXPECT_ATAC_CELLS" --expect-regions "$EXPECT_ATAC_PEAKS" \
    --exclude-obs-values "$SPECIMEN_KEY=$EXCL_CSV" \
    --out-dir "$OUT" --save-path "$OUT/models" \
    --n-topics "$PK" --n-iter "$PI" --random-state "$TOPIC_SEED" \
    --alpha "$TOPIC_ALPHA" "$ALPHA_FLAG" --eta "$TOPIC_ETA" "$ETA_FLAG" \
    --n-cpu "$NCPU" --mallet-path "$MALLET_BIN" --mallet-memory "$mm" \
    --tmp-path "$SCR/mallet" --mallet-log "$OUT/mallet_commands.log" \
    --jvm-gc-log "$OUT/mallet_gc_%p.log" \
    --guard-path "$GUARD" --skip-impute --skip-dars --no-object-pickle \
    2>&1 | tee "$OUT/run_cistopic.log"
RC=${PIPESTATUS[0]}
kill "$SAMPLER" 2>/dev/null; wait "$SAMPLER" 2>/dev/null; SAMPLER=""

# --- summary Ted reads -------------------------------------------------------
# JVM heap (TRAP 1b): requested, launcher's own -Xmx, effective MaxHeapSize (probe),
# whether MALLET's JVMs picked up _JAVA_OPTIONS, and heap in use after GC (-Xlog:gc)
HEAP_EFF=$(awk -F'\t' '$1=="mallet_effective_max_heap_bytes" {print $2}' "$OUT/lda_manifest.tsv" 2>/dev/null)
HEAP_LX=$(awk -F'\t' '$1=="mallet_launcher_xmx" {print $2}' "$OUT/lda_manifest.tsv" 2>/dev/null)
HEAP_JO=$(awk -F'\t' '$1=="_JAVA_OPTIONS" {print $2}' "$OUT/lda_manifest.tsv" 2>/dev/null)
PICKED=$(grep -c "Picked up _JAVA_OPTIONS" "$OUT/mallet_commands.log" 2>/dev/null)
GC_MAX=$(cat "$OUT"/mallet_gc_*.log 2>/dev/null | awk '{ while (match($0, /->[0-9]+M\(/)) { v = substr($0, RSTART + 2, RLENGTH - 4) + 0; if (v > m) m = v; $0 = substr($0, RSTART + RLENGTH) } } END { if (m) print m }')
GC_CAP=$(cat "$OUT"/mallet_gc_*.log 2>/dev/null | awk '{ while (match($0, /M\([0-9]+M\)/)) { v = substr($0, RSTART + 2, RLENGTH - 4) + 0; if (v > m) m = v; $0 = substr($0, RSTART + RLENGTH) } } END { if (m) print m }')
mget() { awk -F'\t' -v k="$1" '$1==k {print $2; exit}' "$OUT/lda_manifest.tsv" 2>/dev/null; }
mpat() { awk -F'\t' -v p="$1" '$1 ~ p {print $2; exit}' "$OUT/lda_manifest.tsv" 2>/dev/null; }
IMP=$(mpat '^mallet_cmd[0-9]+_import-file_s$'); TRN=$(mpat '^mallet_cmd[0-9]+_train-topics_s$')
LDA=$(mget t_lda_all_models_s); RD=$(mget t_read_h5ad_s); OBJ=$(mget t_create_object_s)
TOT=$(mpat '^mallet_cmd[0-9]+_train-topics_total_time$')
GT_RSS=$(awk -F': ' '/Maximum resident set size/ {print $2}' "$OUT/time_v.txt" 2>/dev/null)
GT_WALL=$(awk -F': ' '/Elapsed \(wall clock\)/ {print $2}' "$OUT/time_v.txt" 2>/dev/null)
PG_MAX=$(sort -n "$OUT/rss_kb_samples.txt" 2>/dev/null | tail -1)
[[ "${PG_MAX:-0}" == "0" ]] && PG_MAX="n/a (no samples: ps unavailable?)"
SCR_SIZES=$(cd "$SCR/mallet" 2>/dev/null && du -sk -- * 2>/dev/null | awk '{printf "%s=%.2fGB ", $2, $1/1048576}')
{
    if [[ $RC -eq 0 ]]; then echo "TOPIC PILOT DONE"; else echo "TOPIC PILOT FAILED rc=$RC"; fi
    echo "S6b-2 timing pilot -- job ${SLURM_JOB_ID:-nojob} on $(hostname), $NCPU CPUs, --mem ${SLURM_MEM_PER_NODE:-unset} MB"
    echo "input      : $ATAC_H5AD ($(mget n_cells) cells IN SCOPE of $(mget n_cells_in_file) in the file, $(mget n_cells_excluded) excluded [$(mget exclude_obs_values)] x $(mget n_regions) peaks, nnz $(mget nnz_binary); filters: $(mget filters))"
    echo "model      : K=$PK, n_iter=$PI, alpha=$TOPIC_ALPHA by_topic=$TOPIC_ALPHA_BY_TOPIC, eta=$TOPIC_ETA by_topic=$TOPIC_ETA_BY_TOPIC, seed=$TOPIC_SEED, MALLET threads=$NCPU (alloc $ALLOC_CPU), heap requested $mm"
    echo "time (s)   : read h5ad ${RD:-?} | build object ${OBJ:-?} | MALLET import-file ${IMP:-?} | MALLET train-topics ${TRN:-?} | all of run_cgs_models_mallet ${LDA:-?}"
    if [[ -n "$TRN" && -n "$IMP" && -n "$LDA" ]]; then
        awk -v trn="$TRN" -v imp="$IMP" -v lda="$LDA" -v it="$PI" -v full="$TOPIC_N_ITER" 'BEGIN {
            spi = trn / it; post = lda - imp - trn;
            printf "train-topics: %.1f s over %d iterations -- the number to FIT, not to divide\n", trn, it;
            printf "naive s/iter: %.2f  (train wall / %d). DO NOT PROJECT FROM THIS. It folds the\n", spi, it;
            printf "              FIXED cost of train-topics (JVM start, corpus load, state write)\n";
            printf "              into every iteration. On the healthy build the same arithmetic read\n";
            printf "              121.61 s/iter at K=50 where the 500-iteration run implies 29.71\n";
            printf "              marginal + 1838 s fixed: 4.1x over. Solve fixed and marginal from\n";
            printf "              the two tasks that share K and threads and differ in iterations,\n";
            printf "              then project %d iterations as fixed + %d x marginal.\n", full, full;
            printf "post-proc  : %.0f s (pycisTopic: corpus serialisation, state parse, metrics) = run_cgs_models_mallet - MALLET commands\n", post }'
    fi
    echo "MALLET log : train-topics 'Total time' = ${TOT:-not printed}  (full text: mallet_commands.log)"
    if [[ "$HEAP_EFF" =~ ^[0-9]+$ ]]; then HEAP_EFF_GB=$(awk -v b="$HEAP_EFF" 'BEGIN {printf "%.2f GB", b/1073741824}'); else HEAP_EFF_GB="${HEAP_EFF:-n/a}"; fi
    echo "JVM heap   : requested $mm; launcher's own -Xmx${HEAP_LX:-?}; _JAVA_OPTIONS='${HEAP_JO:-}'; effective MaxHeapSize ${HEAP_EFF_GB} (probe with the launcher's -Xmx); MALLET runs that printed 'Picked up _JAVA_OPTIONS': ${PICKED:-0}"
    echo "heap used  : max heap after GC ${GC_MAX:-n/a} MB, max committed ${GC_CAP:-n/a} MB (mallet_gc_*.log; the live-data figure to size TOPIC_MALLET_MEMORY from)"
    echo "peak RSS   : GNU time max RSS ${GT_RSS:-n/a} kB (largest single process); process-group sum max ${PG_MAX:-n/a} kB (python + java; 15 s samples)"
    echo "wall       : ${GT_WALL:-n/a} (GNU time); also run: sacct -j ${SLURM_JOB_ID:-JOBID} --format=JobID,Elapsed,MaxRSS,TotalCPU"
    echo "scratch    : ${SCR_SIZES:-n/a}"
    echo "guard      : $GUARD $( [[ -e "$GUARD" || -L "$GUARD" ]] && echo PRESENT -- VIOLATION || echo absent )"
} > "$OUT/pilot_summary.txt"
cat "$OUT/pilot_summary.txt"

[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
b2_finish "$RC"
