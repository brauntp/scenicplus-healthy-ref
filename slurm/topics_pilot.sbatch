#!/usr/bin/env bash
# =============================================================================
# Topic-model TIMING PILOT -- BUILD 2 (SPEC_scenicplus_build2 S6b-2)
# =============================================================================
# One MALLET LDA model at TOPIC_PILOT_K (50) topics, TOPIC_PILOT_ITER (20)
# iterations, on the FULL route-B input (all 150,810 cells x all 379,552 peaks,
# binarised, no filters; S6b-1), with the grid's own LDA settings from
# config/build2.env. Purpose: seconds per iteration and peak memory, so the
# array's walltime/--mem can be set and brought to Ted (36 h batch limit).
#
# Writes ONE fresh directory $RUN_DIR/04_topics/pilot/:
#   pilot_summary.txt   <- what Ted reads (first line 'TOPIC PILOT DONE' or
#                          'TOPIC PILOT FAILED rc=N'; the array gates on DONE)
#   lda_manifest.tsv    dims, settings, per-step and per-MALLET-command timings
#   mallet_commands.log MALLET's own output (pycisTopic swallows it; TRAP 12)
#   time_v.txt          GNU /usr/bin/time -v of the python process (if available)
#   rss_kb_samples.txt  process-group RSS sum every 15 s (python + java together)
#   mallet_gc_PID.log   -Xlog:gc of each MALLET JVM (heap in use after every GC)
# MALLET heap: the conda mallet 2.0.8 launcher hard-codes -Xmx1g and ignores
# MALLET_MEMORY, so run_cistopic.py sets _JAVA_OPTIONS=-Xmx$TOPIC_MALLET_MEMORY (applied
# after the launcher's -Xmx), probes the effective MaxHeapSize and stops if it falls
# short; the summary logs requested / launcher / effective heap and heap after GC.
#   models/Topic50.pkl  the 20-iteration model (not used downstream)
#   run_cistopic.log, conda_list_explicit.txt, pip_freeze.txt, provenance.txt
# MALLET corpus/state go to node-local scratch (never RUN_DIR, never the repo);
# that per-job directory is removed at exit unless TOPIC_KEEP_SCRATCH=1.
# The cisTopic object at the SCENIC+ config's cisTopic_obj_fname
# ($RUN_DIR/$CISTOPIC_OBJ_GUARD_REL) must stay ABSENT: checked here before and
# after, and by run_cistopic.py --guard-path.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   sbatch --cpus-per-task=16 --mem=160G --time=12:00:00 \
#       /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/topics_pilot.sbatch
# Optional at submit: --export=ALL,TOPIC_SCRATCH_ROOT=/path/to/node/scratch
# Resources below are PROPOSALS (Ted confirms at submit).
# =============================================================================
#SBATCH --job-name=b2_topics_pilot
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=160G
#SBATCH --time=12:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init topics_pilot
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

# --- LDA booleans from build2.env -> explicit flags ---
case "$TOPIC_ALPHA_BY_TOPIC" in True) ALPHA_FLAG=--alpha-by-topic ;; False) ALPHA_FLAG=--no-alpha-by-topic ;;
    *) b2_die "TOPIC_ALPHA_BY_TOPIC must be True/False, got '$TOPIC_ALPHA_BY_TOPIC'" ;; esac
case "$TOPIC_ETA_BY_TOPIC" in True) ETA_FLAG=--eta-by-topic ;; False) ETA_FLAG=--no-eta-by-topic ;;
    *) b2_die "TOPIC_ETA_BY_TOPIC must be True/False, got '$TOPIC_ETA_BY_TOPIC'" ;; esac

# --- memory sanity: MALLET heap + python headroom must fit the allocation ---
mm="$TOPIC_MALLET_MEMORY"
[[ "$mm" =~ ^[0-9]+[Gg]$ ]] || b2_die "TOPIC_MALLET_MEMORY must look like 64G, got '$mm'"
mm_gb="${mm%[Gg]}"
if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
    alloc_gb=$(( SLURM_MEM_PER_NODE / 1024 ))
    (( mm_gb + TOPIC_PY_RESERVE_GB <= alloc_gb )) || \
        b2_die "MALLET heap ${mm_gb}G + python reserve ${TOPIC_PY_RESERVE_GB}G > --mem ${alloc_gb}G"
    echo "memory    : --mem ${alloc_gb}G >= MALLET ${mm_gb}G + python reserve ${TOPIC_PY_RESERVE_GB}G"
else
    echo "memory    : SLURM_MEM_PER_NODE unset (not a SLURM job?) -- heap check skipped"
fi
NCPU="${SLURM_CPUS_PER_TASK:-1}"

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
OUT="$RUN_DIR/$D_TOPICS/pilot"
b2_fresh_dir "$OUT"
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
SCR="$SCR_ROOT/b2topics.${SLURM_JOB_ID:-$$}"
mkdir "$SCR" || b2_die "cannot create a NEW scratch dir $SCR"
mkdir "$SCR/mpl"
export TMPDIR="$SCR" TMP="$SCR" TEMP="$SCR" MPLCONFIGDIR="$SCR/mpl"
echo "scratch   : $SCR (${free_gb} GB free on $SCR_ROOT)"

SAMPLER=""
cleanup() {
    [[ -n "$SAMPLER" ]] && kill "$SAMPLER" 2>/dev/null
    if [[ "${TOPIC_KEEP_SCRATCH:-0}" == "1" ]]; then
        echo "scratch kept (TOPIC_KEEP_SCRATCH=1): $SCR"
    elif [[ "$SCR" == */b2topics.* && -d "$SCR" ]]; then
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

echo "=== pilot: K=$TOPIC_PILOT_K, $TOPIC_PILOT_ITER iterations, $NCPU MALLET threads ==="
${TIMECMD[@]+"${TIMECMD[@]}"} python "$B2_CODE/01_cistopic/run_cistopic.py" --stage lda \
    --h5ad "$ATAC_H5AD" --expect-cells "$EXPECT_ATAC_CELLS" --expect-regions "$EXPECT_ATAC_PEAKS" \
    --out-dir "$OUT" --save-path "$OUT/models" \
    --n-topics "$TOPIC_PILOT_K" --n-iter "$TOPIC_PILOT_ITER" --random-state "$TOPIC_SEED" \
    --alpha "$TOPIC_ALPHA" "$ALPHA_FLAG" --eta "$TOPIC_ETA" "$ETA_FLAG" \
    --n-cpu "$NCPU" --mallet-path "$MALLET_BIN" --mallet-memory "$TOPIC_MALLET_MEMORY" \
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
    echo "input      : $ATAC_H5AD ($(mget n_cells) cells x $(mget n_regions) peaks, nnz $(mget nnz_binary); filters: $(mget filters))"
    echo "model      : K=$TOPIC_PILOT_K, n_iter=$TOPIC_PILOT_ITER, alpha=$TOPIC_ALPHA by_topic=$TOPIC_ALPHA_BY_TOPIC, eta=$TOPIC_ETA by_topic=$TOPIC_ETA_BY_TOPIC, seed=$TOPIC_SEED, MALLET threads=$NCPU, MALLET_MEMORY=$TOPIC_MALLET_MEMORY"
    echo "time (s)   : read h5ad ${RD:-?} | build object ${OBJ:-?} | MALLET import-file ${IMP:-?} | MALLET train-topics ${TRN:-?} | all of run_cgs_models_mallet ${LDA:-?}"
    if [[ -n "$TRN" && -n "$IMP" && -n "$LDA" ]]; then
        awk -v trn="$TRN" -v imp="$IMP" -v lda="$LDA" -v it="$TOPIC_PILOT_ITER" -v full="$TOPIC_N_ITER" 'BEGIN {
            spi = trn / it; post = lda - imp - trn;
            printf "s/iteration: %.2f  (train-topics wall / %d; includes JVM start, corpus load and state write, so an upper bound)\n", spi, it;
            printf "post-proc  : %.0f s (pycisTopic: corpus serialisation, state parse, metrics) = run_cgs_models_mallet - MALLET commands\n", post;
            printf "projection : %.1f h for ONE model at K=50 and %d iterations (naive: import + %d x s/iteration + post; per-iteration cost rises with K)\n", (imp + full * spi + post) / 3600, full, full }'
    fi
    echo "MALLET log : train-topics 'Total time' = ${TOT:-not printed}  (full text: mallet_commands.log)"
    if [[ "$HEAP_EFF" =~ ^[0-9]+$ ]]; then HEAP_EFF_GB=$(awk -v b="$HEAP_EFF" 'BEGIN {printf "%.2f GB", b/1073741824}'); else HEAP_EFF_GB="${HEAP_EFF:-n/a}"; fi
    echo "JVM heap   : requested $TOPIC_MALLET_MEMORY; launcher's own -Xmx${HEAP_LX:-?}; _JAVA_OPTIONS='${HEAP_JO:-}'; effective MaxHeapSize ${HEAP_EFF_GB} (probe with the launcher's -Xmx); MALLET runs that printed 'Picked up _JAVA_OPTIONS': ${PICKED:-0}"
    echo "heap used  : max heap after GC ${GC_MAX:-n/a} MB, max committed ${GC_CAP:-n/a} MB (mallet_gc_*.log; the live-data figure to size TOPIC_MALLET_MEMORY from)"
    echo "peak RSS   : GNU time max RSS ${GT_RSS:-n/a} kB (largest single process); process-group sum max ${PG_MAX:-n/a} kB (python + java; 15 s samples)"
    echo "wall       : ${GT_WALL:-n/a} (GNU time); also run: sacct -j ${SLURM_JOB_ID:-JOBID} --format=JobID,Elapsed,MaxRSS,TotalCPU"
    echo "scratch    : ${SCR_SIZES:-n/a}"
    echo "guard      : $GUARD $( [[ -e "$GUARD" || -L "$GUARD" ]] && echo PRESENT -- VIOLATION || echo absent )"
} > "$OUT/pilot_summary.txt"
cat "$OUT/pilot_summary.txt"

[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
b2_finish "$RC"
