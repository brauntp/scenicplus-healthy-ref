#!/usr/bin/env bash
# =============================================================================
# Topic-model K-GRID ARRAY -- BUILD 2 (SPEC_scenicplus_build2 S6b-1, S6b-2)
# =============================================================================
# One SLURM array task per value of TOPIC_GRID (config/build2.env; 10 values:
# array index i -> the i-th value, 0-based). Each task trains ONE MALLET LDA
# model on the full route-B input (all cells x all peaks, binarised, no filters)
# with the approved settings passed explicitly from build2.env (= run_cistopic.py
# defaults): n_iter TOPIC_N_ITER 500, alpha TOPIC_ALPHA 50 by-topic, eta
# TOPIC_ETA 0.1 not by-topic, random_state TOPIC_SEED 555; MALLET threads =
# --cpus-per-task. Each task writes its own fresh directory
#   $RUN_DIR/04_topics/models/K{N}/Topic{N}.pkl  (+ lda_manifest.tsv with its sha256,
#   mallet_commands.log, run_cistopic.log, time_v.txt, rss_kb_samples.txt, env record)
# No selection, no binarisation (topics_select.sbatch, then topics_binarize.sbatch).
# Gate: runs only after the timing pilot finished (pilot_summary.txt says
# 'TOPIC PILOT DONE'); Ted sets --time/--mem from that summary.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   sbatch --array=0-9 --cpus-per-task=16 --mem=160G --time=36:00:00 \
#       /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/topics_array.sbatch
# The #SBATCH values below are CONSERVATIVE PLACE-HOLDING DEFAULTS (36 h = batch
# limit, 160G) to be REPLACED at submit from the pilot; a single failed K can be
# re-run with --array=INDEX after its K{N} directory has been moved aside.
# =============================================================================
#SBATCH --job-name=b2_topics_array
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0-9
#SBATCH --cpus-per-task=16
#SBATCH --mem=160G
#SBATCH --time=36:00:00
#SBATCH --output=jobs/%x-%A_%a.out
#SBATCH --error=jobs/%x-%A_%a.err

set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init topics_array
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"
b2_require_gate "$RUN_DIR/$D_TOPICS/pilot/pilot_summary.txt" "TOPIC PILOT DONE"

# --- which K ---
IDX="${SLURM_ARRAY_TASK_ID:-}"
[[ "$IDX" =~ ^[0-9]+$ ]] || b2_die "not an array task (SLURM_ARRAY_TASK_ID='$IDX'); submit with --array=0-9"
read -r -a GRID <<< "$TOPIC_GRID"
(( IDX < ${#GRID[@]} )) || b2_die "array index $IDX outside TOPIC_GRID (${#GRID[@]} values: $TOPIC_GRID)"
K="${GRID[$IDX]}"
[[ "$K" =~ ^[0-9]+$ ]] || b2_die "TOPIC_GRID value '$K' is not an integer"
echo "grid      : index $IDX -> K=$K  (TOPIC_GRID: $TOPIC_GRID)"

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

case "$TOPIC_ALPHA_BY_TOPIC" in True) ALPHA_FLAG=--alpha-by-topic ;; False) ALPHA_FLAG=--no-alpha-by-topic ;;
    *) b2_die "TOPIC_ALPHA_BY_TOPIC must be True/False, got '$TOPIC_ALPHA_BY_TOPIC'" ;; esac
case "$TOPIC_ETA_BY_TOPIC" in True) ETA_FLAG=--eta-by-topic ;; False) ETA_FLAG=--no-eta-by-topic ;;
    *) b2_die "TOPIC_ETA_BY_TOPIC must be True/False, got '$TOPIC_ETA_BY_TOPIC'" ;; esac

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
OUT="$RUN_DIR/$D_TOPICS/models/K$K"
b2_fresh_dir "$OUT"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
MALLET_BIN="$SCPLUS_ENV/bin/mallet"
[[ -x "$MALLET_BIN" ]] || b2_die "no executable mallet at $MALLET_BIN"
[[ "$(command -v java || true)" == "$SCPLUS_ENV/bin/java" ]] || b2_die "java resolves to '$(command -v java || echo none)', not $SCPLUS_ENV/bin/java"

# --- node-local scratch, one directory per array task (corpus.mallet has a FIXED name, TRAP 2) ---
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
SCR="$SCR_ROOT/b2topics.${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-$$}}_${IDX}"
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
        du -sh "$SCR" 2>/dev/null; rm -rf "$SCR"        # this task's own scratch dir only
    fi
}
trap cleanup EXIT

rss_sampler() {
    local pg; pg="$(ps -o pgid= -p $$ | tr -d ' ')"
    while :; do ps -eo pgid=,rss= | awk -v g="$pg" '$1==g {s+=$2} END {print s+0}' >> "$1"; sleep 30; done
}
rss_sampler "$OUT/rss_kb_samples.txt" &
SAMPLER=$!

TIMECMD=()
if /usr/bin/time -v true >/dev/null 2>&1; then TIMECMD=(/usr/bin/time -v -o "$OUT/time_v.txt"); fi

echo "=== K=$K, $TOPIC_N_ITER iterations, $NCPU MALLET threads ==="
${TIMECMD[@]+"${TIMECMD[@]}"} python "$B2_CODE/01_cistopic/run_cistopic.py" --stage lda \
    --h5ad "$ATAC_H5AD" --expect-cells "$EXPECT_ATAC_CELLS" --expect-regions "$EXPECT_ATAC_PEAKS" \
    --out-dir "$OUT" --save-path "$OUT" \
    --n-topics "$K" --n-iter "$TOPIC_N_ITER" --random-state "$TOPIC_SEED" \
    --alpha "$TOPIC_ALPHA" "$ALPHA_FLAG" --eta "$TOPIC_ETA" "$ETA_FLAG" \
    --n-cpu "$NCPU" --mallet-path "$MALLET_BIN" --mallet-memory "$TOPIC_MALLET_MEMORY" \
    --tmp-path "$SCR/mallet" --mallet-log "$OUT/mallet_commands.log" \
    --guard-path "$GUARD" --skip-impute --skip-dars --no-object-pickle \
    2>&1 | tee "$OUT/run_cistopic.log"
RC=${PIPESTATUS[0]}
kill "$SAMPLER" 2>/dev/null; wait "$SAMPLER" 2>/dev/null; SAMPLER=""
echo "peak process-group RSS (kB, 30 s samples): $(sort -n "$OUT/rss_kb_samples.txt" 2>/dev/null | tail -1)"
echo "MALLET heap: requested $TOPIC_MALLET_MEMORY via _JAVA_OPTIONS (launcher -Xmx$(awk -F'\t' '$1=="mallet_launcher_xmx" {print $2}' "$OUT/lda_manifest.tsv" 2>/dev/null)); effective MaxHeapSize bytes $(awk -F'\t' '$1=="mallet_effective_max_heap_bytes" {print $2}' "$OUT/lda_manifest.tsv" 2>/dev/null); JVMs that picked it up: $(grep -c 'Picked up _JAVA_OPTIONS' "$OUT/mallet_commands.log" 2>/dev/null)"
[[ -f "$OUT/time_v.txt" ]] && grep -E 'Maximum resident|Elapsed \(wall' "$OUT/time_v.txt"
if [[ $RC -eq 0 ]]; then
    [[ -f "$OUT/Topic$K.pkl" ]] || { echo "model file $OUT/Topic$K.pkl missing" >&2; RC=1; }
    echo "model     : $OUT/Topic$K.pkl  sha256 $(awk -F'\t' -v k="model_K${K}_sha256" '$1==k {print $2}' "$OUT/lda_manifest.tsv")"
fi
[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
b2_finish "$RC"
