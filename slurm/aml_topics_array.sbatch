#!/usr/bin/env bash
# =============================================================================
# AML topic-model K-GRID ARRAY (A7) -- one task per value of TOPIC_GRID
# =============================================================================
# Separate from the healthy slurm/topics_array.sbatch, which is untouched.
# Array index i -> the i-th value of TOPIC_GRID, 0-based. Each task trains ONE
# MALLET LDA model on the A3 set x all peaks, binarised, no filters, and writes
#   $RUN_DIR/$D_TOPICS/models/K{N}/Topic{N}.pkl
# plus lda_manifest.tsv (with its sha256), mallet_commands.log, run_cistopic.log,
# time_v.txt, rss_kb_samples.txt and the env record. No selection, no
# binarisation: those are aml_topics_select and aml_topics_binarize.
#
# THREE GATES, and two of them are new for AML
# --------------------------------------------
# 1. G1 PASS, as every job here.
# 2. EVERY pilot task finished. The AML pilot is an array writing one directory
#    per configuration, so this checks all of them rather than a single
#    pilot_summary.txt. A grid sized from a partly-failed pilot is sized from
#    nothing.
# 3. TOPIC_GRID_SIGNED_OFF must name the grid it signs off, and match
#    TOPIC_GRID exactly. TOPIC_GRID is marked OPEN in the config precisely
#    because the pilot may revise it, and this array is the expensive step --
#    ten tasks, each up to the 36 h batch limit. Ted signs the grid off by
#    writing it into that key, so the approval is a recorded config decision
#    and not a sentence in a chat log. Changing TOPIC_GRID without changing
#    TOPIC_GRID_SIGNED_OFF stops the job.
#
# TOPIC_MALLET_MEMORY must by then hold the figure the pilot MEASURED; it is
# empty in the config until Ted sets it, and the heap check below refuses an
# empty value, so this job cannot run on a guess.
#
# A3: the exclusion and both cell gates are passed exactly as the pilot passes
# them, so the grid is trained on the same cells the pilot was timed on.
#
# Usage (resources come from the pilot; Ted confirms at submit):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --array=0-9 --cpus-per-task=32 --mem=320G --time=36:00:00 \
#     --export=ALL,B2_CODE=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml,B2_ENV=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml/config/aml.env \
#     /home/groups/MaxsonLab/braun/analysis/scenicplus-aml/slurm/aml_topics_array.sbatch
# A single failed K is re-run with --array=INDEX after its K{N} directory has
# been moved aside. The #SBATCH values below are place-holding defaults.
# =============================================================================
#SBATCH --job-name=aml_topics_array
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0-9
#SBATCH --cpus-per-task=32
#SBATCH --mem=320G
#SBATCH --time=36:00:00
#SBATCH --output=jobs/%x-%A_%a.out
#SBATCH --error=jobs/%x-%A_%a.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_topics_array
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

# --- gate 2: every pilot task finished ---------------------------------------
read -ra PILOT_CFGS <<< "$TOPIC_PILOT_MATRIX"
(( ${#PILOT_CFGS[@]} > 0 )) || b2_die "TOPIC_PILOT_MATRIX is empty"
n_done=0
for cfg in "${PILOT_CFGS[@]}"; do
    IFS=: read -r pk pi pthr <<< "$cfg"
    psum="$RUN_DIR/$D_TOPICS/pilot/K${pk}_i${pi}_t${pthr}/pilot_summary.txt"
    [[ -f "$psum" ]] || b2_die "pilot task $cfg has no summary at $psum; the grid is sized from the pilot and cannot run before it"
    head -1 "$psum" | grep -q "^TOPIC PILOT DONE" || b2_die "pilot task $cfg did not finish: $(head -1 "$psum")"
    n_done=$(( n_done + 1 ))
done
echo "pilot     : $n_done of ${#PILOT_CFGS[@]} pilot tasks DONE"

# --- gate 3: Ted has signed off THIS grid ------------------------------------
[[ -n "${TOPIC_GRID_SIGNED_OFF:-}" ]] || b2_die \
    "TOPIC_GRID_SIGNED_OFF is empty. The grid is Ted's decision after the pilot; set it in config/aml.env to the grid he approved."
sig_norm="$(echo "$TOPIC_GRID_SIGNED_OFF" | tr -s ' ' ' ' | sed 's/^ //; s/ $//')"
grid_norm="$(echo "$TOPIC_GRID" | tr -s ' ' ' ' | sed 's/^ //; s/ $//')"
[[ "$sig_norm" == "$grid_norm" ]] || b2_die \
    "TOPIC_GRID_SIGNED_OFF ('$sig_norm') != TOPIC_GRID ('$grid_norm'). The grid changed after it was signed off; take the new one back to Ted."
echo "grid      : signed off -- $grid_norm"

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

EXCL_CSV="$(echo "$EXCLUDE_SPECIMENS" | tr -s ' ' ',' | sed 's/^,//; s/,$//')"
[[ -n "$EXCL_CSV" ]] || b2_die "EXCLUDE_SPECIMENS is empty; A3 excludes two specimens"
echo "A3        : excluding $SPECIMEN_KEY in $EXCL_CSV; expecting $EXPECT_ATAC_CELLS_IN_SCOPE of $EXPECT_ATAC_CELLS cells in scope"

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
OUT="$RUN_DIR/$D_TOPICS/models/K$K"
b2_fresh_dir "$OUT"
b2_clean_env "$SCPLUS_ENV"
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
SCR="$SCR_ROOT/amltopics.${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-$$}}_${IDX}"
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
    --h5ad "$ATAC_H5AD" --expect-cells "$EXPECT_ATAC_CELLS_IN_SCOPE" \
    --expect-cells-in-file "$EXPECT_ATAC_CELLS" --expect-regions "$EXPECT_ATAC_PEAKS" \
    --exclude-obs-values "$SPECIMEN_KEY=$EXCL_CSV" \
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
