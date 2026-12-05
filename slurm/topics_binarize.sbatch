#!/usr/bin/env bash
# =============================================================================
# Topic BED region sets (family TOPIC_FAMILY = Topics_ntop_5000) -- BUILD 2 (S6b-3)
# =============================================================================
# Runs ONLY after Ted has chosen K and any topic exclusions at the selection
# checkpoint. Both are given explicitly at submit and recorded:
#   TOPIC_K        one value of TOPIC_GRID
#   TOPIC_EXCLUDE  'none', or 1-based topic numbers joined by ':' (e.g. 3:17) or spaces
# Method: binarize_topics(method='ntop') ONLY, ntop = TOPIC_NTOP (5000), on the
# saved model $RUN_DIR/04_topics/models/K{K}/Topic{K}.pkl (sha256 checked against
# that task's lda_manifest.tsv; names checked against the 02 atac.h5ad).
# Outputs:
#   $RUN_DIR/$REGION_SET_FOLDER/$TOPIC_FAMILY/  NEW folder holding ONLY the kept
#       topics' 3-column sorted BEDs, named Topic{N}.bed (N = 1-based topic number,
#       no zero padding). It must not exist beforehand.
#   $RUN_DIR/04_topics/binarize/  (fresh) expected_beds.txt (one bare BED filename per
#       line, C-locale sorted, no header -- the G6 interface), SHA256SUMS (sha256sum
#       format, same order), binarize_summary.tsv, exclusions.tsv, binarize_manifest.tsv,
#       decision.txt, run log, env record.
# The cisTopic object at the SCENIC+ config's cisTopic_obj_fname stays ABSENT.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   TOPIC_K=40 TOPIC_EXCLUDE=none sbatch --cpus-per-task=1 --mem=16G --time=02:00:00 \
#       /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/topics_binarize.sbatch
# (K=40 above is an example only.) Resources are PROPOSALS (Ted confirms at submit).
# =============================================================================
#SBATCH --job-name=b2_topics_binarize
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init topics_binarize
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"
b2_require_gate "$RUN_DIR/$D_TOPICS/selection/SELECTION_CHECKPOINT.txt" "TOPIC SELECTION REPORTED"

# --- Ted's decision, explicit ---
K="${TOPIC_K:-}"
[[ "$K" =~ ^[0-9]+$ ]] || b2_die "TOPIC_K not set (Ted's chosen K): submit as TOPIC_K=K TOPIC_EXCLUDE=... sbatch ..."
in_grid=0; for g in $TOPIC_GRID; do [[ "$g" == "$K" ]] && in_grid=1; done
[[ $in_grid -eq 1 ]] || b2_die "TOPIC_K=$K is not in TOPIC_GRID ($TOPIC_GRID)"
[[ -n "${TOPIC_EXCLUDE+x}" ]] || b2_die "TOPIC_EXCLUDE not set: give 'none' or topic numbers (e.g. 3:17) -- the exclusion decision is always recorded"
EXCL_RAW="$TOPIC_EXCLUDE"
EXCL=()
if [[ "$EXCL_RAW" != "none" ]]; then
    read -r -a EXCL <<< "${EXCL_RAW//:/ }"
    [[ ${#EXCL[@]} -gt 0 ]] || b2_die "TOPIC_EXCLUDE='$EXCL_RAW' is empty; use 'none' for no exclusions"
    for t in "${EXCL[@]}"; do
        [[ "$t" =~ ^[0-9]+$ ]] && (( t >= 1 && t <= K )) || b2_die "TOPIC_EXCLUDE entry '$t' is not a topic number in 1..$K"
    done
fi
echo "decision  : K=$K  exclude=${EXCL_RAW}"

GUARD="$RUN_DIR/$CISTOPIC_OBJ_GUARD_REL"
[[ -e "$GUARD" || -L "$GUARD" ]] && b2_die "GUARD: $GUARD exists -- it must stay absent"
FAM="$RUN_DIR/$REGION_SET_FOLDER/$TOPIC_FAMILY"
[[ -e "$FAM" || -L "$FAM" ]] && b2_die "$FAM exists; refusing (it must hold only this run's kept-topic BEDs)"
MDIR="$RUN_DIR/$D_TOPICS/models/K$K"
[[ -f "$MDIR/Topic$K.pkl" && -f "$MDIR/lda_manifest.tsv" ]] || b2_die "model K=$K not found in $MDIR"
MSHA="$(awk -F'\t' -v k="model_K${K}_sha256" '$1==k {print $2}' "$MDIR/lda_manifest.tsv")"
[[ "$MSHA" =~ ^[0-9a-f]{64}$ ]] || b2_die "no model sha256 for K=$K in $MDIR/lda_manifest.tsv"

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
b2_sha256_check "$MDIR/Topic$K.pkl" "$MSHA"
OUT="$RUN_DIR/$D_TOPICS/binarize"
b2_fresh_dir "$OUT"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
export MPLCONFIGDIR="$OUT/.mpl"
{ echo "K=$K"; echo "TOPIC_EXCLUDE=$EXCL_RAW"; echo "ntop=$TOPIC_NTOP method=ntop family=$TOPIC_FAMILY";
  echo "model=$MDIR/Topic$K.pkl sha256=$MSHA"; echo "submitted_by=${SLURM_JOB_USER:-${USER:-unknown}} job=${SLURM_JOB_ID:-nojob}";
  echo "date=$(date -Is 2>/dev/null || date)"; } > "$OUT/decision.txt"

python "$B2_CODE/01_cistopic/run_cistopic.py" --stage binarize \
    --h5ad "$ATAC_H5AD" --models-from "$MDIR" --select-model "$K" --model-sha256 "$MSHA" \
    --exclude-topics ${EXCL[@]+"${EXCL[@]}"} \
    --binarize-methods ntop --ntop "$TOPIC_NTOP" \
    --region-set-folder "$RUN_DIR/$REGION_SET_FOLDER" --topic-family "$TOPIC_FAMILY" \
    --out-dir "$OUT" --guard-path "$GUARD" --skip-impute --skip-dars \
    2>&1 | tee "$OUT/run_cistopic.log"
RC=${PIPESTATUS[0]}

if [[ $RC -eq 0 ]]; then
    # folder == expected_beds.txt exactly, and every BED matches SHA256SUMS
    if [[ "$(cd "$FAM" && LC_ALL=C ls -1A | LC_ALL=C sort)" != "$(cat "$OUT/expected_beds.txt")" ]]; then
        echo "FAMILY FOLDER MISMATCH: $FAM vs $OUT/expected_beds.txt" >&2; RC=5
    fi
    if command -v sha256sum >/dev/null 2>&1; then CHK=(sha256sum -c --quiet); else CHK=(shasum -a 256 -c --quiet); fi
    ( cd "$FAM" && "${CHK[@]}" "$OUT/SHA256SUMS" ) || { echo "SHA256SUMS check failed in $FAM" >&2; RC=5; }
    echo "BEDs      : $(wc -l < "$OUT/expected_beds.txt" | tr -d ' ') in $FAM (excluded: $EXCL_RAW)"
fi
[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
b2_finish "$RC"
