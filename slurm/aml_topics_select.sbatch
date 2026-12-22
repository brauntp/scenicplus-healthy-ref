#!/usr/bin/env bash
# =============================================================================
# AML topic-model SELECTION CHECKPOINT + topic QC (A7; healthy S6b-2, S6b-4)
# =============================================================================
# Separate from the healthy slurm/topics_select.sbatch, which is untouched.
# After every array task finished. Writes ONE fresh directory
# $RUN_DIR/$D_TOPICS/selection/:
#   report/         topic_selection.py over all grid models: the four metric
#                   curves, evaluate_models' proposed K, each metric's own best K
#   topic_qc/K{N}/  topic_qc.py for EVERY grid model: flags F2 (depth) and F3
#                   (emulsion), F1 and patient dominance REPORTED, F4, and each
#                   topic's cell-type / sample / emulsion / patient composition
#   SELECTION_CHECKPOINT.txt   first line 'TOPIC SELECTION REPORTED'
# NOTHING is binarised, excluded, or written as a region set. Ted chooses K and
# any topic exclusions from these files.
#
# WHAT DIFFERS FROM HEALTHY (Ted, 2026-12-22)
# -------------------------------------------
# 1. The models hold the A3 set (294,474 of 313,016 cells), so the same
#    --exclude-obs-values the array used is given to both scripts, with the same
#    two cell gates. align_exact is unchanged and still demands an exact match.
# 2. Covariates, patient and labels all come from the obs of the pinned A1
#    atac.h5ad: there is no separate stage-27 file or labels table to pin.
# 3. F1 is REPORTED but is not a flag. A3 leaves one specimen per patient, so F1
#    is the patient share, and A7 says patient dominance never flags a topic.
#    topic_qc.py refuses this unless Sample and patient really are one-to-one.
#
# Usage (Ted confirms resources at submit; the ten models total 4.85 GB):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --cpus-per-task=1 --mem=32G --time=08:00:00 --export=ALL,B2_CODE=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml,B2_ENV=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml/config/aml.env /home/groups/MaxsonLab/braun/analysis/scenicplus-aml/slurm/aml_topics_select.sbatch
# =============================================================================
#SBATCH --job-name=aml_topics_select
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_topics_select
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

# --- everything below, down to b2_fresh_dir, refuses BEFORE any output exists ---
GUARD="$RUN_DIR/$CISTOPIC_OBJ_GUARD_REL"
[[ -e "$GUARD" || -L "$GUARD" ]] && b2_die "GUARD: $GUARD exists -- it must stay absent"
[[ "$TOPIC_PATIENT_AUTO_EXCLUDE" == "0" ]] || b2_die "TOPIC_PATIENT_AUTO_EXCLUDE='$TOPIC_PATIENT_AUTO_EXCLUDE'; A7 requires 0"
[[ "$TOPIC_PATIENT_DOMINANCE_REPORT" == "1" ]] || b2_die "TOPIC_PATIENT_DOMINANCE_REPORT='$TOPIC_PATIENT_DOMINANCE_REPORT'; A7 requires the patient share to be reported (1)"
case "$TOPIC_QC_F1_REPORT_ONLY" in 1) F1_FLAG=(--f1-report-only) ;; 0) F1_FLAG=() ;;
    *) b2_die "TOPIC_QC_F1_REPORT_ONLY must be 0 or 1, got '$TOPIC_QC_F1_REPORT_ONLY'" ;; esac
[[ -n "$STAGE27_H5AD" ]] || b2_die "STAGE27_H5AD is empty (the covariate file)"
[[ -n "$ATAC_LABELS_OBS_COL" ]] || b2_die "ATAC_LABELS_OBS_COL is empty (the label column)"

EXCL_CSV="$(echo "$EXCLUDE_SPECIMENS" | tr -s ' ' ',' | sed 's/^,//; s/,$//')"
[[ -n "$EXCL_CSV" ]] || b2_die "EXCLUDE_SPECIMENS is empty; A3 excludes two specimens"
echo "A3        : excluding $SPECIMEN_KEY in $EXCL_CSV; expecting $EXPECT_ATAC_CELLS_IN_SCOPE of $EXPECT_ATAC_CELLS cells in scope"
A3_ARGS=(--exclude-obs-values "$SPECIMEN_KEY=$EXCL_CSV"
         --expect-cells "$EXPECT_ATAC_CELLS_IN_SCOPE" --expect-cells-in-file "$EXPECT_ATAC_CELLS")

# --- every grid model present, and trained on exactly this input ---
MODELS="$RUN_DIR/$D_TOPICS/models"
[[ -d "$MODELS" ]] || b2_die "no models directory $MODELS (run aml_topics_array.sbatch first)"
mf() { awk -F'\t' -v k="$2" '$1==k {print $2}' "$MODELS/K$1/lda_manifest.tsv"; }
mf_is() {   # mf_is K KEY WANT
    local got; got="$(mf "$1" "$2")"
    [[ "$got" == "$3" ]] || b2_die "K=$1 manifest $2='$got', expected '$3' -- this model was not trained on the pinned A3 input"
}
read -r -a GRID <<< "$TOPIC_GRID"
(( ${#GRID[@]} > 0 )) || b2_die "TOPIC_GRID is empty"
NNZ=""
for K in "${GRID[@]}"; do
    [[ -f "$MODELS/K$K/Topic$K.pkl" && -f "$MODELS/K$K/lda_manifest.tsv" ]] || \
        b2_die "grid model K=$K incomplete in $MODELS/K$K (array task unfinished or failed)"
    mf_is "$K" h5ad "$ATAC_H5AD"
    mf_is "$K" n_cells "$EXPECT_ATAC_CELLS_IN_SCOPE"
    mf_is "$K" n_cells_in_file "$EXPECT_ATAC_CELLS"
    mf_is "$K" n_regions "$EXPECT_ATAC_PEAKS"
    mf_is "$K" exclude_obs_values "$SPECIMEN_KEY=$EXCL_CSV"
    mf_is "$K" n_iter "$TOPIC_N_ITER"
    [[ -n "$NNZ" ]] || NNZ="$(mf "$K" nnz_binary)"
    mf_is "$K" nnz_binary "$NNZ"
    [[ "$(mf "$K" "model_K${K}_sha256")" =~ ^[0-9a-f]{64}$ ]] || b2_die "no model sha256 for K=$K in its lda_manifest.tsv"
done
echo "models    : ${#GRID[@]} of ${#GRID[@]} present, same A3 input, nnz $NNZ"

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
if [[ "$STAGE27_H5AD" == "$ATAC_H5AD" ]]; then     # one file, one pin: do not hash it twice
    [[ "$STAGE27_H5AD_SHA256" == "$ATAC_H5AD_SHA256" ]] || b2_die "STAGE27_H5AD is ATAC_H5AD but the two pins differ"
else
    b2_sha256_check "$STAGE27_H5AD" "$STAGE27_H5AD_SHA256"
fi
OUT="$RUN_DIR/$D_TOPICS/selection"
b2_fresh_dir "$OUT"
b2_clean_env "$SCPLUS_ENV"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
export MPLCONFIGDIR="$OUT/.mpl"      # matplotlib cache inside this job's own output dir

echo "=== [1] selection: metric curves + evaluate_models proposal (no binarisation) ==="
mkdir "$OUT/report"
python "$B2_CODE/01_cistopic/topic_selection.py" \
    --models-from "$MODELS" --expect-grid "${GRID[@]}" --h5ad "$ATAC_H5AD" "${A3_ARGS[@]}" \
    --out-dir "$OUT/report" 2>&1 | tee "$OUT/topic_selection.log"
RC=${PIPESTATUS[0]}
[[ $RC -eq 0 ]] || b2_finish "$RC"

echo "=== [2] topic QC for every grid model ==="
mkdir "$OUT/topic_qc"
for K in "${GRID[@]}"; do
    python "$B2_CODE/01_cistopic/topic_qc.py" \
        --model "$MODELS/K$K/Topic$K.pkl" --model-sha256 "$(mf "$K" "model_K${K}_sha256")" \
        --h5ad "$ATAC_H5AD" "${A3_ARGS[@]}" \
        --covariates-h5ad "$STAGE27_H5AD" --labels-obs-col "$ATAC_LABELS_OBS_COL" \
        --patient-col "$PAIR_GROUP_KEY_ATAC" --patient-share "$TOPIC_PATIENT_DOMINANCE_FLAG" \
        ${F1_FLAG[@]+"${F1_FLAG[@]}"} \
        --f1-specimen "$TOPIC_QC_F1_SPECIMEN" --f2-rho "$TOPIC_QC_F2_RHO" --f3-emulsion "$TOPIC_QC_F3_EMULSION" \
        --out-dir "$OUT/topic_qc/K$K" 2>&1 | tee "$OUT/topic_qc_K$K.log"
    RC=${PIPESTATUS[0]}
    [[ $RC -eq 0 ]] || b2_finish "$RC"
done

[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
{
    echo "TOPIC SELECTION REPORTED"
    echo "job ${SLURM_JOB_ID:-nojob}  $(date -Is 2>/dev/null || date)"
    grep -E '^evaluate_models proposed K|^re-computed|^each metric|^metrics |^cells excluded' "$OUT/report/selection_report.txt"
    for K in "${GRID[@]}"; do
        echo "K=$K:"
        grep -E '^[0-9]+ of [0-9]+ topics ' "$OUT/topic_qc/K$K/topic_qc_report.txt" | sed 's/^/    /'
    done
    echo "Ted decides: K (from TOPIC_GRID) and the topic exclusion list (may be empty)."
    echo "Nothing has been binarised or excluded."
} > "$OUT/SELECTION_CHECKPOINT.txt"
cat "$OUT/SELECTION_CHECKPOINT.txt"
b2_finish 0
