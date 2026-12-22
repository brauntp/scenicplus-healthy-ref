#!/usr/bin/env bash
# =============================================================================
# AML topic BED region sets (family TOPIC_FAMILY) -- A7, healthy S6b-3
# =============================================================================
# Separate from the healthy slurm/topics_binarize.sbatch, which is untouched.
# Runs ONLY after the selection checkpoint AND the overlap check, and only for
# the K and exclusion list Ted signed off in config/aml.env.
#
# Method: binarize_topics(method='ntop') ONLY, ntop = TOPIC_NTOP, on the saved
# model $RUN_DIR/$D_TOPICS/models/K{K}/Topic{K}.pkl, whose sha256 is checked
# against that task's lda_manifest.tsv and whose cell and region names are
# checked against the pinned A1 atac.h5ad IN THE A3 SCOPE.
# Outputs:
#   $RUN_DIR/$REGION_SET_FOLDER/$TOPIC_FAMILY/  NEW folder, only the kept topics'
#       3-column sorted BEDs, Topic{N}.bed. It must not exist beforehand.
#   $RUN_DIR/$D_TOPICS/binarize/  (fresh) expected_beds.txt (the G6 interface),
#       SHA256SUMS, binarize_summary.tsv, exclusions.tsv, binarize_manifest.tsv,
#       decision.txt, run log, env record.
# The cisTopic object at the SCENIC+ config's cisTopic_obj_fname stays ABSENT.
#
# WHAT DIFFERS FROM HEALTHY
# -------------------------
# 1. A3: the same --exclude-obs-values and both cell gates the grid was trained
#    with, so the model is checked against the cells it was built on.
# 2. The decision is a RECORDED CONFIG VALUE. Healthy took K and the exclusion
#    list at submit alone; here TOPIC_K and TOPIC_EXCLUDE must still be given at
#    submit, and must equal TOPIC_K_SIGNED_OFF and TOPIC_EXCLUDE_SIGNED_OFF, so a
#    typo at submit stops the job instead of writing a region set nobody approved.
# 3. It refuses until the overlap check has reported: on this cohort K was chosen
#    at the edge of the grid, and that check is what says the choice is not a
#    model splitting programs into copies.
#
# Usage (Ted confirms resources at submit):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --cpus-per-task=1 --mem=32G --time=02:00:00 --export=ALL,TOPIC_K=150,TOPIC_EXCLUDE=none,B2_CODE=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml,B2_ENV=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml/config/aml.env /home/groups/MaxsonLab/braun/analysis/scenicplus-aml/slurm/aml_topics_binarize.sbatch
# The two decision values are spelled INSIDE --export rather than as a shell
# prefix: they then reach the job whatever the submitting shell exports, and a
# missing one stops the job instead of being read as "no exclusions".
# (TOPIC_EXCLUDE = 'none' or 1-based topic numbers joined by ':' e.g. 3:17 -- not
#  commas, which sbatch --export would split.)
# =============================================================================
#SBATCH --job-name=aml_topics_binarize
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_topics_binarize
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"
b2_require_gate "$RUN_DIR/$D_TOPICS/selection/SELECTION_CHECKPOINT.txt" "TOPIC SELECTION REPORTED"
b2_require_gate "$RUN_DIR/$D_TOPICS/overlap/report/overlap_report.txt" "TOPIC OVERLAP REPORTED"

# --- Ted's decision, given at submit AND recorded in the config ---------------
K="${TOPIC_K:-}"
[[ "$K" =~ ^[0-9]+$ ]] || b2_die "TOPIC_K not set (Ted's chosen K): submit as TOPIC_K=K TOPIC_EXCLUDE=... sbatch ..."
[[ -n "${TOPIC_EXCLUDE+x}" ]] || b2_die "TOPIC_EXCLUDE not set: give 'none' or topic numbers (e.g. 3:17) -- the exclusion decision is always recorded"
[[ -n "$TOPIC_K_SIGNED_OFF" ]] || b2_die "TOPIC_K_SIGNED_OFF is empty; K is Ted's decision and is recorded in config/aml.env"
[[ -n "$TOPIC_EXCLUDE_SIGNED_OFF" ]] || b2_die "TOPIC_EXCLUDE_SIGNED_OFF is empty; set it to 'none' or the topic numbers Ted excluded"
[[ "$K" == "$TOPIC_K_SIGNED_OFF" ]] || b2_die "TOPIC_K=$K but TOPIC_K_SIGNED_OFF=$TOPIC_K_SIGNED_OFF -- take the new K back to Ted"
[[ "$TOPIC_EXCLUDE" == "$TOPIC_EXCLUDE_SIGNED_OFF" ]] || b2_die "TOPIC_EXCLUDE='$TOPIC_EXCLUDE' but TOPIC_EXCLUDE_SIGNED_OFF='$TOPIC_EXCLUDE_SIGNED_OFF' -- take the new exclusion list back to Ted"
in_grid=0; for g in $TOPIC_GRID; do [[ "$g" == "$K" ]] && in_grid=1; done
[[ $in_grid -eq 1 ]] || b2_die "TOPIC_K=$K is not in TOPIC_GRID ($TOPIC_GRID)"
EXCL_RAW="$TOPIC_EXCLUDE"
EXCL=()
if [[ "$EXCL_RAW" != "none" ]]; then
    read -r -a EXCL <<< "${EXCL_RAW//:/ }"
    [[ ${#EXCL[@]} -gt 0 ]] || b2_die "TOPIC_EXCLUDE='$EXCL_RAW' is empty; use 'none' for no exclusions"
    for t in "${EXCL[@]}"; do
        [[ "$t" =~ ^[0-9]+$ ]] && (( t >= 1 && t <= K )) || b2_die "TOPIC_EXCLUDE entry '$t' is not a topic number in 1..$K"
    done
fi
N_KEPT=$(( K - ${#EXCL[@]} ))
echo "decision  : K=$K  exclude=$EXCL_RAW  -> $N_KEPT BEDs (signed off in $B2_ENV)"
[[ "$TOPIC_PATIENT_AUTO_EXCLUDE" == "0" ]] || b2_die "TOPIC_PATIENT_AUTO_EXCLUDE='$TOPIC_PATIENT_AUTO_EXCLUDE'; A7 requires 0 -- no topic is dropped for patient dominance"

# --- everything below, down to b2_fresh_dir, refuses BEFORE any output exists ---
GUARD="$RUN_DIR/$CISTOPIC_OBJ_GUARD_REL"
[[ -e "$GUARD" || -L "$GUARD" ]] && b2_die "GUARD: $GUARD exists -- it must stay absent"
FAM="$RUN_DIR/$REGION_SET_FOLDER/$TOPIC_FAMILY"
[[ -e "$FAM" || -L "$FAM" ]] && b2_die "$FAM exists; refusing (it must hold only this run's kept-topic BEDs)"

MDIR="$RUN_DIR/$D_TOPICS/models/K$K"
[[ -f "$MDIR/Topic$K.pkl" && -f "$MDIR/lda_manifest.tsv" ]] || b2_die "model K=$K not found in $MDIR"
mf() { awk -F'\t' -v k="$1" '$1==k {print $2}' "$MDIR/lda_manifest.tsv"; }
mf_is() {   # mf_is KEY WANT
    local got; got="$(mf "$1")"
    [[ "$got" == "$2" ]] || b2_die "K=$K manifest $1='$got', expected '$2' -- this model was not trained on the pinned A3 input"
}
EXCL_CSV="$(echo "$EXCLUDE_SPECIMENS" | tr -s ' ' ',' | sed 's/^,//; s/,$//')"
[[ -n "$EXCL_CSV" ]] || b2_die "EXCLUDE_SPECIMENS is empty; A3 excludes two specimens"
mf_is h5ad "$ATAC_H5AD"
mf_is n_cells "$EXPECT_ATAC_CELLS_IN_SCOPE"
mf_is n_cells_in_file "$EXPECT_ATAC_CELLS"
mf_is n_regions "$EXPECT_ATAC_PEAKS"
mf_is exclude_obs_values "$SPECIMEN_KEY=$EXCL_CSV"
mf_is n_iter "$TOPIC_N_ITER"
MSHA="$(mf "model_K${K}_sha256")"
[[ "$MSHA" =~ ^[0-9a-f]{64}$ ]] || b2_die "no model sha256 for K=$K in $MDIR/lda_manifest.tsv"
echo "A3        : excluding $SPECIMEN_KEY in $EXCL_CSV; expecting $EXPECT_ATAC_CELLS_IN_SCOPE of $EXPECT_ATAC_CELLS cells in scope"

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
b2_sha256_check "$MDIR/Topic$K.pkl" "$MSHA"
OUT="$RUN_DIR/$D_TOPICS/binarize"
b2_fresh_dir "$OUT"
b2_clean_env "$SCPLUS_ENV"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
export MPLCONFIGDIR="$OUT/.mpl"
{ echo "K=$K"; echo "TOPIC_EXCLUDE=$EXCL_RAW"; echo "TOPIC_K_SIGNED_OFF=$TOPIC_K_SIGNED_OFF";
  echo "TOPIC_EXCLUDE_SIGNED_OFF=$TOPIC_EXCLUDE_SIGNED_OFF"; echo "n_kept=$N_KEPT";
  echo "ntop=$TOPIC_NTOP method=ntop family=$TOPIC_FAMILY";
  echo "model=$MDIR/Topic$K.pkl sha256=$MSHA";
  echo "exclude_obs_values=$SPECIMEN_KEY=$EXCL_CSV cells_in_scope=$EXPECT_ATAC_CELLS_IN_SCOPE";
  echo "submitted_by=${SLURM_JOB_USER:-${USER:-unknown}} job=${SLURM_JOB_ID:-nojob}";
  echo "date=$(date -Is 2>/dev/null || date)"; } > "$OUT/decision.txt"

python "$B2_CODE/01_cistopic/run_cistopic.py" --stage binarize \
    --h5ad "$ATAC_H5AD" --exclude-obs-values "$SPECIMEN_KEY=$EXCL_CSV" \
    --expect-cells "$EXPECT_ATAC_CELLS_IN_SCOPE" --expect-cells-in-file "$EXPECT_ATAC_CELLS" \
    --models-from "$MDIR" --select-model "$K" --model-sha256 "$MSHA" \
    --exclude-topics ${EXCL[@]+"${EXCL[@]}"} \
    --binarize-methods ntop --ntop "$TOPIC_NTOP" \
    --region-set-folder "$RUN_DIR/$REGION_SET_FOLDER" --topic-family "$TOPIC_FAMILY" \
    --out-dir "$OUT" --guard-path "$GUARD" --skip-impute --skip-dars \
    2>&1 | tee "$OUT/run_cistopic.log"
RC=${PIPESTATUS[0]}

if [[ $RC -eq 0 ]]; then
    # folder == expected_beds.txt exactly, every BED matches SHA256SUMS, and the
    # count is the one the decision implies
    n_beds=$(wc -l < "$OUT/expected_beds.txt" | tr -d ' ')
    if [[ "$n_beds" != "$N_KEPT" ]]; then
        echo "BED COUNT $n_beds != K - excluded = $N_KEPT" >&2; RC=5
    fi
    if [[ "$(cd "$FAM" && LC_ALL=C ls -1A | LC_ALL=C sort)" != "$(cat "$OUT/expected_beds.txt")" ]]; then
        echo "FAMILY FOLDER MISMATCH: $FAM vs $OUT/expected_beds.txt" >&2; RC=5
    fi
    if command -v sha256sum >/dev/null 2>&1; then CHK=(sha256sum -c --quiet); else CHK=(shasum -a 256 -c --quiet); fi
    ( cd "$FAM" && "${CHK[@]}" "$OUT/SHA256SUMS" ) || { echo "SHA256SUMS check failed in $FAM" >&2; RC=5; }
    echo "BEDs      : $n_beds in $FAM (excluded: $EXCL_RAW)"
fi
[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
b2_finish "$RC"
