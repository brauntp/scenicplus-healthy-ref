#!/usr/bin/env bash
# =============================================================================
# AML topics: how distinct are the topics, within and across K (A7 checkpoint)
# =============================================================================
# Runs AFTER aml_topics_select.sbatch and BEFORE any binarisation. The metric
# curves name a best K of the grid; they cannot say whether the extra topics of
# the larger models are new programs or one program split into near-copies.
# This job measures that, on the region sets the binarise stage would write.
#
# Writes ONE fresh directory $RUN_DIR/$D_TOPICS/overlap/: the full Jaccard
# matrices within and across the compared K, per-topic best-partner and fan-out
# tables annotated with each topic's top patient, region coverage, and
# topic_overlap_report.txt. It writes NO BED, creates no region-set folder, and
# selects no K -- Ted decides (S6b-2, A7).
#
# Read-only on the models: each is sha256-checked against its own lda_manifest.
# One model is resident at a time; the dense topic-by-region matrix at K=150 is
# 565,842 x 150 float64 = 679 MB, doubled by the smoothing copy inside
# binarize_topics, so the peak is a few GB and 32G is ample headroom.
#
# Usage (Ted confirms resources at submit):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --cpus-per-task=1 --mem=32G --time=02:00:00 --export=ALL,B2_CODE=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml,B2_ENV=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml/config/aml.env /home/groups/MaxsonLab/braun/analysis/scenicplus-aml/slurm/aml_topics_overlap.sbatch
# =============================================================================
#SBATCH --job-name=aml_topics_overlap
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
b2_init aml_topics_overlap
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"
b2_require_gate "$RUN_DIR/$D_TOPICS/selection/SELECTION_CHECKPOINT.txt" "TOPIC SELECTION REPORTED"

# --- everything below, down to b2_fresh_dir, refuses BEFORE any output exists ---
GUARD="$RUN_DIR/$CISTOPIC_OBJ_GUARD_REL"
[[ -e "$GUARD" || -L "$GUARD" ]] && b2_die "GUARD: $GUARD exists -- it must stay absent"
# This job must never be mistaken for the binarise stage: if the family folder is
# already there, a K has been chosen and this diagnostic is after the fact.
FAM="$RUN_DIR/$REGION_SET_FOLDER/$TOPIC_FAMILY"
[[ -e "$FAM" || -L "$FAM" ]] && b2_die "$FAM exists -- topics are already binarised; this check belongs BEFORE that"

[[ -n "$TOPIC_OVERLAP_KS" ]] || b2_die "TOPIC_OVERLAP_KS is empty (the K values to compare)"
[[ -n "$TOPIC_OVERLAP_REPORT" ]] || b2_die "TOPIC_OVERLAP_REPORT is empty (the levels to report at)"
read -r -a OKS <<< "$TOPIC_OVERLAP_KS"
(( ${#OKS[@]} >= 2 )) || b2_die "TOPIC_OVERLAP_KS needs two or more values, got '$TOPIC_OVERLAP_KS'"
for K in "${OKS[@]}"; do
    in_grid=0; for g in $TOPIC_GRID; do [[ "$g" == "$K" ]] && in_grid=1; done
    (( in_grid )) || b2_die "TOPIC_OVERLAP_KS value $K is not in TOPIC_GRID ($TOPIC_GRID)"
done
echo "compare   : K ${OKS[*]} at ntop=$TOPIC_NTOP"

MODELS="$RUN_DIR/$D_TOPICS/models"
[[ -d "$MODELS" ]] || b2_die "no models directory $MODELS (run aml_topics_array.sbatch first)"
mf() { awk -F'\t' -v k="$2" '$1==k {print $2}' "$MODELS/K$1/lda_manifest.tsv"; }
mf_is() {   # mf_is K KEY WANT
    local got; got="$(mf "$1" "$2")"
    [[ "$got" == "$3" ]] || b2_die "K=$1 manifest $2='$got', expected '$3' -- this model was not trained on the pinned A3 input"
}
EXCL_CSV="$(echo "$EXCLUDE_SPECIMENS" | tr -s ' ' ',' | sed 's/^,//; s/,$//')"
[[ -n "$EXCL_CSV" ]] || b2_die "EXCLUDE_SPECIMENS is empty; A3 excludes two specimens"
for K in "${OKS[@]}"; do
    [[ -f "$MODELS/K$K/Topic$K.pkl" && -f "$MODELS/K$K/lda_manifest.tsv" ]] || \
        b2_die "model K=$K incomplete in $MODELS/K$K"
    mf_is "$K" h5ad "$ATAC_H5AD"
    mf_is "$K" n_cells "$EXPECT_ATAC_CELLS_IN_SCOPE"
    mf_is "$K" n_regions "$EXPECT_ATAC_PEAKS"
    mf_is "$K" exclude_obs_values "$SPECIMEN_KEY=$EXCL_CSV"
    [[ -d "$RUN_DIR/$D_TOPICS/selection/topic_qc/K$K" ]] || \
        b2_die "no selection topic_qc for K=$K; the patient annotation comes from there"
done

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
OUT="$RUN_DIR/$D_TOPICS/overlap"
b2_fresh_dir "$OUT"
b2_clean_env "$SCPLUS_ENV"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
export MPLCONFIGDIR="$OUT/.mpl"

python "$B2_CODE/01_cistopic/topic_overlap.py" \
    --models-from "$MODELS" --ks "${OKS[@]}" --ntop "$TOPIC_NTOP" --levels $TOPIC_OVERLAP_REPORT \
    --h5ad "$ATAC_H5AD" --exclude-obs-values "$SPECIMEN_KEY=$EXCL_CSV" \
    --expect-cells "$EXPECT_ATAC_CELLS_IN_SCOPE" --expect-cells-in-file "$EXPECT_ATAC_CELLS" \
    --flags-from "$RUN_DIR/$D_TOPICS/selection/topic_qc" \
    --out-dir "$OUT/report" 2>&1 | tee "$OUT/topic_overlap.log"
RC=${PIPESTATUS[0]}
[[ $RC -eq 0 ]] || b2_finish "$RC"

[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
[[ -e "$FAM" || -L "$FAM" ]] && { echo "REGION SETS WRITTEN: $FAM -- this job must not binarise" >&2; b2_finish 3; }
if [[ -n "$(find "$OUT" -name '*.bed' -print -quit)" ]]; then
    echo "BED FILES WRITTEN under $OUT -- this job must not binarise" >&2; b2_finish 3
fi
echo "done      : $OUT/report/topic_overlap_report.txt (nothing binarised, no K selected)"
b2_finish 0
