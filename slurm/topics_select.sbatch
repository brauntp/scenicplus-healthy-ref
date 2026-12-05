#!/usr/bin/env bash
# =============================================================================
# Topic-model SELECTION CHECKPOINT + topic QC flags -- BUILD 2 (S6b-2, S6b-4)
# =============================================================================
# After every array task finished. Writes ONE fresh directory
# $RUN_DIR/04_topics/selection/:
#   report/   topic_selection.py over ALL grid models: the four metric curves
#             (Mimno 2011 coherence, log-likelihood, Cao_Juan_2009, Arun_2010; raw and
#             rescaled), evaluate_models' proposed K, each metric's own best K:
#             selection_report.txt, topic_metrics.tsv, topic_metric_curves.png/.pdf,
#             evaluate_models.pdf, models_provenance.tsv
#   topic_qc/K{N}/  topic_qc.py for EVERY grid model (so the flags are in view
#             whatever K Ted picks): F1 specimen >= TOPIC_QC_F1_SPECIMEN, F2 |rho| >=
#             TOPIC_QC_F2_RHO vs log10 nFrags and vs TSSEnrichment, F3 emulsion >=
#             TOPIC_QC_F3_EMULSION, F4 pycisTopic compute_topic_metrics (reported),
#             beside each topic's cell-type composition. FLAGS ONLY.
#   SELECTION_CHECKPOINT.txt  first line 'TOPIC SELECTION REPORTED' (binarise gate)
# NOTHING is binarised and no region set is written. Ted chooses K and any topic
# exclusions from these files, then submits topics_binarize.sbatch.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   sbatch --cpus-per-task=1 --mem=32G --time=08:00:00 \
#       /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/topics_select.sbatch
# Resources are PROPOSALS (Ted confirms at submit).
# =============================================================================
#SBATCH --job-name=b2_topics_select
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
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init topics_select
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

GUARD="$RUN_DIR/$CISTOPIC_OBJ_GUARD_REL"
[[ -e "$GUARD" || -L "$GUARD" ]] && b2_die "GUARD: $GUARD exists -- it must stay absent"
MODELS="$RUN_DIR/$D_TOPICS/models"
[[ -d "$MODELS" ]] || b2_die "no models directory $MODELS (run topics_array.sbatch first)"
read -r -a GRID <<< "$TOPIC_GRID"
for K in "${GRID[@]}"; do
    [[ -f "$MODELS/K$K/Topic$K.pkl" && -f "$MODELS/K$K/lda_manifest.tsv" ]] || \
        b2_die "grid model K=$K incomplete in $MODELS/K$K (array task unfinished or failed)"
done

b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
b2_sha256_check "$STAGE27_H5AD" "$STAGE27_H5AD_SHA256"
b2_sha256_check "$ATAC_LABELS_TSV" "$ATAC_LABELS_SHA256"
OUT="$RUN_DIR/$D_TOPICS/selection"
b2_fresh_dir "$OUT"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
export MPLCONFIGDIR="$OUT/.mpl"      # matplotlib cache inside this job's own output dir

echo "=== [1] selection: metric curves + evaluate_models proposal (no binarisation) ==="
mkdir "$OUT/report"
# shellcheck disable=SC2086
python "$B2_CODE/01_cistopic/topic_selection.py" \
    --models-from "$MODELS" --expect-grid $TOPIC_GRID --h5ad "$ATAC_H5AD" \
    --out-dir "$OUT/report" 2>&1 | tee "$OUT/topic_selection.log"
RC=${PIPESTATUS[0]}
[[ $RC -eq 0 ]] || b2_finish "$RC"

echo "=== [2] topic QC flags (S6b-4) for every grid model ==="
mkdir "$OUT/topic_qc"
for K in "${GRID[@]}"; do
    SHA="$(awk -F'\t' -v k="model_K${K}_sha256" '$1==k {print $2}' "$MODELS/K$K/lda_manifest.tsv")"
    [[ "$SHA" =~ ^[0-9a-f]{64}$ ]] || b2_die "no model sha256 for K=$K in its lda_manifest.tsv"
    python "$B2_CODE/01_cistopic/topic_qc.py" \
        --model "$MODELS/K$K/Topic$K.pkl" --model-sha256 "$SHA" --h5ad "$ATAC_H5AD" \
        --covariates-h5ad "$STAGE27_H5AD" \
        --labels-tsv "$ATAC_LABELS_TSV" --labels-id-col "$ATAC_LABELS_ID_COL" --labels-col "$ATAC_GROUP_KEY" \
        --f1-specimen "$TOPIC_QC_F1_SPECIMEN" --f2-rho "$TOPIC_QC_F2_RHO" --f3-emulsion "$TOPIC_QC_F3_EMULSION" \
        --out-dir "$OUT/topic_qc/K$K" 2>&1 | tee "$OUT/topic_qc_K$K.log"
    RC=${PIPESTATUS[0]}
    [[ $RC -eq 0 ]] || b2_finish "$RC"
done

{
    echo "TOPIC SELECTION REPORTED"
    echo "job ${SLURM_JOB_ID:-nojob}  $(date -Is 2>/dev/null || date)"
    grep -E '^evaluate_models proposed K|^re-computed|^each metric|^metrics ' "$OUT/report/selection_report.txt"
    for K in "${GRID[@]}"; do
        echo "K=$K: $(grep -E 'topics carry at least one flag' "$OUT/topic_qc/K$K/topic_qc_report.txt")"
    done
    echo "Ted decides: K (from TOPIC_GRID) and the topic exclusion list (may be empty), then:"
    echo "  TOPIC_K=K TOPIC_EXCLUDE=none sbatch \$B2_CODE/slurm/topics_binarize.sbatch"
    echo "  (TOPIC_EXCLUDE = 'none' or 1-based topic numbers joined by ':' e.g. 3:17 -- not commas,"
    echo "   which sbatch --export would split)"
} > "$OUT/SELECTION_CHECKPOINT.txt"
cat "$OUT/SELECTION_CHECKPOINT.txt"
[[ -e "$GUARD" || -L "$GUARD" ]] && { echo "GUARD VIOLATION: $GUARD exists" >&2; b2_finish 3; }
b2_finish 0
