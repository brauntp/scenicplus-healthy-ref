#!/bin/bash
# AML DAR region sets (A7). Separate from the healthy region_sets.sbatch; that
# script is untouched.
#
# Differences from healthy, all of them approved decisions:
#   - groups are the LINEAGE of each metacell read from purity.tsv, not an obs
#     key. DAR_MAJORITY_SOURCE picks the side: atac -> atac_top_lineage. The RNA
#     and ATAC members of a metacell are DIFFERENT cells paired by GLUE
#     proximity, so the ATAC label is the one that describes the accessibility
#     being tested.
#   - a label absent from the crosswalk is kept as its own explicit group
#     (DAR_UNMAPPED_RULE=keep_as_group), never dropped. On this cohort no
#     metacell is unmapped, so the rule does not fire; it stays in because a
#     re-run on other data may need it.
#   - independence is counted per patient:
#       indep(lineage) = SUM_patients n_metacells(patient,lineage)/oversample(patient)
#     using each patient's ORIGINAL pre-cap oversample. Without --indep-by-patient
#     the denominator is a single cohort oversample, which this cohort does not
#     have: the A4 cap changed 19 of 37 patients and left the rest alone.
#
# Usage:
#   sbatch --export=ALL,B2_CODE=<clone>,B2_ENV=<clone>/config/aml.env <clone>/slurm/aml_region_sets.sbatch
#
#SBATCH --job-name=aml_region_sets
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_region_sets
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

H5MU="$RUN_DIR/$PAIRED_H5MU"
DIAG="$RUN_DIR/$PAIRING_DIAGNOSTICS"
PURITY="$RUN_DIR/$PAIRING_PURITY"
FAMDIR="$RUN_DIR/$REGION_SET_FOLDER/$DAR_FAMILY"

# --- preconditions, ALL of them before the first mkdir, so a refusal leaves
# --- nothing behind and the legitimate re-run is not blocked by our own debris
[[ -f "$H5MU"   ]] || b2_die "paired object not found: $H5MU"
[[ -f "$DIAG"   ]] || b2_die "pairing diagnostics not found: $DIAG (authoritative oversample per patient)"
[[ -f "$PURITY" ]] || b2_die "purity table not found: $PURITY (carries the lineage per metacell)"
[[ -e "$FAMDIR" ]] && b2_die "$FAMDIR exists; refusing to overwrite"

case "$DAR_MAJORITY_SOURCE" in
    atac|rna) LIN_COL="${DAR_MAJORITY_SOURCE}_top_lineage" ;;
    *) b2_die "DAR_MAJORITY_SOURCE must be atac or rna, got: $DAR_MAJORITY_SOURCE" ;;
esac
head -1 "$PURITY" | tr '\t' '\n' | grep -qx "$LIN_COL" \
    || b2_die "column $LIN_COL is not in $PURITY (DAR_MAJORITY_SOURCE=$DAR_MAJORITY_SOURCE)"

[[ "$DAR_UNMAPPED_RULE" == "keep_as_group" ]] \
    || b2_die "only DAR_UNMAPPED_RULE=keep_as_group is implemented, got: $DAR_UNMAPPED_RULE"
MERGE="unmapped,not_comparable=$DAR_UNMAPPED_GROUP_NAME"

OUTDIR="$RUN_DIR/$D_DAR"
b2_fresh_dir "$OUTDIR"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUTDIR"
echo "lineage source : $LIN_COL  (DAR_MAJORITY_SOURCE=$DAR_MAJORITY_SOURCE)"
echo "unmapped rule  : $MERGE"
echo "flagged (carried, NOT excluded): ${PAIRING_FLAGGED_PATIENTS:-none}"

echo "=== [0] self-test ==="
python "$B2_CODE/01_cistopic/region_sets_from_metacells.py" --self-test || b2_die "self-test failed"

echo "=== [1] DAR statistics (staging BEDs are not used) ==="
python "$B2_CODE/01_cistopic/region_sets_from_metacells.py" \
    --h5mu "$H5MU" \
    --group-tsv "$PURITY" --group-tsv-key "$LIN_COL" --group-tsv-id-col metacell \
    --merge-values "$MERGE" \
    --patient-key "$H5MU_GROUP_KEY" --indep-by-patient \
    --composition-out "$OUTDIR/lineage_composition.tsv" \
    --out-dir "$OUTDIR/staging" --family "$DAR_FAMILY" \
    --fdr "$DAR_FDR" --min-independent "$DAR_MIN_INDEPENDENT" \
    --diagnostics "$DIAG" --dump-stats "$OUTDIR/dar_stats.npz" 2>&1 | tee "$OUTDIR/generator.log"
GEN_RC=${PIPESTATUS[0]}
[[ $GEN_RC -eq 0 ]] || b2_finish "$GEN_RC"

echo "=== [2] top-N sweep (report only) ==="
# shellcheck disable=SC2086
python "$B2_CODE/01_cistopic/choose_dar_threshold.py" --stats "$OUTDIR/dar_stats.npz" \
    --fdr "$DAR_FDR" --top-n $DAR_TOP_N_REPORT 2>&1 | tee "$OUTDIR/sweep_topn.txt"

echo "=== [3] conditional equal-N write (S6a) ==="
python "$B2_CODE/01_cistopic/choose_dar_threshold.py" --stats "$OUTDIR/dar_stats.npz" \
    --fdr "$DAR_FDR" --top-n "$DAR_TOP_N" --require-full --require-positive \
    --expect-groups "$EXPECT_DAR_GROUPS" \
    --independence-from "$OUTDIR/staging/$DAR_FAMILY.summary.json" \
    --provisional-below "$DAR_PROVISIONAL_BELOW" \
    --out-dir "$RUN_DIR/$REGION_SET_FOLDER" --family "$DAR_FAMILY" \
    --summary-out "$OUTDIR/$DAR_FAMILY.summary.json" --write 2>&1 | tee "$OUTDIR/write.log"
WR_RC=${PIPESTATUS[0]}
if [[ $WR_RC -eq 4 ]]; then
    echo "NOT WRITTEN: S6a condition failed -- bring $OUTDIR/sweep_topn.txt and write.log to Ted."
    b2_finish 4
fi
[[ $WR_RC -eq 0 ]] || b2_finish "$WR_RC"

N_BED=$(find "$FAMDIR" -maxdepth 1 -name '*.bed' | wc -l)
echo "wrote $N_BED BEDs to $FAMDIR (expected $EXPECT_DAR_GROUPS)"
( cd "$FAMDIR" && sha256sum ./*.bed > "$OUTDIR/$DAR_FAMILY.SHA256SUMS" )
[[ "$N_BED" -eq "$EXPECT_DAR_GROUPS" ]] || b2_die "BED count $N_BED != $EXPECT_DAR_GROUPS"
echo "Next: topics (04_topics). The cisTarget database decision (A6) is still OPEN"
echo "and gates motif enrichment, not this stage."
b2_finish 0
