#!/usr/bin/env bash
#SBATCH --job-name=aml_characterize_dropped
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err
# =============================================================================
# A6 part (b) -- AML: what ARE the dropped peaks?
# =============================================================================
# A SEPARATE script from slurm/b2_characterize_dropped.sbatch because the AML ATAC
# labels live in the h5ad itself (obs granja_predicted_celltype), not in a sidecar
# transfer table, so the healthy script's --obs-tsv/--obs-id-col path and its three
# ATAC_LABELS_* config variables do not exist here.
#
# A6 part (a) FAILED on this cohort: 72.78% representable against the >= ~80% rule
# (healthy build 1: 81.2%), 154,037 peaks dropped of which 131,720 have ZERO overlap
# with any SCREEN region. Part (a) says HOW MUCH is lost; this job says WHAT, which
# is what decides whether the loss is cheap or expensive:
#   prevalence  -- in how many cells is the peak open? technical peaks: few.
#   strength    -- mean accessibility, same logic, continuous.
#   specificity -- max-group mean / mean over groups, read BY CELL TYPE and, as the
#                  AML addition Ted approved 2026-12-17, ALSO BY PATIENT, so a
#                  loss concentrated in patient-restricted elements is visible.
# Both readings come from ONE streaming pass; a second pass over 565,842 peaks to
# get the second reading would double the I/O for nothing.
# If the two readings disagree in direction the script says so and takes no verdict
# from the second -- A6 sends that case back to Ted.
#
# Inputs (all checked before any read):
#   ATAC_H5AD   pinned
#   $RUN_DIR/$D_DB_LOCAL/peak_overlap_audit.per_peak.csv  -- uploaded by Ted from the
#       LOCAL audit, with crosscheck.txt beside it. Its sha256 is passed at submit:
#       sbatch --export=ALL,...,B2_AUDIT_PER_PEAK_SHA256=<sha256> ...
#   $RUN_DIR/$D_DB_LOCAL/crosscheck.txt -- line 1 exactly 'CROSSCHECK PASS' and a line
#       'per_peak_sha256=<sha256>' equal to B2_AUDIT_PER_PEAK_SHA256.
# Output: $RUN_DIR/$D_DBCHAR/ (fresh) -> rsync back -> 04_db/db_decision_rule.py
# =============================================================================
set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_characterize_dropped

: "${D_DB_LOCAL:?D_DB_LOCAL missing from aml.env}"
: "${D_DBCHAR:?D_DBCHAR missing from aml.env}"
# No apostrophe in this message: inside ${VAR:?word} bash parses a single quote
# as opening a quoted section even within double quotes, and the script then dies
# with 'unexpected EOF while looking for matching'.
: "${B2_AUDIT_PER_PEAK_SHA256:?pass the per-peak sha256 from the local audit: sbatch --export=ALL,...,B2_AUDIT_PER_PEAK_SHA256=<sha> ...}"

AUDIT_CSV="$RUN_DIR/$D_DB_LOCAL/peak_overlap_audit.per_peak.csv"
MARK="$RUN_DIR/$D_DB_LOCAL/crosscheck.txt"
[[ -f "$AUDIT_CSV" ]] || b2_die "no audit CSV at $AUDIT_CSV -- rsync the local audit outputs up first"
[[ -f "$MARK" ]] || b2_die "no cross-check marker $MARK -- upload crosscheck.txt from the local audit"
[[ "$(head -1 "$MARK")" == "CROSSCHECK PASS" ]] || \
    b2_die "cross-check marker says '$(head -1 "$MARK")', not 'CROSSCHECK PASS' -- stopped for Ted"
grep -qx "per_peak_sha256=$B2_AUDIT_PER_PEAK_SHA256" "$MARK" || \
    b2_die "cross-check marker is not bound to this audit CSV (per_peak_sha256 != B2_AUDIT_PER_PEAK_SHA256)"
echo "marker OK CROSSCHECK PASS, bound to per-peak sha256 ${B2_AUDIT_PER_PEAK_SHA256:0:16}"
b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"
b2_sha256_check "$AUDIT_CSV" "$B2_AUDIT_PER_PEAK_SHA256"

OUT="$RUN_DIR/$D_DBCHAR"
b2_fresh_dir "$OUT"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUT"
cd "$OUT" || b2_die "cannot cd $OUT"

rc=0
# AML: labels come from the h5ad obs, so there is no --obs-tsv. --group-key-2 adds
# the by-patient reading beside the cell-type one, in the same streaming pass.
python "$B2_CODE/04_db/characterize_dropped.py" \
    --atac         "$ATAC_H5AD" \
    --per-peak     "$AUDIT_CSV" \
    --group-key    "$PURITY_ATAC_LABEL_KEY" \
    --group-key-2  "$PAIR_GROUP_KEY" \
    --require-complete-audit \
    --no-plot \
    --out          "$OUT/dropped_characterization" 2>&1 | tee "$OUT/characterize_dropped.log"
rc_c=${PIPESTATUS[0]}
if (( rc_c != 0 )); then
    echo "ERROR: characterize_dropped.py exit $rc_c -- matched test not run" >&2; rc=1
else
    # The prevalence-MATCHED test is the primary one, and it must run on BOTH
    # readings. The naive statistic is confounded whichever grouping it comes from
    # -- on this cohort the naive cell-type effect was +0.152 and collapsed to
    # -0.0265 once matched, so reporting an unmatched by-patient number would be
    # reporting exactly the statistic this analysis exists to distrust.
    for COL in specificity "specificity_by_${PAIR_GROUP_KEY}"; do
        TAG="${COL#specificity_by_}"; [[ "$COL" == specificity ]] && TAG="celltype"
        python "$B2_CODE/04_db/reanalyze_dropped.py" \
            --per-peak           "$OUT/dropped_characterization.per_peak.csv" \
            --specificity-column "$COL" \
            --out                "$OUT/dropped_stratified_$TAG" 2>&1 \
            | tee "$OUT/reanalyze_dropped_$TAG.log"
        rc_r=${PIPESTATUS[0]}
        (( rc_r == 0 )) || { echo "ERROR: reanalyze_dropped.py on $COL exit $rc_r" >&2; rc=1; }
    done
fi

( cd "$OUT" && if command -v sha256sum >/dev/null 2>&1; then H="sha256sum"; else H="shasum -a 256"; fi
  find . -type f ! -name SHA256SUMS | LC_ALL=C sort | while IFS= read -r f; do $H "$f"; done > SHA256SUMS )
echo "-------------------------------------------------------------"
echo "A6 part (a) FAILED already (72.78% < ~80%). This job answers WHAT was lost."
echo "next: rsync $OUT back; read the by-cell-type and BY-PATIENT specificity side by side."
b2_finish "$rc"
