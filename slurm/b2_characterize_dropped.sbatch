#!/usr/bin/env bash
#SBATCH --job-name=b2_characterize_dropped
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err
# =============================================================================
# S5 step 3 (G2 input (b); change 8): the build-1 prevalence-matched test, re-run on
# build-2 ATAC with the S2 labels.
# =============================================================================
# Provenance of build 1's 'prevalence-matched effect -0.0195' (docs/DATABASE_DECISION.md):
#   peak_overlap_audit.py -> <prefix>.per_peak.csv (representable flag per peak)
#   characterize_dropped.py --per-peak that CSV -> dropped_characterization.per_peak.csv
#       (prevalence, strength, specificity = max-group mean / mean over groups)
#   reanalyze_dropped.py --per-peak dropped_characterization.per_peak.csv
#       -> 1:1 nearest-neighbour prevalence matching (2% tolerance, seed 0),
#          rank-biserial of specificity, dropped vs retained = 'matched.effect'.
# So this job NEEDS the audit's per-peak CSV and runs AFTER the local audit (it cannot
# run in parallel with the region-list job as the spec's step-3 wording suggests).
#
# Inputs (all checked before any read):
#   ATAC_H5AD           pinned (S1)
#   ATAC_LABELS_TSV     pinned (S2), joined BY NAME on ATAC_LABELS_ID_COL, group ATAC_GROUP_KEY
#   $RUN_DIR/$D_DB_LOCAL/audit_screen_build2.per_peak.csv  -- uploaded by Ted from the local
#       audit; its sha256 is printed by scripts/10_local_db_audit.py and passed at submit:
#       sbatch --export=ALL,B2_AUDIT_PER_PEAK_SHA256=<sha256> ...
#   $RUN_DIR/$D_DB_LOCAL/crosscheck.txt -- marker from the local audit (Ted, B5): the job
#       refuses unless line 1 is exactly 'CROSSCHECK PASS' and a line
#       'per_peak_sha256=<sha256>' equals B2_AUDIT_PER_PEAK_SHA256.
# Output: $RUN_DIR/$D_DBCHAR/ (fresh): dropped_characterization.{summary.json,per_peak.csv},
#         dropped_stratified.{summary.json,strata.csv} -> rsync back -> 04_db/db_decision_rule.py
# =============================================================================
set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init characterize_dropped

# build2.env additions this job uses (exact lines requested from Ted; see report)
: "${D_DB_LOCAL:?D_DB_LOCAL missing from build2.env}"
: "${D_DBCHAR:?D_DBCHAR missing from build2.env}"
: "${B2_AUDIT_PER_PEAK_SHA256:?pass the audit per-peak sha256 printed by 10_local_db_audit.py: sbatch --export=ALL,B2_AUDIT_PER_PEAK_SHA256=<sha> ...}"

AUDIT_CSV="$RUN_DIR/$D_DB_LOCAL/audit_screen_build2.per_peak.csv"
# B5 gate: the uploaded local-audit outputs must record a cross-check PASS bound to this CSV
MARK="$RUN_DIR/$D_DB_LOCAL/crosscheck.txt"
[[ -f "$MARK" ]] || b2_die "no cross-check marker $MARK -- upload crosscheck.txt from the local audit (S5 chain requires CROSSCHECK PASS)"
[[ "$(head -1 "$MARK")" == "CROSSCHECK PASS" ]] || \
    b2_die "cross-check marker says '$(head -1 "$MARK")', not 'CROSSCHECK PASS' -- S5 chain stopped for Ted"
grep -qx "per_peak_sha256=$B2_AUDIT_PER_PEAK_SHA256" "$MARK" || \
    b2_die "cross-check marker is not bound to this audit CSV (per_peak_sha256 line != B2_AUDIT_PER_PEAK_SHA256)"
echo "marker OK CROSSCHECK PASS, bound to per-peak sha256 ${B2_AUDIT_PER_PEAK_SHA256:0:16}"
b2_sha256_check "$ATAC_H5AD"   "$ATAC_H5AD_SHA256"
b2_sha256_check "$ATAC_LABELS_TSV" "$ATAC_LABELS_SHA256"
b2_sha256_check "$AUDIT_CSV"   "$B2_AUDIT_PER_PEAK_SHA256"

OUT="$RUN_DIR/$D_DBCHAR"
b2_fresh_dir "$OUT"
b2_activate "$PAIRING_ENV"          # numpy/pandas/h5py/scipy; the script's documented env
b2_env_record "$OUT"
cd "$OUT" || b2_die "cannot cd $OUT"

rc=0
python "$B2_CODE/04_db/characterize_dropped.py" \
    --atac       "$ATAC_H5AD" \
    --per-peak   "$AUDIT_CSV" \
    --obs-tsv    "$ATAC_LABELS_TSV" \
    --obs-id-col "$ATAC_LABELS_ID_COL" \
    --group-key  "$ATAC_GROUP_KEY" \
    --require-complete-audit \
    --no-plot \
    --out        "$OUT/dropped_characterization" 2>&1 | tee "$OUT/characterize_dropped.log"
rc_c=${PIPESTATUS[0]}
if (( rc_c != 0 )); then
    echo "ERROR: characterize_dropped.py exit $rc_c -- matched test not run" >&2; rc=1
else
    python "$B2_CODE/04_db/reanalyze_dropped.py" \
        --per-peak "$OUT/dropped_characterization.per_peak.csv" \
        --out      "$OUT/dropped_stratified" 2>&1 | tee "$OUT/reanalyze_dropped.log"
    rc_r=${PIPESTATUS[0]}
    (( rc_r == 0 )) || { echo "ERROR: reanalyze_dropped.py exit $rc_r" >&2; rc=1; }
fi

( cd "$OUT" && if command -v sha256sum >/dev/null 2>&1; then H="sha256sum"; else H="shasum -a 256"; fi
  find . -type f ! -name SHA256SUMS | LC_ALL=C sort | while IFS= read -r f; do $H "$f"; done > SHA256SUMS )
echo "-------------------------------------------------------------"
echo "next: rsync $OUT back; python 04_db/db_decision_rule.py (see its --help)"
b2_finish "$rc"
