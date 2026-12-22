#!/usr/bin/env bash
# =============================================================================
# Region-arm coverage: what can the PREBUILT database even see? (A6, Ted 2026-12-22)
# =============================================================================
# Writes, for every region of every region-set family, the flag that the
# comparison arm's output has to be read against:
#   measurable                  the region is representable in the prebuilt db
#   unmeasurable_in_prebuilt_db it is NOT -- so "no signal" there means NOT
#                               MEASURABLE in healthy, and never "absent in healthy"
#   not_in_audit                fatal: a region the audit never scored
# It joins on COORDINATES, never on the BED name column, which is a within-set
# rank id (NK_187) and differs for the same region in a different set.
#
# This must run BEFORE any enrichment output of the comparison arm is read. The
# DAR families were measured on 2026-12-21; the 150 topic BEDs (job 11809614) were
# not, because they did not exist yet -- that is what this run adds.
#
# Read-only on everything: the audit CSV is sha256-pinned, the BEDs are not touched.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --cpus-per-task=1 --mem=16G --time=00:30:00 --export=ALL,B2_CODE=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml,B2_ENV=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml/config/aml.env /home/groups/MaxsonLab/braun/analysis/scenicplus-aml/slurm/aml_region_arm_coverage.sbatch
# =============================================================================
#SBATCH --job-name=aml_region_arm_coverage
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_region_arm_coverage
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

AUDIT="$RUN_DIR/$D_DB_LOCAL/$REGION_ARM_AUDIT_REL"
[[ -n "$REGION_ARM_FAMILIES" ]] || b2_die "REGION_ARM_FAMILIES is empty"
read -r -a FAMS <<< "$REGION_ARM_FAMILIES"
for F in "${FAMS[@]}"; do
    D="$RUN_DIR/$REGION_SET_FOLDER/$F"
    [[ -d "$D" ]] || b2_die "region-set family not found: $D"
    n=$(find "$D" -maxdepth 1 -name '*.bed' | wc -l | tr -d ' ')
    (( n > 0 )) || b2_die "$D holds no BED file"
    echo "family    : $F ($n BEDs)"
done
b2_sha256_check "$AUDIT" "$REGION_ARM_AUDIT_SHA256"
OUT="$RUN_DIR/$D_REGION_ARM"
b2_fresh_dir "$OUT"
b2_clean_env "$PAIRING_ENV"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUT"

RC=0
for F in "${FAMS[@]}"; do
    SETS="$RUN_DIR/$REGION_SET_FOLDER/$F"
    N=$(find "$SETS" -maxdepth 1 -name '*.bed' | wc -l | tr -d ' ')
    python "$B2_CODE/04_db/region_arm_coverage.py" \
        --audit "$AUDIT" --audit-sha256 "$REGION_ARM_AUDIT_SHA256" \
        --region-sets "$SETS" --expect-sets "$N" \
        --out "$OUT/$F" 2>&1 | tee "$OUT/$F.log"
    rc=${PIPESTATUS[0]}
    [[ $rc -eq 0 ]] || { RC=$rc; echo "family $F FAILED (exit $rc)" >&2; break; }
done

if [[ $RC -eq 0 ]]; then
    for F in "${FAMS[@]}"; do
        [[ -f "$OUT/$F.by_set.csv" && -f "$OUT/$F.per_region.csv" && -f "$OUT/$F.summary.json" ]] \
            || { echo "family $F: outputs missing" >&2; RC=5; }
    done
fi
if [[ $RC -eq 0 ]]; then
    ( cd "$OUT" && sha256sum ./*.csv ./*.json > SHA256SUMS ) || RC=5
    echo "REGION ARM COVERAGE REPORTED" > "$OUT/REGION_ARM_RESULT.txt"
    { echo "job ${SLURM_JOB_ID:-nojob}  $(date -Is 2>/dev/null || date)";
      echo "audit $AUDIT ($REGION_ARM_AUDIT_SHA256)";
      for F in "${FAMS[@]}"; do echo "-- $F"; sed -n 1,40p "$OUT/$F.summary.json"; done
    } >> "$OUT/REGION_ARM_RESULT.txt"
    cat "$OUT/REGION_ARM_RESULT.txt"
fi
b2_finish "$RC"
