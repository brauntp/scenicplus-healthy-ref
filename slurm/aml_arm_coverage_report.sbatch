#!/usr/bin/env bash
# =============================================================================
# Which discovery eRegulons could the COMPARISON arm even have seen? (A12, A13)
# =============================================================================
# Joins each discovery eRegulon's regions to the measured per-region coverage
# and reports, per eRegulon, how much of it the prebuilt database can represent.
# An eRegulon absent from the comparison arm is then readable: mostly
# unmeasurable means the comparison could not test it, and says nothing about
# healthy; fully measurable means the comparison arm looked and did not call it,
# which is a result.
#
# REPORT ONLY. No cutoff on frac_measurable is applied anywhere -- where that
# line falls is Ted's decision, and the file is sorted so he can see the shape
# before drawing one.
#
# Both arms must have finished `main`, and aml_region_arm_coverage must have run
# (its marker is gated below) -- the whole point is that the two sets of numbers
# come from ONE coverage job rather than from a stale copy.
#
# Reads two eRegulon TSVs (~100 MB) and the coverage CSVs. It never opens
# scplusmdata.h5mu.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   A=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml
#   sbatch --cpus-per-task=2 --mem=16G --time=00:30:00 --export=ALL,B2_CODE=$A,B2_ENV=$A/config/aml.env $A/slurm/aml_arm_coverage_report.sbatch
# =============================================================================
#SBATCH --job-name=aml_arm_coverage_report
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_arm_coverage_report
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"
b2_require_gate "$RUN_DIR/$D_REGION_ARM/REGION_ARM_RESULT.txt" "REGION ARM COVERAGE REPORTED"

DISC="$RUN_DIR/$SCPLUS_DISCOVERY_DIR/eRegulon_direct.tsv"
COMP="$RUN_DIR/$SCPLUS_COMPARISON_DIR/eRegulon_direct.tsv"
for F in "$DISC" "$COMP"; do
    [[ -s "$F" ]] || b2_die "eRegulon table missing or empty: $F (run '<arm> main' first)"
done
# The comparison arm's whole TF universe, not just the TFs it called: 9 of the 98
# TFs behind the discovery-only eRegulons are absent from it (2026-12-23), and
# those absences are structural, not findings.
COMP_TFS="$RUN_DIR/$SCPLUS_COMPARISON_DIR/tf_names.txt"
[[ -s "$COMP_TFS" ]] || b2_die "comparison arm tf_names.txt missing or empty: $COMP_TFS"

[[ -n "$REGION_ARM_FAMILIES" ]] || b2_die "REGION_ARM_FAMILIES is empty"
read -r -a FAMS <<< "$REGION_ARM_FAMILIES"
COV=()
for F in "${FAMS[@]}"; do
    C="$RUN_DIR/$D_REGION_ARM/$F.per_region.csv"
    [[ -s "$C" ]] || b2_die "coverage table missing for family $F: $C"
    COV+=("$C")
    echo "coverage  : $F"
done
# Every family measured by the coverage job must be passed in, or regions silently
# fall outside the denominator. The report counts those, but a missing family is a
# submission error, not something to discover in a column.
n_have=$(find "$RUN_DIR/$D_REGION_ARM" -maxdepth 1 -name '*.per_region.csv' | wc -l | tr -d ' ')
(( n_have == ${#COV[@]} )) || b2_die "$n_have per_region.csv files exist but REGION_ARM_FAMILIES names ${#COV[@]}"

OUT="$RUN_DIR/$D_REPORT/arm_coverage"
mkdir -p "$RUN_DIR/$D_REPORT"; b2_fresh_dir "$OUT"
b2_clean_env "$PAIRING_ENV"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUT"

python "$B2_CODE/05_report/arm_coverage_report.py" \
    --discovery "$DISC" --comparison "$COMP" --comparison-tf-names "$COMP_TFS" \
    --coverage "${COV[@]}" --out-dir "$OUT" 2>&1 | tee "$OUT/run.log"
RC=${PIPESTATUS[0]}

if [[ $RC -eq 0 ]]; then
    for F in ARM_COVERAGE_REPORT.txt discovery_eregulon_coverage.tsv \
             absent_from_comparison.tsv comparison_only_eregulons.tsv; do
        [[ -s "$OUT/$F" ]] || { echo "output missing or empty: $F" >&2; RC=5; }
    done
fi
if [[ $RC -eq 0 ]]; then
    head -1 "$OUT/ARM_COVERAGE_REPORT.txt" | grep -q '^ARM COVERAGE REPORTED' \
        || { echo "report marker line missing" >&2; RC=5; }
fi
if [[ $RC -eq 0 ]]; then
    ( cd "$OUT" && sha256sum ./*.tsv ./*.txt > SHA256SUMS ) || RC=5
fi
b2_finish "$RC"
