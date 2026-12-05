#!/usr/bin/env bash
# =============================================================================
# G5 report on the build-2 paired object (SPEC_scenicplus_build2 S10 A/G5)
# =============================================================================
# peek_h5mu (structure, expected 23 groups / 24,108 metacells), qc_paired.py
# (marker specificity + locus linkage -> qc_paired.md, which goes to Ted), and the
# full validate_h5mu pass. Reads RUN_DIR/02_pairing/ACC_GEX.h5mu; writes
# RUN_DIR/02_pairing_qc/. Nothing here changes the paired object.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   sbatch /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/qc_paired.sbatch
#
# --mem 96G as in build 1 (validate_h5mu materialises every matrix; 37.2 GB here).
# =============================================================================
#SBATCH --job-name=b2_qc_paired
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=01:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init qc_paired
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

H5MU="$RUN_DIR/$PAIRED_H5MU"
[[ -f "$H5MU" ]] || b2_die "paired object not found: $H5MU (run pairing.sbatch run first)"
OUTDIR="$RUN_DIR/${D_PAIR}_qc"
b2_fresh_dir "$OUTDIR"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUTDIR"
echo "object: $H5MU ($(du -h "$H5MU" | cut -f1))"

echo "=== [1/3] structure (metadata only) ==="
python "$B2_CODE/03_pipeline/peek_h5mu.py" "$H5MU" \
    --expect-metacells "$EXPECT_METACELLS" --expect-groups "$EXPECT_GROUPS" \
    --group-key "$H5MU_GROUP_KEY" 2>&1 | tee "$OUTDIR/peek.log"
PEEK_RC=${PIPESTATUS[0]}

echo "=== [2/3] marker specificity and locus linkage ==="
TIMEV=(); /usr/bin/time -v true >/dev/null 2>&1 && TIMEV=(/usr/bin/time -v)   # GNU time only
${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/02_pair/qc_paired.py" \
    --h5mu "$H5MU" \
    --markers "$B2_CODE/00_inspect/marker_tss_hg38.tsv" \
    --group-key "$H5MU_GROUP_KEY" \
    --expect-groups "$EXPECT_GROUPS" \
    --expect-metacells "$EXPECT_METACELLS" \
    --out "$OUTDIR/qc_paired"
QC_RC=$?

echo "=== [3/3] full NaN / structural validation ==="
python "$B2_CODE/03_pipeline/validate_h5mu.py" "$H5MU" 2>&1 | tee "$OUTDIR/validate.log"
VAL_RC=${PIPESTATUS[0]}

echo "=== [4/4] RNA symbols vs the pinned genome annotation (decision B3, advisory) ==="
b2_sha256_check "$GENOME_ANNOTATION_TSV" "$GENOME_ANNOTATION_SHA256"
python "$B2_CODE/03_pipeline/annotation_symbol_overlap.py" --h5mu "$H5MU" \
    --annotation "$GENOME_ANNOTATION_TSV" 2>&1 | tee "$OUTDIR/annotation_symbol_overlap.txt"

printf 'peek     : %s\nqc       : %s\nvalidate : %s\n' \
    "$( [[ $PEEK_RC -eq 0 ]] && echo PASS || echo "PROBLEM (rc=$PEEK_RC)" )" \
    "$( [[ $QC_RC   -eq 0 ]] && echo PASS || echo "FAIL (rc=$QC_RC)" )" \
    "$( [[ $VAL_RC  -eq 0 ]] && echo PASS || echo "PROBLEM (rc=$VAL_RC)" )" | tee "$OUTDIR/summary.txt"
echo "G5: Ted reads $OUTDIR/qc_paired.md (verdict, then locus linkage) before anything downstream."
if [[ $PEEK_RC -ne 0 || $QC_RC -ne 0 || $VAL_RC -ne 0 ]]; then b2_finish 2; fi
b2_finish 0
