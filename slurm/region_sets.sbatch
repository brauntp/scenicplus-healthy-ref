#!/usr/bin/env bash
# =============================================================================
# DAR region sets (family DARs_cell_type) -- BUILD 2 (SPEC_scenicplus_build2 S6a)
# =============================================================================
#   [1] region_sets_from_metacells.py on the build-2 paired object: one-vs-rest
#       Mann-Whitney on metacells, BH FDR, --min-independent 5 from the build-2
#       pairing diagnostics, --dump-stats. Its own BEDs go to a STAGING folder
#       (RUN_DIR/03_dar/staging) and are never used by SCENIC+.
#   [2] choose_dar_threshold.py --top-n 2000 5000 8000 : report only.
#   [3] equal-N 5,000 per group written to RUN_DIR/01_atac/region_sets/DARs_cell_type
#       ONLY IF every eligible group has >= 5,000 FDR-passing regions and the stats
#       hold exactly EXPECT_DAR_GROUPS (22) groups; otherwise NOTHING is written,
#       exit 4, and the sweep goes back to Ted. The same happens if any region that
#       would be written has log2FC <= 0 (decision B4). Groups with < 20 independent
#       metacells are labelled 'provisional' in the summary.
# The summary JSON stays in RUN_DIR/03_dar/ so region_set_folder holds only BEDs.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   sbatch /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/region_sets.sbatch
# Resources as build 1 (4 CPUs, 32G, 2 h; the matrix is streamed in blocks).
# =============================================================================
#SBATCH --job-name=b2_region_sets
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init region_sets
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

H5MU="$RUN_DIR/$PAIRED_H5MU"
DIAG="$RUN_DIR/$D_PAIR/pairing_diagnostics.csv"
FAMDIR="$RUN_DIR/$REGION_SET_FOLDER/$DAR_FAMILY"
[[ -f "$H5MU" ]] || b2_die "paired object not found: $H5MU"
[[ -f "$DIAG" ]] || b2_die "pairing diagnostics not found: $DIAG (authoritative independence counts)"
[[ -e "$FAMDIR" ]] && b2_die "$FAMDIR exists; refusing to overwrite"
OUTDIR="$RUN_DIR/$D_DAR"
b2_fresh_dir "$OUTDIR"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUTDIR"

echo "=== [0] self-test ==="
python "$B2_CODE/01_cistopic/region_sets_from_metacells.py" --self-test || b2_die "self-test failed"

echo "=== [1] DAR statistics (staging BEDs are not used) ==="
python "$B2_CODE/01_cistopic/region_sets_from_metacells.py" \
    --h5mu "$H5MU" --group-key "$H5MU_GROUP_KEY" \
    --out-dir "$OUTDIR/staging" --family "$DAR_FAMILY" \
    --fdr "$DAR_FDR" --min-independent "$DAR_MIN_INDEPENDENT" \
    --diagnostics "$DIAG" --dump-stats "$OUTDIR/dar_stats.npz" 2>&1 | tee "$OUTDIR/generator.log"
GEN_RC=${PIPESTATUS[0]}
[[ $GEN_RC -eq 0 ]] || b2_finish "$GEN_RC"

echo "=== [2] top-N sweep (report) ==="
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
( cd "$FAMDIR" && sha256sum ./*.bed > "$OUTDIR/DARs_cell_type.SHA256SUMS" )
[[ "$N_BED" -eq "$EXPECT_DAR_GROUPS" ]] || b2_die "BED count $N_BED != $EXPECT_DAR_GROUPS"
b2_finish 0
