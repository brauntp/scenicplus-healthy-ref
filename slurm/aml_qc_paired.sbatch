#!/usr/bin/env bash
# =============================================================================
# QC on the AML paired object (A10 B, and the per-patient report of A2/A4)
# =============================================================================
# A SEPARATE script from slurm/qc_paired.sbatch: there, one key groups everything.
# Here the two groupings are different things and both are needed --
#   PATIENT    is the pairing group, and what the h5mu obs column holds;
#   LINEAGE    (the ATAC majority label, via the purity table) is what the marker
#              specificity check has to use, because markers mark cell types and
#              not patients. Running that check on patients would be meaningless.
# So peek_h5mu gates on patients, and qc_paired.py groups on the lineage it reads
# from the pairing job's purity table, while reporting per patient beside it.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --export=ALL,B2_CODE=<clone>,B2_ENV=<clone>/config/aml.env <clone>/slurm/aml_qc_paired.sbatch
#
# --mem 200G: validate_h5mu materialises every matrix, and this object is ~82 GB
# dense against healthy's 37.2 GB, so healthy's 96G would not hold it.
# =============================================================================
#SBATCH --job-name=aml_qc_paired
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=200G
#SBATCH --time=03:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_qc_paired
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

H5MU="$RUN_DIR/$PAIRED_H5MU"
PURITY="$RUN_DIR/$D_PAIR/purity.tsv"
DIAG="$RUN_DIR/$D_PAIR/pairing_diagnostics.csv"
[[ -f "$H5MU" ]] || b2_die "paired object not found: $H5MU (run aml_pairing.sbatch run first)"
[[ -f "$PURITY" ]] || b2_die "purity table not found: $PURITY (it is written by the pairing run)"
[[ -f "$DIAG" ]] || b2_die "pairing diagnostics not found: $DIAG"
OUTDIR="$RUN_DIR/${D_PAIR}_qc"
b2_fresh_dir "$OUTDIR"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUTDIR"
echo "object: $H5MU ($(du -h "$H5MU" | cut -f1))"

echo "=== [1/4] structure, grouped by PATIENT (metadata only) ==="
python "$B2_CODE/03_pipeline/peek_h5mu.py" "$H5MU" \
    --expect-metacells "$EXPECT_METACELLS" --expect-groups "$EXPECT_GROUPS" \
    --group-key "$H5MU_GROUP_KEY" 2>&1 | tee "$OUTDIR/peek.log"
PEEK_RC=${PIPESTATUS[0]}

echo "=== [2/4] marker specificity by LINEAGE, linkage, and the per-patient report ==="
# No --expect-groups here: the number of lineages is an outcome of the labels, not
# a planned quantity like the patient count, so gating on it would be inventing a
# number. Metacells ARE gated: that figure came from the dry run.
TIMEV=(); /usr/bin/time -v true >/dev/null 2>&1 && TIMEV=(/usr/bin/time -v)
${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/02_pair/qc_paired.py" \
    --h5mu "$H5MU" \
    --markers "$B2_CODE/00_inspect/marker_tss_hg38.tsv" \
    --group-tsv "$PURITY" --group-tsv-key atac_top_lineage \
    --group-tsv-as majority_lineage \
    --merge-values "unmapped,not_comparable=$DAR_UNMAPPED_GROUP_NAME" \
    --group-key majority_lineage \
    --patient-key "$PAIR_GROUP_KEY" \
    --purity-tsv "$PURITY" --pairing-diagnostics "$DIAG" \
    --expect-metacells "$EXPECT_METACELLS" \
    --out "$OUTDIR/qc_paired"
QC_RC=$?

echo "=== [3/4] full NaN / structural validation ==="
python "$B2_CODE/03_pipeline/validate_h5mu.py" "$H5MU" 2>&1 | tee "$OUTDIR/validate.log"
VAL_RC=${PIPESTATUS[0]}

echo "=== [4/4] RNA symbols vs the pinned annotation, now that names are symbols ==="
# Before the gene-name fix this reported 8 of 17,434. It is the end-to-end check
# that the paired object really carries gene_name_v44 symbols and not Ensembl ids.
b2_sha256_check "$GENOME_ANNOTATION_TSV" "$GENOME_ANNOTATION_SHA256"
python "$B2_CODE/03_pipeline/annotation_symbol_overlap.py" --h5mu "$H5MU" \
    --annotation "$GENOME_ANNOTATION_TSV" \
    --markers "$B2_CODE/00_inspect/marker_tss_hg38.tsv" 2>&1 | tee "$OUTDIR/annotation_symbol_overlap.txt"

printf 'peek      : %s\nqc        : %s\nvalidate  : %s\n' \
    "$( [[ $PEEK_RC -eq 0 ]] && echo PASS || echo "PROBLEM (rc=$PEEK_RC)" )" \
    "$( [[ $QC_RC   -eq 0 ]] && echo PASS || echo "FAIL (rc=$QC_RC)" )" \
    "$( [[ $VAL_RC  -eq 0 ]] && echo PASS || echo "PROBLEM (rc=$VAL_RC)" )" | tee "$OUTDIR/summary.txt"
echo "Read qc_paired.md and qc_paired_per_patient.tsv; both go to Ted."
if [[ $PEEK_RC -eq 0 && $QC_RC -eq 0 && $VAL_RC -eq 0 ]]; then b2_finish 0; fi
b2_finish 2
