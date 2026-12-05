#!/usr/bin/env bash
# =============================================================================
# GLUE-anchored metacell pairing -- BUILD 2 (SPEC_scenicplus_build2 S1-S4, G4/G5)
# =============================================================================
# Two modes, same inputs and parameters (all from config/build2.env):
#
#   dry-run  plan only: sha256 pins, exact-name joins, labels, RNA QC stop, then
#            the G4 gate -- exactly EXPECT_GROUPS groups / EXPECT_METACELLS
#            metacells (exit 3 otherwise). Writes RUN_DIR/02_pairing_dryrun/.
#   run      the pairing: ACC_GEX.h5mu + diagnostics (+ Granja agreement flags) +
#            membership map + donor composition + S4 self-check, then
#            validate_h5mu.py (G5 part 1). Writes RUN_DIR/02_pairing/.
#
# Submit FROM RUN_DIR (logs -> RUN_DIR/jobs), dry run first:
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#   sbatch --mem=48G --time=01:00:00 --cpus-per-task=4 \
#       /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/pairing.sbatch dry-run
#   sbatch /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/pairing.sbatch run
#
# Memory (run): dense output 37.2 GB at 24,108 metacells (S3 arithmetic) plus the
# sparse inputs; build 1 ran 40.4 GB of output at --mem=80G. --max-dense-gb is
# derived from the job's own --mem (60%), as in build 1.
# The build-1 version of this script (setenv.sh, outputs in the repo) is at tag build1.
# =============================================================================
#SBATCH --job-name=b2_pairing
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=04:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
MODE="${1:-}"
case "$MODE" in dry-run|run) ;; *) echo "usage: sbatch pairing.sbatch dry-run|run" >&2; exit 2 ;; esac

B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init "pairing-$MODE"
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"      # S8: env verification before any data job

if [[ "$MODE" == dry-run ]]; then OUTDIR="$RUN_DIR/${D_PAIR}_dryrun"; else OUTDIR="$RUN_DIR/$D_PAIR"; fi
[[ "$H5MU_GROUP_KEY" == "$RNA_GROUP_KEY" ]] || \
    b2_die "H5MU_GROUP_KEY must equal RNA_GROUP_KEY (the h5mu obs column is named by --group-key)"
[[ "$MODE" == run && -e "$RUN_DIR/$PAIRED_H5MU" ]] && b2_die "$RUN_DIR/$PAIRED_H5MU exists; refusing to overwrite"
b2_fresh_dir "$OUTDIR"
# The shell pins the same files the script pins: a mismatch here costs seconds.
b2_sha256_check "$RNA_H5AD"             "$RNA_H5AD_SHA256"
b2_sha256_check "$ATAC_H5AD"            "$ATAC_H5AD_SHA256"
b2_sha256_check "$RNA_GLUE_H5AD"        "$RNA_GLUE_H5AD_SHA256"
b2_sha256_check "$ATAC_GLUE_H5AD"       "$ATAC_GLUE_H5AD_SHA256"
b2_sha256_check "$ATAC_LABELS_TSV"      "$ATAC_LABELS_SHA256"
b2_sha256_check "$GRANJA_AGREEMENT_TSV" "$GRANJA_AGREEMENT_SHA256"

b2_activate "$PAIRING_ENV"
b2_env_record "$OUTDIR"
python -c "import anndata, mudata, scipy, numpy, h5py; \
print('env ok:', 'anndata', anndata.__version__, 'mudata', mudata.__version__, \
      'scipy', scipy.__version__, 'numpy', numpy.__version__, 'h5py', h5py.__version__)" \
    || b2_die "pairing env cannot import its libraries"

# --- guard rail: --max-dense-gb = 60% of the job's --mem (unit parsed, not assumed)
MEM_RAW=$(scontrol show job "${SLURM_JOB_ID:-0}" 2>/dev/null | grep -oE 'mem=[0-9]+[KMGT]?' | head -1 | sed 's/mem=//')
MEM_GB=0
if [[ -n "$MEM_RAW" ]]; then
    NUM="${MEM_RAW//[!0-9]/}"; UNIT="${MEM_RAW//[0-9]/}"
    case "${UNIT:-M}" in
        K) MEM_GB=$(( NUM / 1048576 )) ;; M) MEM_GB=$(( NUM / 1024 )) ;;
        G) MEM_GB=$NUM ;;                 T) MEM_GB=$(( NUM * 1024 )) ;;
    esac
fi
if [[ "$MEM_GB" -gt 0 ]]; then MAX_DENSE=$(( MEM_GB * 6 / 10 )); else MAX_DENSE=48; fi
echo "job memory ${MEM_RAW:-unknown} -> --max-dense-gb ${MAX_DENSE}"

# NO --use-raw: rna.h5ad X is raw int32 counts.
ARGS=(
    --atac "$ATAC_H5AD" --rna "$RNA_H5AD"
    --rna-latent-h5ad "$RNA_GLUE_H5AD" --atac-latent-h5ad "$ATAC_GLUE_H5AD"
    --latent-key "$LATENT_KEY"
    --pin "$RNA_H5AD=$RNA_H5AD_SHA256" --pin "$ATAC_H5AD=$ATAC_H5AD_SHA256"
    --pin "$RNA_GLUE_H5AD=$RNA_GLUE_H5AD_SHA256" --pin "$ATAC_GLUE_H5AD=$ATAC_GLUE_H5AD_SHA256"
    --pin "$ATAC_LABELS_TSV=$ATAC_LABELS_SHA256"
    --pin "$GRANJA_AGREEMENT_TSV=$GRANJA_AGREEMENT_SHA256"
    --require-pins
    --obs-tsv "$ATAC_LABELS_TSV" --obs-tsv-id-col "$ATAC_LABELS_ID_COL" --obs-tsv-exact
    --group-key "$RNA_GROUP_KEY" --group-key-atac "$ATAC_GROUP_KEY"
    --rna-qc-key "$RNA_QC_KEY" --rna-qc-pass "$RNA_QC_PASS"
    --donor-key-rna "$RNA_DONOR_KEY" --donor-key-atac "$ATAC_DONOR_KEY"
    --cells-per-metacell "$K" --oversample "$OVERSAMPLE"
    --min-metacells-per-group "$FLOOR" --min-cells-per-group "$MIN_CELLS"
    --seed "$PAIR_SEED"
    --expect-groups "$EXPECT_GROUPS" --expect-metacells "$EXPECT_METACELLS"
    --max-dense-gb "$MAX_DENSE"
    --group-flags "$GRANJA_AGREEMENT_TSV" --group-flags-prefix granja_
)

TIMEV=(); /usr/bin/time -v true >/dev/null 2>&1 && TIMEV=(/usr/bin/time -v)   # GNU time only

if [[ "$MODE" == dry-run ]]; then
    ${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/02_pair/aggregate_atac_sparse.py" "${ARGS[@]}" \
        --out "$OUTDIR/ACC_GEX.h5mu" --dry-run 2>&1 | tee "$OUTDIR/dry_run.log"
    RC=${PIPESTATUS[0]}
    if ! grep -q "^GATE G4 PASS" "$OUTDIR/dry_run.log"; then
        echo "G4 is not PASS (python exit $RC)" >&2
        [[ $RC -eq 0 ]] && RC=3
    fi
    echo "G4 dry-run exit: $RC   (0 = PASS; 3 = groups/metacells differ from the approved arithmetic)"
    b2_finish "$RC"
fi

echo "=== pairing started $(date) on $(hostname) ==="
${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/02_pair/aggregate_atac_sparse.py" "${ARGS[@]}" \
    --out "$RUN_DIR/$PAIRED_H5MU" \
    --diagnostics "$OUTDIR/pairing_diagnostics" \
    --membership-dir "$OUTDIR" --selfcheck-per-group "$SELFCHECK_PER_GROUP"
AGG_RC=$?
echo "=== pairing finished $(date) (exit $AGG_RC) ==="

VAL_RC=1
if [[ -f "$RUN_DIR/$PAIRED_H5MU" ]]; then
    python "$B2_CODE/03_pipeline/validate_h5mu.py" "$RUN_DIR/$PAIRED_H5MU"
    VAL_RC=$?
fi
( cd "$OUTDIR" && sha256sum membership_rna.tsv.gz membership_atac.tsv.gz \
      metacell_donor_composition_rna.tsv metacell_donor_composition_atac.tsv \
      pairing_diagnostics.csv pairing_diagnostics.json > SHA256SUMS 2>/dev/null ) || true
echo "aggregate+self-check exit: $AGG_RC   validate_h5mu exit: $VAL_RC"
echo "G5 next: slurm/qc_paired.sbatch (report to Ted)."
if [[ $AGG_RC -eq 0 && $VAL_RC -eq 0 ]]; then b2_finish 0; fi
b2_finish 2
