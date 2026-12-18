#!/usr/bin/env bash
# =============================================================================
# GLUE-anchored metacell pairing -- AML (SPEC_aml_scenicplus A1-A5, A10 gates)
# =============================================================================
# A SEPARATE script from slurm/pairing.sbatch on purpose. The two configurations
# differ in what the grouping IS -- healthy groups by cell-type label with the RNA
# QC call gating pairing and ATAC labels joined from a sidecar table; AML groups by
# PATIENT, takes no label into the grouping at all, and reads its labels from the
# h5ad. Folding both into one script would need conditionals around every argument
# and would put healthy build 2 at risk of changing. Healthy stays byte-identical.
#
#   dry-run  plan only: pins, exclusions, the A4 cap computed from the job's own
#            counts, and the planned-arithmetic comparison. Writes
#            RUN_DIR/02_pairing_dryrun/. THE DRY RUN IS THE AUTHORITY for the
#            metacell counts (A4); the planned figures are the handoff estimate.
#   run      the pairing: ACC_GEX.h5mu + diagnostics + membership (carrying patient
#            and specimen) + per-metacell purity + the self-check, then validate_h5mu.
#
# Submit FROM RUN_DIR (logs -> RUN_DIR/jobs), dry run first:
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   sbatch --export=ALL,B2_CODE=<clone>,B2_ENV=<clone>/config/aml.env --mem=48G --time=01:00:00 --cpus-per-task=4 <clone>/slurm/aml_pairing.sbatch dry-run
#   sbatch --export=ALL,B2_CODE=<clone>,B2_ENV=<clone>/config/aml.env --mem=<from the dry run> <clone>/slurm/aml_pairing.sbatch run
#
# Memory: ~87 GB dense estimated by proportion from healthy's measured 37.2 GB, but
# the dry run prints the real figure. PAIR_MAX_DENSE_GB and the job's --mem are set
# from THAT, at the paste block, with Ted confirming (A5). In run mode this script
# REFUSES to start while PAIR_MAX_DENSE_GB is empty rather than guessing a stop.
# =============================================================================
#SBATCH --job-name=aml_pairing
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=06:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
MODE="${1:-}"
case "$MODE" in dry-run|run) ;; *) echo "usage: sbatch aml_pairing.sbatch dry-run|run" >&2; exit 2 ;; esac

B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init "aml-pairing-$MODE"
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

if [[ "$MODE" == dry-run ]]; then OUTDIR="$RUN_DIR/${D_PAIR}_dryrun"; else OUTDIR="$RUN_DIR/$D_PAIR"; fi
[[ "$H5MU_GROUP_KEY" == "$PAIR_GROUP_KEY" ]] || \
    b2_die "H5MU_GROUP_KEY ($H5MU_GROUP_KEY) must equal PAIR_GROUP_KEY ($PAIR_GROUP_KEY): the h5mu obs column is named by --group-key"
[[ "$MODE" == run && -e "$RUN_DIR/$PAIRED_H5MU" ]] && b2_die "$RUN_DIR/$PAIRED_H5MU exists; refusing to overwrite"

# --- the dense stop (A5) -- CHECKED BEFORE ANYTHING IS CREATED -----------------
# dry-run: no stop, so the job REPORTS the real dense size instead of dying on an
# estimate. run: PAIR_MAX_DENSE_GB must be set, from the dry run, confirmed by Ted.
# This check sits ABOVE b2_fresh_dir deliberately: a precondition that refuses
# after creating the output directory leaves a stale directory that then blocks
# the legitimate re-run. Every precondition belongs before the first mkdir.
if [[ "$MODE" == run ]]; then
    [[ -n "${PAIR_MAX_DENSE_GB:-}" ]] || b2_die "PAIR_MAX_DENSE_GB is empty in $B2_ENV. A5 sets it from the DRY RUN's own figure, confirmed at the paste block. Run dry-run first; this job will not guess a memory stop."
    MAX_DENSE="$PAIR_MAX_DENSE_GB"
else
    MAX_DENSE=0
fi
echo "dense stop: ${MAX_DENSE} GB (0 = report only, dry run)"

b2_fresh_dir "$OUTDIR"
b2_sha256_check "$RNA_H5AD"      "$RNA_H5AD_SHA256"
b2_sha256_check "$ATAC_H5AD"     "$ATAC_H5AD_SHA256"
b2_sha256_check "$RNA_GLUE_H5AD" "$RNA_GLUE_H5AD_SHA256"
b2_sha256_check "$ATAC_GLUE_H5AD" "$ATAC_GLUE_H5AD_SHA256"
b2_sha256_check "$CROSSWALK_TSV" "$CROSSWALK_SHA256"

b2_activate "$PAIRING_ENV"
b2_env_record "$OUTDIR"
python -c "import anndata, mudata, scipy, numpy, h5py; \
print('env ok:', 'anndata', anndata.__version__, 'mudata', mudata.__version__, \
      'scipy', scipy.__version__, 'numpy', numpy.__version__, 'h5py', h5py.__version__)" \
    || b2_die "pairing env cannot import its libraries"

# A3 exclusions as repeated KEY=V1,V2 (the specimen list is space-separated in the config)
EXCL_CSV="${EXCLUDE_SPECIMENS// /,}"

ARGS=(
    --atac "$ATAC_H5AD" --rna "$RNA_H5AD"
    --rna-latent-h5ad "$RNA_GLUE_H5AD" --atac-latent-h5ad "$ATAC_GLUE_H5AD"
    --latent-key "$LATENT_KEY"
    --pin "$RNA_H5AD=$RNA_H5AD_SHA256" --pin "$ATAC_H5AD=$ATAC_H5AD_SHA256"
    --pin "$RNA_GLUE_H5AD=$RNA_GLUE_H5AD_SHA256" --pin "$ATAC_GLUE_H5AD=$ATAC_GLUE_H5AD_SHA256"
    --require-pins
    # A2: PATIENT only. No cell-type label enters the grouping, and the RNA QC call
    # does NOT gate pairing -- it restricts the purity table only (Ted, 2026-12-17).
    --group-key "$PAIR_GROUP_KEY" --group-key-atac "$PAIR_GROUP_KEY_ATAC"
    --donor-key-rna "$SPECIMEN_KEY" --donor-key-atac "$SPECIMEN_KEY"
    # A3
    --exclude-obs-values "${SPECIMEN_KEY}=${EXCL_CSV}"
    --expect-cells-rna "$EXPECT_RNA_CELLS_IN_SCOPE" --expect-cells-atac "$EXPECT_ATAC_CELLS_IN_SCOPE"
    # A4 -- the cap is computed by the job; the planned figures are only compared
    --cap-rule "$PATIENT_CAP_RULE"
    --planned-metacells-uncapped "$PLANNED_METACELLS_UNCAPPED"
    --planned-metacells-capped "$PLANNED_METACELLS_CAPPED"
    --planned-groups-at-cap "$PLANNED_N_PATIENTS_CAPPED"
    --expect-groups "$EXPECT_GROUPS"
    # A5
    --cells-per-metacell "$K" --oversample "$OVERSAMPLE"
    --min-metacells-per-group "$FLOOR" --min-cells-per-group "$MIN_CELLS"
    --seed "$PAIR_SEED"
    --max-dense-gb "$MAX_DENSE"
    # gene naming (Ted, 2026-12-18): the var index is Ensembl gene_ids
    --rna-var-names-from "$RNA_VAR_NAMES_FROM" --drop-dup-var-columns
)

TIMEV=(); /usr/bin/time -v true >/dev/null 2>&1 && TIMEV=(/usr/bin/time -v)

if [[ "$MODE" == dry-run ]]; then
    ${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/02_pair/aggregate_atac_sparse.py" "${ARGS[@]}" \
        --out "$OUTDIR/ACC_GEX.h5mu" --dry-run 2>&1 | tee "$OUTDIR/dry_run.log"
    RC=${PIPESTATUS[0]}
    grep -q "^GATE in-scope cells PASS" "$OUTDIR/dry_run.log" || { echo "in-scope cell gate is not PASS" >&2; [[ $RC -eq 0 ]] && RC=3; }
    echo "A4 dry-run exit: $RC   (0 = plan reproduces the approved arithmetic; 3 = it diverges -> Ted)"
    echo "Read 'A4 cap', 'dense output' and the per-group table above: PAIR_MAX_DENSE_GB and --mem come from THOSE."
    b2_finish "$RC"
fi

echo "=== AML pairing started $(date) on $(hostname) ==="
${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/02_pair/aggregate_atac_sparse.py" "${ARGS[@]}" \
    --out "$RUN_DIR/$PAIRED_H5MU" \
    --diagnostics "$OUTDIR/pairing_diagnostics" \
    --membership-dir "$OUTDIR" --selfcheck-per-group "$SELFCHECK_PER_GROUP" \
    --membership-obs "$PAIR_GROUP_KEY" --membership-obs "$SPECIMEN_KEY" \
    --purity-out "$OUTDIR/purity.tsv" \
    --purity-rna-key "$PURITY_RNA_LABEL_KEY" \
    --purity-rna-qc-key "$PURITY_RNA_QC_KEY" --purity-rna-qc-pass "$PURITY_RNA_QC_PASS" \
    --purity-atac-key "$PURITY_ATAC_LABEL_KEY" \
    --purity-crosswalk "$CROSSWALK_TSV"
AGG_RC=$?
echo "=== AML pairing finished $(date) (exit $AGG_RC) ==="

VAL_RC=1
if [[ -f "$RUN_DIR/$PAIRED_H5MU" ]]; then
    python "$B2_CODE/03_pipeline/validate_h5mu.py" "$RUN_DIR/$PAIRED_H5MU"
    VAL_RC=$?
fi
( cd "$OUTDIR" && sha256sum membership_rna.tsv.gz membership_atac.tsv.gz \
      metacell_donor_composition_rna.tsv metacell_donor_composition_atac.tsv \
      purity.tsv pairing_diagnostics.csv pairing_diagnostics.json > SHA256SUMS 2>/dev/null ) || true
echo "aggregate+self-check exit: $AGG_RC   validate_h5mu exit: $VAL_RC"
echo "Next: qc_paired (per-patient counts, purity distribution, cross-modal gap) to Ted."
if [[ $AGG_RC -eq 0 && $VAL_RC -eq 0 ]]; then b2_finish 0; fi
b2_finish 2
