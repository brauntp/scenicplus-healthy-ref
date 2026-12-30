#!/usr/bin/env bash
# =============================================================================
# SCENIC+ arm link calls -- the CALLING job (stage 06_link_calls)
# =============================================================================
# Applies the six settings Ted made on 2026-12-24 from the calibration run
# (RESULT_scenicplus_link_calls_calibration_2026-12-24.md, section 3) and writes
# one row per candidate pair, the per-set BED files and the panel report.
#
# The calls are RECOMPUTED from the paired object by the function the calibration
# job ran, with its seed and null pool. Three gates stop the job: the candidate
# set, the calibration table's columns, and the expected call counts. On a miss
# the table is written as DIVERGED_candidates_calls.tsv.gz, there is no result
# marker, and the question goes to Ted.
#
# Provenance (ruling 8), as for the calibration job: b2_init refuses a clone with
# uncommitted changes; every input is checked against its pin BEFORE anything is
# created; provenance.txt, inputs_sha256.tsv and the environment are written into
# the output folder, RUN_DIR/07_link_calls/calls.
#
# Resources: the calibration job measured 16 min, 16.86 GB MaxRSS on 8 CPUs
# (job 11833916). This job does the same reads and statistics, less the synthetic
# control, plus small annotation tables. Requested: 8 CPUs, 48 GB, 1 hour.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   A=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml
#   sbatch --export=ALL,B2_CODE=$A,B2_ENV=$A/config/aml.env $A/slurm/aml_link_calls_call.sbatch
# =============================================================================
#SBATCH --job-name=aml_link_calls
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_link_calls_call
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

# --- every key this job reads must hold a value (the config has no defaults) ---
for K_ in D_LINK_CALLS LC_H5MU_BYTES LC_H5MU_SHA256 LC_COMPOSITION_REL LC_PAIRING_SUMS_REL \
          LC_SEARCH_SPACE_REL LC_SEARCH_SPACE_SHA256 LC_GENE_LIST LC_GENE_LIST_SHA256 LC_GTF LC_GTF_SHA256 \
          LC_EXPECT_LIST_GENES LC_EXPECT_SEARCH_SPACE_ROWS LC_EXPECT_LIST_PAIRS LC_EXPECT_LIST_GENES_WITH_ROWS \
          LC_EXPECT_CANDIDATE_PAIRS LC_EXPECT_CANDIDATE_PEAKS LC_CP_SCALE LC_REQUIRE_COUNT_MEANS LC_SEED \
          LC_NULL_POOL_SIZE LC_NULL_BINS LC_CN_MIN_BP LC_CN_MAX_BP LC_SUPPORT_QUANTILES LC_NULL_QUANTILES \
          LC_BLOCK_ROWS LC_PANEL_BED PAIRED_H5MU H5MU_GROUP_KEY K EXPECT_METACELLS EXPECT_PATIENTS EXPECT_ATAC_PEAKS \
          LC_RULE_W_SUPPORT_QUANTILE LC_RULE_W_MIN_PATIENTS LC_RULE_W_ALPHA LC_RULE_MIN_METACELLS \
          LC_RULE_B_ALPHA LC_RULE_B_LOO_ALPHA LC_RULE_B_CN_ALPHA LC_PATIENT_SHARE_DEFINITION \
          LC_CALIBRATION_TABLE_REL LC_CALIBRATION_TABLE_SHA256 LC_R2G_REL LC_R2G_SHA256 LC_EREGULON_TABLES \
          LC_SPINE LC_SPINE_SHA256 LC_EXPECT_SPINE_ELEMENTS \
          LC_EXPECT_CALLS_W_PAIRS LC_EXPECT_CALLS_W_GENES LC_EXPECT_CALLS_B_PAIRS LC_EXPECT_CALLS_B_GENES \
          LC_EXPECT_CALLS_BOTH_PAIRS LC_EXPECT_CALLS_EITHER_PAIRS LC_EXPECT_CALLS_EITHER_GENES LC_EXPECT_CALLS_EITHER_PEAKS; do
    [[ -n "${!K_:-}" ]] || b2_die "$K_ is empty in $B2_ENV -- an OPEN value; this job will not invent it"
done

H5MU="$RUN_DIR/$PAIRED_H5MU"
COMP="$RUN_DIR/$LC_COMPOSITION_REL"
SUMS="$RUN_DIR/$LC_PAIRING_SUMS_REL"
SS="$RUN_DIR/$LC_SEARCH_SPACE_REL"
CALTAB="$RUN_DIR/$LC_CALIBRATION_TABLE_REL"
R2G="$RUN_DIR/$LC_R2G_REL"
OUT="$RUN_DIR/$D_LINK_CALLS/calls"
[[ -e "$OUT" ]] && b2_die "output exists, refusing to overwrite: $OUT (move it aside yourself if a re-run is intended)"
for F in "$H5MU" "$COMP" "$SUMS" "$SS" "$LC_GENE_LIST" "$LC_GTF" "$CALTAB" "$R2G" "$LC_SPINE"; do
    [[ -s "$F" ]] || b2_die "input missing or empty: $F"
done
[[ "$LC_PANEL_BED" == none || -s "$LC_PANEL_BED" ]] || b2_die "LC_PANEL_BED is neither 'none' nor a file: $LC_PANEL_BED"

# LC_EREGULON_TABLES: space-separated  arm=path-under-RUN_DIR=sha256
EREG_ARGS=(); EREG_ROWS=()
for E_ in $LC_EREGULON_TABLES; do
    IFS='=' read -r E_ARM E_REL E_SHA E_REST <<< "$E_"
    [[ -n "$E_ARM" && -n "$E_REL" && -n "$E_SHA" && -z "${E_REST:-}" ]] || b2_die "LC_EREGULON_TABLES entry is not arm=path=sha256: $E_"
    [[ -s "$RUN_DIR/$E_REL" ]] || b2_die "eRegulon table missing or empty: $RUN_DIR/$E_REL"
    EREG_ARGS+=(--eregulon "$E_ARM=$RUN_DIR/$E_REL"); EREG_ROWS+=("$RUN_DIR/$E_REL|$E_SHA|$E_ARM")
done
[[ ${#EREG_ARGS[@]} -gt 0 ]] || b2_die "LC_EREGULON_TABLES names no table"

# --- pins, all BEFORE the first mkdir -----------------------------------------
b2_sha256_check "$LC_GTF"       "$LC_GTF_SHA256"
b2_sha256_check "$LC_GENE_LIST" "$LC_GENE_LIST_SHA256"
b2_sha256_check "$SS"           "$LC_SEARCH_SPACE_SHA256"
b2_sha256_check "$CALTAB"       "$LC_CALIBRATION_TABLE_SHA256"
b2_sha256_check "$R2G"          "$LC_R2G_SHA256"
b2_sha256_check "$LC_SPINE"     "$LC_SPINE_SHA256"
for E_ in "${EREG_ROWS[@]}"; do IFS='|' read -r E_PATH E_SHA E_ARM <<< "$E_"; b2_sha256_check "$E_PATH" "$E_SHA"; done
if [[ "$LC_PANEL_BED" != none ]]; then
    [[ -n "${LC_PANEL_BED_SHA256:-}" ]] || b2_die "LC_PANEL_BED is set but LC_PANEL_BED_SHA256 is empty"
    b2_sha256_check "$LC_PANEL_BED" "$LC_PANEL_BED_SHA256"
fi
COMP_PIN="$(awk -v f="$(basename "$COMP")" '{n=$2; sub(/^\.\//,"",n); sub(/^\*/,"",n); if (n==f) print $1}' "$SUMS")"
[[ "$COMP_PIN" =~ ^[0-9a-f]{64}$ ]] || b2_die "no single sha256 line for $(basename "$COMP") in $SUMS"
b2_sha256_check "$COMP" "$COMP_PIN"
BYTES="$(wc -c < "$H5MU" | tr -d ' ')"
[[ "$BYTES" == "$LC_H5MU_BYTES" ]] || b2_die "$H5MU is $BYTES bytes, pinned at $LC_H5MU_BYTES"
echo "hashing the paired object ($BYTES bytes) -- minutes"
b2_sha256_check "$H5MU" "$LC_H5MU_SHA256"

# --- optional keys of a second list (ruling 17, Ted 2026-12-30). All unset = the run of 2026-12-24.
#     Pins are checked here, BEFORE the first mkdir.
OPT_ARGS=(); OPT_ROWS=()
opt_pinned() {   # opt_pinned KEY_REL KEY_SHA FLAG : a file under RUN_DIR, pinned, passed as FLAG
    local rel="${!1:-}" sha="${!2:-}"
    [[ -n "$rel" ]] || return 0
    [[ -n "$sha" ]] || b2_die "$1 is set but $2 is empty in $B2_ENV"
    b2_sha256_check "$RUN_DIR/$rel" "$sha"
    OPT_ARGS+=("$3" "$RUN_DIR/$rel"); OPT_ROWS+=("$RUN_DIR/$rel|$sha|$2")
}
[[ -z "${LC_GENE_LIST_MODE:-}" ]] || OPT_ARGS+=(--gene-list-mode "$LC_GENE_LIST_MODE")
if [[ -n "${LC_NULL_POOL_FROM_REL:-}" && -z "${LC_NULL_POOL_BINS_FROM_REL:-}" ]]; then
    b2_die "LC_NULL_POOL_FROM_REL is set but LC_NULL_POOL_BINS_FROM_REL is empty in $B2_ENV"
fi
opt_pinned LC_NULL_POOL_FROM_REL LC_NULL_POOL_FROM_SHA256 --null-pool-from
opt_pinned LC_NULL_POOL_BINS_FROM_REL LC_NULL_POOL_BINS_FROM_SHA256 --null-pool-bins-from
opt_pinned LC_REFERENCE_CALLS_TABLE_REL LC_REFERENCE_CALLS_TABLE_SHA256 --reference-calls-table

mkdir -p "$RUN_DIR/$D_LINK_CALLS"; b2_fresh_dir "$OUT"
b2_clean_env "$PAIRING_ENV"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUT"
python -c "import anndata, mudata, scipy, numpy, pandas, h5py; \
print('env ok:', 'anndata', anndata.__version__, 'mudata', mudata.__version__, 'scipy', scipy.__version__, \
      'numpy', numpy.__version__, 'pandas', pandas.__version__, 'h5py', h5py.__version__)" \
    || b2_die "pairing env cannot import its libraries"

# the sha256 of every input, as verified above (a pin that passed IS the file's hash)
row() { printf '%s\t%s\t%s\t%s\n' "$1" "$(wc -c < "$1" | tr -d ' ')" "$2" "$3"; }
{ printf 'input\tbytes\tsha256\tpinned_by\n'
  row "$H5MU" "$LC_H5MU_SHA256" "LC_H5MU_SHA256"
  row "$COMP" "$COMP_PIN" "$SUMS"
  row "$SS" "$LC_SEARCH_SPACE_SHA256" "LC_SEARCH_SPACE_SHA256"
  row "$LC_GENE_LIST" "$LC_GENE_LIST_SHA256" "LC_GENE_LIST_SHA256"
  row "$LC_GTF" "$LC_GTF_SHA256" "LC_GTF_SHA256"
  row "$CALTAB" "$LC_CALIBRATION_TABLE_SHA256" "LC_CALIBRATION_TABLE_SHA256"
  row "$R2G" "$LC_R2G_SHA256" "LC_R2G_SHA256"
  row "$LC_SPINE" "$LC_SPINE_SHA256" "LC_SPINE_SHA256"
  for E_ in "${EREG_ROWS[@]}"; do IFS='|' read -r E_PATH E_SHA E_ARM <<< "$E_"; row "$E_PATH" "$E_SHA" "LC_EREGULON_TABLES ($E_ARM)"; done
  [[ "$LC_PANEL_BED" == none ]] || row "$LC_PANEL_BED" "$LC_PANEL_BED_SHA256" "LC_PANEL_BED_SHA256"
  for R_ in ${OPT_ROWS[@]+"${OPT_ROWS[@]}"}; do IFS='|' read -r R_PATH R_SHA R_KEY <<< "$R_"; printf '%s\t%s\t%s\t%s\n' "$R_PATH" "$(wc -c < "$R_PATH" | tr -d ' ')" "$R_SHA" "$R_KEY"; done
  [[ -z "${LC_BASE_ENV:-}" ]] || printf '%s\t%s\t%s\t%s\n' "$LC_BASE_ENV" "$(wc -c < "$LC_BASE_ENV" | tr -d ' ')" "$(sha256sum "$LC_BASE_ENV" | cut -d' ' -f1)" "recorded (sourced by the config above)"
  row "$B2_ENV" "$(sha256sum "$B2_ENV" | cut -d' ' -f1)" "recorded"
} > "$OUT/inputs_sha256.tsv"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
TIMEV=(); /usr/bin/time -v true >/dev/null 2>&1 && TIMEV=(/usr/bin/time -v)
echo "=== link calls started $(date) on $(hostname) ==="
${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/06_link_calls/call_links.py" \
    --h5mu "$H5MU" --search-space "$SS" --gene-list "$LC_GENE_LIST" --gtf "$LC_GTF" \
    --composition "$COMP" --out-dir "$OUT" \
    --patient-key "$H5MU_GROUP_KEY" --cells-per-metacell "$K" \
    --require-count-means "$LC_REQUIRE_COUNT_MEANS" --cp-scale "$LC_CP_SCALE" --seed "$LC_SEED" \
    --null-pool-size "$LC_NULL_POOL_SIZE" --null-bins "$LC_NULL_BINS" \
    --cn-min-bp "$LC_CN_MIN_BP" --cn-max-bp "$LC_CN_MAX_BP" \
    --support-quantiles "$LC_SUPPORT_QUANTILES" --null-quantiles "$LC_NULL_QUANTILES" \
    --block-rows "$LC_BLOCK_ROWS" --panel-bed "$LC_PANEL_BED" \
    --expect-metacells "$EXPECT_METACELLS" --expect-patients "$EXPECT_PATIENTS" --expect-peaks "$EXPECT_ATAC_PEAKS" \
    --expect-list-genes "$LC_EXPECT_LIST_GENES" --expect-search-space-rows "$LC_EXPECT_SEARCH_SPACE_ROWS" \
    --expect-list-pairs "$LC_EXPECT_LIST_PAIRS" --expect-list-genes-with-rows "$LC_EXPECT_LIST_GENES_WITH_ROWS" \
    --expect-candidate-pairs "$LC_EXPECT_CANDIDATE_PAIRS" --expect-candidate-peaks "$LC_EXPECT_CANDIDATE_PEAKS" \
    --routew-support-quantile "$LC_RULE_W_SUPPORT_QUANTILE" --routew-min-patients "$LC_RULE_W_MIN_PATIENTS" \
    --routew-alpha "$LC_RULE_W_ALPHA" --min-metacells "$LC_RULE_MIN_METACELLS" \
    --routeb-alpha "$LC_RULE_B_ALPHA" --routeb-loo-alpha "$LC_RULE_B_LOO_ALPHA" --routeb-cn-alpha "$LC_RULE_B_CN_ALPHA" \
    --patient-share-definition "$LC_PATIENT_SHARE_DEFINITION" \
    --calibration-table "$CALTAB" --region-to-gene "$R2G" "${EREG_ARGS[@]}" \
    --spine "$LC_SPINE" --expect-spine-elements "$LC_EXPECT_SPINE_ELEMENTS" \
    --expect-calls-w-pairs "$LC_EXPECT_CALLS_W_PAIRS" --expect-calls-w-genes "$LC_EXPECT_CALLS_W_GENES" \
    --expect-calls-b-pairs "$LC_EXPECT_CALLS_B_PAIRS" --expect-calls-b-genes "$LC_EXPECT_CALLS_B_GENES" \
    --expect-calls-both-pairs "$LC_EXPECT_CALLS_BOTH_PAIRS" --expect-calls-either-pairs "$LC_EXPECT_CALLS_EITHER_PAIRS" \
    --expect-calls-either-genes "$LC_EXPECT_CALLS_EITHER_GENES" --expect-calls-either-peaks "$LC_EXPECT_CALLS_EITHER_PEAKS" \
    ${OPT_ARGS[@]+"${OPT_ARGS[@]}"} \
    2>&1 | tee "$OUT/run.log"
RC=${PIPESTATUS[0]}
echo "=== link calls finished $(date) (exit $RC) ==="

if [[ $RC -eq 0 ]]; then
    for F in CALLS_RESULT.txt candidates_calls.tsv.gz call_counts.tsv calibration_reproduced.tsv eregulon_tables.tsv \
             panel_report.tsv candidate_counts.tsv gene_mapping.tsv object_check.tsv patients.tsv \
             patient_key.DO_NOT_EXPORT.tsv null_pool_bins.tsv null_pool.tsv.gz routeW_per_patient_null_quantiles.tsv.gz; do
        [[ -s "$OUT/$F" ]] || { echo "output missing or empty: $F" >&2; RC=5; }
    done
    for F in called_peaks_routeW.bed called_peaks_routeB.bed called_peaks_either.bed; do
        [[ -e "$OUT/$F" ]] || { echo "output missing: $F" >&2; RC=5; }
    done
fi
if [[ $RC -eq 0 ]]; then
    head -1 "$OUT/CALLS_RESULT.txt" | grep -q '^LINK CALLS WRITTEN' || { echo "result marker line missing" >&2; RC=5; }
fi
if [[ $RC -eq 0 ]]; then
    ( cd "$OUT" && find . -type f ! -name SHA256SUMS | LC_ALL=C sort | while IFS= read -r f; do sha256sum "$f"; done > SHA256SUMS ) || RC=5
fi
echo "patient_key.DO_NOT_EXPORT.tsv maps the patient index to patient ids and stays in $OUT."
b2_finish "$RC"
