#!/usr/bin/env bash
# =============================================================================
# SCENIC+ arm link calls -- the CALIBRATION job (stage 06_link_calls)
# =============================================================================
# SPEC_scenicplus_link_calls_2026-12-24.md, rulings 1-8 and section 7. This job
# CALLS NOTHING AND APPLIES NO CUTOFF. It writes what Ted sets k and the cutoffs
# from: the null distributions, the cross-chromosome call rate over a grid, the
# synthetic subset recovery, the panel genes' pairs, and the Route W / Route B
# ingredients for every candidate pair.
#
# Provenance (ruling 8): b2_init refuses a clone with uncommitted changes; every
# input is checked against its pin BEFORE anything is created; the record
# (provenance.txt, inputs_sha256.tsv, the environment) is written into the output
# folder, RUN_DIR/07_link_calls/calibration.
#
# The paired object is 88.5 GB. It is hashed once (minutes) and then read in row
# blocks; the ATAC block is never loaded whole.
#
# Resources are ESTIMATES (8 CPUs, 64 GB, 2 hours), approved as such. Record what
# sacct reports.
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml
#   A=/home/groups/MaxsonLab/braun/analysis/scenicplus-aml
#   sbatch --export=ALL,B2_CODE=$A,B2_ENV=$A/config/aml.env $A/slurm/aml_link_calls_calibrate.sbatch
# =============================================================================
#SBATCH --job-name=aml_link_calibrate
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_link_calls_calibrate
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

# --- every key this job reads must hold a value (the config has no defaults) ---
for K_ in D_LINK_CALLS LC_H5MU_BYTES LC_H5MU_SHA256 LC_COMPOSITION_REL LC_PAIRING_SUMS_REL \
          LC_SEARCH_SPACE_REL LC_SEARCH_SPACE_SHA256 LC_GENE_LIST LC_GENE_LIST_SHA256 LC_GTF LC_GTF_SHA256 \
          LC_EXPECT_LIST_GENES LC_EXPECT_SEARCH_SPACE_ROWS LC_EXPECT_LIST_PAIRS LC_EXPECT_LIST_GENES_WITH_ROWS \
          LC_EXPECT_CANDIDATE_PAIRS LC_EXPECT_CANDIDATE_PEAKS LC_CP_SCALE LC_REQUIRE_COUNT_MEANS LC_SEED \
          LC_NULL_POOL_SIZE LC_NULL_BINS LC_CN_MIN_BP LC_CN_MAX_BP LC_SYN_PAIRS LC_SYN_K LC_SYN_SHIFT_SD \
          LC_SUPPORT_QUANTILES LC_ALPHA_GRID LC_NULL_QUANTILES LC_NULL_SAMPLE_PER_GENE LC_BLOCK_ROWS \
          LC_PANEL_GENES LC_PANEL_BED PAIRED_H5MU H5MU_GROUP_KEY K EXPECT_METACELLS EXPECT_PATIENTS EXPECT_ATAC_PEAKS; do
    [[ -n "${!K_:-}" ]] || b2_die "$K_ is empty in $B2_ENV -- an OPEN value; this job will not invent it"
done

H5MU="$RUN_DIR/$PAIRED_H5MU"
COMP="$RUN_DIR/$LC_COMPOSITION_REL"
SUMS="$RUN_DIR/$LC_PAIRING_SUMS_REL"
SS="$RUN_DIR/$LC_SEARCH_SPACE_REL"
OUT="$RUN_DIR/$D_LINK_CALLS/calibration"
[[ -e "$OUT" ]] && b2_die "output exists, refusing to overwrite: $OUT (move it aside yourself if a re-run is intended)"
for F in "$H5MU" "$COMP" "$SUMS" "$SS" "$LC_GENE_LIST" "$LC_GTF"; do
    [[ -s "$F" ]] || b2_die "input missing or empty: $F"
done
[[ "$LC_PANEL_BED" == none || -s "$LC_PANEL_BED" ]] || b2_die "LC_PANEL_BED is neither 'none' nor a file: $LC_PANEL_BED"

# --- pins, all BEFORE the first mkdir -----------------------------------------
b2_sha256_check "$LC_GTF"       "$LC_GTF_SHA256"
b2_sha256_check "$LC_GENE_LIST" "$LC_GENE_LIST_SHA256"
b2_sha256_check "$SS"           "$LC_SEARCH_SPACE_SHA256"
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
opt_pinned LC_REFERENCE_CALIBRATION_TABLE_REL LC_REFERENCE_CALIBRATION_TABLE_SHA256 --reference-calibration-table
[[ -z "${LC_PER_GENE_GRID_MAX_K:-}" ]] || OPT_ARGS+=(--per-gene-grid-max-k "$LC_PER_GENE_GRID_MAX_K")

mkdir -p "$RUN_DIR/$D_LINK_CALLS"; b2_fresh_dir "$OUT"
b2_clean_env "$PAIRING_ENV"
b2_activate "$PAIRING_ENV"
b2_env_record "$OUT"
python -c "import anndata, mudata, scipy, numpy, pandas, h5py; \
print('env ok:', 'anndata', anndata.__version__, 'mudata', mudata.__version__, 'scipy', scipy.__version__, \
      'numpy', numpy.__version__, 'pandas', pandas.__version__, 'h5py', h5py.__version__)" \
    || b2_die "pairing env cannot import its libraries"

# the sha256 of every input, as verified above (a pin that passed IS the file's hash)
{ printf 'input\tbytes\tsha256\tpinned_by\n'
  printf '%s\t%s\t%s\t%s\n' "$H5MU" "$BYTES" "$LC_H5MU_SHA256" "LC_H5MU_SHA256"
  printf '%s\t%s\t%s\t%s\n' "$COMP" "$(wc -c < "$COMP" | tr -d ' ')" "$COMP_PIN" "$SUMS"
  printf '%s\t%s\t%s\t%s\n' "$SS" "$(wc -c < "$SS" | tr -d ' ')" "$LC_SEARCH_SPACE_SHA256" "LC_SEARCH_SPACE_SHA256"
  printf '%s\t%s\t%s\t%s\n' "$LC_GENE_LIST" "$(wc -c < "$LC_GENE_LIST" | tr -d ' ')" "$LC_GENE_LIST_SHA256" "LC_GENE_LIST_SHA256"
  printf '%s\t%s\t%s\t%s\n' "$LC_GTF" "$(wc -c < "$LC_GTF" | tr -d ' ')" "$LC_GTF_SHA256" "LC_GTF_SHA256"
  for R_ in ${OPT_ROWS[@]+"${OPT_ROWS[@]}"}; do IFS='|' read -r R_PATH R_SHA R_KEY <<< "$R_"; printf '%s\t%s\t%s\t%s\n' "$R_PATH" "$(wc -c < "$R_PATH" | tr -d ' ')" "$R_SHA" "$R_KEY"; done
  [[ -z "${LC_BASE_ENV:-}" ]] || printf '%s\t%s\t%s\t%s\n' "$LC_BASE_ENV" "$(wc -c < "$LC_BASE_ENV" | tr -d ' ')" "$(sha256sum "$LC_BASE_ENV" | cut -d' ' -f1)" "recorded (sourced by the config above)"
  printf '%s\t%s\t%s\t%s\n' "$B2_ENV" "$(wc -c < "$B2_ENV" | tr -d ' ')" "$(sha256sum "$B2_ENV" | cut -d' ' -f1)" "recorded"
} > "$OUT/inputs_sha256.tsv"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
TIMEV=(); /usr/bin/time -v true >/dev/null 2>&1 && TIMEV=(/usr/bin/time -v)
echo "=== calibration started $(date) on $(hostname) ==="
${TIMEV[@]+"${TIMEV[@]}"} python "$B2_CODE/06_link_calls/calibrate_link_calls.py" \
    --h5mu "$H5MU" --search-space "$SS" --gene-list "$LC_GENE_LIST" --gtf "$LC_GTF" \
    --composition "$COMP" --out-dir "$OUT" \
    --patient-key "$H5MU_GROUP_KEY" --cells-per-metacell "$K" \
    --require-count-means "$LC_REQUIRE_COUNT_MEANS" --cp-scale "$LC_CP_SCALE" --seed "$LC_SEED" \
    --null-pool-size "$LC_NULL_POOL_SIZE" --null-bins "$LC_NULL_BINS" \
    --cn-min-bp "$LC_CN_MIN_BP" --cn-max-bp "$LC_CN_MAX_BP" \
    --syn-pairs "$LC_SYN_PAIRS" --syn-k "$LC_SYN_K" --syn-shift-sd "$LC_SYN_SHIFT_SD" \
    --support-quantiles "$LC_SUPPORT_QUANTILES" --alpha-grid "$LC_ALPHA_GRID" \
    --null-quantiles "$LC_NULL_QUANTILES" --null-sample-per-gene "$LC_NULL_SAMPLE_PER_GENE" \
    --block-rows "$LC_BLOCK_ROWS" --panel-genes "$LC_PANEL_GENES" --panel-bed "$LC_PANEL_BED" \
    --expect-metacells "$EXPECT_METACELLS" --expect-patients "$EXPECT_PATIENTS" --expect-peaks "$EXPECT_ATAC_PEAKS" \
    --expect-list-genes "$LC_EXPECT_LIST_GENES" --expect-search-space-rows "$LC_EXPECT_SEARCH_SPACE_ROWS" \
    --expect-list-pairs "$LC_EXPECT_LIST_PAIRS" --expect-list-genes-with-rows "$LC_EXPECT_LIST_GENES_WITH_ROWS" \
    --expect-candidate-pairs "$LC_EXPECT_CANDIDATE_PAIRS" --expect-candidate-peaks "$LC_EXPECT_CANDIDATE_PEAKS" \
    ${OPT_ARGS[@]+"${OPT_ARGS[@]}"} \
    2>&1 | tee "$OUT/run.log"
RC=${PIPESTATUS[0]}
echo "=== calibration finished $(date) (exit $RC) ==="

if [[ $RC -eq 0 ]]; then
    for F in CALIBRATION_RESULT.txt candidate_counts.tsv gene_mapping.tsv genes.tsv object_check.tsv patients.tsv \
             patient_key.DO_NOT_EXPORT.tsv null_pool_bins.tsv null_pool.tsv.gz routeW_per_patient_null_quantiles.tsv.gz \
             grid_routeW.tsv grid_routeB.tsv synthetic_recovery.tsv synthetic_pairs.tsv.gz candidates_calibration.tsv.gz \
             candidates_routeW_per_patient.npz null_held_out_sample_routeW_per_patient.npz route_split.tsv panel_gene_pairs.tsv; do
        [[ -s "$OUT/$F" ]] || { echo "output missing or empty: $F" >&2; RC=5; }
    done
    if [[ -n "${LC_PER_GENE_GRID_MAX_K:-}" && "${LC_PER_GENE_GRID_MAX_K:-0}" != 0 ]]; then
        for F in grid_routeW_per_gene.tsv.gz grid_routeB_per_gene.tsv.gz; do
            [[ -s "$OUT/$F" ]] || { echo "output missing or empty: $F" >&2; RC=5; }
        done
    fi
    if [[ -n "${LC_REFERENCE_CALIBRATION_TABLE_REL:-}" ]]; then
        [[ -s "$OUT/shared_genes_vs_reference.tsv" ]] || { echo "output missing or empty: shared_genes_vs_reference.tsv" >&2; RC=5; }
    fi
fi
if [[ $RC -eq 0 ]]; then
    head -1 "$OUT/CALIBRATION_RESULT.txt" | grep -q '^LINK CALL CALIBRATION REPORTED' \
        || { echo "result marker line missing" >&2; RC=5; }
fi
if [[ $RC -eq 0 ]]; then
    ( cd "$OUT" && find . -type f ! -name SHA256SUMS | LC_ALL=C sort | while IFS= read -r f; do sha256sum "$f"; done > SHA256SUMS ) || RC=5
fi
echo "patient_key.DO_NOT_EXPORT.tsv maps the patient index to patient ids and stays in $OUT."
b2_finish "$RC"
