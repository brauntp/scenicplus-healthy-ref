#!/usr/bin/env bash
# =============================================================================
# tests/test_aml.sh -- fixture tests for the AML additions to 02_pair
# =============================================================================
#   tests/test_aml.sh <new run dir> <python env prefix>
#
# Builds tests/fixtures_aml.py and exercises ONLY the AML paths: A3 exclusion,
# A4 median cap (including the maximin prefix property), the in-scope and
# planned-arithmetic gates, membership obs columns, and A2 purity.
# Healthy/build-2 behaviour is covered by tests/test_core.sh and is NOT retested
# here. Refuses if <run dir> exists; deletes nothing.
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_aml.sh <new run dir> <python env prefix>}"
ENVP="${2:?python env prefix}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
PY="$ENVP/bin/python"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$RUN"; RUN="$(cd "$RUN" && pwd)"
SC="$SRC/02_pair/aggregate_atac_sparse.py"
CW="$SRC/config/crosswalk_granja_bmm.tsv"
LOG="$RUN/test_aml.log"
N_PASS=0; N_FAIL=0
ok()  { echo "PASS  $*" | tee -a "$LOG"; N_PASS=$((N_PASS+1)); }
bad() { echo "FAIL  $*" | tee -a "$LOG"; N_FAIL=$((N_FAIL+1)); }
expect() { local want="$1" name="$2"; shift 2
    "$@" > "$RUN/out_$name.txt" 2>&1; local rc=$?
    if [[ "$rc" == "$want" ]]; then ok "$name (exit $rc)"
    else bad "$name (exit $rc, wanted $want)"; tail -4 "$RUN/out_$name.txt"; fi; }
expect_nz() { local name="$1" pat="$2"; shift 2
    "$@" > "$RUN/out_$name.txt" 2>&1; local rc=$?
    if [[ "$rc" != 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt"; then ok "$name (exit $rc, '$pat')"
    else bad "$name (exit $rc; '$pat' not found)"; tail -4 "$RUN/out_$name.txt"; fi; }

"$PY" "$SRC/tests/fixtures_aml.py" "$RUN" > "$RUN/fixture.log" 2>&1 || { echo "fixture build failed"; cat "$RUN/fixture.log"; exit 2; }
D="$RUN/data"
# a tiny annotation whose Gene column holds the fixture's v44 symbols
printf 'Chromosome\tStart\tEnd\tStrand\tGene\tTranscription_Start_Site\n' > "$RUN/annot.tsv"
for i in $(seq 0 149); do printf 'chr1\t%d\t%d\t+\tSYM%d\t%d\n' "$((i*1000))" "$((i*1000+500))" "$i" "$((i*1000))" >> "$RUN/annot.tsv"; done
BASE=(--atac "$D/atac.h5ad" --rna "$D/rna.h5ad"
      --rna-latent-h5ad "$D/rna_glue.h5ad" --atac-latent-h5ad "$D/atac_glue.h5ad"
      --latent-key X_glue --group-key patient_id --group-key-atac patient_id
      --cells-per-metacell 10 --oversample 2 --min-cells-per-group 50 --seed 666)
EXCL=(--exclude-obs-values "specimen=S3b,S3c")

echo "== config/aml.env satisfies the build2_lib contract ==" | tee -a "$LOG"
# b2_init sources B2_ENV and then asserts B2_CODE == B2_CODE_EXPECTED. A config
# that names this anything else (AML_CODE_EXPECTED, say) leaves the variable
# empty and EVERY job dies with "code and config disagree". Cheap to assert here,
# expensive to discover on ARC.
cfg_has() {  # cfg_has <KEY>
    grep -Eq "^$1=[^[:space:]]" "$SRC/config/aml.env"
}
for k in B2_CODE_EXPECTED RUN_DIR CONDA_BASE SCPLUS_ENV PAIRING_ENV; do
    expect 0 "aml_env_defines_$k" cfg_has "$k"
done
# Values still OPEN must stay EMPTY, so the job that needs one stops rather than
# guesses. This list shrinks as decisions are taken: PAIR_MAX_DENSE_GB and
# PAIR_MEM were set from the 2026-12-18 dry run's MEASURED figures, and the two
# A10 definitions from Ted's 2026-12-17 approval.
# A trailing comment is allowed: `VAR=   # OPEN: ...` still assigns empty in sh.
cfg_set()   { grep -Eq "^$1=[^[:space:]#]" "$SRC/config/aml.env"; }
# None is open for a script that exists: STAGE27_H5AD, the last one, was decided
# 2026-12-22 (the covariates are in the pinned atac.h5ad).
for k in PAIR_MAX_DENSE_GB PAIR_MEM A10_SUPPORTING_METACELL_DEF A10_WITHIN_PATIENT_STAT DAR_MAJORITY_SOURCE DAR_UNMAPPED_RULE \
         TOPIC_PILOT_MALLET_MEMORY TOPIC_PILOT_MATRIX TOPIC_PILOT_MEM TOPIC_PILOT_TIME TOPIC_PY_RESERVE_GB \
         TOPIC_MALLET_MEMORY TOPIC_GRID_SIGNED_OFF \
         STAGE27_H5AD STAGE27_H5AD_SHA256 ATAC_LABELS_OBS_COL TOPIC_QC_F1_REPORT_ONLY \
         TOPIC_OVERLAP_KS TOPIC_OVERLAP_REPORT TOPIC_K_SIGNED_OFF TOPIC_EXCLUDE_SIGNED_OFF; do
    expect 0 "aml_env_records_decided_${k}" cfg_set "$k"
done

echo "== A7 topics pilot: the array, the matrix and the A3 set agree ==" | tee -a "$LOG"
PILOT="$SRC/slurm/aml_topics_pilot.sbatch"
# shellcheck disable=SC2016
matrix_len() { grep -E '^TOPIC_PILOT_MATRIX=' "$SRC/config/aml.env" | sed 's/^[^=]*=//; s/"//g' | wc -w; }
matrix_shape_ok() {   # every entry must be K:iterations:threads, all integers
    local v; v=$(grep -E '^TOPIC_PILOT_MATRIX=' "$SRC/config/aml.env" | sed 's/^[^=]*=//; s/"//g')
    local e; for e in $v; do [[ "$e" =~ ^[0-9]+:[0-9]+:[0-9]+$ ]] || return 1; done
    [[ -n "$v" ]]
}
# The array range and the matrix length are two spellings of one number, in two
# files. If they drift, the extra config is never run and nothing says so.
array_matches_matrix() {
    local hi n
    hi=$(grep -oE '^#SBATCH --array=0-[0-9]+' "$PILOT" | grep -oE '[0-9]+$')
    n=$(matrix_len)
    [[ -n "$hi" ]] && (( hi + 1 == n ))
}
expect 0 pilot_matrix_shape matrix_shape_ok
expect 0 pilot_array_matches_matrix array_matches_matrix
# The pilot MEASURES TOPIC_MALLET_MEMORY, so it must neither read it as its heap
# nor be runnable while it is set.
expect 0 pilot_heap_is_the_pilot_key grep -q 'mm="\$TOPIC_PILOT_MALLET_MEMORY"' "$PILOT"
expect 0 pilot_refuses_if_measured_value_set \
    grep -q 'TOPIC_MALLET_MEMORY is set to' "$PILOT"
# A7: topics run on the A3 set, and the two cell gates must both be passed.
expect 0 pilot_passes_exclusion grep -q -- '--exclude-obs-values' "$PILOT"
expect 0 pilot_gates_in_scope grep -q -- '--expect-cells "\$EXPECT_ATAC_CELLS_IN_SCOPE"' "$PILOT"
expect 0 pilot_gates_in_file grep -q -- '--expect-cells-in-file "\$EXPECT_ATAC_CELLS"' "$PILOT"
expect 0 pilot_calls_clean_env grep -q 'b2_clean_env "\$SCPLUS_ENV"' "$PILOT"
expect 0 pilot_usage_has_cd grep -q 'cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml' "$PILOT"

echo "== A7 topics grid array: gates, A3 set, sign-off ==" | tee -a "$LOG"
ARR="$SRC/slurm/aml_topics_array.sbatch"
# The array is the expensive step: ten tasks, each up to the 36 h batch limit.
# Each of these is a refusal that has to survive a careless edit.
expect 0 array_gates_g1 grep -q 'b2_require_gate "\$RUN_DIR/\$D_ENV/G1_RESULT.txt" "G1 PASS"' "$ARR"
expect 0 array_gates_every_pilot_task grep -q 'pilot task \$cfg has no summary' "$ARR"
expect 0 array_gates_pilot_done grep -q 'TOPIC PILOT DONE' "$ARR"
expect 0 array_gates_grid_signoff grep -q 'TOPIC_GRID_SIGNED_OFF is empty' "$ARR"
expect 0 array_gates_signoff_matches_grid grep -q 'The grid changed after it was signed off' "$ARR"
expect 0 array_passes_exclusion grep -q -- '--exclude-obs-values' "$ARR"
expect 0 array_gates_in_scope grep -q -- '--expect-cells "\$EXPECT_ATAC_CELLS_IN_SCOPE"' "$ARR"
expect 0 array_gates_in_file grep -q -- '--expect-cells-in-file "\$EXPECT_ATAC_CELLS"' "$ARR"
expect 0 array_calls_clean_env grep -q 'b2_clean_env "\$SCPLUS_ENV"' "$ARR"
expect 0 array_usage_has_cd grep -q 'cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_aml' "$ARR"
# The array reads the MEASURED heap, never the pilot's own generous request.
expect 0 array_heap_is_measured_key grep -q 'mm="\$TOPIC_MALLET_MEMORY"' "$ARR"
array_no_pilot_heap() { ! grep -q 'TOPIC_PILOT_MALLET_MEMORY' "$ARR"; }
expect 0 array_does_not_read_pilot_heap array_no_pilot_heap
# Scratch must not collide with the pilot's, nor between array tasks.
expect 0 array_scratch_per_task grep -q 'amltopics\.\${SLURM_ARRAY_JOB_ID' "$ARR"

echo "== A3 cell exclusion in run_cistopic.py ==" | tee -a "$LOG"
expect 0 cell_exclusion_fixtures "$PY" "$SRC/tests/check_cell_exclusion.py" "$RUN/cellexcl"

echo "== A3 exclusion and the in-scope gate ==" | tee -a "$LOG"
expect 0 excl_gate_right "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" \
    --expect-cells-rna 2060 --expect-cells-atac 1600 --dry-run --out "$RUN/x1.h5mu"
expect 3 excl_gate_wrong "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" \
    --expect-cells-rna 2061 --expect-cells-atac 1600 --dry-run --out "$RUN/x2.h5mu"
expect_nz excl_typo_is_error "matched no" "$PY" "$SC" "${BASE[@]}" \
    --exclude-obs-values "specimen=S3b,NOPE" --dry-run --out "$RUN/x3.h5mu"
expect_nz excl_bad_key "not in rna obs" "$PY" "$SC" "${BASE[@]}" \
    --exclude-obs-values "nosuchcol=S3b" --dry-run --out "$RUN/x4.h5mu"

echo "== A4 median cap ==" | tee -a "$LOG"
expect 0 cap_value_and_totals "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" --cap-rule median \
    --expect-cap 60 --expect-groups 5 --planned-metacells-uncapped 320 \
    --planned-metacells-capped 260 --planned-groups-at-cap 3 --dry-run --out "$RUN/x5.h5mu"
expect 3 cap_wrong_expect_cap "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" --cap-rule median \
    --expect-cap 59 --dry-run --out "$RUN/x6.h5mu"
expect 3 planned_divergence_stops "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" --cap-rule median \
    --planned-metacells-capped 999 --dry-run --out "$RUN/x7.h5mu"
expect 0 no_cap_leaves_totals "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" \
    --planned-metacells-uncapped 320 --planned-metacells-capped 320 \
    --dry-run --out "$RUN/x8.h5mu"

echo "== full runs: uncapped and capped ==" | tee -a "$LOG"
for V in uncapped capped; do
    O="$RUN/$V"; mkdir -p "$O"
    CAP=(); [[ "$V" == capped ]] && CAP=(--cap-rule median --expect-cap 60)
    expect 0 "run_$V" "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" "${CAP[@]}" \
        --rna-var-names-from gene_name_v44 --drop-dup-var-columns \
        --membership-obs patient_id --membership-obs specimen \
        --donor-key-rna specimen --donor-key-atac specimen \
        --membership-dir "$O" --selfcheck-per-group 3 \
        --purity-out "$O/purity.tsv" --purity-rna-key predicted_CellType_Broad \
        --purity-rna-qc-key mapping_error_QC --purity-rna-qc-pass Pass \
        --purity-atac-key granja_predicted_celltype --purity-crosswalk "$CW" \
        --out "$O/ACC_GEX.h5mu" --diagnostics "$O/diag"
done

echo "== gene naming: the self-named column must never be usable ==" | tee -a "$LOG"
# The real defect: var 'gene_name' is present twice and every value is the
# literal string "gene_name". Using it would name every gene "gene_name" and
# build a near-empty search space that still produces output.
expect_nz var_names_refuses_self_named "SELF-NAMED" "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" \
    --rna-var-names-from gene_name --dry-run --out "$RUN/v1.h5mu"
expect_nz var_names_refuses_non_unique "not 1:1" "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" \
    --rna-var-names-from ambiguous_names --dry-run --out "$RUN/v2.h5mu"
expect_nz var_names_refuses_missing_column "not in RNA var" "$PY" "$SC" "${BASE[@]}" "${EXCL[@]}" \
    --rna-var-names-from nosuchcolumn --dry-run --out "$RUN/v3.h5mu"
# A8 check: same guard on the same column
expect_nz a8_refuses_self_named "SELF-NAMED" "$PY" "$SRC/03_pipeline/annotation_symbol_overlap.py" \
    --rna-h5ad "$D/rna.h5ad" --annotation "$RUN/annot.tsv" --gene-name-column gene_name

echo "== qc_paired: lineage grouping and the per-patient report ==" | tee -a "$LOG"
O="$RUN/capped"
expect 0 qc_paired_aml "$PY" "$SRC/02_pair/qc_paired.py" --h5mu "$O/ACC_GEX.h5mu" \
    --markers "$SRC/00_inspect/marker_tss_hg38.tsv" \
    --group-tsv "$O/purity.tsv" --group-tsv-key atac_top_lineage \
    --group-tsv-as majority_lineage \
    --merge-values "unmapped,not_comparable=unclassified_by_healthy_ref" \
    --group-key majority_lineage --patient-key patient_id \
    --purity-tsv "$O/purity.tsv" --pairing-diagnostics "$O/diag.csv" \
    --out "$RUN/qc" --no-plot
# A group table from another run must never be joined by accident.
expect_nz qc_rejects_foreign_group_tsv "does not describe this object" \
    "$PY" "$SRC/02_pair/qc_paired.py" --h5mu "$O/ACC_GEX.h5mu" \
    --markers "$SRC/00_inspect/marker_tss_hg38.tsv" \
    --group-tsv "$RUN/uncapped/purity.tsv" --group-tsv-key atac_top_lineage \
    --group-key majority_lineage --out "$RUN/qc_bad" --no-plot

echo "== DAR region sets: lineage groups and per-patient independence ==" | tee -a "$LOG"
expect 0 dar_dryrun "$PY" "$SRC/01_cistopic/region_sets_from_metacells.py" \
    --h5mu "$O/ACC_GEX.h5mu" --group-tsv "$O/purity.tsv" \
    --group-tsv-key atac_top_lineage \
    --merge-values "unmapped,not_comparable=unclassified_by_healthy_ref" \
    --patient-key patient_id --indep-by-patient --diagnostics "$O/diag.csv" \
    --composition-out "$RUN/dar/composition.tsv" --out-dir "$RUN/dar" \
    --family DARs_lineage --min-independent 5 --dry-run
expect 0 dar_write "$PY" "$SRC/01_cistopic/region_sets_from_metacells.py" \
    --h5mu "$O/ACC_GEX.h5mu" --group-tsv "$O/purity.tsv" \
    --group-tsv-key atac_top_lineage \
    --merge-values "unmapped,not_comparable=unclassified_by_healthy_ref" \
    --patient-key patient_id --indep-by-patient --diagnostics "$O/diag.csv" \
    --composition-out "$RUN/dar/composition.tsv" --out-dir "$RUN/dar" \
    --family DARs_lineage --min-independent 5
# --indep-by-patient must refuse rather than fall back to a raw metacell count
expect_nz dar_indep_needs_patient_key "needs --patient-key" \
    "$PY" "$SRC/01_cistopic/region_sets_from_metacells.py" \
    --h5mu "$O/ACC_GEX.h5mu" --group-tsv "$O/purity.tsv" \
    --group-tsv-key atac_top_lineage --indep-by-patient \
    --out-dir "$RUN/dar_bad" --dry-run
expect_nz dar_rejects_foreign_group_tsv "does not describe this object" \
    "$PY" "$SRC/01_cistopic/region_sets_from_metacells.py" \
    --h5mu "$O/ACC_GEX.h5mu" --group-tsv "$RUN/uncapped/purity.tsv" \
    --group-tsv-key atac_top_lineage --out-dir "$RUN/dar_bad2" --dry-run

echo "== A10: patient support and within-patient correlation ==" | tee -a "$LOG"
expect 0 a10_fixture "$PY" "$SRC/tests/fixtures_a10.py" "$RUN/a10"
expect 0 a10_run "$PY" "$SRC/05_report/patient_support.py" \
    --h5mu "$RUN/a10/ACC_GEX.h5mu" --patient-key patient_id \
    --links "$RUN/a10/links.tsv" --auc-h5mu "$RUN/a10/AUCell_direct.h5mu" \
    --out-prefix "$RUN/a10/a10"
expect 0 a10_assertions "$PY" "$SRC/tests/check_a10.py" "$RUN/a10"
# An AUC object whose metacells are not the paired object's must be refused,
# never aligned by position.
expect_nz a10_rejects_misaligned_auc "Refusing to align by position" \
    "$PY" "$SRC/05_report/patient_support.py" --h5mu "$O/ACC_GEX.h5mu" \
    --auc-h5mu "$RUN/a10/AUCell_direct.h5mu" --out-prefix "$RUN/a10/bad"
# A link table naming features absent from the object must be refused too.
expect_nz a10_rejects_foreign_links "Refusing to guess" \
    "$PY" "$SRC/05_report/patient_support.py" --h5mu "$O/ACC_GEX.h5mu" \
    --links "$RUN/a10/links.tsv" --out-prefix "$RUN/a10/bad2"

echo "== region-arm coverage: the healthy_arm column ==" | tee -a "$LOG"
# Joins on coordinates, never the BED rank-id name column; counts slots and
# distinct regions separately; a region missing from the audit is fatal.
expect 0 region_arm_coverage "$PY" "$SRC/tests/check_region_arm_coverage.py"

echo "== assertions on the written outputs ==" | tee -a "$LOG"
expect 0 assertions "$PY" "$SRC/tests/check_aml_outputs.py" "$RUN"

echo "== result: $N_PASS passed, $N_FAIL failed" | tee -a "$LOG"
[[ "$N_FAIL" == 0 ]]
