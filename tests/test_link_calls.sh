#!/usr/bin/env bash
# =============================================================================
# tests/test_link_calls.sh -- stage 06_link_calls, the calibration job and the calling job
# =============================================================================
#   tests/test_link_calls.sh <new run dir> <PYTHON BINARY>
#
# Runs the REAL slurm/aml_link_calls_calibrate.sbatch with bash (no SLURM) against
# the REAL config/aml.env with only paths, pins, sizes and expected counts
# replaced, on a small paired object with three planted pairs (within every
# patient; between patients only; within one patient only). The python needs
# numpy, scipy, pandas, h5py, anndata and mudata (the scplus-pairing pins).
# The promoter rule against the REAL annotation is a separate check that needs the
# real files: tests/check_link_calls_realdata.py.
# Refuses if <run dir> exists.
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_link_calls.sh <new run dir> <PYTHON BINARY>}"
PY="${2:?PYTHON BINARY}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
[[ -x "$PY" ]] || { echo "refusing: python '$PY' not executable"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$RUN"; RUN="$(cd "$RUN" && pwd)"
CODE="$RUN/code"; RD="$RUN/run"; FX="$SRC/tests/fixtures_link_calls.py"
SB="$CODE/slurm/aml_link_calls_calibrate.sbatch"
OUT="$RD/07_link_calls/calibration"
N_PASS=0; N_FAIL=0
ok()  { echo "PASS  $*"; N_PASS=$((N_PASS+1)); }
bad() { echo "FAIL  $*"; N_FAIL=$((N_FAIL+1)); }

echo "== unit checks =="
"$PY" "$FX" unit && ok unit_checks || bad unit_checks

echo "== the real config =="
val() { bash -c "set -a; source '$SRC/config/aml.env'; printf '%s' \"\${$1-UNSET}\""; }
[[ "$(val D_LINK_CALLS)" == 07_link_calls ]] && ok run_folder_is_07 || bad run_folder_is_07
[[ "$(val D_LINK_CALLS)" != "$(val D_REPORT)" ]] && ok run_folder_is_not_the_report_folder || bad run_folder_is_not_the_report_folder
[[ "$(val LC_PANEL_GENES)" == "GATA2 RUNX1 ERG SPI1 CEBPA" ]] && ok panel_is_the_ruled_five || bad panel_is_the_ruled_five
[[ "$(val LC_NULL_POOL_SIZE)/$(val LC_CN_MIN_BP)/$(val LC_CN_MAX_BP)/$(val LC_SYN_PAIRS)/$(val LC_SYN_K)/$(val LC_SYN_SHIFT_SD)/$(val LC_CP_SCALE)" \
   == "20000/2000000/10000000/200/3 5 10/1 2/10000" ]] && ok approved_design_values || bad approved_design_values
[[ "$(sha256sum "$SRC/config/selfrenewal_v31_07_d3_gene_level.tsv" | cut -d' ' -f1)" == "$(val LC_GENE_LIST_SHA256)" ]] \
    && ok gene_list_in_repo_matches_its_pin || bad gene_list_in_repo_matches_its_pin
grep -q 'cutoff\|--min-\|--k ' <<< "$("$PY" "$SRC/06_link_calls/calibrate_link_calls.py" --help | grep -- '^  --')" \
    && bad calibration_script_takes_no_cutoff || ok calibration_script_takes_no_cutoff

mkdir "$CODE"
( cd "$SRC" && tar --exclude=.git --exclude=__pycache__ -cf - . ) | ( cd "$CODE" && tar -xf - )
commit() { ( cd "$CODE" && { [[ -d .git ]] || git init -q; } && git add -A && git -c user.name=t -c user.email=t@t commit -qm fx --allow-empty >/dev/null ); }
"$PY" "$FX" make --root "$RUN" --code "$CODE" || { echo "fixture failed"; exit 2; }
commit
export B2_CODE="$CODE" B2_ENV="$CODE/config/aml.lc.env"

echo "== static checks on the sbatch =="
"$PY" "$SRC/tests/check_static.py" --repo "$CODE" --python "$PY" --workdir "$RUN/static" "$SB" > "$RUN/static.txt" 2>&1 \
    && ok static_flags_and_writes || { bad static_flags_and_writes; grep FAIL "$RUN/static.txt"; }

refuse() {   # refuse NAME PATTERN [CONFIG_LINES...]
    local name="$1" pat="$2"; shift 2
    local cfg="$B2_ENV" rc
    if [[ $# -gt 0 ]]; then
        cfg="$CODE/config/aml.lc.$name.env"; cp "$B2_ENV" "$cfg"; printf '%s\n' "$@" >> "$cfg"; commit
    fi
    ( cd "$RD" && B2_ENV="$cfg" bash "$SB" ) > "$RUN/out_$name.txt" 2>&1; rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt"; then ok "$name"
    else bad "$name (exit $rc)"; tail -4 "$RUN/out_$name.txt"; fi
}
ZERO="$(printf '0%.0s' {1..64})"

echo "== refusals before anything is created =="
# the config as COMMITTED names ARC paths; it must not run here
( cd "$RD" && B2_ENV="$CODE/config/aml.env" bash "$SB" ) > "$RUN/out_realcfg.txt" 2>&1
grep -q "code and config disagree\|is empty in" "$RUN/out_realcfg.txt" && ok real_config_does_not_run_in_a_fixture || bad real_config_does_not_run_in_a_fixture
refuse empty_object_pin "LC_H5MU_SHA256 is empty" "LC_H5MU_SHA256="
refuse empty_gtf "LC_GTF is empty" "LC_GTF="
refuse bad_gtf_sha "sha256 MISMATCH" "LC_GTF_SHA256=$ZERO"
refuse bad_gene_list_sha "sha256 MISMATCH" "LC_GENE_LIST_SHA256=$ZERO"
refuse bad_search_space_sha "sha256 MISMATCH" "LC_SEARCH_SPACE_SHA256=$ZERO"
refuse bad_object_sha "sha256 MISMATCH" "LC_H5MU_SHA256=$ZERO"
refuse wrong_object_bytes "pinned at" "LC_H5MU_BYTES=12345"
cp "$RD/02_pairing/SHA256SUMS" "$RUN/sums.saved"
echo "$ZERO  purity.tsv" > "$RD/02_pairing/SHA256SUMS"
refuse composition_not_in_sums "no single sha256 line"
echo "$ZERO  metacell_donor_composition_rna.tsv" > "$RD/02_pairing/SHA256SUMS"
refuse composition_sha_mismatch "sha256 MISMATCH"
cp "$RUN/sums.saved" "$RD/02_pairing/SHA256SUMS"
mv "$RD/00_env_check/G1_RESULT.txt" "$RUN/g1.saved"
refuse needs_G1 "gate marker missing"
mv "$RUN/g1.saved" "$RD/00_env_check/G1_RESULT.txt"
echo "# stray edit" >> "$CODE/06_link_calls/linkcalls_lib.py"
refuse dirty_tree "is not clean at start"
( cd "$CODE" && git checkout -q -- 06_link_calls/linkcalls_lib.py )
[[ ! -e "$RD/07_link_calls" ]] && ok refusals_created_nothing || bad refusals_created_nothing

echo "== refusals inside the job (the output folder is left as evidence) =="
refuse wrong_candidate_count "does not reproduce the approved figures" "LC_EXPECT_CANDIDATE_PAIRS=7"
[[ -s "$OUT/candidate_counts.tsv" ]] && grep -q "FAIL" "$OUT/candidate_counts.tsv" && ok wrong_count_is_written_down || bad wrong_count_is_written_down
refuse output_exists "refusing to overwrite"
mv "$RD/07_link_calls" "$RUN/lc_wrong_count"
refuse wrong_cells_per_metacell "object records cells_per_metacell" "K=7"
mv "$RD/07_link_calls" "$RUN/lc_wrong_k"
refuse wrong_patient_count "patients in the object" "EXPECT_PATIENTS=5"
mv "$RD/07_link_calls" "$RUN/lc_wrong_patients"
refuse null_bin_cannot_be_filled "eligible peaks" "LC_NULL_POOL_SIZE=20000"
[[ -s "$OUT/null_pool_bins.tsv" ]] && ok unfilled_bin_is_written_down || bad unfilled_bin_is_written_down
mv "$RD/07_link_calls" "$RUN/lc_null_bins"

echo "== an object that does not hold count means stops the job =="
"$PY" - "$RD/02_pairing/ACC_GEX.h5mu" "$RUN/h5mu.saved" <<'PYEOF'
import shutil, sys, h5py
src, keep = sys.argv[1], sys.argv[2]
shutil.copy(src, keep)
with h5py.File(src, "r+") as f:
    x = f["mod/scRNA/X"]
    x[...] = x[...] * 1.37          # same shape and size, no longer multiples of 1/K
PYEOF
S2="$(sha256sum "$RD/02_pairing/ACC_GEX.h5mu" | cut -d' ' -f1)"
refuse not_count_means "are not means of integer counts" "LC_H5MU_SHA256=$S2"
grep -q "scRNA" "$OUT/object_check.tsv" 2>/dev/null && ok object_check_is_written_down || bad object_check_is_written_down
mv "$RD/07_link_calls" "$RUN/lc_not_counts"
cp "$RUN/h5mu.saved" "$RD/02_pairing/ACC_GEX.h5mu"

echo "== the run =="
( cd "$RD" && bash "$SB" ) > "$RUN/out_run.txt" 2>&1; rc=$?
[[ $rc -eq 0 ]] && ok calibration_exit_0 || { bad "calibration_exit_0 (exit $rc)"; tail -15 "$RUN/out_run.txt"; }
"$PY" "$FX" check --root "$RUN" > "$RUN/check.txt" 2>&1; crc=$?
cat "$RUN/check.txt" | sed 's/^/    /'
[[ $crc -eq 0 ]] && ok output_checks || bad output_checks
( cd "$CODE" && [[ -z "$(git status --porcelain --untracked-files=all --ignored)" ]] ) && ok job_wrote_nothing_into_the_clone || bad job_wrote_nothing_into_the_clone

echo "== same seed, same numbers =="
mv "$RD/07_link_calls" "$RUN/lc_first"
( cd "$RD" && bash "$SB" ) > "$RUN/out_run2.txt" 2>&1
A="$RUN/lc_first/calibration"; same=1
for F in candidates_calibration.tsv.gz grid_routeW.tsv grid_routeB.tsv synthetic_recovery.tsv null_pool.tsv.gz patients.tsv patient_key.DO_NOT_EXPORT.tsv; do
    cmp -s <(gzip -cdf "$A/$F") <(gzip -cdf "$OUT/$F") || { same=0; echo "differs: $F"; }
done
[[ $same -eq 1 ]] && ok rerun_is_identical || bad rerun_is_identical

# =============================================================================
# the CALLING job (slurm/aml_link_calls_call.sbatch) on the calibration just written
# =============================================================================
SBC="$CODE/slurm/aml_link_calls_call.sbatch"
OUTC="$RD/07_link_calls/calls"
echo "== the calling job: static checks and the real config =="
"$PY" "$SRC/tests/check_static.py" --repo "$CODE" --python "$PY" --workdir "$RUN/static_call" "$SBC" > "$RUN/static_call.txt" 2>&1 \
    && ok call_static_flags_and_writes || { bad call_static_flags_and_writes; grep FAIL "$RUN/static_call.txt"; }
[[ "$(val LC_RULE_W_SUPPORT_QUANTILE)/$(val LC_RULE_W_MIN_PATIENTS)/$(val LC_RULE_W_ALPHA)/$(val LC_RULE_MIN_METACELLS)/$(val LC_RULE_B_ALPHA)/$(val LC_RULE_B_LOO_ALPHA)/$(val LC_RULE_B_CN_ALPHA)" \
   == "0.999/5/0.001/100/0.01/0.01/0.01" ]] && ok real_config_holds_the_six_settings || bad real_config_holds_the_six_settings
[[ "$(val LC_EXPECT_CALLS_W_PAIRS)/$(val LC_EXPECT_CALLS_W_GENES)/$(val LC_EXPECT_CALLS_B_PAIRS)/$(val LC_EXPECT_CALLS_B_GENES)/$(val LC_EXPECT_CALLS_BOTH_PAIRS)/$(val LC_EXPECT_CALLS_EITHER_PAIRS)/$(val LC_EXPECT_CALLS_EITHER_GENES)/$(val LC_EXPECT_CALLS_EITHER_PEAKS)" \
   == "99/76/1854/359/43/1910/370/1874" ]] && ok real_config_expects_the_calibration_counts || bad real_config_expects_the_calibration_counts
[[ " $(val LC_SUPPORT_QUANTILES) " == *" $(val LC_RULE_W_SUPPORT_QUANTILE) "* ]] && ok rule_quantile_is_one_the_calibration_computed || bad rule_quantile_is_one_the_calibration_computed
grep -q -- '--routew-min-patients' <<< "$("$PY" "$SRC/06_link_calls/call_links.py" --help)" && ok call_script_help || bad call_script_help
"$PY" - "$SRC/06_link_calls/call_links.py" <<'PYEOF' && ok call_script_has_no_default_for_any_rule || bad call_script_has_no_default_for_any_rule
import re, sys
src = open(sys.argv[1]).read()
rules = re.findall(r'add_argument\("(--(?:routew|routeb|min-metacells|patient-share)[^"]*)"([^\n]*)', src)
assert len(rules) == 8, rules
assert all("**R" in rest and "default" not in rest for _, rest in rules), rules
PYEOF

# the calling job's keys: rule values for the fixture, annotation pins, and the calibration table's pin
CALSHA="$(sha256sum "$OUT/candidates_calibration.tsv.gz" | cut -d' ' -f1)"
mapfile -t CALL_LINES < "$RUN/calls.env.lines"
CALL_LINES+=("LC_CALIBRATION_TABLE_SHA256=$CALSHA")
ZEROEXP=(LC_EXPECT_CALLS_W_PAIRS=0 LC_EXPECT_CALLS_W_GENES=0 LC_EXPECT_CALLS_B_PAIRS=0 LC_EXPECT_CALLS_B_GENES=0
         LC_EXPECT_CALLS_BOTH_PAIRS=0 LC_EXPECT_CALLS_EITHER_PAIRS=0 LC_EXPECT_CALLS_EITHER_GENES=0 LC_EXPECT_CALLS_EITHER_PEAKS=0)
refuse_call() {   # refuse_call NAME PATTERN CONFIG_LINES...
    local name="$1" pat="$2"; shift 2
    local cfg="$CODE/config/aml.lc.$name.env" rc
    cp "$B2_ENV" "$cfg"; printf '%s\n' "$@" >> "$cfg"; commit
    ( cd "$RD" && B2_ENV="$cfg" bash "$SBC" ) > "$RUN/out_$name.txt" 2>&1; rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt"; then ok "$name"
    else bad "$name (exit $rc)"; tail -4 "$RUN/out_$name.txt"; fi
}

echo "== calling job: refusals before anything is created =="
# the real annotation pins name ARC files; with only the fixture's base keys replaced the job must not start
( cd "$RD" && bash "$SBC" ) > "$RUN/out_call_realpins.txt" 2>&1; rc=$?
[[ $rc -ne 0 ]] && grep -q "input missing or empty\|sha256 MISMATCH" "$RUN/out_call_realpins.txt" \
    && ok call_with_the_real_annotation_pins_does_not_run_in_a_fixture || bad call_with_the_real_annotation_pins_does_not_run_in_a_fixture
[[ "$(val LC_PATIENT_SHARE_DEFINITION)" == positive_rho_share && "$(val LC_EREGULON_TABLES)" == discovery=*eRegulon_direct.tsv=*\ comparison=*eRegulon_direct.tsv=* \
   && "$(val LC_EREGULON_TABLES)" != *extended* ]] \
    && ok real_config_holds_the_ruled_annotation_choices || bad real_config_holds_the_ruled_annotation_choices
PB="$SRC/config/link_calls_panel_hg38.bed"
[[ "$(val LC_PANEL_BED)" == */config/link_calls_panel_hg38.bed && "$(sha256sum "$PB" | cut -d' ' -f1)" == "$(val LC_PANEL_BED_SHA256)" ]] \
    && ok panel_file_in_repo_matches_its_pin || bad panel_file_in_repo_matches_its_pin
[[ "$(grep -v '^#' "$PB" | awk -F'\t' 'NF==4 && $3>$2 && $2~/^[0-9]+$/ {print $4}' | sort | tr '\n' ' ')" == "$(val LC_PANEL_GENES | tr ' ' '\n' | sort | tr '\n' ' ')" \
   && "$(grep -vc '^#' "$PB")" == 5 ]] && ok panel_file_is_one_4_column_interval_per_ruled_gene || bad panel_file_is_one_4_column_interval_per_ruled_gene
refuse_call call_share_definition_open "LC_PATIENT_SHARE_DEFINITION is empty" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_PATIENT_SHARE_DEFINITION="
refuse_call call_bad_calibration_sha "sha256 MISMATCH" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_CALIBRATION_TABLE_SHA256=$ZERO"
refuse_call call_bad_r2g_sha "sha256 MISMATCH" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_R2G_SHA256=$ZERO"
refuse_call call_bad_spine_sha "sha256 MISMATCH" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_SPINE_SHA256=$ZERO"
refuse_call call_bad_eregulon_sha "sha256 MISMATCH" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_EREGULON_TABLES=discovery=05_scenicplus_discovery/eRegulon_direct.tsv=$ZERO"
refuse_call call_eregulon_entry_malformed "is not arm=path=sha256" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_EREGULON_TABLES=05_scenicplus_discovery/eRegulon_direct.tsv"
refuse_call call_panel_without_pin "LC_PANEL_BED_SHA256 is empty" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_PANEL_BED_SHA256="
[[ ! -e "$OUTC" ]] && ok call_refusals_created_nothing || bad call_refusals_created_nothing

echo "== calling job: refusals inside the job =="
refuse_call call_quantile_not_in_calibration "is not one of --support-quantiles" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_RULE_W_SUPPORT_QUANTILE=0.9"
mv "$OUTC" "$RUN/calls_bad_quantile"
refuse_call call_wrong_spine_count "elements, expected" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_EXPECT_SPINE_ELEMENTS=99"
mv "$OUTC" "$RUN/calls_bad_spine"
# a metacell floor that drops patients changes Route W, so the calibration is no longer reproduced
refuse_call call_floor_drops_patients "does not reproduce the calibration" "${CALL_LINES[@]}" "${ZEROEXP[@]}" "LC_RULE_MIN_METACELLS=35"
grep -q "under the floor of 35" "$RUN/out_call_floor_drops_patients.txt" && [[ -s "$OUTC/DIVERGED_candidates_calls.tsv.gz" && ! -e "$OUTC/CALLS_RESULT.txt" ]] \
    && [[ "$(awk -F'\t' '$1=="patients_counted_for_routeW"{print $2}' "$OUTC/call_counts.tsv")" == 10 ]] \
    && grep -q "routeW_patients_evaluable.*FAIL" "$OUTC/calibration_reproduced.tsv" \
    && ok floor_drops_two_patients_and_is_written_down || bad floor_drops_two_patients_and_is_written_down
mv "$OUTC" "$RUN/calls_floor"
# wrong expected counts: the table is written as DIVERGED, with no marker and no BED file
refuse_call call_wrong_expected_counts "does not reproduce the calibration" "${CALL_LINES[@]}" "${ZEROEXP[@]}"
[[ -s "$OUTC/DIVERGED_candidates_calls.tsv.gz" && ! -e "$OUTC/candidates_calls.tsv.gz" && ! -e "$OUTC/CALLS_RESULT.txt" && ! -e "$OUTC/called_peaks_either.bed" ]] \
    && grep -q "FAIL" "$OUTC/call_counts.tsv" && ! grep -q "FAIL" "$OUTC/calibration_reproduced.tsv" \
    && ok diverged_run_leaves_evidence_and_no_result || bad diverged_run_leaves_evidence_and_no_result
mapfile -t EXP_LINES < <("$PY" "$FX" expect_lines --counts "$OUTC/call_counts.tsv")
[[ ${#EXP_LINES[@]} -eq 8 ]] && ok eight_expected_counts_read_back || bad eight_expected_counts_read_back
mv "$OUTC" "$RUN/calls_diverged"

echo "== calling job: the run =="
CFGC="$CODE/config/aml.lc.calls.env"; cp "$B2_ENV" "$CFGC"; printf '%s\n' "${CALL_LINES[@]}" "${EXP_LINES[@]}" >> "$CFGC"; commit
( cd "$RD" && B2_ENV="$CFGC" bash "$SBC" ) > "$RUN/out_calls.txt" 2>&1; rc=$?
[[ $rc -eq 0 ]] && ok calls_exit_0 || { bad "calls_exit_0 (exit $rc)"; tail -15 "$RUN/out_calls.txt"; }
"$PY" "$FX" check_calls --root "$RUN" > "$RUN/check_calls.txt" 2>&1; crc=$?
cat "$RUN/check_calls.txt" | sed 's/^/    /'
[[ $crc -eq 0 ]] && ok calls_output_checks || bad calls_output_checks
( cd "$CODE" && [[ -z "$(git status --porcelain --untracked-files=all --ignored)" ]] ) && ok calls_job_wrote_nothing_into_the_clone || bad calls_job_wrote_nothing_into_the_clone
( cd "$RD" && B2_ENV="$CFGC" bash "$SBC" ) > "$RUN/out_calls_again.txt" 2>&1
grep -q "refusing to overwrite" "$RUN/out_calls_again.txt" && ok calls_output_is_never_overwritten || bad calls_output_is_never_overwritten
mv "$OUTC" "$RUN/calls_first"
( cd "$RD" && B2_ENV="$CFGC" bash "$SBC" ) > "$RUN/out_calls2.txt" 2>&1
same=1
for F in candidates_calls.tsv.gz call_counts.tsv called_peaks_routeW.bed called_peaks_routeB.bed called_peaks_either.bed panel_report.tsv; do
    cmp -s <(gzip -cdf "$RUN/calls_first/$F") <(gzip -cdf "$OUTC/$F") || { same=0; echo "differs: $F"; }
done
[[ $same -eq 1 ]] && ok calls_rerun_is_identical || bad calls_rerun_is_identical

echo "--- test_link_calls: $N_PASS passed, $N_FAIL failed ---"
[[ $N_FAIL -eq 0 ]]
