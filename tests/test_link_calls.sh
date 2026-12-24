#!/usr/bin/env bash
# =============================================================================
# tests/test_link_calls.sh -- stage 06_link_calls, the calibration job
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

echo "--- test_link_calls: $N_PASS passed, $N_FAIL failed ---"
[[ $N_FAIL -eq 0 ]]
