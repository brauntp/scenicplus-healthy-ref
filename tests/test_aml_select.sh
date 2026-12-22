#!/usr/bin/env bash
# =============================================================================
# tests/test_aml_select.sh -- the AML topics stages, end to end, on synthetic data
# =============================================================================
#   tests/test_aml_select.sh <new run dir> <PYTHON BINARY>
#
# Runs the REAL aml_topics_array.sbatch, then select, then overlap, then binarise
# (bash, no SLURM; pycisTopic and MALLET stubbed as in tests/test_topics.sh) under
# the REAL config/aml.env with only paths, pins, counts and grid replaced. Then:
# outputs recomputed independently, every refusal, and the python-level refusals.
# Refuses if <run dir> exists.
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_aml_select.sh <new run dir> <PYTHON BINARY>}"
PY="${2:?PYTHON BINARY}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
[[ -x "$PY" ]] || { echo "refusing: python '$PY' not executable"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$RUN"; RUN="$(cd "$RUN" && pwd)"
CODE="$RUN/code"; RD="$RUN/run"; FX="$SRC/tests/fixtures_aml_select.py"
N_PASS=0; N_FAIL=0
ok()  { echo "PASS  $*"; N_PASS=$((N_PASS+1)); }
bad() { echo "FAIL  $*"; N_FAIL=$((N_FAIL+1)); }

mkdir "$CODE"
( cd "$SRC" && tar --exclude=.git --exclude=__pycache__ -cf - . ) | ( cd "$CODE" && tar -xf - )
commit() { ( cd "$CODE" && { [[ -d .git ]] || git init -q; } && git add -A && git -c user.name=t -c user.email=t@t commit -qm fx --allow-empty ); }
"$PY" "$FX" make --root "$RUN" --code "$CODE" || { echo "fixture failed"; exit 2; }
commit
export B2_CODE="$CODE" B2_ENV="$CODE/config/aml.fixture.env" STUB_CALL_LOG="$RUN/stub_calls.jsonl"
export TOPIC_SCRATCH_ROOT="$RUN/node_scratch"
SELECT="$CODE/slurm/aml_topics_select.sbatch"
SEL="$RD/04_topics/selection"

echo "== the real config carries the three 2026-12-22 decisions =="
val() { bash -c "set -a; source '$SRC/config/aml.env'; printf '%s' \"\${$1-UNSET}\""; }
is()  { [[ "$(val "$2")" == "$3" ]] && ok "$1" || bad "$1 (got '$(val "$2")')"; }
is covariates_are_the_pinned_A1_file STAGE27_H5AD "$(val ATAC_H5AD)"
is covariate_pin_is_the_A1_pin STAGE27_H5AD_SHA256 "$(val ATAC_H5AD_SHA256)"
is label_is_an_obs_column ATAC_LABELS_OBS_COL granja_predicted_celltype
is f1_is_report_only TOPIC_QC_F1_REPORT_ONLY 1
is patient_auto_exclude_stays_0 TOPIC_PATIENT_AUTO_EXCLUDE 0

echo "== refusals: each names its reason and leaves no output directory =="
refuse() {   # refuse NAME PATTERN [KEY=VALUE ...]  -- overrides go in a variant config
    local name="$1" pat="$2"; shift 2
    local cfg="$CODE/config/aml.fx.$name.env" rc
    cp "$CODE/config/aml.fixture.env" "$cfg"; printf '%s\n' "$@" >> "$cfg"; commit
    ( cd "$RD" && B2_ENV="$cfg" bash "$SELECT" ) > "$RUN/out_$name.txt" 2>&1; rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt" && [[ ! -e "$SEL" ]]; then ok "$name"
    else bad "$name (exit $rc, selection dir: $([[ -e $SEL ]] && echo CREATED || echo none))"; tail -4 "$RUN/out_$name.txt"; fi
}
refuse no_models_yet "no models directory"
i=0
for K in 4 6 8; do
    ( cd "$RD" && SLURM_ARRAY_TASK_ID=$i SLURM_CPUS_PER_TASK=2 SLURM_JOB_ID=$((100+i)) bash "$CODE/slurm/aml_topics_array.sbatch" ) > "$RUN/out_array_$K.txt" 2>&1 \
        && ok "array_K$K (the real grid job trains the fixture model)" || { bad "array_K$K"; tail -5 "$RUN/out_array_$K.txt"; }
    i=$((i+1))
done
"$RUN/fake_conda/envs/scenicplus/bin/python" "$FX" plant --root "$RUN" || bad plant
refuse wrong_cells_in_scope "manifest n_cells=" EXPECT_ATAC_CELLS_IN_SCOPE=241
refuse wrong_cells_in_file "manifest n_cells_in_file=" EXPECT_ATAC_CELLS=999
refuse different_exclusion "manifest exclude_obs_values=" 'EXCLUDE_SPECIMENS="S3b"'
refuse empty_exclusion "EXCLUDE_SPECIMENS is empty" EXCLUDE_SPECIMENS=
refuse different_iterations "manifest n_iter=" TOPIC_N_ITER=499
refuse grid_model_missing "grid model K=10 incomplete" 'TOPIC_GRID="4 6 8 10"'
refuse wrong_input_pin "sha256 MISMATCH" "ATAC_H5AD_SHA256=$(printf '0%.0s' {1..64})"
refuse covariate_pin_differs "two pins differ" "STAGE27_H5AD_SHA256=$(printf '0%.0s' {1..64})"
refuse covariates_unset "STAGE27_H5AD is empty" STAGE27_H5AD=
refuse label_unset "ATAC_LABELS_OBS_COL is empty" ATAC_LABELS_OBS_COL=
refuse f1_setting_invalid "must be 0 or 1" TOPIC_QC_F1_REPORT_ONLY=yes
refuse patient_auto_exclude_on "A7 requires 0" TOPIC_PATIENT_AUTO_EXCLUDE=1
refuse patient_report_off "to be reported" TOPIC_PATIENT_DOMINANCE_REPORT=0
M="$RD/04_topics/models/K8/lda_manifest.tsv"; cp "$M" "$RUN/K8_manifest.saved"
sed -i 's/^nnz_binary\t.*/nnz_binary\t1/' "$M"
refuse one_model_other_input "K=8 manifest nnz_binary='1'"
cp "$RUN/K8_manifest.saved" "$M"
mkdir -p "$RD/01_atac"; touch "$RD/01_atac/cistopic_obj.pkl"
refuse guard_path_exists "GUARD:"
rm -r "$RD/01_atac"
mv "$RD/00_env_check/G1_RESULT.txt" "$RUN/G1.saved"
refuse g1_missing "gate marker missing"
mv "$RUN/G1.saved" "$RD/00_env_check/G1_RESULT.txt"

echo "== a failing step fails the job and leaves no checkpoint =="
fails_midway() {   # fails_midway NAME PATTERN CONFIG -- partial output is moved aside
    ( cd "$RD" && B2_ENV="$3" bash "$SELECT" ) > "$RUN/out_$1.txt" 2>&1; local rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$2" "$RUN/out_$1.txt" && [[ ! -e "$SEL/SELECTION_CHECKPOINT.txt" ]]; then ok "$1"
    else bad "$1 (exit $rc)"; tail -4 "$RUN/out_$1.txt"; fi
    [[ -e "$SEL" ]] && mv "$SEL" "$RUN/partial_$1"
}
sed 's/^ATAC_LABELS_OBS_COL=.*/ATAC_LABELS_OBS_COL=nosuchlabel/' "$B2_ENV" > "$CODE/config/aml.fx.badlabel.env"; commit
fails_midway topic_qc_failure_stops_job "obs column 'nosuchlabel' not found" "$CODE/config/aml.fx.badlabel.env"
P="$RD/04_topics/models/K4/Topic4.pkl"; cp "$P" "$RUN/K4.saved"; printf 'x' >> "$P"
fails_midway altered_model_file_stops_job "!= lda_manifest" "$B2_ENV"
cp "$RUN/K4.saved" "$P"

echo "== the job itself =="
( cd "$RD" && bash "$SELECT" ) > "$RUN/out_select.txt" 2>&1 \
    && ok "select exit 0" || { bad "select exit 0"; tail -15 "$RUN/out_select.txt"; }
grep -q '"binarize_topics"' "$STUB_CALL_LOG" && bad "select called binarize_topics" || ok "select never calls binarize_topics"
"$PY" "$FX" check --root "$RUN" > "$RUN/check.log" 2>&1 && ok "outputs: $(tail -1 "$RUN/check.log")" || { bad outputs; grep -v ^PASS "$RUN/check.log" | tail -20; }
( cd "$RD" && bash "$SELECT" ) > "$RUN/out_again.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "refusing to overwrite" "$RUN/out_again.txt" && ok "second run refuses to overwrite" || bad "second run refuses to overwrite"

echo "== python-level refusals, label sources, Gini =="
"$PY" "$FX" cli --root "$RUN" --code "$CODE" > "$RUN/cli.log" 2>&1 && ok "cli: $(tail -1 "$RUN/cli.log")" || { bad cli; grep -v ^PASS "$RUN/cli.log" | tail -20; }

echo "== the overlap check (report only) =="
OV="$CODE/slurm/aml_topics_overlap.sbatch"
ovrefuse() {   # ovrefuse NAME PATTERN [KEY=VALUE ...]
    local name="$1" pat="$2"; shift 2
    local cfg="$CODE/config/aml.fx.$name.env" rc
    cp "$CODE/config/aml.fixture.env" "$cfg"; printf '%s\n' "$@" >> "$cfg"; commit
    ( cd "$RD" && B2_ENV="$cfg" bash "$OV" ) > "$RUN/out_$name.txt" 2>&1; rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt" && [[ ! -e "$RD/04_topics/overlap" ]]; then ok "$name"
    else bad "$name (exit $rc)"; tail -4 "$RUN/out_$name.txt"; fi
}
ovrefuse overlap_one_K "two or more values" TOPIC_OVERLAP_KS=8
ovrefuse overlap_K_outside_grid "not in TOPIC_GRID" 'TOPIC_OVERLAP_KS="8 200"'
mv "$SEL/SELECTION_CHECKPOINT.txt" "$RUN/cp.saved"
ovrefuse overlap_needs_selection "gate marker missing"
mv "$RUN/cp.saved" "$SEL/SELECTION_CHECKPOINT.txt"
ovrefuse overlap_wrong_exclusion "manifest exclude_obs_values=" 'EXCLUDE_SPECIMENS="S3b"'
ovrefuse overlap_model_other_input "manifest n_regions=" EXPECT_ATAC_PEAKS=299
# A failure INSIDE the python leaves the output directory behind, by design: it is
# the job's own record of how far it got. ntop at or above the region count is the
# cheapest such failure, and the one TRAP 8 is about.
ovfail() {   # ovfail NAME PATTERN KEY=VALUE -- fails midway; directory survives
    local name="$1" pat="$2"; shift 2
    local cfg="$CODE/config/aml.fx.$name.env" rc
    cp "$CODE/config/aml.fixture.env" "$cfg"; printf '%s\n' "$@" >> "$cfg"; commit
    ( cd "$RD" && B2_ENV="$cfg" bash "$OV" ) > "$RUN/out_$name.txt" 2>&1; rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt" && [[ -d "$RD/04_topics/overlap" ]]; then ok "$name"
    else bad "$name (exit $rc)"; tail -4 "$RUN/out_$name.txt"; fi
    [[ -e "$RD/04_topics/overlap" ]] && mv "$RD/04_topics/overlap" "$RUN/partial_$name"
}
ovfail overlap_ntop_above_regions "TRAP 8" TOPIC_NTOP=5000
# the models are read-only here, so the sha256 in each manifest is the only thing
# standing between a changed pickle and a plausible wrong answer
P8="$RD/04_topics/models/K8/Topic8.pkl"; cp "$P8" "$RUN/K8_overlap.saved"; printf 'x' >> "$P8"
( cd "$RD" && bash "$OV" ) > "$RUN/out_ovsha.txt" 2>&1
if [[ $? -ne 0 ]] && grep -q "!= lda_manifest" "$RUN/out_ovsha.txt"; then ok overlap_altered_model_stops_job
else bad overlap_altered_model_stops_job; tail -4 "$RUN/out_ovsha.txt"; fi
cp "$RUN/K8_overlap.saved" "$P8"
[[ -e "$RD/04_topics/overlap" ]] && mv "$RD/04_topics/overlap" "$RUN/partial_ovsha"
# and it must never be mistaken for the binarise stage
mkdir -p "$RD/01_atac/region_sets/Topics_ntop_5000"
ovrefuse overlap_after_binarise "already binarised"
rmdir "$RD/01_atac/region_sets/Topics_ntop_5000" "$RD/01_atac/region_sets" "$RD/01_atac"
( cd "$RD" && bash "$OV" ) > "$RUN/out_overlap.txt" 2>&1 && ok "overlap exit 0" || { bad "overlap exit 0"; tail -15 "$RUN/out_overlap.txt"; }
"$PY" "$FX" check-overlap --root "$RUN" > "$RUN/overlap.log" 2>&1 && ok "overlap outputs: $(tail -1 "$RUN/overlap.log")" || { bad "overlap outputs"; grep -v ^PASS "$RUN/overlap.log" | tail -20; }

echo "== the binarise stage (the only step that writes a region set) =="
BZ="$CODE/slurm/aml_topics_binarize.sbatch"
FAM="$RD/01_atac/region_sets/Topics_ntop_5000"
bzrefuse() {   # bzrefuse NAME PATTERN SUBMIT_VARS... -- refuses, writes nothing
    local name="$1" pat="$2"; shift 2
    ( cd "$RD" && env "$@" bash "$BZ" ) > "$RUN/out_$name.txt" 2>&1; local rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt" && [[ ! -e "$FAM" ]] && [[ ! -e "$RD/04_topics/binarize" ]]; then ok "$name"
    else bad "$name (exit $rc)"; tail -4 "$RUN/out_$name.txt"; fi
}
bzrefuse binarize_no_K "TOPIC_K not set" TOPIC_EXCLUDE=2:5
bzrefuse binarize_no_exclude "TOPIC_EXCLUDE not set" TOPIC_K=6
bzrefuse binarize_K_not_signed_off "take the new K back to Ted" TOPIC_K=4 TOPIC_EXCLUDE=2:5
bzrefuse binarize_exclusion_not_signed_off "take the new exclusion list back to Ted" TOPIC_K=6 TOPIC_EXCLUDE=none
# the range check sits BEHIND the sign-off gate, so reaching it needs a config
# that signs off the out-of-range list in the first place
sed 's/^TOPIC_EXCLUDE_SIGNED_OFF=.*/TOPIC_EXCLUDE_SIGNED_OFF=2:9/' "$B2_ENV" > "$CODE/config/aml.fx.bzrange.env"; commit
( cd "$RD" && env TOPIC_K=6 TOPIC_EXCLUDE=2:9 B2_ENV="$CODE/config/aml.fx.bzrange.env" bash "$BZ" ) > "$RUN/out_bzrange.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "is not a topic number in 1..6" "$RUN/out_bzrange.txt" && [[ ! -e "$FAM" ]] && ok binarize_topic_out_of_range || bad binarize_topic_out_of_range
mv "$RD/04_topics/overlap/report/overlap_report.txt" "$RUN/ovrep.saved"
bzrefuse binarize_needs_overlap_check "gate marker missing" TOPIC_K=6 TOPIC_EXCLUDE=2:5
mv "$RUN/ovrep.saved" "$RD/04_topics/overlap/report/overlap_report.txt"
sed 's/^EXPECT_ATAC_PEAKS=.*/EXPECT_ATAC_PEAKS=299/' "$B2_ENV" > "$CODE/config/aml.fx.bzpeaks.env"; commit
( cd "$RD" && env TOPIC_K=6 TOPIC_EXCLUDE=2:5 B2_ENV="$CODE/config/aml.fx.bzpeaks.env" bash "$BZ" ) > "$RUN/out_bzpeaks.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "manifest n_regions=" "$RUN/out_bzpeaks.txt" && [[ ! -e "$FAM" ]] && ok binarize_model_other_input || bad binarize_model_other_input
sed 's/^TOPIC_PATIENT_AUTO_EXCLUDE=.*/TOPIC_PATIENT_AUTO_EXCLUDE=1/' "$B2_ENV" > "$CODE/config/aml.fx.bzauto.env"; commit
( cd "$RD" && env TOPIC_K=6 TOPIC_EXCLUDE=2:5 B2_ENV="$CODE/config/aml.fx.bzauto.env" bash "$BZ" ) > "$RUN/out_bzauto.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "A7 requires 0" "$RUN/out_bzauto.txt" && [[ ! -e "$FAM" ]] && ok binarize_patient_auto_exclude_on || bad binarize_patient_auto_exclude_on

( cd "$RD" && env TOPIC_K=6 TOPIC_EXCLUDE=2:5 bash "$BZ" ) > "$RUN/out_binarize.txt" 2>&1 \
    && ok "binarize exit 0" || { bad "binarize exit 0"; tail -15 "$RUN/out_binarize.txt"; }
"$PY" "$FX" check-binarize --root "$RUN" > "$RUN/binarize.log" 2>&1 && ok "binarize outputs: $(tail -1 "$RUN/binarize.log")" || { bad "binarize outputs"; grep -v ^PASS "$RUN/binarize.log" | tail -20; }
( cd "$RD" && env TOPIC_K=6 TOPIC_EXCLUDE=2:5 bash "$BZ" ) > "$RUN/out_binarize2.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "refusing" "$RUN/out_binarize2.txt" && ok "binarize refuses to overwrite the family folder" || bad "binarize rerun refusal"

echo "== result: $N_PASS passed, $N_FAIL failed"
[[ "$N_FAIL" == 0 ]]
