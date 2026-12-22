#!/usr/bin/env bash
# =============================================================================
# tests/test_aml_scenicplus.sh -- the AML SCENIC+ arms and the coverage job
# =============================================================================
#   tests/test_aml_scenicplus.sh <new run dir> <PYTHON BINARY>
#
# Runs the REAL slurm/aml_scenicplus.sbatch and slurm/aml_region_arm_coverage.sbatch
# with bash (no SLURM) against the REAL config/aml.env with only paths, pins and
# sizes replaced. The config stage renders a real config.yaml through the real
# make_config.sh; the snakemake-driven stages (ctx onward) are NOT run -- their
# GATES are, which is where this build differs from healthy and where a mistake
# would cost hours on the cluster rather than seconds here.
# Refuses if <run dir> exists.
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_aml_scenicplus.sh <new run dir> <PYTHON BINARY>}"
PY="${2:?PYTHON BINARY}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
[[ -x "$PY" ]] || { echo "refusing: python '$PY' not executable"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$RUN"; RUN="$(cd "$RUN" && pwd)"
CODE="$RUN/code"; RD="$RUN/run"; FX="$SRC/tests/fixtures_aml_scenicplus.py"
SP="$CODE/slurm/aml_scenicplus.sbatch"; RA="$CODE/slurm/aml_region_arm_coverage.sbatch"
N_PASS=0; N_FAIL=0
ok()  { echo "PASS  $*"; N_PASS=$((N_PASS+1)); }
bad() { echo "FAIL  $*"; N_FAIL=$((N_FAIL+1)); }

mkdir "$CODE"
( cd "$SRC" && tar --exclude=.git --exclude=__pycache__ -cf - . ) | ( cd "$CODE" && tar -xf - )
commit() { ( cd "$CODE" && { [[ -d .git ]] || git init -q; } && git add -A && git -c user.name=t -c user.email=t@t commit -qm fx --allow-empty >/dev/null ); }
"$PY" "$FX" make --root "$RUN" --code "$CODE" || { echo "fixture failed"; exit 2; }
commit
export B2_CODE="$CODE" B2_ENV="$CODE/config/aml.sci.env"

sp() { ( cd "$RD" && env "${@:3}" bash "$SP" "$1" "$2" ); }
refuse() {   # refuse NAME PATTERN ARM STAGE [CONFIG_LINES...]
    local name="$1" pat="$2" arm="$3" stage="$4"; shift 4
    local cfg="$B2_ENV" rc
    if [[ $# -gt 0 ]]; then
        cfg="$CODE/config/aml.sci.$name.env"; cp "$B2_ENV" "$cfg"; printf '%s\n' "$@" >> "$cfg"; commit
    fi
    ( cd "$RD" && B2_ENV="$cfg" bash "$SP" "$arm" "$stage" ) > "$RUN/out_$name.txt" 2>&1; rc=$?
    if [[ $rc -ne 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt"; then ok "$name"
    else bad "$name (exit $rc)"; tail -4 "$RUN/out_$name.txt"; fi
}

echo "== the real config carries both arms =="
val() { bash -c "set -a; source '$SRC/config/aml.env'; printf '%s' \"\${$1-UNSET}\""; }
[[ "$(val SCPLUS_ARMS)" == "discovery comparison" ]] && ok arms_declared || bad "arms_declared ($(val SCPLUS_ARMS))"
for k in SCPLUS_DISCOVERY_DB_PREFIX SCPLUS_COMPARISON_DB_PREFIX MOTIF_ANNOTATIONS_SHA256 REGION_ARM_AUDIT_SHA256; do
    [[ -n "$(val $k)" ]] && ok "aml_env_sets_$k" || bad "aml_env_sets_$k"
done
# the two arms must not share a workdir, or one run silently overwrites the other
[[ "$(val SCPLUS_DISCOVERY_DIR)" != "$(val SCPLUS_COMPARISON_DIR)" ]] && ok arms_have_separate_workdirs || bad arms_have_separate_workdirs
[[ "$(val SCPLUS_DISCOVERY_RANKINGS_SHA256)" != "$(val SCPLUS_COMPARISON_RANKINGS_SHA256)" ]] && ok arms_have_different_databases || bad arms_have_different_databases

echo "== argument and pin refusals (nothing written) =="
refuse bad_stage "usage:" discovery not_a_stage
refuse unknown_arm "unknown arm" nosucharm config
refuse bad_rankings_sha "sha256 MISMATCH" discovery config "SCPLUS_DISCOVERY_RANKINGS_SHA256=$(printf '0%.0s' {1..64})"
refuse wrong_rankings_bytes "pinned at" discovery config "SCPLUS_DISCOVERY_RANKINGS_BYTES=999999"
refuse bad_motif_annotation_sha "sha256 MISMATCH" discovery config "MOTIF_ANNOTATIONS_SHA256=$(printf '0%.0s' {1..64})"
refuse empty_arm_key "is empty in" discovery config "SCPLUS_DISCOVERY_DB_PREFIX="
mv "$RD/01_genome_annotation_check/G3_RESULT.txt" "$RUN/g3.saved"
refuse config_needs_G3 "gate marker missing" discovery config
mv "$RUN/g3.saved" "$RD/01_genome_annotation_check/G3_RESULT.txt"
mv "$RD/02_pairing/ACC_GEX.h5mu" "$RUN/h5mu.saved"
refuse config_needs_paired_object "paired object missing" discovery config
mv "$RUN/h5mu.saved" "$RD/02_pairing/ACC_GEX.h5mu"
mv "$RD/db_scores_hidden" "$RD/x" 2>/dev/null
S="$(bash -c "set -a; source '$B2_ENV'; echo \$SCPLUS_DISCOVERY_DB_DIR/\$SCPLUS_DISCOVERY_DB_PREFIX.regions_vs_motifs.scores.feather")"
mv "$S" "$S.saved"
refuse config_needs_scores_feather "DEM scores feather missing" discovery config
mv "$S.saved" "$S"
[[ ! -e "$RD/05_scenicplus_discovery" ]] && ok refusals_left_no_workdir || bad refusals_left_no_workdir

echo "== the config stage, one arm at a time =="
for ARM in discovery comparison; do
    sp "$ARM" config > "$RUN/out_config_$ARM.txt" 2>&1 \
        && ok "config_$ARM exit 0" || { bad "config_$ARM exit 0"; tail -12 "$RUN/out_config_$ARM.txt"; }
    "$PY" "$FX" check-config --root "$RUN" --arm "$ARM" > "$RUN/cfg_$ARM.log" 2>&1 \
        && ok "config_${ARM}_outputs: $(tail -1 "$RUN/cfg_$ARM.log")" \
        || { bad "config_${ARM}_outputs"; grep -v ^PASS "$RUN/cfg_$ARM.log" | tail -12; }
done
sp discovery config > "$RUN/out_config_again.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "refusing to overwrite" "$RUN/out_config_again.txt" && ok config_refuses_to_overwrite || bad config_refuses_to_overwrite

echo "== the gates on the stages this test does not run =="
refuse ctx_needs_G6 "gate marker missing" discovery ctx
for ARM in discovery comparison; do
    printf 'GATE G6 PASS\nfixture\n' > "$RD/05_scenicplus_${ARM}_jobs/G6_RESULT.txt"
done
# the comparison arm cannot start enrichment before the healthy_arm flag exists
refuse comparison_ctx_needs_coverage "REGION ARM COVERAGE REPORTED" comparison ctx
# and both arms still refuse the wrong width (SLURM_CPUS_PER_TASK unset -> 1 != CTX_CPUS=2)
refuse discovery_ctx_wrong_width "must run at --cpus-per-task" discovery ctx
refuse main_needs_ctx_results "run 'discovery ctx' first" discovery main
refuse export_needs_adjacency "region_to_gene adjacency missing" discovery export

# the rendered config must be caught naming the OTHER arm's database. Two arms
# pointed at one prefix is exactly that mistake, and it must not render.
cp "$B2_ENV" "$CODE/config/aml.sci.sameprefix.env"
D_PRE="$(bash -c "set -a; source '$B2_ENV'; printf '%s' \"\$SCPLUS_DISCOVERY_DB_PREFIX\"")"
printf 'SCPLUS_COMPARISON_DB_PREFIX=%s\n' "$D_PRE" >> "$CODE/config/aml.sci.sameprefix.env"; commit
rm -rf "$RD/05_scenicplus_discovery"
( cd "$RD" && B2_ENV="$CODE/config/aml.sci.sameprefix.env" bash "$SP" discovery config ) > "$RUN/out_sameprefix.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "OTHER arm" "$RUN/out_sameprefix.txt" \
    && ok config_catches_other_arms_database || { bad config_catches_other_arms_database; tail -4 "$RUN/out_sameprefix.txt"; }

echo "== the region-arm coverage job =="
( cd "$RD" && bash "$RA" ) > "$RUN/out_coverage.txt" 2>&1 \
    && ok "coverage exit 0" || { bad "coverage exit 0"; tail -12 "$RUN/out_coverage.txt"; }
"$PY" "$FX" check-coverage --root "$RUN" > "$RUN/coverage.log" 2>&1 \
    && ok "coverage outputs: $(tail -1 "$RUN/coverage.log")" \
    || { bad "coverage outputs"; grep -v ^PASS "$RUN/coverage.log" | tail -12; }
cp "$B2_ENV" "$CODE/config/aml.sci.badaudit.env"
printf 'REGION_ARM_AUDIT_SHA256=%s\n' "$(printf '0%.0s' {1..64})" >> "$CODE/config/aml.sci.badaudit.env"; commit
cp -r "$RD/01_db_region_arm" "$RUN/coverage_done"; rm -rf "$RD/01_db_region_arm"
( cd "$RD" && B2_ENV="$CODE/config/aml.sci.badaudit.env" bash "$RA" ) > "$RUN/out_badaudit.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "sha256 MISMATCH" "$RUN/out_badaudit.txt" && [[ ! -e "$RD/01_db_region_arm" ]] \
    && ok coverage_refuses_unpinned_audit || bad coverage_refuses_unpinned_audit
# a region the audit never scored must STOP the job, not be quietly called
# measurable -- the one failure the healthy_arm column exists to prevent
A="$RD/01_db_audit_local/peak_overlap_audit.per_peak.csv"
cp "$A" "$RUN/audit.saved"
head -n -1 "$A" > "$A.trim" && mv "$A.trim" "$A"
cp "$B2_ENV" "$CODE/config/aml.sci.shortaudit.env"
printf 'REGION_ARM_AUDIT_SHA256=%s\n' "$(sha256sum "$A" | cut -d' ' -f1)" >> "$CODE/config/aml.sci.shortaudit.env"; commit
( cd "$RD" && B2_ENV="$CODE/config/aml.sci.shortaudit.env" bash "$RA" ) > "$RUN/out_shortaudit.txt" 2>&1
[[ $? -ne 0 ]] && grep -qi "not in audit\|not_in_audit" "$RUN/out_shortaudit.txt" \
    && ok coverage_refuses_region_not_in_audit || { bad coverage_refuses_region_not_in_audit; tail -4 "$RUN/out_shortaudit.txt"; }
cp "$RUN/audit.saved" "$A"
rm -rf "$RD/01_db_region_arm"; cp -r "$RUN/coverage_done" "$RD/01_db_region_arm"

# with the coverage present, the comparison arm's ctx gets past that gate
cp -r "$RUN/coverage_done" "$RD/01_db_region_arm"
refuse comparison_ctx_passes_coverage_gate "must run at --cpus-per-task" comparison ctx

# the per-region LABEL for an unaudited region, read on the one path that ships
# it: --allow-not-in-audit. A constant quietly renamed to "measurable" passes
# every count-based check and is wrong exactly where it matters.
head -n -1 "$RUN/audit.saved" > "$RUN/audit.short.csv"
mkdir -p "$RUN/cov_allow"
"$PY" "$CODE/04_db/region_arm_coverage.py" \
    --audit "$RUN/audit.short.csv" \
    --region-sets "$RD/01_atac/region_sets/DARs_lineage" \
    --out "$RUN/cov_allow/DARs_lineage" --allow-not-in-audit \
    > "$RUN/out_allow.txt" 2>&1
if grep -qr "not_in_audit" "$RUN/cov_allow"/*.per_region.csv 2>/dev/null; then ok coverage_labels_unaudited_region
else bad coverage_labels_unaudited_region; tail -4 "$RUN/out_allow.txt"; fi

echo "== result: $N_PASS passed, $N_FAIL failed"
[[ "$N_FAIL" == 0 ]]
