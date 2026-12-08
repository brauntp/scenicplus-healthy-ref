#!/usr/bin/env bash
# =============================================================================
# Fixture tests for the build-2 check jobs (change 8): G1 env check, S5 region list +
# local audit + characterize_dropped + G2 rule, G3 genome-annotation check.
#
#   bash tests/test_checks.sh <NEW run dir>
#
# Refuses to start if the run dir exists. Copies this repo (no .git) into <run>/repo,
# generates synthetic fixtures + fake conda envs under <run>/fx (tests/make_check_fixtures.py),
# runs every sbatch with plain bash (SBATCH lines are comments) against per-scenario
# fixture configs (B2_ENV) and RUN_DIRs under <run>/runs/, and asserts outcomes.
# Deletes nothing. Writes nothing outside <run>. Final line: 'TESTS: n PASS, m FAIL'.
#
# Local interpreters (override by env var):
#   PY_IO    numpy/pandas/h5py/pyarrow/pyyaml   (fixture generation, local audit, fx_io env)
#   PY_MAIN  mirror of ARC scenicplus core pins (wrapped by the fake scenicplus env)
#   PY_PAIR  mirror of ARC scplus-pairing        (fake pairing env; pyflakes)
#   JAVA     a JDK 17 java binary;  MALLET_PKG  extracted conda-forge mallet-2.0.8 package
#   LOCAL_AUDIT  session script scripts/10_local_db_audit.py (skipped if absent, e.g. on ARC)
# =============================================================================
set -uo pipefail
RUN="${1:?usage: bash tests/test_checks.sh <new run dir>}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists" >&2; exit 2; }
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CE=/Users/tedbraun/.claude-science/conda/envs
PY_IO="${PY_IO:-$CE/python/bin/python}"
PY_MAIN="${PY_MAIN:-$CE/scplus-b2-main/bin/python}"
PY_PAIR="${PY_PAIR:-$CE/scplus-b2-pairing/bin/python}"
JAVA="${JAVA:-$CE/nxf/lib/jvm/bin/java}"
MALLET_PKG="${MALLET_PKG:-/Users/tedbraun/comp_ws/claude_science/computational_workspace/_testruns/scenicplus-build2_checks_malletpkg/x}"
LOCAL_AUDIT="${LOCAL_AUDIT:-$SRC/../scripts/10_local_db_audit.py}"
export PYTHONDONTWRITEBYTECODE=1
unset UCSC_FIXTURE_MODE B2_AUDIT_PER_PEAK_SHA256

mkdir -p "$RUN" || exit 2
RUN="$(cd "$RUN" && pwd -P)"
LOG="$RUN/TEST_LOG.txt"
exec > >(tee -a "$LOG") 2>&1
if [[ -n "${TRACE:-}" ]]; then exec 9>"$RUN/trace.log"; BASH_XTRACEFD=9; PS4='+ $(date +%H:%M:%S) ${LINENO}: '; set -x; fi
NP=0; NF=0
ok()   { NP=$((NP+1)); echo "PASS  $*"; }
bad()  { NF=$((NF+1)); echo "FAIL  $*"; }
chk()  { local name="$1"; shift; if "$@"; then ok "$name"; else bad "$name"; fi; }
hdr()  { echo; echo "=== $* ==="; }
sha()  { shasum -a 256 "$1" | cut -d' ' -f1; }
first_line() { head -1 "$1" 2>/dev/null; }

echo "run dir : $RUN"
echo "source  : $SRC"
echo "date    : $(date)"
for x in "$PY_IO" "$PY_MAIN" "$PY_PAIR" "$JAVA"; do [[ -x "$x" ]] || { echo "missing $x"; exit 2; }; done
[[ -f "$MALLET_PKG/bin/mallet" ]] || { echo "missing $MALLET_PKG/bin/mallet"; exit 2; }

# ---------------------------------------------------------------- setup -------------------
hdr "setup"
rsync -a --exclude .git --exclude __pycache__ "$SRC/" "$RUN/repo/" || exit 2
"$PY_IO" "$RUN/repo/tests/make_check_fixtures.py" --root "$RUN/fx" --py-main "$PY_MAIN" \
    --py-pairing "$PY_PAIR" --py-io "$PY_IO" --java "$JAVA" --mallet-pkg "$MALLET_PKG" \
    --env-yml "$RUN/repo/03_pipeline/environment.yml" > "$RUN/fx_make.log" 2>&1 || { cat "$RUN/fx_make.log"; exit 2; }
cp "$RUN/fx/repo_patch/environment.yml" "$RUN/repo/03_pipeline/environment.yml"   # fixture pins
FX="$RUN/fx"; FB="$FX/fixbase"; D="$FX/data"
( cd "$RUN/repo" && find . -type f | LC_ALL=C sort | while IFS= read -r f; do shasum -a 256 "$f"; done ) > "$RUN/repo_before.sha256"
echo "fixtures: $(grep -E '"n_(cells|peaks|db_regions|peaks_with_db_region)"' "$FX/fixture_info.json" | tr -d ' \n')"

# mkenv <scenario> KEY=VAL ...  -> $RUN/envs/<scenario>.env and RUN_DIR $RUN/runs/<scenario>/jobs
mkenv() {
    local sc="$1"; shift
    mkdir -p "$RUN/runs/$sc/jobs" "$RUN/envs"
    "$PY_IO" - "$RUN/repo/config/build2.env" "$RUN/envs/$sc.env" \
        "B2_CODE_EXPECTED=$RUN/repo" "RUN_DIR=$RUN/runs/$sc" "CONDA_BASE=$FB" "$@" <<'PYEOF'
import sys
src, dst, *kv = sys.argv[1:]
over = dict(x.split("=", 1) for x in kv)
out, seen = [], set()
for ln in open(src).read().splitlines():
    k = ln.split("=", 1)[0].strip() if "=" in ln and not ln.lstrip().startswith("#") else None
    if k in over:
        out.append(f"{k}={over[k]}"); seen.add(k)
    else:
        out.append(ln)
out += [f"{k}={v}" for k, v in over.items() if k not in seen]
open(dst, "w").write("\n".join(out) + "\n")
PYEOF
}
# runjob <scenario> <sbatch name>  (extra env via the caller's environment)
runjob() {
    local sc="$1" job="$2"
    ( cd "$RUN/runs/$sc" && B2_CODE="$RUN/repo" B2_ENV="$RUN/envs/$sc.env" \
        bash "$RUN/repo/slurm/$job" > "jobs/${job%.sbatch}.out" 2> "jobs/${job%.sbatch}.err" )
}
ENV_ADD=(PAIRING_PINS_MIN_DISTS=7 D_DB_LOCAL=01_db_audit_local D_DBCHAR=01_db_characterize)

# ---------------------------------------------------------------- static ------------------
hdr "static checks"
for f in slurm/b2_env_check.sbatch slurm/b2_db_regions.sbatch slurm/b2_characterize_dropped.sbatch \
         slurm/b2_genome_annotation_check.sbatch slurm/b2_g3_fetch_login.sh slurm/build2_lib.sh tests/test_checks.sh; do
    chk "bash -n $f" bash -n "$RUN/repo/$f"
done
PYFILES=(03_pipeline/_check_pins.py 04_db/characterize_dropped.py 04_db/db_decision_rule.py
         04_db/fetch_db_regions.py tests/make_check_fixtures.py tests/check_static.py 03_pipeline/pin_exceptions.py 03_pipeline/ucsc_probe.py)
# py_compile writes a .pyc next to the source regardless of PYTHONDONTWRITEBYTECODE (run02
# finding) -> compile to a cfile under $RUN/pyc so the repo snapshot stays exact
pyc() { "$PY_PAIR" -c 'import py_compile,sys; py_compile.compile(sys.argv[1], cfile=sys.argv[2], doraise=True)' "$1" "$RUN/pyc/$(basename "$1")c"; }
mkdir -p "$RUN/pyc"
for f in "${PYFILES[@]}"; do
    chk "py_compile $f" pyc "$RUN/repo/$f"
    chk "pyflakes $f" "$PY_PAIR" -m pyflakes "$RUN/repo/$f"
done
if [[ -f "$LOCAL_AUDIT" ]]; then
    chk "py_compile 10_local_db_audit.py" pyc "$LOCAL_AUDIT"
    chk "pyflakes 10_local_db_audit.py" "$PY_PAIR" -m pyflakes "$LOCAL_AUDIT"
fi
chk "check_static (flags in --help, heredocs, placeholders, no writes under \$B2_CODE)" \
    "$PY_PAIR" "$RUN/repo/tests/check_static.py" --repo "$RUN/repo" --python "$PY_PAIR" \
    --workdir "$RUN/static_heredocs" "$RUN/repo/slurm/b2_env_check.sbatch" \
    "$RUN/repo/slurm/b2_db_regions.sbatch" "$RUN/repo/slurm/b2_characterize_dropped.sbatch" \
    "$RUN/repo/slurm/b2_genome_annotation_check.sbatch"
chk "_check_pins --help lists --min-dists" bash -c "'$PY_PAIR' '$RUN/repo/03_pipeline/_check_pins.py' --help | grep -q -- --min-dists"

# ---------------------------------------------------------------- G1 ----------------------
hdr "G1 env check"
mkenv g1_pass SCPLUS_ENV="$FB/envs/fx_scplus" PAIRING_ENV="$FB/envs/fx_pairing" "${ENV_ADD[@]}"
runjob g1_pass b2_env_check.sbatch; rc=$?
R="$RUN/runs/g1_pass/00_env_check"
chk "G1 pass: exit 0 (got $rc)" test "$rc" -eq 0
chk "G1 pass: G1_RESULT first line 'G1 PASS'" test "$(first_line "$R/G1_RESULT.txt")" = "G1 PASS"
chk "G1 pass: mallet import-file+train-topics really ran (doc_topics 3 docs)" \
    test "$(grep -cE '^[0-9]+[[:space:]]+d[0-9]' "$R/scenicplus/mallet_probe/doc_topics.txt" 2>/dev/null)" -eq 3
chk "G1 pass: conda list + pip freeze recorded per env" test -s "$R/scenicplus/conda_list_explicit.txt" -a -s "$R/scenicplus/pip_freeze.txt" -a -s "$R/scplus-pairing/conda_list_explicit.txt" -a -s "$R/scplus-pairing/pip_freeze.txt"
chk "G1 pass: mallet heap NOTE recorded" awk -F'\t' '$2=="mallet_heap" && $3=="NOTE" && $4 ~ /does NOT read MALLET_MEMORY/ {f=1} END {exit !f}' "$R/ENV_CHECK_SUMMARY.tsv"
echo "--- G1 pass summary"; cat "$R/ENV_CHECK_SUMMARY.tsv"

runjob g1_pass b2_env_check.sbatch; rc=$?
chk "G1 re-run refuses to overwrite (exit $rc)" bash -c "[[ $rc -ne 0 ]] && grep -q 'refusing to overwrite' '$RUN/runs/g1_pass/jobs/b2_env_check.err'"

mkenv g1_fail_mallet SCPLUS_ENV="$FB/envs/fx_scplus_badmallet" PAIRING_ENV="$FB/envs/fx_pairing" "${ENV_ADD[@]}"
runjob g1_fail_mallet b2_env_check.sbatch; rc=$?
R="$RUN/runs/g1_fail_mallet/00_env_check"
chk "G1 fail-mallet: non-zero exit (got $rc)" test "$rc" -ne 0
chk "G1 fail-mallet: 'G1 FAIL'" test "$(first_line "$R/G1_RESULT.txt")" = "G1 FAIL"
chk "G1 fail-mallet: exactly one FAIL row, and it is mallet" \
    test "$(awk -F'\t' '$3=="FAIL"{print $1":"$2}' "$R/ENV_CHECK_SUMMARY.tsv" | tr '\n' ' ')" = "scenicplus:mallet "

mkenv g1_fail_multi SCPLUS_ENV="$FB/envs/fx_scplus_multibad" PAIRING_ENV="$FB/envs/does_not_exist" "${ENV_ADD[@]}"
runjob g1_fail_multi b2_env_check.sbatch; rc=$?
R="$RUN/runs/g1_fail_multi/00_env_check"
F="$(awk -F'\t' '$3=="FAIL"{print $1":"$2}' "$R/ENV_CHECK_SUMMARY.tsv" | tr '\n' ' ')"
echo "--- G1 multi FAIL rows: $F"
chk "G1 fail-multi: non-zero exit + 'G1 FAIL'" bash -c "[[ $rc -ne 0 && '$(first_line "$R/G1_RESULT.txt")' == 'G1 FAIL' ]]"
for want in scenicplus:pins scenicplus:smoke_test scenicplus:java scenicplus:mallet scplus-pairing:activate scplus-pairing:preflight_pairing; do
    chk "G1 fail-multi: $want FAIL reported" bash -c "[[ ' $F' == *' $want '* ]]"
done

hdr "G1 approved pin exceptions (decision B9)"
# A second repo copy whose pairing_env.yml pins pyyaml one patch BELOW what the fixture pairing env has
# (the env wraps PY_PAIR), so _check_pins reports exactly one drift row.
rsync -a --exclude .git --exclude __pycache__ "$RUN/repo/" "$RUN/repo_drift/"
HAVE_YAML="$("$PY_PAIR" -c 'import importlib.metadata as m; print(m.version("PyYAML"))')"
"$PY_IO" - "$RUN/repo_drift/03_pipeline/pairing_env.yml" "$HAVE_YAML" <<'PYEOF'
import re, sys
p, have = sys.argv[1], sys.argv[2]
maj, mi, pa = have.split(".")[:3]
low = f"{maj}.{mi}.{int(pa) - 1}" if int(pa) > 0 else f"{maj}.{int(mi) - 1}.99"
s = open(p).read(); n = len(re.findall(r"^\s*- pyyaml=\S+", s, re.M)); assert n == 1, n
open(p, "w").write(re.sub(r"^(\s*- pyyaml=)\S+", r"\g<1>" + low, s, flags=re.M)); print(low)
PYEOF
LOW_YAML="$(grep -oE 'pyyaml=[0-9.]+' "$RUN/repo_drift/03_pipeline/pairing_env.yml" | cut -d= -f2)"
runjob_code() {  # runjob_code <code dir> <scenario> <sbatch>
    ( cd "$RUN/runs/$2" && B2_CODE="$1" B2_ENV="$RUN/envs/$2.env" \
        bash "$1/slurm/$3" > "jobs/${3%.sbatch}.out" 2> "jobs/${3%.sbatch}.err" )
}
row() { awk -F'\t' -v e="$2" -v c="$3" '$1==e && $2==c {print $3}' "$RUN/runs/$1/00_env_check/ENV_CHECK_SUMMARY.tsv"; }
for case in exc_ok exc_none exc_wrong; do
    case "$case" in
        exc_ok)    X="pyyaml:$LOW_YAML:$HAVE_YAML" ;;
        exc_none)  X="" ;;
        exc_wrong) X="pyyaml:$LOW_YAML:9.9.9" ;;
    esac
    mkenv "g1_$case" B2_CODE_EXPECTED="$RUN/repo_drift" SCPLUS_ENV="$FB/envs/fx_scplus" PAIRING_ENV="$FB/envs/fx_pairing" \
        "PAIRING_PIN_EXCEPTIONS=\"$X\"" "${ENV_ADD[@]}"
    runjob_code "$RUN/repo_drift" "g1_$case" b2_env_check.sbatch; rc=$?
    R1="$(first_line "$RUN/runs/g1_$case/00_env_check/G1_RESULT.txt")"; P="$(row "g1_$case" scplus-pairing pins)"
    if [[ $case == exc_ok ]]; then
        chk "B9 $case: exit 0, 'G1 PASS', pairing pins EXCEPTION (got $rc / $R1 / $P)" bash -c "[[ $rc -eq 0 && '$R1' == 'G1 PASS' && '$P' == EXCEPTION ]]"
        chk "B9 $case: G1_RESULT lists the approved exception" grep -q "approved exceptions (B9): 1" "$RUN/runs/g1_$case/00_env_check/G1_RESULT.txt"
    else
        chk "B9 $case: non-zero, 'G1 FAIL', pairing pins FAIL (got $rc / $R1 / $P)" bash -c "[[ $rc -ne 0 && '$R1' == 'G1 FAIL' && '$P' == FAIL ]]"
    fi
done

hdr "_check_pins floor on the pairing mirror (informational + regression)"
"$PY_PAIR" - <<'PYEOF'
import importlib.metadata as m
print("pairing mirror distributions:", len({(d.metadata['Name'] or '').lower() for d in m.distributions()}),
      "(includes pyflakes, absent on ARC)")
PYEOF
"$PY_IO" - "$RUN/repo/03_pipeline/pairing_env.yml" "$RUN/pins_pairing_probe.txt" <<'PYEOF'
import sys, yaml
d = yaml.safe_load(open(sys.argv[1])); out = []
for x in d["dependencies"]:
    if isinstance(x, str) and "=" in x and not any(c in x for c in "<>!"):
        n, v = x.split("=", 1)
        if n.strip() not in ("python", "pip"): out.append(f"{n.strip()}=={v.strip().lstrip('=')}")
    elif isinstance(x, dict): out += [p for p in x.get("pip", []) if "==" in p]
open(sys.argv[2], "w").write("\n".join(out) + "\n")
PYEOF
"$PY_PAIR" "$RUN/repo/03_pipeline/_check_pins.py" "$RUN/pins_pairing_probe.txt" --min-dists 21 > "$RUN/pins_floor21.log" 2>&1; rc=$?
chk "_check_pins: floor above the visible count -> exit 4 (got $rc)" test "$rc" -eq 4
"$PY_PAIR" "$RUN/repo/03_pipeline/_check_pins.py" "$RUN/pins_pairing_probe.txt" --min-dists 7 > "$RUN/pins_floor7.log" 2>&1; rc=$?
chk "_check_pins: pairing pins with --min-dists 7 -> exit 0 (got $rc)" test "$rc" -eq 0

# ---------------------------------------------------------------- S5 (a) ------------------
hdr "S5 (a) region list job"
FEA="$D/fixture_screen.regions_vs_motifs.rankings.feather"
FSIZE="$(stat -f %z "$FEA" 2>/dev/null || stat -c %s "$FEA")"
S5ENV=(SCPLUS_ENV="$FB/envs/fx_io" PAIRING_ENV="$FB/envs/fx_pairing" CISTARGET_DB_DIR="$D" DB_PREFIX=fixture_screen
       CTX_RANKINGS_BYTES="$FSIZE" ATAC_H5AD="$D/atac.h5ad" ATAC_H5AD_SHA256="$(sha "$D/atac.h5ad")"
       ATAC_LABELS_TSV="$D/labels.tsv.gz" ATAC_LABELS_SHA256="$(sha "$D/labels.tsv.gz")"
       STAGE27_H5AD="$D/stage27.h5ad" STAGE27_H5AD_SHA256="$(sha "$D/stage27.h5ad")" EXPECT_ATAC_PEAKS=3000 "${ENV_ADD[@]}")
mkenv s5 "${S5ENV[@]}"
runjob s5 b2_db_regions.sbatch; rc=$?
R="$RUN/runs/s5/01_db_audit"
chk "db_regions: exit 0 (got $rc)" test "$rc" -eq 0
NDB="$("$PY_IO" -c 'import json,sys;print(json.load(open(sys.argv[1]))["n_db_regions"])' "$FX/fixture_info.json")"
NGOT="$("$PY_IO" -c 'import pandas as pd,sys;print(len(pd.read_parquet(sys.argv[1])))' "$R/screen_db_regions_build2.parquet" 2>/dev/null)"
chk "db_regions: parquet has all $NDB feather regions (got $NGOT)" test "$NGOT" = "$NDB"
chk "db_regions: var digest n_var 3000" grep -q '"n_var": 3000' "$R/atac02_var_names.json"
chk "db_regions: rankings_feather.sha256 is one sha256sum-format line" \
    bash -c "[[ \$(wc -l < '$R/rankings_feather.sha256' | tr -d ' ') -eq 1 && \"\$(cat '$R/rankings_feather.sha256')\" == '$(sha "$FEA")  $FEA' ]]"
chk "db_regions: rankings_feather.sha256 verifies with shasum -c" bash -c "shasum -a 256 -c '$R/rankings_feather.sha256' >/dev/null"
mkenv s5_badsize "${S5ENV[@]}" CTX_RANKINGS_BYTES=123
runjob s5_badsize b2_db_regions.sbatch; rc=$?
chk "db_regions: size mismatch stops before any output (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/s5_badsize/01_db_audit' ]] && grep -q 'CTX_RANKINGS_BYTES' '$RUN/runs/s5_badsize/jobs/b2_db_regions.err'"

# ---------------------------------------------------------------- S5 (b) ------------------
hdr "S5 (b) local audit driver"
if [[ -f "$LOCAL_AUDIT" ]]; then
    "$PY_IO" "$LOCAL_AUDIT" --arc-db-dir "$R" --out "$RUN/local_audit" --repo "$RUN/repo" \
        --env "$RUN/envs/s5.env" --stage27-h5ad "$D/stage27.h5ad" \
        --crosscheck-parquet "$D/migrated_screen_db_regions.parquet" \
        --crosscheck-sha256 "$(sha "$D/migrated_screen_db_regions.parquet")" > "$RUN/local_audit.log" 2>&1; rc=$?
    tail -8 "$RUN/local_audit.log"
    LA="$RUN/local_audit"
    chk "local audit: exit 0 (got $rc)" test "$rc" -eq 0
    chk "local audit: cross-check PASS in manifest" grep -q '"status": "PASS"' "$LA/manifest.json"
    chk "local audit: crosscheck.txt line 1 'CROSSCHECK PASS'" test "$(first_line "$LA/crosscheck.txt")" = "CROSSCHECK PASS"
    chk "local audit: crosscheck.txt bound to the per-peak CSV sha256" \
        grep -qx "per_peak_sha256=$(sha "$LA/audit_screen_build2.per_peak.csv")" "$LA/crosscheck.txt"
    chk "local audit: next commands printed on PASS" grep -q 'sbatch --export=ALL,B2_AUDIT_PER_PEAK_SHA256=' "$RUN/local_audit.log"
    chk "local audit: per-peak CSV has 3000 rows + header" test "$(wc -l < "$LA/audit_screen_build2.per_peak.csv" | tr -d ' ')" -eq 3001
    NREP_TRUE="$("$PY_IO" -c 'import json,sys;print(json.load(open(sys.argv[1]))["n_peaks_with_db_region"])' "$FX/fixture_info.json")"
    NREP="$("$PY_IO" -c 'import json,sys;print(json.load(open(sys.argv[1]))["verdict"]["n_representable"])' "$LA/audit_screen_build2.summary.json")"
    chk "local audit: representable = peaks constructed with a DB region ($NREP vs $NREP_TRUE)" test "$NREP" = "$NREP_TRUE"
    chk "local audit: fraction_overlap 0.4 recorded" grep -q '"fraction_overlap": 0.4' "$LA/audit_screen_build2.summary.json"
    "$PY_IO" "$LOCAL_AUDIT" --arc-db-dir "$R" --out "$RUN/local_audit_xdiff" --repo "$RUN/repo" \
        --env "$RUN/envs/s5.env" --stage27-h5ad "$D/stage27.h5ad" \
        --crosscheck-parquet "$D/migrated_screen_db_regions_short.parquet" \
        --crosscheck-sha256 "$(sha "$D/migrated_screen_db_regions_short.parquet")" > "$RUN/local_audit_xdiff.log" 2>&1; rc=$?
    LX="$RUN/local_audit_xdiff"
    chk "local audit DIFFER: exit 3 (got $rc)" test "$rc" -eq 3
    chk "local audit DIFFER: crosscheck.txt line 1 'CROSSCHECK DIFFER'" test "$(first_line "$LX/crosscheck.txt")" = "CROSSCHECK DIFFER"
    chk "local audit DIFFER: no audit run, no per-peak CSV" test ! -e "$LX/audit_screen_build2.per_peak.csv" -a ! -e "$LX/peak_overlap_audit.log"
    chk "local audit DIFFER: next commands NOT printed" bash -c "! grep -qE 'sbatch|rsync' '$RUN/local_audit_xdiff.log'"
    mkenv s5_reorder "${S5ENV[@]}" STAGE27_H5AD_SHA256="$(sha "$D/stage27_reordered.h5ad")"
    "$PY_IO" "$LOCAL_AUDIT" --arc-db-dir "$R" --out "$RUN/local_audit_reorder" --repo "$RUN/repo" \
        --env "$RUN/envs/s5_reorder.env" --stage27-h5ad "$D/stage27_reordered.h5ad" \
        --crosscheck-parquet "$D/migrated_screen_db_regions.parquet" \
        --crosscheck-sha256 "$(sha "$D/migrated_screen_db_regions.parquet")" > "$RUN/local_audit_reorder.log" 2>&1; rc=$?
    chk "local audit: var-name order differs -> STOP exit 1 (got $rc)" bash -c "[[ $rc -eq 1 ]] && grep -q 'same set, different order' '$RUN/local_audit_reorder.log'"
    "$PY_IO" "$LOCAL_AUDIT" --arc-db-dir "$R" --out "$RUN/local_audit" --repo "$RUN/repo" --env "$RUN/envs/s5.env" \
        --stage27-h5ad "$D/stage27.h5ad" > "$RUN/local_audit_rerun.log" 2>&1; rc=$?
    chk "local audit: refuses existing --out (exit $rc)" bash -c "[[ $rc -eq 1 ]] && grep -q 'refusing to overwrite' '$RUN/local_audit_rerun.log'"
else
    bad "local audit driver not found at $LOCAL_AUDIT (S5 b/c/G2-real skipped)"
fi

# ---------------------------------------------------------------- S5 (c) ------------------
hdr "S5 (c) characterize_dropped job"
if [[ -d "$RUN/local_audit" ]]; then
    mkdir "$RUN/runs/s5/01_db_audit_local"         # stands in for Ted's rsync up
    cp "$LA/audit_screen_build2.per_peak.csv" "$LA/audit_screen_build2.summary.json" "$LA/SHA256SUMS" "$RUN/runs/s5/01_db_audit_local/"
    PIN="$("$PY_IO" -c 'import json,sys;print(json.load(open(sys.argv[1]))["per_peak_sha256"])' "$LA/manifest.json")"
    UL="$RUN/runs/s5/01_db_audit_local"
    # cj <tag>: one characterize attempt in the s5 RUN_DIR with the per-peak pin exported
    cj() { ( cd "$RUN/runs/s5" && B2_CODE="$RUN/repo" B2_ENV="$RUN/envs/s5.env" B2_AUDIT_PER_PEAK_SHA256="$2" \
             bash "$RUN/repo/slurm/b2_characterize_dropped.sbatch" > "jobs/$1.out" 2> "jobs/$1.err" ); }
    ( cd "$RUN/runs/s5" && B2_CODE="$RUN/repo" B2_ENV="$RUN/envs/s5.env" \
        bash "$RUN/repo/slurm/b2_characterize_dropped.sbatch" > jobs/nopin.out 2> jobs/nopin.err ); rc=$?
    chk "characterize: missing B2_AUDIT_PER_PEAK_SHA256 -> stop (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/s5/01_db_characterize' ]]"
    cj nomarker "$PIN"; rc=$?
    chk "characterize: no crosscheck.txt uploaded -> refuse, no output (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/s5/01_db_characterize' ]] && grep -q 'no cross-check marker' '$RUN/runs/s5/jobs/nomarker.err'"
    cp "$RUN/local_audit_xdiff/crosscheck.txt" "$UL/crosscheck.txt"
    cj differmarker "$PIN"; rc=$?
    chk "characterize: 'CROSSCHECK DIFFER' marker -> refuse, no output (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/s5/01_db_characterize' ]] && grep -q \"says 'CROSSCHECK DIFFER'\" '$RUN/runs/s5/jobs/differmarker.err'"
    mv "$UL/crosscheck.txt" "$RUN/crosscheck_differ_used.txt"
    cp "$LA/crosscheck.txt" "$UL/crosscheck.txt"
    cj badpin "$(printf '0%.0s' {1..64})"; rc=$?
    chk "characterize: PASS marker not bound to the exported pin -> refuse (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/s5/01_db_characterize' ]] && grep -q 'not bound to this audit CSV' '$RUN/runs/s5/jobs/badpin.err'"
    ( export B2_AUDIT_PER_PEAK_SHA256="$PIN"; runjob s5 b2_characterize_dropped.sbatch ); rc=$?
    C="$RUN/runs/s5/01_db_characterize"
    chk "characterize: exit 0 (got $rc)" test "$rc" -eq 0
    chk "characterize: labels joined by name, all matched" grep -q 'all matched exactly' "$C/characterize_dropped.log"
    chk "characterize: audit ids == var names guard ran" grep -q 'audit ids == object var_names (3,000 peaks)' "$C/characterize_dropped.log"
    chk "characterize: matched test present" "$PY_IO" -c 'import json,sys;m=json.load(open(sys.argv[1]))["matched"];sys.exit(0 if m and m["n_pairs"]>=200 else 1)' "$C/dropped_stratified.summary.json"
    grep -A6 'PREVALENCE-MATCHED' "$C/reanalyze_dropped.log"

    mkenv s5_badname "${S5ENV[@]}" ATAC_LABELS_TSV="$D/labels_badname.tsv.gz" ATAC_LABELS_SHA256="$(sha "$D/labels_badname.tsv.gz")"
    mkdir "$RUN/runs/s5_badname/01_db_audit_local"
    cp "$LA/audit_screen_build2.per_peak.csv" "$LA/crosscheck.txt" "$RUN/runs/s5_badname/01_db_audit_local/"
    ( export B2_AUDIT_PER_PEAK_SHA256="$PIN"; runjob s5_badname b2_characterize_dropped.sbatch ); rc=$?
    chk "characterize: one renamed cell -> exact-name STOP (exit $rc)" bash -c "[[ $rc -ne 0 ]] && grep -q 'cell names differ' '$RUN/runs/s5_badname/01_db_characterize/characterize_dropped.log'"

    head -2001 "$LA/audit_screen_build2.per_peak.csv" > "$RUN/per_peak_truncated.csv"
    "$PY_PAIR" "$RUN/repo/04_db/characterize_dropped.py" --atac "$D/atac.h5ad" --per-peak "$RUN/per_peak_truncated.csv" \
        --obs-tsv "$D/labels.tsv.gz" --obs-id-col cell --group-key glue_predicted_CellType_Broad \
        --require-complete-audit --no-plot --out "$RUN/trunc_char" > "$RUN/trunc_char.log" 2>&1; rc=$?
    chk "characterize: incomplete audit -> STOP (exit $rc)" bash -c "[[ $rc -ne 0 ]] && grep -q 'require-complete-audit' '$RUN/trunc_char.log'"

    hdr "G2 rule on the fixture pipeline outputs"
    "$PY_IO" "$RUN/repo/04_db/db_decision_rule.py" --audit-summary "$LA/audit_screen_build2.summary.json" \
        --matched-summary "$C/dropped_stratified.summary.json" --env "$RUN/envs/s5.env" \
        --out "$RUN/g2_fixture_decision.json"; rc=$?
    chk "G2 on fixture: ~70% representable -> BACK-TO-TED exit 1 (got $rc)" test "$rc" -eq 1
fi

# ---------------------------------------------------------------- G2 synthetic ------------
hdr "G2 rule on synthetic summaries"
G2="$RUN/g2_synth"; mkdir -p "$G2"
mk_g2() {  # name n_rep n_peaks effect|none
    "$PY_IO" - "$G2/$1" "$2" "$3" "$4" <<'PYEOF'
import json, sys
p, nrep, n, eff = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
json.dump({"inputs": {"fraction_overlap": 0.4}, "peak_set": {"n_peaks": n},
           "verdict": {"n_representable": nrep}}, open(p + ".audit.json", "w"))
m = None if eff == "none" else {"n_pairs": 1000, "effect": float(eff), "p": 0.01,
                                "prevalence_ratio": 1.0, "median_retained": 4.6, "median_dropped": 4.5}
json.dump({"n_peaks": n, "matched": m, "verdict": "x"}, open(p + ".matched.json", "w"))
PYEOF
}
g2() {  # name expect_rc grep_pattern
    "$PY_IO" "$RUN/repo/04_db/db_decision_rule.py" --audit-summary "$G2/$1.audit.json" \
        --matched-summary "$G2/$1.matched.json" --env "$RUN/repo/config/build2.env" > "$G2/$1.out" 2>&1
    local rc=$?
    chk "G2 $1: exit $2 (got $rc) and '$3'" bash -c "[[ $rc -eq $2 ]] && grep -q -- '$3' '$G2/$1.out'"
}
mk_g2 keep        85000 100000 -0.0200;  g2 keep        0 "OUTCOME: KEEP"
mk_g2 fail_a      70000 100000 -0.0200;  g2 fail_a      1 "rule (a): FAIL"
mk_g2 fail_b      85000 100000  0.0300;  g2 fail_b      1 "rule (b): FAIL"
mk_g2 border_80   80000 100000 -0.0200;  g2 border_80   1 "rule (a): BORDERLINE -> Ted"
mk_g2 border_809  80900 100000 -0.0200;  g2 border_809  1 "rule (a): BORDERLINE -> Ted"
mk_g2 border_79   79000 100000 -0.0200;  g2 border_79   1 "rule (a): BORDERLINE -> Ted"
mk_g2 below_band  78900 100000 -0.0200;  g2 below_band  1 "rule (a): FAIL"
mk_g2 effect_zero 85000 100000  0.0000;  g2 effect_zero 0 "rule (b): PASS"
mk_g2 no_matched  85000 100000  none;    g2 no_matched  1 "rule (b): NOT AVAILABLE"
mk_g2 build1     319802 393832 -0.0195;  g2 build1      0 "OUTCOME: KEEP"
echo "--- G2 output for build-1 values:"; cat "$G2/build1.out"

# ---------------------------------------------------------------- G3 ----------------------
hdr "G3 genome-annotation check"
mkdir -p "$FX/annot_build1"
( export UCSC_FIXTURE_MODE=pass UCSC_FIXTURE_DIR="$D/ucsc"
  "$FB/envs/fx_io/bin/python" "$RUN/repo/03_pipeline/build_genome_annotation.py" --out-dir "$FX/annot_build1/x" ) > "$RUN/annot_build1.log" 2>&1 \
  || { bad "could not make fixture build-1 annotation"; }
G3ENV=(SCPLUS_ENV="$FB/envs/fx_io" GENOME_ANNOTATION_TSV="$FX/annot_build1/x/genome_annotation.tsv"
       GENOME_ANNOTATION_SHA256="$(sha "$FX/annot_build1/x/genome_annotation.tsv")"
       CHROMSIZES_TSV="$FX/annot_build1/x/chromsizes.tsv" CHROMSIZES_SHA256="$(sha "$FX/annot_build1/x/chromsizes.tsv")")
for mode in pass differ nonet; do
    mkenv "g3_$mode" "${G3ENV[@]}"
    ( export UCSC_FIXTURE_MODE=$mode UCSC_FIXTURE_DIR="$D/ucsc"; runjob "g3_$mode" b2_genome_annotation_check.sbatch ); rc=$?
    R="$RUN/runs/g3_$mode/01_genome_annotation_check"
    case $mode in
      pass)   chk "G3 pass: exit 0 (got $rc), first line 'G3 PASS'" bash -c "[[ $rc -eq 0 && '$(first_line "$R/G3_RESULT.txt")' == 'G3 PASS' ]]" ;;
      differ) chk "G3 differ: exit 3 (got $rc), first line 'G3 DIFFER'" bash -c "[[ $rc -eq 3 && '$(first_line "$R/G3_RESULT.txt")' == 'G3 DIFFER' ]]"
              chk "G3 differ: NEWGENE1 only_fresh and GENE6A only_build1 listed" \
                  test "$(awk -F'\t' 'NR>1{print $1":"$2}' "$R/diff_genes.tsv" | LC_ALL=C sort | tr '\n' ' ')" = "GENE6A:only_build1 NEWGENE1:only_fresh "
              echo "--- G3 differ report"; cat "$R/ANNOT_CHECK_REPORT.txt"; cat "$R/G3_RESULT.txt" ;;
      nonet)  chk "G3 no network: exit 2 (got $rc), first line 'G3 ERROR', nothing built" bash -c "[[ $rc -eq 2 && '$(first_line "$R/G3_RESULT.txt")' == 'G3 ERROR' && ! -e '$R/fresh' ]]" ;;
    esac
done
mkenv g3_badpin "${G3ENV[@]}" CHROMSIZES_SHA256="$(printf 'a%.0s' {1..64})"
( export UCSC_FIXTURE_MODE=pass UCSC_FIXTURE_DIR="$D/ucsc"; runjob g3_badpin b2_genome_annotation_check.sbatch ); rc=$?
chk "G3 wrong pin: stop before any output (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/g3_badpin/01_genome_annotation_check' ]]"

hdr "G3 login-node fetch + batch compare (decision B10)"
g3pre() {  # g3pre <scenario> <fixture network mode for the BATCH step>  -> runs '... prebuilt'
    ( export UCSC_FIXTURE_MODE="$2" UCSC_FIXTURE_DIR="$D/ucsc"
      cd "$RUN/runs/$1" && B2_CODE="$RUN/repo" B2_ENV="$RUN/envs/$1.env" \
        bash "$RUN/repo/slurm/b2_genome_annotation_check.sbatch" prebuilt > jobs/g3_prebuilt.out 2> jobs/g3_prebuilt.err )
}
for sc in pre_ok pre_differ pre_missing pre_tamper; do mkenv "g3_$sc" "${G3ENV[@]}"; done
# pass: login fetch WITH network, batch compare with the network OFF (proves the batch step makes no call)
( export UCSC_FIXTURE_MODE=pass UCSC_FIXTURE_DIR="$D/ucsc"; runjob g3_pre_ok b2_g3_fetch_login.sh ); rc=$?
F="$RUN/runs/g3_pre_ok/01_genome_annotation_check_fresh"
chk "B10 login fetch: exit 0 (got $rc), FETCH_DONE first line + 2 sha lines" bash -c "[[ $rc -eq 0 && '$(first_line "$F/FETCH_DONE")' == 'G3 FETCH DONE' && \$(grep -cE '^[0-9a-f]{64}  (genome_annotation|chromsizes)\.tsv$' '$F/FETCH_DONE') -eq 2 ]]"
g3pre g3_pre_ok nonet; rc=$?
R="$RUN/runs/g3_pre_ok/01_genome_annotation_check"
chk "B10 prebuilt compare, network off: exit 0 (got $rc), 'G3 PASS', mode prebuilt, no probe in batch" \
    bash -c "[[ $rc -eq 0 && '$(first_line "$R/G3_RESULT.txt")' == 'G3 PASS' ]] && grep -q 'mode: prebuilt' '$R/G3_RESULT.txt' && grep -q 'login node' '$R/G3_RESULT.txt' && [[ ! -e '$R/ucsc_probe.log' && ! -e '$R/fresh' && -s '$R/FETCH_DONE.from_login_node' ]]"
# differ: fetch from a changed UCSC answer -> batch compare reports DIFFER
( export UCSC_FIXTURE_MODE=differ UCSC_FIXTURE_DIR="$D/ucsc"; runjob g3_pre_differ b2_g3_fetch_login.sh )
g3pre g3_pre_differ nonet; rc=$?
chk "B10 prebuilt differ: exit 3 (got $rc), 'G3 DIFFER'" bash -c "[[ $rc -eq 3 && '$(first_line "$RUN/runs/g3_pre_differ/01_genome_annotation_check/G3_RESULT.txt")' == 'G3 DIFFER' ]]"
# missing: no login fetch -> refuse before any output
g3pre g3_pre_missing nonet; rc=$?
chk "B10 prebuilt without a fetch: refuses, no output (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/g3_pre_missing/01_genome_annotation_check' ]] && grep -q 'gate marker missing' '$RUN/runs/g3_pre_missing/jobs/g3_prebuilt.err'"
# tamper: a fetched file changed after FETCH_DONE -> sha mismatch, refuse before any output
( export UCSC_FIXTURE_MODE=pass UCSC_FIXTURE_DIR="$D/ucsc"; runjob g3_pre_tamper b2_g3_fetch_login.sh )
printf 'chrZ\t0\t1\n' >> "$RUN/runs/g3_pre_tamper/01_genome_annotation_check_fresh/fresh/chromsizes.tsv"
g3pre g3_pre_tamper nonet; rc=$?
chk "B10 prebuilt after tampering: sha mismatch, no output (exit $rc)" bash -c "[[ $rc -ne 0 && ! -e '$RUN/runs/g3_pre_tamper/01_genome_annotation_check' ]] && grep -q 'sha256 MISMATCH' '$RUN/runs/g3_pre_tamper/jobs/g3_prebuilt.err'"
# login fetch without network -> G3 FETCH FAILED, no FETCH_DONE
mkenv g3_pre_nonet "${G3ENV[@]}"
( export UCSC_FIXTURE_MODE=nonet UCSC_FIXTURE_DIR="$D/ucsc"; runjob g3_pre_nonet b2_g3_fetch_login.sh ); rc=$?
chk "B10 login fetch without network: exit 2 (got $rc), FETCH FAILED, no FETCH_DONE" bash -c "[[ $rc -eq 2 && '$(first_line "$RUN/runs/g3_pre_nonet/01_genome_annotation_check_fresh/FETCH_RESULT.txt")' == 'G3 FETCH FAILED' && ! -e '$RUN/runs/g3_pre_nonet/01_genome_annotation_check_fresh/FETCH_DONE' ]]"

# ---------------------------------------------------------------- B18 extract_for_plots --totals --------
hdr "B18 extract_for_plots.py --totals / --no-copy (pairing env)"
XF="$RUN/fx_extract"; mkdir -p "$XF"
"$PY_IO" - "$XF" <<'PYEOF' || bad "B18 fixture generation"
import sys, h5py, numpy as np, pandas as pd
d = sys.argv[1]
rng = np.random.default_rng(7)
X = rng.poisson(2.0, size=(7, 6)).astype(np.float32) / 3          # mean-count-like values
cells = ["B_mc0", "B_mc1", "HSC MPP_mc0", "HSC MPP_mc1", "HSC MPP_mc2", "pDC_mc0", "pDC_mc1"]
genes = ["G0", "G1", "G2", "G3", "G4", "G5"]
with h5py.File(f"{d}/paired.h5mu", "w") as h:
    g = h.create_group("mod/scRNA")
    g.create_dataset("X", data=X)
    o = g.create_group("obs"); o.attrs["_index"] = "Cell"; o.create_dataset("Cell", data=np.array(cells, dtype="S"))
    v = g.create_group("var"); v.attrs["_index"] = "_index"; v.create_dataset("_index", data=np.array(genes, dtype="S"))
np.save(f"{d}/X.npy", X)
pd.DataFrame({"TF": ["G3", "G1", "GX"]}).to_csv(f"{d}/ereg_direct.tsv", sep="\t", index=False)
PYEOF
( cd "$XF" && "$PY_PAIR" "$RUN/repo/05_report/extract_for_plots.py" --paired paired.h5mu --ereg-direct ereg_direct.tsv \
    --ereg-extended absent.tsv --auc-direct absent_a.h5mu --auc-extended absent_b.h5mu --out-dir out_new --block 3 \
    --totals --no-copy > new.log 2>&1 ); rc=$?
chk "B18 --totals --no-copy run exits 0 (got $rc)" test $rc -eq 0
chk "B18 --no-copy: out dir holds only tf_expression + metacell_rna_totals" bash -c \
    "[[ \$(ls '$XF/out_new' | sed 's/\\..*//' | sort -u | tr '\\n' ' ') == 'metacell_rna_totals tf_expression ' ]]"
"$PY_IO" - "$XF" > "$XF/assert_new.log" 2>&1 <<'PYEOF'; rc=$?
import sys, glob, numpy as np, pandas as pd
d = sys.argv[1]
def rd(stem):
    p = glob.glob(f"{d}/out_new/{stem}.*")[0]
    return pd.read_parquet(p) if p.endswith(".parquet") else pd.read_csv(p, index_col=0)
X = np.load(f"{d}/X.npy")
tf, tot = rd("tf_expression"), rd("metacell_rna_totals")
if "metacell" in tf.columns: tf = tf.set_index("metacell")
if "metacell" in tot.columns: tot = tot.set_index("metacell")
assert list(tf.columns) == ["group", "G1", "G3"], list(tf.columns)
assert np.allclose(tf[["G1", "G3"]].to_numpy(), X[:, [1, 3]]), "TF columns"
assert np.allclose(tot.rna_total.to_numpy(), X.sum(1, dtype=np.float64)), "totals"
assert list(tot.group) == ["B", "B", "HSC MPP", "HSC MPP", "HSC MPP", "pDC", "pDC"], list(tot.group)
assert list(tot.index) == list(tf.index)
print("ok")
PYEOF
chk "B18 TF columns == X[:, TFs], totals == row sums over ALL genes, groups from names (block 3 of 7 rows)" test $rc -eq 0
( cd "$XF" && "$PY_PAIR" "$RUN/repo/05_report/extract_for_plots.py" --paired paired.h5mu --ereg-direct ereg_direct.tsv \
    --ereg-extended absent.tsv --auc-direct absent_a.h5mu --auc-extended absent_b.h5mu --out-dir out_default \
    > default.log 2>&1 ); rc=$?
chk "B18 default run (no new flags) exits 0 (got $rc)" test $rc -eq 0
chk "B18 default run writes no totals file" bash -c "! ls '$XF'/out_default/metacell_rna_totals.* >/dev/null 2>&1"
chk "B18 default run still copies the eRegulon table" test -f "$XF/out_default/ereg_direct.tsv"

# ---------------------------------------------------------------- repo untouched ---------
hdr "no job wrote into the code tree"
( cd "$RUN/repo" && find . -type f | LC_ALL=C sort | while IFS= read -r f; do shasum -a 256 "$f"; done ) > "$RUN/repo_after.sha256"
chk "fixture repo file list + contents unchanged by all jobs" cmp -s "$RUN/repo_before.sha256" "$RUN/repo_after.sha256"

echo
echo "TESTS: $NP PASS, $NF FAIL"
[[ $NF -eq 0 ]]
