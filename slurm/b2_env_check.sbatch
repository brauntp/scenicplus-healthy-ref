#!/usr/bin/env bash
#SBATCH --job-name=b2_env_check
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err
# =============================================================================
# G1 -- environment verification (S8; change 8). Read-only: NO repair, NO install.
# =============================================================================
# For each env, by FULL PATH from config/build2.env (never by name):
#   SCPLUS_ENV  : pip pins (environment.yml pip section) via 03_pipeline/_check_pins.py
#                 03_pipeline/smoke_test.sh
#                 java -version (java must resolve inside the env)
#                 mallet ACTUALLY executed: tiny import-file + train-topics (exit 0).
#                 (conda mallet 2.0.8: no-arg -> exit 1 without starting java,
#                  'import-file --help' -> exit 255; measured locally on the
#                  conda-forge package mallet-2.0.8-ha770c72_0 + openjdk 17.)
#   PAIRING_ENV : pins (pairing_env.yml '=' conda specs + '==' pip specs) via _check_pins.py
#                 03_pipeline/preflight_pairing.sh (run with cwd = its output dir: it
#                 checks free disk of '.')
#   both        : conda list --explicit + pip freeze (b2_env_record), conda-section pins
#                 reported (INFO, not gating).
# Output: $RUN_DIR/$D_ENV/ (fresh): G1_RESULT.txt (first line 'G1 PASS' | 'G1 FAIL'),
#         ENV_CHECK_SUMMARY.tsv (env, check, status, detail), one subdir per env with logs.
# Any FAIL -> the job exits non-zero; back to Ted (S8: no repair without a decision).
#
# Submit (Ted, from RUN_DIR):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2 && \
#   sbatch /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/b2_env_check.sbatch
# =============================================================================
set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init env_check

# build2.env additions this job uses (exact lines requested from Ted; see report)
: "${PAIRING_PINS_MIN_DISTS:?PAIRING_PINS_MIN_DISTS missing from build2.env}"

# no pinned data inputs are read by this job (the pin sources are tracked repo files)
OUT="$RUN_DIR/$D_ENV"
b2_fresh_dir "$OUT"
SUMMARY="$OUT/ENV_CHECK_SUMMARY.tsv"
printf "env\tcheck\tstatus\tdetail\n" > "$SUMMARY"

rec() {  # rec <env> <check> <PASS|FAIL|INFO|NOTE> <detail>
    printf "%s\t%s\t%s\t%s\n" "$1" "$2" "$3" "$4" >> "$SUMMARY"
    echo "  [$3] $1 :: $2 :: $4"
}
rc_status() { [[ "$1" -eq 0 ]] && echo PASS || echo FAIL; }

# --- conda-section pins, reported only (INFO): spec name=ver vs conda list --explicit ---------
conda_pins_info() {  # <env label> <yml> <explicit list>
    python - "$2" "$3" <<'PYEOF' | while IFS=$'\t' read -r st det; do rec "$1" "conda_pin" "$st" "$det"; done
import re, sys
yml, expl = sys.argv[1], sys.argv[2]
specs = []
for ln in open(yml):
    s = ln.split("#", 1)[0].strip()
    m = re.match(r"^-\s+([A-Za-z0-9_.\-]+)=([0-9][^\s=<>]*)$", s)
    if m:
        specs.append((m.group(1), m.group(2)))
urls = [u.strip() for u in open(expl) if u.startswith("http")]
for name, ver in specs:
    pat = re.compile(r"/" + re.escape(name) + r"-" + re.escape(ver) + r"([.\-_])")
    hit = [u.rsplit("/", 1)[-1] for u in urls if pat.search(u)]
    print(("INFO\t%s=%s found: %s" % (name, ver, hit[0])) if hit
          else ("INFO\t%s=%s NOT matched in conda list --explicit" % (name, ver)))
PYEOF
}

# =============================================================================
# scenicplus env (subshell: activation does not leak into the pairing check)
# =============================================================================
check_scplus() {
    local E="scenicplus" D="$OUT/scenicplus"
    mkdir "$D" || exit 1
    b2_activate "$SCPLUS_ENV"
    rec "$E" activate PASS "$SCPLUS_ENV ($(python --version 2>&1))"
    cd "$D" || exit 1

    b2_env_record "$D"
    if grep -q '^@EXPLICIT' "$D/conda_list_explicit.txt"; then
        rec "$E" conda_list_explicit PASS "$(grep -c '^http' "$D/conda_list_explicit.txt") packages"
    else rec "$E" conda_list_explicit FAIL "no @EXPLICIT marker (see conda_list_explicit.txt)"; fi
    if grep -qE '==| @ ' "$D/pip_freeze.txt"; then
        rec "$E" pip_freeze PASS "$(grep -cE '==| @ ' "$D/pip_freeze.txt") entries"
    else rec "$E" pip_freeze FAIL "empty or failed (see pip_freeze.txt)"; fi

    # pip pins: the pip section of environment.yml, extracted exactly as create_env.sh does
    local yml="$B2_CODE/03_pipeline/environment.yml" rc
    python - "$yml" "$D/pins_pip.txt" > "$D/pins_extract.log" 2>&1 <<'PYEOF'
import sys, yaml
d = yaml.safe_load(open(sys.argv[1]))
pip = [x for y in d["dependencies"] if isinstance(y, dict) for x in y.get("pip", [])]
open(sys.argv[2], "w").write("\n".join(pip) + "\n")
PYEOF
    rc=$?
    if (( rc != 0 )); then
        rec "$E" pins FAIL "could not extract pip pins from $yml (pins_extract.log)"
    else
        python "$B2_CODE/03_pipeline/_check_pins.py" "$D/pins_pip.txt" > "$D/check_pins.log" 2>&1
        rc=$?
        rec "$E" pins "$(rc_status $rc)" "_check_pins.py exit $rc: $(grep -cF '==' "$D/pins_pip.txt") pins; $(tail -1 "$D/check_pins.log" | sed 's/^ *//')"
    fi
    conda_pins_info "$E" "$yml" "$D/conda_list_explicit.txt"

    # smoke test (cds to the repo root itself; writes nothing)
    bash "$B2_CODE/03_pipeline/smoke_test.sh" > "$D/smoke_test.log" 2>&1
    rc=$?
    rec "$E" smoke_test "$(rc_status $rc)" "smoke_test.sh exit $rc; $(grep -c '^  FAIL' "$D/smoke_test.log") FAIL lines"

    # java: must resolve inside the env and start
    local jv jreal envreal
    jv="$(command -v java || true)"
    envreal="$(cd "$SCPLUS_ENV" && pwd -P)"
    if [[ -z "$jv" ]]; then
        rec "$E" java FAIL "no java on PATH"
    else
        jreal="$(python -c 'import os,sys;print(os.path.realpath(sys.argv[1]))' "$jv")"
        java -version > "$D/java_version.log" 2>&1
        rc=$?
        if [[ "$jreal" != "$envreal"/* ]]; then
            rec "$E" java FAIL "java resolves outside the env: $jv -> $jreal"
        else
            rec "$E" java "$(rc_status $rc)" "java -version exit $rc: $(grep -m1 -i 'version' "$D/java_version.log")  [$jv -> $jreal]"
        fi
    fi
    rec "$E" java_env INFO "JAVA_HOME=${JAVA_HOME:-unset} _JAVA_OPTIONS=${_JAVA_OPTIONS:-unset} JAVA_TOOL_OPTIONS=${JAVA_TOOL_OPTIONS:-unset}"

    # mallet: must be the env's launcher, and must actually run java end to end
    local mv="$SCPLUS_ENV/bin/mallet" P="$D/mallet_probe"
    if [[ "$(command -v mallet || true)" != "$mv" || ! -x "$mv" ]]; then
        rec "$E" mallet FAIL "mallet resolves to '$(command -v mallet || echo none)', expected $mv"
    else
        mkdir "$P"
        printf 'd1\tX\tchr1:100-600 chr1:900-1400 chr2:50-550\nd2\tX\tchr1:900-1400 chr3:10-510\nd3\tX\tchr3:10-510 chr2:50-550 chr1:100-600\n' > "$P/tiny.txt"
        ( cd "$P" && mallet import-file --input tiny.txt --output tiny.mallet \
              --keep-sequence --token-regex '\S+' --preserve-case ) > "$P/import.log" 2>&1
        local rc1=$?
        ( cd "$P" && mallet train-topics --input tiny.mallet --num-topics 2 \
              --num-iterations 10 --random-seed 1 --output-doc-topics doc_topics.txt ) > "$P/train.log" 2>&1
        local rc2=$?
        local ndoc=0
        [[ -s "$P/doc_topics.txt" ]] && ndoc="$(grep -cE '^[0-9]+[[:space:]]+d[0-9]' "$P/doc_topics.txt")"
        if (( rc1 == 0 && rc2 == 0 )) && [[ "$ndoc" -eq 3 ]]; then
            rec "$E" mallet PASS "import-file exit 0, train-topics exit 0, 3/3 documents scored ($mv)"
        else
            rec "$E" mallet FAIL "import-file exit $rc1, train-topics exit $rc2, documents scored $ndoc/3 (mallet_probe/*.log)"
        fi
        # heap: report how the launcher sets -Xmx (S6b relevance; not a G1 criterion)
        if grep -q 'MALLET_MEMORY' "$mv"; then
            rec "$E" mallet_heap NOTE "launcher references MALLET_MEMORY: $(grep -m1 -n 'MEMORY=' "$mv")"
        else
            rec "$E" mallet_heap NOTE "launcher does NOT read MALLET_MEMORY; heap line: '$(grep -m1 -n 'MEMORY=' "$mv" || echo none)'"
        fi
    fi
}

# =============================================================================
# pairing env
# =============================================================================
check_pairing() {
    local E="scplus-pairing" D="$OUT/scplus-pairing"
    mkdir "$D" || exit 1
    b2_activate "$PAIRING_ENV"
    rec "$E" activate PASS "$PAIRING_ENV ($(python --version 2>&1))"
    cd "$D" || exit 1   # preflight_pairing.sh checks free disk of '.'

    b2_env_record "$D"
    if grep -q '^@EXPLICIT' "$D/conda_list_explicit.txt"; then
        rec "$E" conda_list_explicit PASS "$(grep -c '^http' "$D/conda_list_explicit.txt") packages"
    else rec "$E" conda_list_explicit FAIL "no @EXPLICIT marker (see conda_list_explicit.txt)"; fi
    if grep -qE '==| @ ' "$D/pip_freeze.txt"; then
        rec "$E" pip_freeze PASS "$(grep -cE '==| @ ' "$D/pip_freeze.txt") entries"
    else rec "$E" pip_freeze FAIL "empty or failed (see pip_freeze.txt)"; fi

    # pins: conda 'name=ver' specs (except python, pip) as name==ver + pip 'name==ver' specs
    local yml="$B2_CODE/03_pipeline/pairing_env.yml" rc
    python - "$yml" "$D/pins_pairing.txt" > "$D/pins_extract.log" 2>&1 <<'PYEOF'
import sys, yaml
d = yaml.safe_load(open(sys.argv[1]))
out = []
for x in d["dependencies"]:
    if isinstance(x, str) and "=" in x and not any(c in x for c in "<>!"):
        n, v = x.split("=", 1)
        if n.strip() not in ("python", "pip"):
            out.append(f"{n.strip()}=={v.strip().lstrip('=')}")
    elif isinstance(x, dict):
        out += [p for p in x.get("pip", []) if "==" in p]
open(sys.argv[2], "w").write("\n".join(out) + "\n")
print(f"{len(out)} pins: {out}")
PYEOF
    rc=$?
    if (( rc != 0 )); then
        rec "$E" pins FAIL "could not extract pins from $yml (pins_extract.log)"
    else
        python "$B2_CODE/03_pipeline/_check_pins.py" "$D/pins_pairing.txt" \
            --min-dists "$PAIRING_PINS_MIN_DISTS" > "$D/check_pins.log" 2>&1
        rc=$?
        # B9 (Ted 2026-12-05): exact name:spec:installed drift triplets approved in build2.env are recorded as
        # EXCEPTION (not PASS); any other drift, or a MISSING pin, stays FAIL.
        # shellcheck disable=SC2086
        if (( rc == 3 )) && [[ -n "${PAIRING_PIN_EXCEPTIONS:-}" ]] && \
           exc="$(python "$B2_CODE/03_pipeline/pin_exceptions.py" "$D/check_pins.log" $PAIRING_PIN_EXCEPTIONS 2>&1)"; then
            rec "$E" pins EXCEPTION "approved drift (B9): $exc; _check_pins.py --min-dists $PAIRING_PINS_MIN_DISTS exit 3, no other drift"
        else
            rec "$E" pins "$(rc_status $rc)" "_check_pins.py --min-dists $PAIRING_PINS_MIN_DISTS exit $rc: $(grep -cF '==' "$D/pins_pairing.txt") pins; $(tail -1 "$D/check_pins.log" | sed 's/^ *//')${exc:+ [exceptions: $exc]}"
        fi
    fi
    conda_pins_info "$E" "$yml" "$D/conda_list_explicit.txt"

    bash "$B2_CODE/03_pipeline/preflight_pairing.sh" > "$D/preflight_pairing.log" 2>&1
    rc=$?
    rec "$E" preflight_pairing "$(rc_status $rc)" "preflight_pairing.sh exit $rc"
}

# each env in its own subshell; a b2_die inside (activation failure) ends only that subshell
has_rec() { awk -F'\t' -v e="$1" -v c="$2" '$1==e && $2==c {f=1} END {exit !f}' "$SUMMARY"; }
( check_scplus );  rc_s=$?
has_rec scenicplus activate || rec scenicplus activate FAIL "b2_activate $SCPLUS_ENV failed (see jobs/*.err)"
( check_pairing ); rc_p=$?
has_rec scplus-pairing activate || rec scplus-pairing activate FAIL "b2_activate $PAIRING_ENV failed (see jobs/*.err)"
(( rc_s == 0 )) || rec scenicplus subshell FAIL "check aborted with exit $rc_s"
(( rc_p == 0 )) || rec scplus-pairing subshell FAIL "check aborted with exit $rc_p"

# required checks present? (a check that never ran is a FAIL, not a silent pass)
for need in "scenicplus pins" "scenicplus smoke_test" "scenicplus java" "scenicplus mallet" \
            "scenicplus conda_list_explicit" "scenicplus pip_freeze" \
            "scplus-pairing pins" "scplus-pairing preflight_pairing" \
            "scplus-pairing conda_list_explicit" "scplus-pairing pip_freeze"; do
    set -- $need
    has_rec "$1" "$2" || rec "$1" "$2" FAIL "check did not run"
done

nfail="$(awk -F'\t' 'NR>1 && $3=="FAIL"' "$SUMMARY" | wc -l | tr -d ' ')"
npass="$(awk -F'\t' 'NR>1 && $3=="PASS"' "$SUMMARY" | wc -l | tr -d ' ')"
{
    if (( nfail == 0 )); then echo "G1 PASS"; else echo "G1 FAIL"; fi
    echo "checks: $npass PASS, $nfail FAIL (ENV_CHECK_SUMMARY.tsv)"
    echo "scenicplus env : $SCPLUS_ENV"
    echo "pairing env    : $PAIRING_ENV"
    echo "code           : $B2_CODE ($B2_BRANCH @ $B2_COMMIT)"
    echo "job            : ${SLURM_JOB_ID:-nojob} on $(hostname)  $(date -Is 2>/dev/null || date)"
    nexc="$(awk -F'\t' 'NR>1 && $3=="EXCEPTION"' "$SUMMARY" | wc -l | tr -d ' ')"
    echo "approved exceptions (B9): $nexc"
    awk -F'\t' 'NR>1 && ($3=="FAIL" || $3=="NOTE" || $3=="EXCEPTION")' "$SUMMARY" | sed 's/^/  /'
} > "$OUT/G1_RESULT.txt"
echo "-------------------------------------------------------------"
cat "$OUT/G1_RESULT.txt"
echo "-------------------------------------------------------------"
( cd "$OUT" && if command -v sha256sum >/dev/null 2>&1; then H="sha256sum"; else H="shasum -a 256"; fi
  find . -type f ! -name SHA256SUMS | LC_ALL=C sort | while IFS= read -r f; do $H "$f"; done > SHA256SUMS )
if (( nfail == 0 )); then b2_finish 0; else b2_finish 1; fi
