#!/usr/bin/env bash
# =============================================================================
# tests/test_topics.sh -- fixture tests for change 5 (topics; S6b, S6b-1..4)
# =============================================================================
#   bash tests/test_topics.sh RUN_DIR PYTHON
# RUN_DIR must NOT exist (refuses otherwise); everything is written inside it:
# a copy of this repo (RUN_DIR/code, the B2_CODE of every test), stub pycisTopic,
# synthetic inputs, a fake SCPLUS env/conda hook, RUN_DIR/run (the jobs' RUN_DIR).
# PYTHON = an interpreter with numpy/scipy/pandas/h5py/anndata/matplotlib/pyflakes
# (no pycisTopic/MALLET/java needed: stubbed). Nothing is deleted; scratch is kept
# (TOPIC_KEEP_SCRATCH=1). Exit 0 only if every check passes.
#   [S] static: bash -n, py_compile, pyflakes, sbatch --flags vs --help, placeholder
#       tokens, write-to-B2_CODE grep
#   [U] unit (fixtures_topics.py unit): (ii) h5ad loader, (iii) topic QC, env defaults
#   [C] CLI (fixtures_topics.py cli): (i) guard, (ii) h5ad route, (iv) binarise
#   [E] end-to-end: pilot -> array -> select -> binarise sbatch files, gates/refusals
#   [W] the code copy is byte-identical before/after (nothing writes under B2_CODE)
# =============================================================================
set -uo pipefail
T="${1:?usage: test_topics.sh RUN_DIR PYTHON}"
PY="${2:?usage: test_topics.sh RUN_DIR PYTHON}"
[[ -e "$T" ]] && { echo "REFUSE: $T exists (use the next unused run number)"; exit 2; }
[[ -x "$PY" ]] || { echo "REFUSE: python '$PY' not executable"; exit 2; }
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
mkdir -p "$T" || exit 2
T="$(cd "$T" && pwd -P)"
cp -R "$SRC" "$T/code" || exit 2
C="$T/code"
export PYTHONDONTWRITEBYTECODE=1 TMPDIR="$T/tmp_driver" MPLCONFIGDIR="$T/tmp_driver/mpl"
mkdir -p "$TMPDIR" "$T/pyc"
NPASS=0; FAILS=()
ok()   { NPASS=$((NPASS+1)); echo "PASS  $1"; }
bad()  { FAILS+=("$1"); echo "FAIL  $1${2:+  -- $2}"; }
chk()  { local name="$1"; shift; if "$@"; then ok "$name"; else bad "$name"; fi; }
hash_tree() { (cd "$1" && find . -type f -print | LC_ALL=C sort | while IFS= read -r f; do shasum -a 256 "$f"; done); }

echo "run dir : $T"; echo "source  : $SRC"; echo "python  : $PY ($("$PY" --version 2>&1))"
hash_tree "$C" > "$T/code_tree_before.sha256"

SB=(slurm/topics_pilot.sbatch slurm/topics_array.sbatch slurm/topics_select.sbatch slurm/topics_binarize.sbatch)
PYF=(01_cistopic/run_cistopic.py 01_cistopic/topic_qc.py 01_cistopic/topic_selection.py tests/fixtures_topics.py)

echo "=== [S] static checks ==="
for f in "${SB[@]}" tests/test_topics.sh; do chk "S.bash -n $f" bash -n "$C/$f"; done
for f in "${PYF[@]}"; do
    chk "S.py_compile $f" "$PY" -c "import py_compile,sys; py_compile.compile(sys.argv[1], cfile=sys.argv[2], doraise=True)" "$C/$f" "$T/pyc/$(basename "$f")c"
done
if "$PY" -m pyflakes --version >/dev/null 2>&1; then
    for f in "${PYF[@]}"; do
        out="$("$PY" -m pyflakes "$C/$f" 2>&1)"; [[ -z "$out" ]] && ok "S.pyflakes $f" || bad "S.pyflakes $f" "$out"
    done
else bad "S.pyflakes available in $PY"; fi
# every --flag passed to a repo script in an sbatch exists in that script's --help
for f in "${SB[@]}"; do
    for script in run_cistopic.py topic_selection.py topic_qc.py; do
        flags="$(awk -v s="01_cistopic/$script" 'index($0, s) && /python/ {on=1} on {print} on && !/\\$/ {on=0}' "$C/$f" \
                 | grep -oE -- '--[a-z][a-z0-9-]+' | LC_ALL=C sort -u)"
        [[ -z "$flags" ]] && continue
        help="$(PYTHONPATH="$T/stubs_none" "$PY" "$C/01_cistopic/$script" --help 2>&1)"
        miss=""; for fl in $flags; do grep -qE -- "(^|[ ,])${fl}([ ,=]|$)" <<< "$help" || miss="$miss $fl"; done
        [[ -z "$miss" ]] && ok "S.flags $f -> $script ($(echo $flags | wc -w | tr -d ' ') flags in --help)" || bad "S.flags $f -> $script" "missing:$miss"
    done
done
PHRE='<[A-Z][A-Z0-9_]{2,}>'      # template placeholders such as the config's ABS_PATH token
ph="$(cd "$C" && grep -nE "$PHRE" "${SB[@]}" "${PYF[@]}" | grep -v 'PHRE=')"
[[ -z "$ph" ]] && ok "S.no <PLACEHOLDER> tokens in the touched files" || bad "S.no <PLACEHOLDER> tokens" "$ph"
# any non-comment sbatch line that names B2_CODE AND performs a write
wr="$(cd "$C" && grep -nE '\$B2_CODE|\$\{B2_CODE' "${SB[@]}" | grep -vE '^[^:]+:[0-9]+:[[:space:]]*#' \
      | grep -E '(>|[[:space:]]tee[[:space:]]|mkdir|touch|[[:space:]]cp[[:space:]]|[[:space:]]mv[[:space:]]|b2_fresh_dir|--(out-dir|save-path|tmp-path|mallet-log|region-set-folder))')"
[[ -z "$wr" ]] && ok "S.no write targets under \$B2_CODE in the sbatch files" || bad "S.write under B2_CODE" "$wr"
chk "S.mandatory #SBATCH partition+exclude in every topic sbatch" bash -c '
  for f in "$@"; do grep -qx "#SBATCH --partition=batch" "$f" && grep -qx "#SBATCH --exclude=cnode-07-\[5-29\],cnode-08-\[1-35\]" "$f" || exit 1; done' _ "${SB[@]/#/$C/}"

echo "=== fixtures ==="
"$PY" "$C/tests/fixtures_topics.py" make --root "$T" --code "$C" || { bad "fixtures make"; }

echo "=== [U] unit ==="
(cd "$T" && "$PY" "$C/tests/fixtures_topics.py" unit --root "$T" --code "$C") > "$T/unit.log" 2>&1
URC=$?; cat "$T/unit.log" | grep -E '^(PASS|FAIL|---)'
[[ $URC -eq 0 ]] && ok "U.unit suite" || bad "U.unit suite" "see $T/unit.log"

echo "=== [C] CLI ==="
(cd "$T" && "$PY" "$C/tests/fixtures_topics.py" cli --root "$T" --code "$C") > "$T/cli.log" 2>&1
CRC=$?; cat "$T/cli.log" | grep -E '^(PASS|FAIL|---)'
[[ $CRC -eq 0 ]] && ok "C.cli suite" || bad "C.cli suite" "see $T/cli.log"

echo "=== [E] sbatch end-to-end (fake SLURM env; bash $(bash --version | head -1 | awk '{print $4}')) ==="
RUN="$T/run"
export B2_CODE="$C" B2_ENV="$T/fixture.env" TOPIC_SCRATCH_ROOT="$T/node_scratch" TOPIC_KEEP_SCRATCH=1 \
       STUB_CALL_LOG="$T/sbatch_stub_calls.jsonl" PATH="/usr/bin:/bin:/usr/sbin:/sbin"
unset TMPDIR MPLCONFIGDIR PYTHONPATH
SEQ=0; LASTLOG=""
sb() {   # sb NAME [VAR=val ...] -- run slurm/NAME.sbatch from RUN_DIR; log in RUN_DIR/jobs/NN_NAME.log
    local name="$1"; shift
    SEQ=$((SEQ+1)); LASTLOG="$RUN/jobs/$(printf '%02d' "$SEQ")_$name.log"
    (cd "$RUN" && env SLURM_CPUS_PER_TASK=2 SLURM_MEM_PER_NODE=163840 SLURM_JOB_PARTITION=batch "$@" \
        bash "$C/slurm/$name.sbatch") > "$LASTLOG" 2>&1
}
lastlog() { echo "$LASTLOG"; }
G="$RUN/01_atac/cistopic_obj.pkl"

sb topics_array SLURM_JOB_ID=900001 SLURM_ARRAY_JOB_ID=900001 SLURM_ARRAY_TASK_ID=0
[[ $? -ne 0 ]] && grep -q "gate marker missing" "$(lastlog topics_array)" && ok "E.array refuses before the pilot (gate)" || bad "E.array gate"
sb topics_pilot SLURM_JOB_ID=900002 SLURM_MEM_PER_NODE=65536
[[ $? -ne 0 ]] && grep -q "MALLET heap" "$(lastlog topics_pilot)" && [[ ! -e "$RUN/04_topics/pilot" ]] \
    && ok "E.pilot refuses --mem 64G < MALLET heap 32G + python reserve 48G (before any output)" || bad "E.pilot heap check"
sb topics_pilot SLURM_JOB_ID=900003; PRC=$?
[[ $PRC -eq 0 ]] && ok "E.pilot exit 0" || bad "E.pilot exit 0" "rc=$PRC $(tail -5 "$(lastlog topics_pilot)")"
chk "E.pilot_summary first line 'TOPIC PILOT DONE'" test "$(head -1 "$RUN/04_topics/pilot/pilot_summary.txt" 2>/dev/null)" == "TOPIC PILOT DONE"
grep -qE '^s/iteration: [0-9.]+' "$RUN/04_topics/pilot/pilot_summary.txt" && grep -q "Total time' = 2 seconds" "$RUN/04_topics/pilot/pilot_summary.txt" \
    && grep -qE "process-group sum max ([1-9][0-9]* kB|n/a \(no samples)" "$RUN/04_topics/pilot/pilot_summary.txt" \
    && ok "E.pilot summary reports s/iteration, MALLET's own timing, RSS line ($(grep -oE 'process-group sum max [^;(]*' "$RUN/04_topics/pilot/pilot_summary.txt"))" || bad "E.pilot summary content"
PS="$RUN/04_topics/pilot/pilot_summary.txt"
grep -q "launcher's own -Xmx1g" "$PS" && grep -q "effective MaxHeapSize 32.00 GB" "$PS" \
    && grep -q "printed 'Picked up _JAVA_OPTIONS': 2" "$PS" && grep -q "max heap after GC 120 MB, max committed 512 MB" "$PS" \
    && ok "E.pilot summary logs the effective -Xmx (32G over the launcher's 1g) and heap after GC" \
    || bad "E.pilot heap lines" "$(grep -E '^(JVM heap|heap used)' "$PS")"
chk "E.pilot model + env record + mallet log" test -f "$RUN/04_topics/pilot/models/Topic6.pkl" -a -f "$RUN/04_topics/pilot/provenance.txt" -a -s "$RUN/04_topics/pilot/mallet_commands.log"
"$PY" - "$STUB_CALL_LOG" <<'EOF' && ok "E.pilot called LDA with K=6, n_iter=20, all 240 cells x 300 peaks, n_cpu=2" || bad "E.pilot LDA call"
import json, sys
c = [json.loads(l) for l in open(sys.argv[1]) if '"run_cgs_models_mallet"' in l][-1]
sys.exit(0 if (c["n_topics"], c["n_iter"], c["n_cells"], c["n_regions"], c["n_cpu"], c["random_state"], c["alpha"], c["eta"], c["alpha_by_topic"], c["eta_by_topic"]) == ([6], 20, 240, 300, 2, 555, 50.0, 0.1, True, False) else 1)
EOF
read -r -a GRID <<< "$(awk -F= '$1=="TOPIC_GRID" {gsub(/"/,"",$2); print $2}' "$B2_ENV")"
for i in "${!GRID[@]}"; do
    sb topics_array SLURM_JOB_ID=$((900100+i)) SLURM_ARRAY_JOB_ID=900100 SLURM_ARRAY_TASK_ID=$i
    rc=$?; K=${GRID[$i]}
    [[ $rc -eq 0 && -f "$RUN/04_topics/models/K$K/Topic$K.pkl" ]] && ok "E.array task $i -> K=$K" || bad "E.array task $i" "rc=$rc"
done
"$PY" - "$STUB_CALL_LOG" <<'EOF' && ok "E.array used n_iter 500 / alpha 50 by-topic / eta 0.1 not by-topic / seed 555 from build2.env" || bad "E.array LDA settings"
import json, sys
cs = [json.loads(l) for l in open(sys.argv[1]) if '"run_cgs_models_mallet"' in l][-3:]
sys.exit(0 if [c["n_topics"] for c in cs] == [[4], [6], [8]] and all((c["n_iter"], c["alpha"], c["alpha_by_topic"], c["eta"], c["eta_by_topic"], c["random_state"]) == (500, 50.0, True, 0.1, False, 555) for c in cs) else 1)
EOF
sb topics_array SLURM_JOB_ID=900199 SLURM_ARRAY_JOB_ID=900199 SLURM_ARRAY_TASK_ID=0
[[ $? -ne 0 ]] && grep -q "refusing to overwrite" "$(lastlog topics_array)" && ok "E.array refuses to overwrite an existing K dir" || bad "E.array overwrite refusal"
sb topics_array SLURM_JOB_ID=900198 SLURM_ARRAY_JOB_ID=900198 SLURM_ARRAY_TASK_ID=${#GRID[@]}
[[ $? -ne 0 ]] && grep -q "outside TOPIC_GRID" "$(lastlog topics_array)" && ok "E.array refuses an index outside the grid" || bad "E.array index check"
mkdir -p "$RUN/01_atac"; echo test-owned > "$G"
sb topics_pilot SLURM_JOB_ID=900004
[[ $? -ne 0 ]] && grep -q "GUARD" "$(lastlog topics_pilot)" && ok "E.sbatch refuses when the guard path exists" || bad "E.guard refusal"
mv "$G" "$RUN/01_atac/guard_test_moved_aside"          # test-owned file renamed, not deleted

nbin_before=$(grep -c '"binarize_topics"' "$STUB_CALL_LOG" 2>/dev/null || true)
sb topics_select SLURM_JOB_ID=900300 SLURM_CPUS_PER_TASK=1 SLURM_MEM_PER_NODE=32768; SRC_=$?
[[ $SRC_ -eq 0 ]] && ok "E.select exit 0" || bad "E.select exit 0" "rc=$SRC_ $(tail -5 "$(lastlog topics_select)")"
S="$RUN/04_topics/selection"
chk "E.select checkpoint marker" test "$(head -1 "$S/SELECTION_CHECKPOINT.txt" 2>/dev/null)" == "TOPIC SELECTION REPORTED"
grep -q "^evaluate_models proposed K: 6" "$S/report/selection_report.txt" && grep -q "(agrees)" "$S/report/selection_report.txt" \
    && ok "E.select: evaluate_models proposal (planted K=6) + agreeing re-computation" || bad "E.select proposal"
"$PY" - "$S/report/topic_metrics.tsv" <<'EOF' && ok "E.select table has the four metric curves (raw + rescaled) for every grid K" || bad "E.select metrics table"
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t")
need = [f"{m}_{s}" for m in ("Mimno_2011", "loglikelihood", "Cao_Juan_2009", "Arun_2010") for s in ("raw", "rescaled")]
sys.exit(0 if list(d["K"]) == [4, 6, 8] and all(c in d.columns for c in need) else 1)
EOF
chk "E.select curves figure written" test -s "$S/report/topic_metric_curves.png" -a -s "$S/report/topic_metric_curves.pdf"
for K in "${GRID[@]}"; do chk "E.select topic QC flags for K=$K" test -s "$S/topic_qc/K$K/topic_qc_flags.tsv" -a -s "$S/topic_qc/K$K/topic_celltype_composition.tsv"; done
nbin_after=$(grep -c '"binarize_topics"' "$STUB_CALL_LOG" 2>/dev/null || true)
[[ "$nbin_before" == "$nbin_after" && -z "$(find "$RUN" -name '*.bed' -print -quit)" && ! -e "$RUN/01_atac/region_sets" ]] \
    && ok "E.select did NOT binarise (no binarize_topics call, no BED, no region_sets)" || bad "E.select binarised something"

sb topics_binarize SLURM_JOB_ID=900400 SLURM_CPUS_PER_TASK=1 SLURM_MEM_PER_NODE=16384 TOPIC_EXCLUDE=none
[[ $? -ne 0 ]] && grep -q "TOPIC_K not set" "$(lastlog topics_binarize)" && ok "E.binarise refuses without TOPIC_K" || bad "E.binarise TOPIC_K check"
sb topics_binarize SLURM_JOB_ID=900401 SLURM_CPUS_PER_TASK=1 SLURM_MEM_PER_NODE=16384 TOPIC_K=6
[[ $? -ne 0 ]] && grep -q "TOPIC_EXCLUDE not set" "$(lastlog topics_binarize)" && ok "E.binarise refuses without an explicit TOPIC_EXCLUDE" || bad "E.binarise TOPIC_EXCLUDE check"
sb topics_binarize SLURM_JOB_ID=900402 SLURM_CPUS_PER_TASK=1 SLURM_MEM_PER_NODE=16384 TOPIC_K=7 TOPIC_EXCLUDE=none
[[ $? -ne 0 ]] && grep -q "not in TOPIC_GRID" "$(lastlog topics_binarize)" && ok "E.binarise refuses K outside the grid" || bad "E.binarise grid check"
sb topics_binarize SLURM_JOB_ID=900403 SLURM_CPUS_PER_TASK=1 SLURM_MEM_PER_NODE=16384 TOPIC_K=6 TOPIC_EXCLUDE=2:5; BRC=$?
[[ $BRC -eq 0 ]] && ok "E.binarise exit 0 (K=6, exclude 2:5)" || bad "E.binarise exit 0" "rc=$BRC $(tail -8 "$(lastlog topics_binarize)")"
FAM="$RUN/01_atac/region_sets/$(awk -F= '$1=="TOPIC_FAMILY" {print $2}' "$B2_ENV" | awk '{print $1}')"
B="$RUN/04_topics/binarize"
chk "E.binarise family folder = Topic1/3/4/6.bed exactly" test "$(cd "$FAM" 2>/dev/null && ls -1A | LC_ALL=C sort | tr '\n' ' ')" == "Topic1.bed Topic3.bed Topic4.bed Topic6.bed "
chk "E.binarise expected_beds.txt == folder listing (G6 interface)" test "$(cat "$B/expected_beds.txt" 2>/dev/null)" == "$(cd "$FAM" 2>/dev/null && ls -1A | LC_ALL=C sort)"
chk "E.binarise SHA256SUMS verifies" bash -c 'cd "$1" && shasum -a 256 -c "$2" >/dev/null' _ "$FAM" "$B/SHA256SUMS"
chk "E.binarise decision recorded" grep -q "^TOPIC_EXCLUDE=2:5" "$B/decision.txt"
chk "E.binarise wrote nothing but BEDs into the family folder" test -z "$(cd "$FAM" && ls -1A | grep -v '\.bed$')"
sb topics_binarize SLURM_JOB_ID=900404 SLURM_CPUS_PER_TASK=1 SLURM_MEM_PER_NODE=16384 TOPIC_K=6 TOPIC_EXCLUDE=none
[[ $? -ne 0 ]] && grep -q "exists; refusing" "$(lastlog topics_binarize)" && ok "E.binarise refuses when the family folder exists" || bad "E.binarise rerun refusal"
chk "E.guard path absent after all jobs" test ! -e "$G"
chk "E.no cistopic_obj*.pkl anywhere in RUN_DIR" test -z "$(find "$RUN" -name 'cistopic_obj*.pkl' -print -quit)"

echo "=== [W] nothing written under B2_CODE ==="
hash_tree "$C" > "$T/code_tree_after.sha256"
if diff -q "$T/code_tree_before.sha256" "$T/code_tree_after.sha256" >/dev/null; then
    ok "W.code copy byte-identical before/after all tests ($(wc -l < "$T/code_tree_after.sha256" | tr -d ' ') files)"
else bad "W.code tree changed" "$(diff "$T/code_tree_before.sha256" "$T/code_tree_after.sha256" | head -5)"; fi

echo "==================================================================="
echo "driver checks: $NPASS passed, ${#FAILS[@]} failed   (unit/cli detail: $T/unit.log, $T/cli.log)"
for f in "${FAILS[@]+"${FAILS[@]}"}"; do echo "  FAILED: $f"; done
[[ ${#FAILS[@]} -eq 0 ]]
