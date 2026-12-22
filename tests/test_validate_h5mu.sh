#!/usr/bin/env bash
# =============================================================================
# tests/test_validate_h5mu.sh -- the streaming validator, against the one it replaced
# =============================================================================
#   tests/test_validate_h5mu.sh <new run dir> <PYTHON BINARY>
#
# 03_pipeline/validate_h5mu.py stopped reading the whole MuData on 2026-12-22
# (the AML object is 83 GB; the dry run was OOM-killed at 96 GB, jobs 11812750
# and 11812751, and run_pipeline.sh runs the validator before EVERY stage).
#
# The claim that has to hold is that NOTHING it decides changed. So the previous
# implementation is kept verbatim at tests/assets/validate_h5mu_pre_streaming.py
# and run here over the same fixtures: for every case, both must give the same
# exit code, the same RESULT line and the same list of failed checks.
#
# Then: that chunking cannot miss a value at a block boundary, that peak memory
# no longer grows with the file, and that no full read crept back in.
# Refuses if <run dir> exists.
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_validate_h5mu.sh <new run dir> <PYTHON BINARY>}"
PY="${2:?PYTHON BINARY}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
[[ -x "$PY" ]] || { echo "refusing: python '$PY' not executable"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$RUN"; RUN="$(cd "$RUN" && pwd)"
NEW="$SRC/03_pipeline/validate_h5mu.py"
OLD="$SRC/tests/assets/validate_h5mu_pre_streaming.py"
FX="$SRC/tests/fixtures_validate_h5mu.py"
N_PASS=0; N_FAIL=0
ok()  { echo "PASS  $*"; N_PASS=$((N_PASS+1)); }
bad() { echo "FAIL  $*"; N_FAIL=$((N_FAIL+1)); }
[[ -f "$OLD" ]] || { echo "refusing: the pre-streaming implementation is missing: $OLD"; exit 2; }

# verdict = exit code + the WHOLE report, colour stripped. Comparing only the
# RESULT line let two mutants through: warnings and the printed names are part of
# what this tool is for, so they are part of the contract. What IS filtered is the
# library chatter the old reader emits (mudata's own deprecation and duplicate-name
# warnings and their echoed source lines) -- the new one does not call mudata, so
# those lines are not report content and cannot be compared.
verdict() {
    local out rc
    out="$("$@" 2>&1)"; rc=$?
    printf 'exit=%s\n' "$rc"
    printf '%s\n' "$out" | sed 's/\x1b\[[0-9;]*m//g' | grep -vE "FutureWarning|DeprecationWarning|UserWarning|warnings\\.warn|^\\s+(self|utils)\\.|^\\s*$"
}

echo "== fixtures =="
CASES="$("$PY" "$FX" make --root "$RUN/fx" --big 2>/dev/null | tail -1)"
[[ -n "$CASES" ]] || { echo "fixture build failed"; exit 2; }
echo "built: $(echo "$CASES" | wc -w) cases"

echo "== every verdict identical to the implementation this replaced =="
for c in $CASES; do
    F="$RUN/fx/$c.h5mu"
    verdict "$PY" "$OLD" "$F" > "$RUN/old_$c.txt"
    verdict "$PY" "$NEW" "$F" > "$RUN/new_$c.txt"
    if diff -q "$RUN/old_$c.txt" "$RUN/new_$c.txt" >/dev/null; then
        ok "$c ($(head -1 "$RUN/new_$c.txt"), $(grep -c '^  - ' "$RUN/new_$c.txt") failed check(s), report identical)"
    else
        bad "$c -- verdicts differ"; diff "$RUN/old_$c.txt" "$RUN/new_$c.txt" | head -8
    fi
done

echo "== a non-finite value is found whatever the block size =="
for c in nan_rna_sparse nan_rna_dense inf_atac_last; do
    for n in 1 2 3 7 1000000; do
        verdict "$PY" "$NEW" "$RUN/fx/$c.h5mu" --x-chunk-elems "$n" > "$RUN/chunk_${c}_$n.txt"
        if diff -q "$RUN/new_$c.txt" "$RUN/chunk_${c}_$n.txt" >/dev/null; then
            ok "$c at chunk $n"
        else
            bad "$c at chunk $n -- verdict changed with the block size"; diff "$RUN/new_$c.txt" "$RUN/chunk_${c}_$n.txt" | head -6
        fi
    done
done

echo "== peak memory no longer grows with the file =="
cat > "$RUN/peak.py" <<'PYEOF'
import resource, subprocess, sys
subprocess.run(sys.argv[1:], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss // 1024)
PYEOF
mb() { "$PY" "$RUN/peak.py" "$@"; }
O_S=$(mb "$PY" "$OLD" "$RUN/fx/small_x.h5mu")
O_L=$(mb "$PY" "$OLD" "$RUN/fx/large_x.h5mu")
N_S=$(mb "$PY" "$NEW" "$RUN/fx/small_x.h5mu" --x-chunk-elems 100000)
N_L=$(mb "$PY" "$NEW" "$RUN/fx/large_x.h5mu" --x-chunk-elems 100000)
echo "peak RSS MB: old $O_S -> $O_L   new $N_S -> $N_L   (X grows 100x)"
(( O_L - O_S > 50 )) && ok "the old implementation grew by $((O_L - O_S)) MB (the defect)" \
    || bad "the old implementation grew by only $((O_L - O_S)) MB -- fixture too small to prove anything"
(( N_L - N_S < 25 )) && ok "the streaming one grew by $((N_L - N_S)) MB" \
    || bad "the streaming one grew by $((N_L - N_S)) MB -- it is still reading X whole"
(( N_L < O_L )) && ok "streaming peaks lower on the large file ($N_L MB vs $O_L MB)" \
    || bad "streaming peaks no lower ($N_L MB vs $O_L MB)"

echo "== no full read crept back in =="
# Parsed, not grepped: the file EXPLAINS the read it removed, so a text search
# matches its own comment. The question is whether the CODE calls it.
cat > "$RUN/reads_whole.py" <<'INNER_PY'
import ast, sys
t = ast.parse(open(sys.argv[1]).read())
calls = any(isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
            and n.func.attr in ("read", "read_h5mu")
            and isinstance(n.func.value, ast.Name) and n.func.value.id == "mudata"
            for n in ast.walk(t))
imports = any((isinstance(n, ast.Import) and any(a.name.split(".")[0] == "mudata" for a in n.names))
              or (isinstance(n, ast.ImportFrom) and (n.module or "").split(".")[0] == "mudata")
              for n in ast.walk(t))
print("calls=%s imports=%s" % (calls, imports))
INNER_PY
NEW_USE="$("$PY" "$RUN/reads_whole.py" "$NEW")"
OLD_USE="$("$PY" "$RUN/reads_whole.py" "$OLD")"
[[ "$NEW_USE" == "calls=False imports=False" ]] && ok "validate_h5mu.py neither imports mudata nor calls its read ($NEW_USE)" || bad "validate_h5mu.py reads through mudata again ($NEW_USE)"
[[ "$OLD_USE" == "calls=True imports=True" ]] && ok "the kept copy is the pre-streaming one, which did ($OLD_USE)" || bad "tests/assets copy is not the pre-streaming implementation ($OLD_USE)"

echo "== result: $N_PASS passed, $N_FAIL failed"
[[ "$N_FAIL" == 0 ]]
