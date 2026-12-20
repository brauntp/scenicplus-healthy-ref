#!/usr/bin/env bash
# Every b2_* function an AML job calls must be DEFINED in build2_lib.sh.
#
# This exists because b2_clean_env was defined inside aml_build_db.sbatch and
# then called from aml_db_rankings.sbatch, where it did not exist: shell does
# not inherit functions across scripts. The job died five seconds in, on the
# cluster, after a day of other fixes. Nothing caught it because the rankings
# test exercised a refusal that fires BEFORE the call, so the line never ran.
# A static check costs nothing and covers the whole class.
set -uo pipefail
SRC="$(cd "$(dirname "$0")/.." && pwd)"
LIB="$SRC/slurm/build2_lib.sh"
fail=0
defined=$(grep -oE "^[a-z0-9_]+\(\)" "$LIB" | tr -d '()' | sort -u)
for f in "$SRC"/slurm/aml_*.sbatch; do
    # calls: a b2_* word at the start of a line or after && / || / ( etc,
    # excluding the script's own definitions and comments
    called=$(grep -vE "^\s*#" "$f" | grep -oE "\bb2_[a-z0-9_]+\b" | sort -u)
    selfdef=$(grep -oE "^b2_[a-z0-9_]+\(\)" "$f" | tr -d '()' | sort -u)
    for c in $called; do
        grep -qx "$c" <<< "$defined" && continue
        grep -qx "$c" <<< "$selfdef" && continue
        echo "FAIL  $(basename "$f") calls $c, which build2_lib.sh does not define"
        fail=1
    done
done
[[ $fail -eq 0 ]] && echo "PASS  every b2_* call in the AML jobs resolves to build2_lib.sh"
exit $fail
