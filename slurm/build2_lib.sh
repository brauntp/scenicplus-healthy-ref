#!/usr/bin/env bash
# =============================================================================
# slurm/build2_lib.sh -- shared preamble for every SCENIC+ build-2 job (S8, S9)
# =============================================================================
# A submitted batch script runs as a COPY in the SLURM spool directory, so it
# cannot find the repo from BASH_SOURCE. Every build-2 sbatch therefore starts:
#
#     B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
#     source "$B2_CODE/slurm/build2_lib.sh" || exit 1
#     b2_init <step-name>
#
# and is submitted FROM RUN_DIR (so '#SBATCH --output=jobs/...' lands in RUN_DIR/jobs):
#
#     cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2
#     sbatch /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/<job>.sbatch
#
# B2_ENV (default $B2_CODE/config/build2.env) exists so the local fixture tests
# can point the same scripts at fixture paths; on ARC it is never set.
# Functions: b2_init, b2_die, b2_sha256_check, b2_fresh_dir, b2_activate,
#            b2_env_record, b2_repo_clean, b2_require_gate, b2_finish.
# =============================================================================

b2_die() { echo "ERROR [${B2_STEP:-build2}]: $*" >&2; exit 1; }
b2_log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${B2_STEP:-build2}] $*"; }

b2_init() {
    B2_STEP="${1:?b2_init needs a step name}"
    export PYTHONDONTWRITEBYTECODE=1          # no __pycache__ in the clone (b2_repo_clean)
    : "${B2_CODE:?B2_CODE unset}"
    B2_ENV="${B2_ENV:-$B2_CODE/config/build2.env}"
    [[ -f "$B2_ENV" ]] || b2_die "config not found: $B2_ENV"
    set -a
    # shellcheck disable=SC1090
    source "$B2_ENV" || b2_die "cannot source $B2_ENV"
    set +a
    [[ "$B2_CODE" == "$B2_CODE_EXPECTED" ]] || \
        b2_die "B2_CODE=$B2_CODE but $B2_ENV expects $B2_CODE_EXPECTED -- code and config disagree"
    [[ -d "$RUN_DIR" ]] || b2_die "RUN_DIR does not exist: $RUN_DIR (create it first; jobs never create it)"
    local here run
    here="$(pwd -P)"; run="$(cd "$RUN_DIR" && pwd -P)"
    [[ "$here" == "$run" ]] || b2_die "submit from RUN_DIR: cwd is $here, RUN_DIR is $run (logs and outputs would go astray)"
    [[ -d "$RUN_DIR/jobs" ]] || b2_die "$RUN_DIR/jobs missing -- SLURM discards logs without it"
    B2_COMMIT="$(git -C "$B2_CODE" rev-parse HEAD 2>/dev/null || echo unknown)"
    B2_BRANCH="$(git -C "$B2_CODE" rev-parse --abbrev-ref HEAD 2>/dev/null || echo unknown)"
    b2_repo_clean start
    echo "==============================================================="
    echo "step      : $B2_STEP"
    echo "job       : ${SLURM_JOB_NAME:-local} (${SLURM_JOB_ID:-nojob})  node: $(hostname)"
    echo "partition : ${SLURM_JOB_PARTITION:-none}  cpus: ${SLURM_CPUS_PER_TASK:-unset}  mem: ${SLURM_MEM_PER_NODE:-unset} MB"
    echo "code      : $B2_CODE  ($B2_BRANCH @ $B2_COMMIT)"
    echo "config    : $B2_ENV  (sha256 $(sha256sum "$B2_ENV" 2>/dev/null | cut -c1-16 || shasum -a 256 "$B2_ENV" | cut -c1-16))"
    echo "RUN_DIR   : $RUN_DIR"
    echo "started   : $(date -Is 2>/dev/null || date)"
    echo "==============================================================="
}

# b2_sha256_check <path> <expected sha256> -- before ANY read of the file
b2_sha256_check() {
    local p="$1" want="$2" got
    [[ -f "$p" ]] || b2_die "missing input: $p"
    [[ "$want" =~ ^[0-9a-f]{64}$ ]] || b2_die "bad pin for $p: '$want'"
    if command -v sha256sum >/dev/null 2>&1; then got="$(sha256sum "$p" | cut -d' ' -f1)"
    else got="$(shasum -a 256 "$p" | cut -d' ' -f1)"; fi
    [[ "$got" == "$want" ]] || b2_die "sha256 MISMATCH $p: got $got, pinned $want"
    echo "sha256 OK  ${got:0:16}  $p"
}

# b2_fresh_dir <dir> -- create an output directory that must not exist yet (never overwrite)
b2_fresh_dir() {
    local d="$1"
    [[ -e "$d" ]] && b2_die "output exists, refusing to overwrite: $d (move it aside yourself if a re-run is intended)"
    mkdir -p "$(dirname "$d")" && mkdir "$d" || b2_die "cannot create $d"
    echo "output    : $d (new)"
}

# b2_activate <env full path> -- conda env by FULL PATH only (S8)
# --export=ALL carries the submitting shell's PATH and LD_LIBRARY_PATH into the
# job. A spack python ahead of conda makes b2_activate refuse; conda env libs
# left on LD_LIBRARY_PATH (activate.d hooks prepend, nothing restores on
# deactivate) can shadow the libraries of whichever env we then activate. Both
# have happened. Make the job independent of where it was submitted from: drop
# inherited conda-env library paths, and put the env we are about to use first.
b2_clean_env() {   # $1 = env prefix to put first
    local keep=""
    IFS=: read -ra _p <<< "${LD_LIBRARY_PATH:-}"
    for d in ${_p[@]+"${_p[@]}"}; do
        case "$d" in */miniconda3/envs/*) ;; "") ;; *) keep="${keep:+$keep:}$d" ;; esac
    done
    export LD_LIBRARY_PATH="$keep"
    export PATH="$1/bin:$PATH"
}

b2_activate() {
    local envp="$1"
    [[ "$envp" == /* ]] || b2_die "env must be a full path, got '$envp'"
    [[ -x "$envp/bin/python" ]] || b2_die "no python in $envp"
    if [[ -f "$CONDA_BASE/etc/profile.d/conda.sh" ]]; then
        # shellcheck disable=SC1091
        source "$CONDA_BASE/etc/profile.d/conda.sh"
        conda activate "$envp" || b2_die "conda activate $envp failed"
    else
        b2_die "no conda hook at $CONDA_BASE/etc/profile.d/conda.sh"
    fi
    [[ "$(command -v python)" == "$envp/bin/python" ]] || b2_die "python resolves to $(command -v python), not $envp/bin/python"
    case ":${LD_LIBRARY_PATH:-}:" in *":$envp/lib:"*) ;; *) export LD_LIBRARY_PATH="$envp/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}";; esac
    echo "env       : $envp ($(python --version 2>&1))"
}

# b2_env_record <out dir> -- conda list --explicit + pip freeze of the ACTIVE env (S8)
b2_env_record() {
    local d="$1"
    conda list --explicit > "$d/conda_list_explicit.txt" 2>&1 || echo "WARNING: conda list --explicit failed" >&2
    python -m pip freeze > "$d/pip_freeze.txt" 2>&1 || echo "WARNING: pip freeze failed" >&2
    { echo "step=$B2_STEP"; echo "job=${SLURM_JOB_ID:-nojob}"; echo "node=$(hostname)";
      echo "code=$B2_CODE"; echo "branch=$B2_BRANCH"; echo "commit=$B2_COMMIT";
      echo "config=$B2_ENV"; echo "env=${CONDA_PREFIX:-}"; echo "python=$(command -v python)";
      echo "date=$(date -Is 2>/dev/null || date)"; } > "$d/provenance.txt"
}

# b2_repo_clean <label> -- no job may write into the repo (S9)
b2_repo_clean() {
    [[ -d "$B2_CODE/.git" ]] || { echo "repo check: $B2_CODE is not a git clone (fixture?) -- skipped"; return 0; }
    local dirty
    dirty="$(git -C "$B2_CODE" status --porcelain --untracked-files=all --ignored 2>/dev/null)"   # ignored files count: an h5ad written into the clone is .gitignored
    [[ -z "$dirty" ]] || b2_die "repo $B2_CODE is not clean at $1:"$'\n'"$dirty"
}

# b2_require_gate <file> <expected first line> -- refuse to run before an earlier gate passed
b2_require_gate() {
    local f="$1" want="$2" got
    [[ -f "$f" ]] || b2_die "gate marker missing: $f (expected '$want' -- run that gate first)"
    got="$(head -1 "$f")"
    [[ "$got" == "$want" ]] || b2_die "gate not passed: $f says '$got', need '$want' -- back to Ted"
    echo "gate      : $want ($f)"
}

# b2_finish <rc> -- final repo check and exit
b2_finish() {
    local rc="${1:-0}"
    b2_repo_clean end
    echo "finished  : $(date -Is 2>/dev/null || date)  exit $rc"
    exit "$rc"
}
