#!/usr/bin/env bash
# =============================================================================
# tests/test_core.sh -- fixture tests for build-2 changes 1-4, 6, 7, 9, 10
# =============================================================================
#   tests/test_core.sh <new run dir> <pairing env prefix> <main env prefix> [<build-1 aggregate_atac_sparse.py>]
#
# Copies this repo into <run dir>/code, writes a synthetic fixture (tests/fixtures_core.py),
# and runs the REAL sbatch scripts with bash (no SLURM) from a fixture RUN_DIR, with a stub
# conda hook that activates envs by full path. Refuses if <run dir> exists; deletes nothing.
# The optional build-1 script enables the pairing-equivalence test (build-1 code vs build-2
# code on the same inputs must give bit-identical metacells).
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_core.sh <new run dir> <pairing env> <main env> [build-1 aggregate script]}"
PENV="${2:?pairing env prefix}"; MENV="${3:?main env prefix}"; B1="${4:-}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
PYP="$PENV/bin/python"; PYM="$MENV/bin/python"
mkdir -p "$RUN"
cp -Rp "$SRC" "$RUN/code"
CODE="$RUN/code"
LOG="$RUN/test_core.log"
N_PASS=0; N_FAIL=0
ok()   { echo "PASS  $*" | tee -a "$LOG"; N_PASS=$((N_PASS + 1)); }
bad()  { echo "FAIL  $*" | tee -a "$LOG"; N_FAIL=$((N_FAIL + 1)); }
expect() {  # expect <want rc> <name> <cmd...>
    local want="$1" name="$2"; shift 2
    "$@" > "$RUN/out_$name.txt" 2>&1; local rc=$?
    if [[ "$rc" == "$want" ]]; then ok "$name (exit $rc)"; else bad "$name (exit $rc, wanted $want; see out_$name.txt)"; tail -5 "$RUN/out_$name.txt"; fi
}
expect_nz() {  # expect_nz <name> <grep pattern> <cmd...> : nonzero exit AND message
    local name="$1" pat="$2"; shift 2
    "$@" > "$RUN/out_$name.txt" 2>&1; local rc=$?
    if [[ "$rc" != 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt"; then ok "$name (exit $rc, '$pat')"
    else bad "$name (exit $rc; pattern '$pat' $(grep -c -- "$pat" "$RUN/out_$name.txt") hits)"; tail -5 "$RUN/out_$name.txt"; fi
}
manifest() { ( cd "$CODE" && find . -type f -print0 | sort -z | xargs -0 shasum -a 256 ); }
manifest > "$RUN/code_manifest_before.txt"

echo "== static checks" | tee -a "$LOG"
MINE_SH=(slurm/build2_lib.sh slurm/pairing.sbatch slurm/qc_paired.sbatch slurm/region_sets.sbatch
         slurm/scenicplus.sbatch slurm/browser_tracks.sbatch slurm/celltype_rho.sbatch slurm/size_cistarget.sbatch
         03_pipeline/make_config.sh config/build2.env tests/test_core.sh)
MINE_PY=(02_pair/aggregate_atac_sparse.py 01_cistopic/choose_dar_threshold.py 01_cistopic/region_sets_from_metacells.py
         05_report/export_peak_gene_links.py 03_pipeline/check_g6.py 03_pipeline/annotation_symbol_overlap.py
         tests/fixtures_core.py tests/check_core_outputs.py)
for f in "${MINE_SH[@]}"; do expect 0 "bash_n_$(basename "$f")" bash -n "$CODE/$f"; done
# pyflakes: no NEW message relative to the build-1 file (build 1 carries a few f-strings without
# placeholders and one unused local; those are reported, not failed). Needs the build-1 tree (arg 4).
B1ROOT=""; [[ -n "$B1" ]] && B1ROOT="$(cd "$(dirname "$B1")/.." && pwd)"
pyflakes_new() {  # pyflakes_new <relative path>
    local cur old
    cur="$("$PYP" -m pyflakes "$CODE/$1" 2>&1 | sed -E 's/^[^:]+:[0-9]+:[0-9]+:? //' | sort)"
    old=""
    [[ -n "$B1ROOT" && -f "$B1ROOT/$1" ]] && old="$("$PYP" -m pyflakes "$B1ROOT/$1" 2>&1 | sed -E 's/^[^:]+:[0-9]+:[0-9]+:? //' | sort)"
    echo "build-2 messages:"; echo "$cur"; echo "build-1 messages:"; echo "$old"
    [[ -z "$(comm -23 <(echo "$cur" | sed '/^$/d') <(echo "$old" | sed '/^$/d'))" ]]
}
for f in "${MINE_PY[@]}"; do expect 0 "pyflakes_no_new_$(basename "$f")" pyflakes_new "$f"; done
expect 0 placeholders_none bash -c "! grep -nE '<[A-Z][A-Z0-9_]{2,}>' $CODE/slurm/*.sbatch $CODE/config/build2.env $CODE/slurm/build2_lib.sh"
cat > "$RUN/write_audit.py" <<'PY'
# no output token (redirect, tee, mkdir, cp/mv target, --out*, --diagnostics, --membership-dir,
# --summary-out, b2_fresh_dir) may be followed by a $B2_CODE path on the same logical line
import re, sys
toks = re.compile(r"(>>?|\btee\b|\bmkdir\b|\bcp\b|\bmv\b|--out(?:-dir|-prefix)?\b|--diagnostics\b|"
                  r"--membership-dir\b|--summary-out\b|\bb2_fresh_dir\b|--dump-stats\b)")
bad = 0
for f in sys.argv[1:]:
    logical = re.sub(r"\\\n", " ", open(f).read())
    for n, line in enumerate(logical.splitlines(), 1):
        if line.lstrip().startswith("#"):
            continue
        for m in toks.finditer(line):
            nxt = line[m.end():].split("|")[0].split(";")[0].split("&&")[0]
            first = nxt.split()[0] if nxt.split() else ""
            if "B2_CODE" in first:
                print(f"{f}:{n}: {line.strip()[:160]}"); bad += 1
sys.exit(1 if bad else 0)
PY
expect 0 no_writes_into_code "$PYP" "$RUN/write_audit.py" "$CODE/slurm/pairing.sbatch" "$CODE/slurm/qc_paired.sbatch" \
    "$CODE/slurm/region_sets.sbatch" "$CODE/slurm/scenicplus.sbatch" "$CODE/03_pipeline/make_config.sh"
expect 0 every_sbatch_has_partition_and_exclude bash -c "for f in $CODE/slurm/*.sbatch; do grep -qx '#SBATCH --partition=batch' \$f && grep -qx '#SBATCH --exclude=cnode-07-\\[5-29\\],cnode-08-\\[1-35\\]' \$f || { echo \$f; exit 1; }; done"
# --flag audit: every --flag passed to a python script in my sbatch files appears in that script's --help
cat > "$RUN/flag_audit.py" <<'PY'
import re, subprocess, sys
code, py = sys.argv[1], sys.argv[2]
calls = {"slurm/pairing.sbatch": ["02_pair/aggregate_atac_sparse.py", "03_pipeline/validate_h5mu.py"],
         "slurm/qc_paired.sbatch": ["03_pipeline/peek_h5mu.py", "02_pair/qc_paired.py",
                                    "03_pipeline/annotation_symbol_overlap.py"],
         "slurm/region_sets.sbatch": ["01_cistopic/region_sets_from_metacells.py", "01_cistopic/choose_dar_threshold.py"],
         "slurm/scenicplus.sbatch": ["03_pipeline/check_g6.py", "05_report/export_peak_gene_links.py"]}
shell_ok = {"--cpus-per-task", "--mem", "--time", "--partition", "--exclude", "--output", "--error", "--job-name",
            "--nodes", "--ntasks", "--units", "--format", "--porcelain", "--untracked-files", "--ignored", "--version",
            "--explicit", "--config", "--cores", "--target", "--dry-run", "--out", "--help", "--abbrev-ref"}
bad = 0
for sb, scripts in calls.items():
    text = "\n".join(re.sub(r"\s#\s.*$", "", l) for l in open(f"{code}/{sb}") if not l.lstrip().startswith("#"))
    used = set(re.findall(r"(?<![\w-])(--[a-z][a-z0-9-]+)", text))
    helps = ""
    for s in scripts:
        helps += subprocess.run([py, f"{code}/{s}", "--help"], capture_output=True, text=True).stdout
    helps += subprocess.run(["bash", f"{code}/03_pipeline/make_config.sh", "--help"], capture_output=True, text=True).stdout
    known = set(re.findall(r"(--[a-z][a-z0-9-]+)", helps)) | shell_ok
    miss = sorted(used - known)
    print(sb, "flags used:", len(used), "unknown:", miss)
    bad += len(miss)
sys.exit(1 if bad else 0)
PY
expect 0 flag_audit "$PYP" "$RUN/flag_audit.py" "$CODE" "$PYP"

echo "== fixture" | tee -a "$LOG"
STUB="$RUN/conda_stub"; mkdir -p "$STUB/etc/profile.d"
cat > "$STUB/etc/profile.d/conda.sh" <<'SH'
# stub conda hook for the fixture tests: activate by FULL PATH only, like ARC
conda() {
    case "$1" in
        activate) [[ -x "$2/bin/python" ]] || return 1
                  export CONDA_PREFIX="$2" CONDA_DEFAULT_ENV="$2" PATH="$2/bin:$PATH" ;;
        list)     echo "# stub 'conda list --explicit' for ${CONDA_PREFIX:-none}" ;;
        *)        echo "stub conda: unsupported $*" >&2; return 1 ;;
    esac
}
SH
expect 0 fixture_build "$PYP" "$CODE/tests/fixtures_core.py" "$RUN/fx" "$CODE" "$STUB" "$PENV" "$MENV"
ENV1="$RUN/fx/build2.fixture.env"; ENV2="$RUN/fx/build2.fixture_topn20.env"
set -a; source "$ENV1"; set +a
D="$RUN/fx/data"
AG="$CODE/02_pair/aggregate_atac_sparse.py"
COMMON=(--latent-key X_glue --group-key predicted_CellType_Broad --cells-per-metacell 10 --oversample 2
        --min-metacells-per-group 30 --min-cells-per-group 50 --seed 666)
B2ARGS=(--rna "$D/rna.h5ad" --atac "$D/atac.h5ad" --rna-latent-h5ad "$D/rna_glue.h5ad" --atac-latent-h5ad "$D/atac_glue.h5ad"
        --obs-tsv "$D/v2_atac_transfer.tsv.gz" --obs-tsv-id-col cell --obs-tsv-exact
        --group-key-atac glue_predicted_CellType_Broad --rna-qc-key mapping_error_QC --rna-qc-pass Pass
        --donor-key-rna Donor_SampleID --donor-key-atac Sample "${COMMON[@]}")

echo "== aggregate_atac_sparse.py (S1, S2, S3/G4, S4)" | tee -a "$LOG"
expect 0 g4_dryrun_pass "$PYP" "$AG" "${B2ARGS[@]}" --expect-groups 3 --expect-metacells 140 --dry-run --out "$RUN/x.h5mu"
grep -q "^GATE G4 PASS" "$RUN/out_g4_dryrun_pass.txt" && ok g4_pass_line || bad g4_pass_line
expect 3 g4_dryrun_wrong_count "$PYP" "$AG" "${B2ARGS[@]}" --expect-groups 3 --expect-metacells 141 --dry-run --out "$RUN/x.h5mu"
expect_nz pin_mismatch "sha256 MISMATCH" "$PYP" "$AG" "${B2ARGS[@]}" --pin "$D/rna.h5ad=$(printf '0%.0s' {1..64})" --dry-run --out "$RUN/x.h5mu"
expect_nz require_pins_unpinned "unpinned input" "$PYP" "$AG" "${B2ARGS[@]}" --pin "$D/rna.h5ad=$RNA_H5AD_SHA256" --require-pins --dry-run --out "$RUN/x.h5mu"
expect_nz stray_pin "not inputs of this run" "$PYP" "$AG" "${B2ARGS[@]}" --pin "$D/agreement.tsv=$GRANJA_AGREEMENT_SHA256" --dry-run --out "$RUN/x.h5mu"
B2_FAIL=("${B2ARGS[@]}"); B2_FAIL[1]="$D/rna_failcell_labelled.h5ad"
expect_nz qc_fail_cell_labelled "carry a 'predicted_CellType_Broad' label" "$PYP" "$AG" "${B2_FAIL[@]}" --dry-run --out "$RUN/x.h5mu"
B2_LAT=("${B2ARGS[@]}"); B2_LAT[5]="$D/rna_glue_missing1.h5ad"
expect_nz latent_name_mismatch "not the same cells" "$PYP" "$AG" "${B2_LAT[@]}" --dry-run --out "$RUN/x.h5mu"
B2_V2=("${B2ARGS[@]}"); B2_V2[9]="$D/v2_extra_row.tsv.gz"
expect_nz labels_not_exact "not keyed by exactly the ATAC cells" "$PYP" "$AG" "${B2_V2[@]}" --dry-run --out "$RUN/x.h5mu"

echo "== slurm/pairing.sbatch via bash, from RUN_DIR (fixture env)" | tee -a "$LOG"
mkdir -p "$RUN_DIR/jobs"
JOB() { ( cd "$1" && B2_CODE="$CODE" B2_ENV="$2" bash "${@:3}" ); }
expect_nz pairing_refuses_without_g1 "gate marker missing" JOB "$RUN_DIR" "$ENV1" "$CODE/slurm/pairing.sbatch" dry-run
mkdir -p "$RUN_DIR/00_env_check"; echo "G1 PASS" > "$RUN_DIR/00_env_check/G1_RESULT.txt"
expect_nz pairing_refuses_wrong_cwd "submit from RUN_DIR" JOB "$RUN" "$ENV1" "$CODE/slurm/pairing.sbatch" dry-run
expect 0 pairing_sbatch_dryrun JOB "$RUN_DIR" "$ENV1" "$CODE/slurm/pairing.sbatch" dry-run
expect_nz pairing_dryrun_no_overwrite "refusing to overwrite" JOB "$RUN_DIR" "$ENV1" "$CODE/slurm/pairing.sbatch" dry-run
expect 0 pairing_sbatch_run JOB "$RUN_DIR" "$ENV1" "$CODE/slurm/pairing.sbatch" run
for f in ACC_GEX.h5mu membership_rna.tsv.gz membership_atac.tsv.gz metacell_donor_composition_rna.tsv \
         metacell_donor_composition_atac.tsv pairing_diagnostics.csv pairing_diagnostics.json provenance.txt pip_freeze.txt; do
    [[ -s "$RUN_DIR/02_pairing/$f" ]] && ok "pairing_output_$f" || bad "pairing_output_$f missing"
done
expect 0 pairing_outputs_independent "$PYP" "$CODE/tests/check_core_outputs.py" outputs "$RUN_DIR/02_pairing" \
    "$RUN_DIR/02_pairing/ACC_GEX.h5mu" "$D/rna.h5ad" "$D/atac.h5ad" 10 140
expect_nz pairing_run_no_overwrite "refusing to overwrite" JOB "$RUN_DIR" "$ENV1" "$CODE/slurm/pairing.sbatch" run
expect 0 selfcheck_catches_perturbation "$PYP" "$CODE/tests/check_core_outputs.py" perturb "$AG" "${B2ARGS[@]}" \
    --out "$RUN/perturbed/ACC_GEX.h5mu" --membership-dir "$RUN/perturbed" --diagnostics "$RUN/perturbed/diag"

if [[ -n "$B1" ]]; then
    echo "== build-1 equivalence (same pairing, same numbers)" | tee -a "$LOG"
    B1IN=(--rna "$D/rna_with_glue.h5ad" --atac "$D/atac_with_glue_labels.h5ad" "${COMMON[@]}")
    expect 0 build1_script_run "$PYP" "$B1" "${B1IN[@]}" --out "$RUN/eq/b1.h5mu"
    expect 0 build2_script_build1_flags "$PYP" "$AG" "${B1IN[@]}" --out "$RUN/eq/b2_b1flags.h5mu"
    expect 0 equal_b1_vs_b2code "$PYP" "$CODE/tests/check_core_outputs.py" equal "$RUN/eq/b1.h5mu" "$RUN/eq/b2_b1flags.h5mu"
    expect 0 equal_b1_vs_b2inputs "$PYP" "$CODE/tests/check_core_outputs.py" equal "$RUN/eq/b1.h5mu" "$RUN_DIR/02_pairing/ACC_GEX.h5mu"
fi

echo "== slurm/region_sets.sbatch (S6a)" | tee -a "$LOG"
expect 4 region_sets_refuses_short_groups JOB "$RUN_DIR" "$ENV1" "$CODE/slurm/region_sets.sbatch"
[[ ! -e "$RUN_DIR/01_atac/region_sets/DARs_cell_type" ]] && ok dar_nothing_written_when_short || bad dar_nothing_written_when_short
grep -q "NOT WRITTEN (--require-full)" "$RUN_DIR/03_dar/write.log" && ok dar_short_reported || bad dar_short_reported
# feasible N in a second RUN_DIR holding the same paired object
set -a; source "$ENV2"; set +a
mkdir -p "$RUN_DIR/jobs" "$RUN_DIR/00_env_check"
cp -Rp "$RUN/fx/RUN/02_pairing" "$RUN_DIR/02_pairing"
echo "G1 PASS" > "$RUN_DIR/00_env_check/G1_RESULT.txt"
expect 0 region_sets_write_top20 JOB "$RUN_DIR" "$ENV2" "$CODE/slurm/region_sets.sbatch"
FAM="$RUN_DIR/01_atac/region_sets/DARs_cell_type"
[[ "$(ls "$FAM" | wc -l | tr -d ' ')" == 3 && "$(cat "$FAM"/*.bed | wc -l | tr -d ' ')" == 60 ]] && ok dar_3_beds_of_20 || bad "dar_3_beds_of_20 ($(ls "$FAM"))"
[[ "$(ls "$RUN_DIR/01_atac/region_sets")" == DARs_cell_type ]] && ok dar_folder_holds_only_family || bad dar_folder_holds_only_family
expect 0 dar_provisional_labels "$PYP" -c "import json,sys; s=json.load(open('$RUN_DIR/03_dar/DARs_cell_type.summary.json'))['sets']; p={x['group']:x['provisional'] for x in s}; print(p); sys.exit(0 if p=={'A':False,'B':False,'C':True} else 1)"
expect 0 dar_beds_are_top_by_log2fc "$PYP" -c "
import numpy as np,sys
z=np.load('$RUN_DIR/03_dar/dar_stats.npz'); bad=0
for i,g in enumerate(z['groups']):
    sig=z['q'][i]<=0.05; idx=np.flatnonzero(sig); top=set(idx[np.argsort(-z['eff'][i][idx])[:20]])
    names={int(l.split()[3].rsplit('_',1)[1]) for l in open('$FAM/'+str(g)+'.bed')}
    bad+= names!=top
sys.exit(bad)"

echo "== decision B4: no DAR region with log2FC <= 0 is ever written" | tee -a "$LOG"
CDT="$CODE/01_cistopic/choose_dar_threshold.py"; NPZ="$RUN_DIR/03_dar/dar_stats.npz"
"$PYP" -c "import numpy as np; z=np.load('$NPZ'); s=z['q']<=0.05; print('fdr-passing', s.sum(1).tolist(), 'of which log2fc<=0', (s&(z['eff']<=0)).sum(1).tolist())" | tee -a "$LOG"
# The fixture has no significantly DEPLETED regions, so B4 is tested on a synthetic stats file:
# group X: 30 FDR-passing enriched + 10 FDR-passing depleted regions; group Y: 50 enriched.
"$PYP" - "$RUN/b4_stats.npz" <<'PY'
import sys, numpy as np
n = 100; eff = np.zeros((2, n), np.float32); q = np.ones((2, n), np.float32)
eff[0, :30] = np.linspace(3, 1, 30); q[0, :30] = 0.001
eff[0, 30:40] = -2.0; q[0, 30:40] = 0.001
eff[1, 40:90] = np.linspace(2, 0.5, 50); q[1, 40:90] = 0.001
np.savez_compressed(sys.argv[1], groups=np.array(["X", "Y"]), eff=eff, q=q,
                    chrom=np.array(["chr1"] * n), start=np.arange(n) * 1000, end=np.arange(n) * 1000 + 500)
PY
expect_nz b4_stops_on_nonpositive "NONPOS X" "$PYP" "$CDT" --stats "$RUN/b4_stats.npz" --top-n 40 \
    --require-full --require-positive --out-dir "$RUN/b4_nonpos" --summary-out "$RUN/b4_nonpos.json" --write
[[ ! -e "$RUN/b4_nonpos" ]] && ok b4_nothing_written || bad b4_nothing_written
expect 0 b4_writes_when_all_positive "$PYP" "$CDT" --stats "$RUN/b4_stats.npz" --top-n 30 --require-full --require-positive \
    --out-dir "$RUN/b4_pos" --summary-out "$RUN/b4_pos.json" --write
expect 0 b4_without_flag_build1_behaviour "$PYP" "$CDT" --stats "$RUN/b4_stats.npz" --top-n 40 --require-full \
    --out-dir "$RUN/b4_b1" --summary-out "$RUN/b4_b1.json" --write
grep -q "10 with log2FC<=0" "$RUN/out_b4_without_flag_build1_behaviour.txt" && ok b4_nonpositive_reported || bad b4_nonpositive_reported

echo "== decision B3: RNA symbol overlap with the pinned annotation" | tee -a "$LOG"
expect 0 symbol_overlap "$PYP" "$CODE/03_pipeline/annotation_symbol_overlap.py" --h5mu "$RUN_DIR/02_pairing/ACC_GEX.h5mu" \
    --annotation "$D/genome_annotation.tsv"
grep -q "matched              : 4  (3.3% of RNA)" "$RUN/out_symbol_overlap.txt" && ok symbol_overlap_numbers || bad symbol_overlap_numbers

echo "== make_config.sh + scenicplus.sbatch config stage (S7) + check_g6.py (G6)" | tee -a "$LOG"
expect_nz scplus_config_needs_g3 "gate marker missing" JOB "$RUN_DIR" "$ENV2" "$CODE/slurm/scenicplus.sbatch" config
mkdir -p "$RUN_DIR/01_genome_annotation_check"; echo "G3 PASS" > "$RUN_DIR/01_genome_annotation_check/G3_RESULT.txt"
expect 0 scplus_config_stage JOB "$RUN_DIR" "$ENV2" "$CODE/slurm/scenicplus.sbatch" config
CFG="$RUN_DIR/05_scenicplus/config.yaml"
expect 0 config_only_placeholder_lines_differ "$PYP" -c "
import re,sys
t=open('$CODE/03_pipeline/config.template.yaml').read().splitlines(); c=open('$CFG').read().splitlines()
assert len(t)==len(c), (len(t),len(c))
d=[(a,b) for a,b in zip(t,c) if a!=b]
ok=all(re.search(r'<[A-Z][A-Z0-9_]{2,}>',a) for a,_ in d) and not any(re.search(r'<[A-Z][A-Z0-9_]{2,}>',b) for _,b in d)
print(len(d),'lines differ, all placeholder lines:',ok); sys.exit(0 if ok and len(d)==9 else 1)"
expect 0 config_values "$PYP" -c "
import yaml,sys; c=yaml.safe_load(open('$CFG')); i=c['input_data']; o=c['output_data']
want={'region_set_folder':'$RUN_DIR/01_atac/region_sets','cisTopic_obj_fname':'$RUN_DIR/01_atac/cistopic_obj.pkl',
 'ctx_db_fname':'$D/db/fx.regions_vs_motifs.rankings.feather'}
bad=[k for k,v in want.items() if i[k]!=v]+([] if o['combined_GEX_ACC_mudata']=='$RUN_DIR/02_pairing/ACC_GEX.h5mu' else ['mudata'])
bad+=[] if c['params_data_preparation']['key_to_group_by']=='predicted_CellType_Broad' else ['key']
print(bad); sys.exit(1 if bad else 0)"
expect_nz scplus_config_no_overwrite "refusing to overwrite" JOB "$RUN_DIR" "$ENV2" "$CODE/slurm/scenicplus.sbatch" config
[[ -f "$RUN_DIR/05_scenicplus/genome_annotation.tsv" ]] && ok annotation_staged || bad annotation_staged
# G6 cases: each case is its own folder + config copy (nothing is deleted)
cat > "$RUN/g6_cases.py" <<'PY'
import os, shutil, sys, yaml
run, cfgp, dar_family, topic_family = sys.argv[1:5]
base = yaml.safe_load(open(cfgp))
src_dar = base["input_data"]["region_set_folder"] + "/" + dar_family
# B13: real dry-run logs carry run_pipeline.sh's pre-flight text, which names prepare_GEX_ACC on
# purpose (the 'intended guard' and '[3/5] paired MuData hand-off' lines are from the build-2 dry run
# 11621221 paste; the BYPASSED line is from run_pipeline.sh source); the ok case must PASS with it.
preflight = (
    "ok    prepare_GEX_ACC input absent (intended guard): /x/01_atac/cistopic_obj.pkl\n"
    "ok    prepare_GEX_ACC input absent (intended guard): /x/00_rna/rna_processed.h5ad\n"
    "=== [3/5] paired MuData hand-off ===\n"
    "      output_data.combined_GEX_ACC_mudata makes snakemake treat prepare_GEX_ACC\n"
    "      as already satisfied, so neither prepare_GEX_ACC branch ever runs.\n"
    "  prepare_GEX_ACC        : BYPASSED (output pre-satisfied by 02_pair/glue_metacells.py)\n")
table = ("Job stats:\njob                           count\n--------------------------  -------\n"
         "all                               1\nmotif_enrichment_cistarget        1\ntotal                             2\n")
log_ok = preflight + "Building DAG of jobs...\n\nrule motif_enrichment_cistarget:\n    jobid: 1\n\n" + table
log_prepare = (preflight + "Building DAG of jobs...\n\nrule prepare_GEX_ACC_multiome:\n    jobid: 2\n\n"
               + table.replace("motif_enrichment_cistarget        1\n",
                               "motif_enrichment_cistarget        1\nprepare_GEX_ACC_multiome          1\n"))
for case in ("ok", "stray_file", "missing_topic_bed", "guard_present", "dag_prepare", "hidden_file", "no_jobtable"):
    d = os.path.join(run, "g6", case); rsf = os.path.join(d, "region_sets")
    shutil.copytree(src_dar, os.path.join(rsf, dar_family))
    os.makedirs(os.path.join(rsf, topic_family))
    for t in ("Topic1.bed", "Topic2.bed"):
        open(os.path.join(rsf, topic_family, t), "w").write("chr1\t1\t2\n")
    open(os.path.join(d, "expected_beds.txt"), "w").write("Topic1.bed\nTopic2.bed\n")
    cfg = yaml.safe_load(open(cfgp))
    cfg["input_data"]["region_set_folder"] = rsf
    cfg["input_data"]["cisTopic_obj_fname"] = os.path.join(d, "cistopic_obj.pkl")
    cfg["input_data"]["GEX_anndata_fname"] = os.path.join(d, "rna_processed.h5ad")
    log = log_ok
    if case == "stray_file": open(os.path.join(rsf, topic_family, "summary.json"), "w").write("{}")
    if case == "missing_topic_bed": open(os.path.join(d, "expected_beds.txt"), "a").write("Topic3.bed\n")
    if case == "guard_present": open(cfg["input_data"]["cisTopic_obj_fname"], "w").write("x")
    if case == "dag_prepare": log = log_prepare
    if case == "no_jobtable": log = preflight
    if case == "hidden_file": open(os.path.join(rsf, ".DS_Store"), "w").write("x")
    yaml.safe_dump(cfg, open(os.path.join(d, "config.yaml"), "w"))
    open(os.path.join(d, "dry.log"), "w").write(log)
PY
expect 0 g6_cases_built "$PYM" "$RUN/g6_cases.py" "$RUN" "$CFG" DARs_cell_type Topics_ntop_5000
for c in ok stray_file missing_topic_bed guard_present dag_prepare hidden_file no_jobtable; do
    want=1; [[ $c == ok ]] && want=0
    expect $want "g6_$c" "$PYM" "$CODE/03_pipeline/check_g6.py" --config "$RUN/g6/$c/config.yaml" --dryrun-log "$RUN/g6/$c/dry.log" \
        --dar-summary "$RUN_DIR/03_dar/DARs_cell_type.summary.json" --dar-family DARs_cell_type --expect-dar 3 \
        --topic-expected "$RUN/g6/$c/expected_beds.txt" --topic-family Topics_ntop_5000
done

echo "== export_peak_gene_links.py nearest TSS of any gene (S7 item 2)" | tee -a "$LOG"
"$PYP" - "$D/atac.h5ad" "$RUN/adj.tsv" <<'PY'
import sys, anndata as ad, numpy as np, pandas as pd
v = list(ad.read_h5ad(sys.argv[1], backed="r").var_names)
rng = np.random.default_rng(1); rows = []
for r in v[::7]:
    for g in rng.choice(["G0", "G1", "G2", "G3"], 2, replace=False):
        rows.append((g, r, float(rng.random()), float(rng.uniform(-1, 1)), "[-1000]"))
pd.DataFrame(rows, columns=["target", "region", "importance", "rho", "Distance"]).to_csv(sys.argv[2], sep="\t", index=False)
PY
expect 0 export_links "$PYM" "$CODE/05_report/export_peak_gene_links.py" --adj "$RUN/adj.tsv" --out-dir "$RUN/links" \
    --genome-annotation "$D/genome_annotation.tsv" --no-bedpe
expect 0 links_nearest_tss_bruteforce "$PYM" "$CODE/tests/check_core_outputs.py" links "$RUN/links" "$RUN/adj.tsv" "$D/genome_annotation.tsv"
# B15: the flags scenicplus.sbatch export passes (--min-abs-rho 0 --top-n-per-gene 0) keep every link in 'high'
expect 0 export_links_unfiltered "$PYM" "$CODE/05_report/export_peak_gene_links.py" --adj "$RUN/adj.tsv" \
    --out-dir "$RUN/links_unfiltered" --genome-annotation "$D/genome_annotation.tsv" --no-bedpe \
    --min-abs-rho 0 --top-n-per-gene 0
expect 0 links_high_equals_full "$PYM" -c "import sys, pandas as pd; a = pd.read_csv(sys.argv[1], sep='\t'); h = pd.read_csv(sys.argv[2], sep='\t'); print(len(a), len(h)); sys.exit(0 if len(a) == len(h) > 0 else 1)" "$RUN/adj.tsv" "$RUN/links_unfiltered/peak_gene_links_high.tsv"
expect 0 sbatch_export_passes_no_filter grep -q -- "--min-abs-rho 0 --top-n-per-gene 0" "$CODE/slurm/scenicplus.sbatch"

echo "== nothing written into the code copy" | tee -a "$LOG"
manifest > "$RUN/code_manifest_after.txt"
expect 0 code_tree_unchanged diff "$RUN/code_manifest_before.txt" "$RUN/code_manifest_after.txt"

echo "== result: $N_PASS passed, $N_FAIL failed" | tee -a "$LOG"
[[ $N_FAIL -eq 0 ]]
