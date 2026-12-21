#!/usr/bin/env bash
# =============================================================================
# tests/test_aml_sbatch.sh -- integration test for slurm/aml_pairing.sbatch
# =============================================================================
#   tests/test_aml_sbatch.sh <new run dir> <python env prefix>
#
# Runs the REAL sbatch script with bash (no SLURM) from a fixture RUN_DIR against
# a fixture aml.env, so the SHELL layer is exercised and not just the python.
# This test exists because the job scripts were the layer that was wrong: the
# healthy pairing.sbatch references 11 config variables the AML config does not
# define, and under `set -u` that is an unbound-variable death at submit time --
# which bash -n cannot see.
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_aml_sbatch.sh <new run dir> <python env prefix>}"
ENVP="${2:?python env prefix}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$RUN"; RUN="$(cd "$RUN" && pwd)"
PY="$ENVP/bin/python"
LOG="$RUN/test_aml_sbatch.log"
N_PASS=0; N_FAIL=0
ok()  { echo "PASS  $*" | tee -a "$LOG"; N_PASS=$((N_PASS+1)); }
bad() { echo "FAIL  $*" | tee -a "$LOG"; N_FAIL=$((N_FAIL+1)); }
expect() { local want="$1" name="$2"; shift 2
    "$@" > "$RUN/out_$name.txt" 2>&1; local rc=$?
    if [[ "$rc" == "$want" ]]; then ok "$name (exit $rc)"
    else bad "$name (exit $rc, wanted $want)"; tail -6 "$RUN/out_$name.txt"; fi; }
expect_nz() { local name="$1" pat="$2"; shift 2
    "$@" > "$RUN/out_$name.txt" 2>&1; local rc=$?
    if [[ "$rc" != 0 ]] && grep -q -- "$pat" "$RUN/out_$name.txt"; then ok "$name (exit $rc, '$pat')"
    else bad "$name (exit $rc; '$pat' not found)"; tail -6 "$RUN/out_$name.txt"; fi; }

# ---- fixture code tree (a clean git repo, as b2_repo_clean requires) ---------
CODE="$RUN/code"
cp -Rp "$SRC" "$CODE"
find "$CODE" -name "__pycache__" -type d -exec rm -rf {} + 2>/dev/null
rm -rf "$CODE/.git"
( cd "$CODE" && git init -q && git add -A && git -c user.name=t -c user.email=t@t commit -qm fixture )

# ---- fixture data and config -------------------------------------------------
"$PY" "$SRC/tests/fixtures_aml.py" "$RUN/fx" > "$RUN/fixture.log" 2>&1 || { echo "fixture failed"; cat "$RUN/fixture.log"; exit 2; }
D="$RUN/fx/data"
RD="$RUN/rundir"; mkdir -p "$RD/jobs"
# stub conda hook, as tests/test_core.sh uses: activate by FULL PATH only, like ARC
STUB="$RUN/conda_stub"; mkdir -p "$STUB/etc/profile.d"
cat > "$STUB/etc/profile.d/conda.sh" <<'SH'
conda() {
    case "$1" in
        activate) [[ -x "$2/bin/python" ]] || return 1
                  export CONDA_PREFIX="$2" CONDA_DEFAULT_ENV="$2" PATH="$2/bin:$PATH" ;;
        list)     echo "# stub conda list --explicit for ${CONDA_PREFIX:-none}" ;;
        *)        echo "stub conda: unsupported $*" >&2; return 1 ;;
    esac
}
SH
sha() { sha256sum "$1" | cut -d' ' -f1; }
cat > "$CODE/config/aml.fixture.env" <<EOF
B2_CODE_EXPECTED=$CODE
RUN_DIR=$RD
CONDA_BASE=$STUB
SCPLUS_ENV=$ENVP
PAIRING_ENV=$ENVP
RNA_H5AD=$D/rna.h5ad
RNA_H5AD_SHA256=$(sha "$D/rna.h5ad")
ATAC_H5AD=$D/atac.h5ad
ATAC_H5AD_SHA256=$(sha "$D/atac.h5ad")
RNA_GLUE_H5AD=$D/rna_glue.h5ad
RNA_GLUE_H5AD_SHA256=$(sha "$D/rna_glue.h5ad")
ATAC_GLUE_H5AD=$D/atac_glue.h5ad
ATAC_GLUE_H5AD_SHA256=$(sha "$D/atac_glue.h5ad")
CROSSWALK_TSV=$CODE/config/crosswalk_granja_bmm.tsv
CROSSWALK_SHA256=$(sha "$CODE/config/crosswalk_granja_bmm.tsv")
LATENT_KEY=X_glue
PAIR_GROUP_KEY=patient_id
PAIR_GROUP_KEY_ATAC=patient_id
SPECIMEN_KEY=specimen
PURITY_RNA_LABEL_KEY=predicted_CellType_Broad
PURITY_RNA_QC_KEY=mapping_error_QC
PURITY_RNA_QC_PASS=Pass
PURITY_ATAC_LABEL_KEY=granja_predicted_celltype
RNA_VAR_NAMES_FROM=gene_name_v44
EXCLUDE_SPECIMENS="S3b S3c"
EXPECT_RNA_CELLS_IN_SCOPE=2060
EXPECT_ATAC_CELLS_IN_SCOPE=1600
PATIENT_CAP_RULE=median
PLANNED_METACELLS_UNCAPPED=320
PLANNED_METACELLS_CAPPED=260
PLANNED_N_PATIENTS_CAPPED=3
EXPECT_GROUPS=5
K=10
OVERSAMPLE=2
FLOOR=0
MIN_CELLS=50
PAIR_SEED=666
SELFCHECK_PER_GROUP=2
PAIR_MAX_DENSE_GB=
H5MU_GROUP_KEY=patient_id
PAIRING_PINS_MIN_DISTS=7
D_ENV=00_env_check
D_PAIR=02_pairing
PAIRED_H5MU=02_pairing/ACC_GEX.h5mu
EOF
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfg )
mkdir -p "$RD/00_env_check"; printf 'G1 PASS\nfixture\n' > "$RD/00_env_check/G1_RESULT.txt"
export B2_CODE="$CODE" B2_ENV="$CODE/config/aml.fixture.env"

echo "== the job script runs at all (the layer that was broken) ==" | tee -a "$LOG"
expect 0 aml_pairing_dryrun bash -c "cd '$RD' && bash '$CODE/slurm/aml_pairing.sbatch' dry-run"
expect_nz aml_pairing_rejects_bad_mode "usage:" bash -c "cd '$RD' && bash '$CODE/slurm/aml_pairing.sbatch' wrong-mode"
expect_nz aml_pairing_needs_rundir_cwd "submit from RUN_DIR" bash -c "cd '$RUN' && bash '$CODE/slurm/aml_pairing.sbatch' dry-run"
# run mode must REFUSE while the dense stop is unset, rather than guessing
expect_nz aml_pairing_run_needs_dense_stop "PAIR_MAX_DENSE_GB is empty" bash -c "cd '$RD' && bash '$CODE/slurm/aml_pairing.sbatch' run"

echo "== with the dense stop set, run mode completes ==" | tee -a "$LOG"
sed -i 's/^PAIR_MAX_DENSE_GB=$/PAIR_MAX_DENSE_GB=8/' "$CODE/config/aml.fixture.env"
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfg2 )
expect 0 aml_pairing_run bash -c "cd '$RD' && bash '$CODE/slurm/aml_pairing.sbatch' run"
expect 0 aml_pairing_outputs "$PY" "$SRC/tests/check_aml_sbatch_outputs.py" "$RD"
expect_nz aml_pairing_no_overwrite "refusing to overwrite" bash -c "cd '$RD' && bash '$CODE/slurm/aml_pairing.sbatch' run"

echo "== qc on the paired object: lineage grouping + per-patient report ==" | tee -a "$LOG"
# an annotation whose Gene column holds the fixture's v44 symbols, so the
# end-to-end symbol check has something real to match against
ANN="$RUN/genome_annotation.tsv"
printf 'Chromosome\tStart\tEnd\tStrand\tGene\tTranscription_Start_Site\n' > "$ANN"
for i in $(seq 0 149); do printf 'chr1\t%d\t%d\t+\tSYM%d\t%d\n' "$((i*1000))" "$((i*1000+500))" "$i" "$((i*1000))" >> "$ANN"; done
cat >> "$CODE/config/aml.fixture.env" <<EOF
EXPECT_METACELLS=260
DAR_UNMAPPED_GROUP_NAME=unclassified_by_healthy_ref
GENOME_ANNOTATION_TSV=$ANN
GENOME_ANNOTATION_SHA256=$(sha256sum "$ANN" | cut -d' ' -f1)
EOF
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfg4 )
expect 0 aml_qc_paired bash -c "cd '$RD' && bash '$CODE/slurm/aml_qc_paired.sbatch'"
expect 0 aml_qc_paired_outputs "$PY" "$SRC/tests/check_aml_qc_sbatch.py" "$RD"

echo "== A6 part (b): characterize_dropped and its cross-check gate ==" | tee -a "$LOG"
# a per-peak audit CSV over the fixture peaks, and a marker bound to its sha256
DBL="$RD/01_db_audit_local"; mkdir -p "$DBL"
"$PY" - "$D/atac.h5ad" "$DBL/peak_overlap_audit.per_peak.csv" <<'PYEOF'
import sys, anndata, pandas as pd
v = anndata.read_h5ad(sys.argv[1], backed="r").var_names
pd.DataFrame({"region": list(v),
              "representable": [i % 4 != 0 for i in range(len(v))]}).to_csv(sys.argv[2], index=False)
PYEOF
ACSV="$DBL/peak_overlap_audit.per_peak.csv"
ASHA=$(sha256sum "$ACSV" | cut -d' ' -f1)
printf 'CROSSCHECK PASS
per_peak_sha256=%s
' "$ASHA" > "$DBL/crosscheck.txt"
cat >> "$CODE/config/aml.fixture.env" <<EOF
D_DB_LOCAL=01_db_audit_local
D_DBCHAR=01_db_characterize
PURITY_ATAC_LABEL_KEY=granja_predicted_celltype
EOF
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfg3 )

expect 0 aml_chardropped bash -c "cd '$RD' && B2_AUDIT_PER_PEAK_SHA256='$ASHA' bash '$CODE/slurm/aml_characterize_dropped.sbatch'"
expect 0 aml_chardropped_outputs "$PY" "$SRC/tests/check_aml_chardropped.py" "$RD"
# the gate must refuse a CSV the marker does not describe
rm -rf "$RD/01_db_characterize"
expect_nz aml_chardropped_rejects_unbound_sha "not bound to this audit CSV"     bash -c "cd '$RD' && B2_AUDIT_PER_PEAK_SHA256=deadbeef bash '$CODE/slurm/aml_characterize_dropped.sbatch'"
printf 'CROSSCHECK FAIL
per_peak_sha256=%s
' "$ASHA" > "$DBL/crosscheck.txt"
expect_nz aml_chardropped_rejects_failed_marker "not 'CROSSCHECK PASS'"     bash -c "cd '$RD' && B2_AUDIT_PER_PEAK_SHA256='$ASHA' bash '$CODE/slurm/aml_characterize_dropped.sbatch'"

echo "== A7: DAR region sets from the metacell lineage ==" | tee -a "$LOG"
# EXPECT_DAR_GROUPS is DERIVED from the fixture, never hard-coded: the real
# cohort has 9 lineages and the fixture does not, so a literal here would be a
# number that passes for the wrong reason.
PUR="$RD/02_pairing/purity.tsv"
NG=$("$PY" - "$PUR" <<'PYEOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t")
print(d["atac_top_lineage"].astype(str).nunique())
PYEOF
)
echo "fixture lineages: $NG" | tee -a "$LOG"
cat >> "$CODE/config/aml.fixture.env" <<EOF
D_DAR=03_dar
REGION_SET_FOLDER=01_atac/region_sets
PAIRING_DIAGNOSTICS=02_pairing/pairing_diagnostics.csv
PAIRING_PURITY=02_pairing/purity.tsv
DAR_FAMILY=DARs_lineage
DAR_FDR=0.05
DAR_MAJORITY_SOURCE=atac
DAR_UNMAPPED_RULE=keep_as_group
DAR_UNMAPPED_GROUP_NAME=unclassified_by_healthy_ref
DAR_MIN_INDEPENDENT=1
DAR_TOP_N=50
DAR_TOP_N_REPORT="25 50"
DAR_PROVISIONAL_BELOW=20
EXPECT_DAR_GROUPS=$NG
PAIRING_FLAGGED_PATIENTS="P2"
EOF
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfg4 )

# Config is sourced AFTER the environment (build2_lib b2_init), so a config
# value CANNOT be overridden by an env var at submit time -- that is by design,
# the config is authoritative. Each refusal therefore gets its own config.
# NB: capture the destination BEFORE shift -- taking "$1" after it appends the
# override to a file named after the override and silently leaves the variant
# identical to the original, so every refusal case passes for the wrong reason.
mkcfg() { local f="$CODE/config/$1"; shift
          cp "$CODE/config/aml.fixture.env" "$f"
          printf '%s\n' "$@" >> "$f"; }
mkcfg aml.fx.nopurity.env PAIRING_PURITY=02_pairing/does_not_exist.tsv
mkcfg aml.fx.badsrc.env   DAR_MAJORITY_SOURCE=bogus
mkcfg aml.fx.baddrop.env  DAR_UNMAPPED_RULE=drop
mkcfg aml.fx.wrongn.env   EXPECT_DAR_GROUPS=$((NG + 3))
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfgvariants )

# a refusal must leave NO output directory behind: that bug shipped once on
# aml_pairing and was caught only by an integration test, not by review.
rm -rf "$RD/03_dar"
expect_nz aml_region_sets_precondition_before_mkdir "purity table not found" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.nopurity.env' bash '$CODE/slurm/aml_region_sets.sbatch'"
if [[ -e "$RD/03_dar" ]]; then bad "aml_region_sets_leaves_no_debris (03_dar created by a refusal)"
else ok "aml_region_sets_leaves_no_debris"; fi

expect_nz aml_region_sets_rejects_bad_majority_source "must be atac or rna" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.badsrc.env' bash '$CODE/slurm/aml_region_sets.sbatch'"
expect_nz aml_region_sets_rejects_unimplemented_unmapped_rule "only DAR_UNMAPPED_RULE=keep_as_group" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.baddrop.env' bash '$CODE/slurm/aml_region_sets.sbatch'"

rm -rf "$RD/03_dar" "$RD/01_atac"
expect 0 aml_region_sets bash -c "cd '$RD' && bash '$CODE/slurm/aml_region_sets.sbatch'"
expect 0 aml_region_sets_outputs "$PY" "$SRC/tests/check_aml_region_sets.py" "$RD" "$NG"

# the group-count gate must refuse a write that does not match what config expects
rm -rf "$RD/03_dar" "$RD/01_atac"
# any nonzero is the requirement here: the write step and the BED-count guard
# can each be the one that refuses, and which of them fires is not the contract
expect_nz aml_region_sets_rejects_wrong_expect_groups "" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.wrongn.env' bash '$CODE/slurm/aml_region_sets.sbatch'"

expect_nz aml_region_sets_refuses_overwrite "refusing to overwrite" \
    bash -c "cd '$RD' && bash '$CODE/slurm/aml_region_sets.sbatch'"

echo "== A6: custom cisTarget database build, refusal paths ==" | tee -a "$LOG"
# a BED that IS the fixture ATAC var_names, and a motif collection of stubs
DBA="$RD/01_db_audit"; mkdir -p "$DBA"
"$PY" - "$D/atac.h5ad" "$DBA/consensus_peaks.bed" <<'PYEOF'
import sys, anndata
v = anndata.read_h5ad(sys.argv[1], backed="r").var_names.astype(str)
with open(sys.argv[2], "w") as fh:
    for r in v:
        c, se = r.split(":"); a, b = se.split("-")
        fh.write(f"{c}\t{a}\t{b}\t{r}\n")
print(f"wrote {len(v)} regions")
PYEOF
CBED="$DBA/consensus_peaks.bed"
BSHA=$(sha256sum "$CBED" | cut -d' ' -f1)
MDIR="$RUN/motifs"; mkdir -p "$MDIR"
: > "$CODE/config/motifs_shared_screen_v10_clust_public.txt"
for i in 1 2 3 4 5; do echo "mot_$i" >> "$CODE/config/motifs_shared_screen_v10_clust_public.txt"; printf 'test\n' > "$MDIR/mot_$i.cb"; done
LSHA=$(sha256sum "$CODE/config/motifs_shared_screen_v10_clust_public.txt" | cut -d' ' -f1)
mkdir -p "$RUN/ctdbsrc"; printf '#!/bin/bash\nexit 0\n' > "$RUN/cbust"; chmod +x "$RUN/cbust"
touch "$RUN/fake.fasta" "$RUN/fake.bowtie_index.1.bt2"
cat >> "$CODE/config/aml.fixture.env" <<EOF
D_DBCUSTOM=01_db_custom
CTDB_PREBUILT_ROLE=healthy_comparison
CTDB_CUSTOM_ROLE=discovery
CTDB_BED=01_db_audit/consensus_peaks.bed
CTDB_BED_SHA256=$BSHA
CTDB_MOTIFS_LIST_SHA256=$LSHA
CTDB_EXPECT_MOTIFS=5
CTDB_MOTIFS_DIR=$MDIR
CTDB_SRC=$RUN/ctdbsrc
CTDB_CBUST=$RUN/cbust
CTDB_GENOME_FA=$RUN/fake.fasta
CTDB_BOWTIE_INDEX=$RUN/fake.bowtie_index
CTDB_GENOME_FA_SHA256=$(sha256sum "$RUN/fake.fasta" | cut -d' ' -f1)
CTDB_CONTIGS=chr1
CTDB_OUT_BASENAME=fixture_db
CTDB_BGPADDING=0
CTDB_MASK=0
CTDB_SEED=42
EXPECT_ATAC_PEAKS=$(grep -c . "$CBED")
EOF
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfgdb )

# Order matters: the .cb check runs BEFORE the var_names check, so the test that
# aims at var_names must run while the motif list is still valid, and each
# variant must carry the hashes that are current when IT runs -- a stale hash
# makes the job refuse for the wrong reason and the test pass for the wrong one.
rm -rf "$RD/01_db_custom"
mkcfg aml.fx.badbedsha.env CTDB_BED_SHA256=0000000000000000000000000000000000000000000000000000000000000000
mkcfg aml.fx.badmotifn.env CTDB_EXPECT_MOTIFS=999
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfgdbv1 )
expect_nz aml_build_db_rejects_bed_sha "sha256 MISMATCH" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.badbedsha.env' bash '$CODE/slurm/aml_build_db.sbatch'"
expect_nz aml_build_db_rejects_motif_count "CTDB_EXPECT_MOTIFS" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.badmotifn.env' bash '$CODE/slurm/aml_build_db.sbatch'"

# the FASTA hash is now the gate that stands in for sequence correctness
mkcfg aml.fx.badfasta.env CTDB_GENOME_FA_SHA256=1111111111111111111111111111111111111111111111111111111111111111
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfgdbfa )
expect_nz aml_build_db_rejects_unpinned_fasta "sha256 MISMATCH" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.badfasta.env' bash '$CODE/slurm/aml_build_db.sbatch'"

# the job must survive a contaminated submitting shell: a foreign python ahead
# of conda on PATH, and another env's lib on LD_LIBRARY_PATH. Both happened on
# ARC and both stopped the job at b2_activate.
mkdir -p "$RUN/fakebin"
printf '#!/bin/bash\necho WRONG-PYTHON\n' > "$RUN/fakebin/python"; chmod +x "$RUN/fakebin/python"
rm -rf "$RD/01_db_custom"
PATH="$RUN/fakebin:$PATH" LD_LIBRARY_PATH="/nonexistent/miniconda3/envs/other/lib" \
    bash -c "cd '$RD' && DRY_RUN=1 bash '$CODE/slurm/aml_build_db.sbatch'" \
    > "$RUN/out_aml_build_db_dirty_shell.txt" 2>&1
if grep -q "python resolves to" "$RUN/out_aml_build_db_dirty_shell.txt"; then
    bad "aml_build_db_survives_dirty_shell (still tripped the activation guard)"
    tail -3 "$RUN/out_aml_build_db_dirty_shell.txt"
elif grep -q "\[2/5\]" "$RUN/out_aml_build_db_dirty_shell.txt"; then
    ok "aml_build_db_survives_dirty_shell"
else
    bad "aml_build_db_survives_dirty_shell (never reached step 2)"
    tail -3 "$RUN/out_aml_build_db_dirty_shell.txt"
fi

# BED no longer the object var_names (motif list still valid, so we reach it)
sed -i '1s/^chr1\t/chr9\t/' "$CBED"
XSHA=$(sha256sum "$CBED" | cut -d' ' -f1)
mkcfg aml.fx.bedmismatch.env CTDB_BED_SHA256=$XSHA
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfgdbv2 )
expect_nz aml_build_db_rejects_bed_not_varnames "BED regions != ATAC var_names" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.bedmismatch.env' bash '$CODE/slurm/aml_build_db.sbatch'"

# a motif id whose .cb is absent must stop the build, not be silently skipped
echo "mot_absent" >> "$CODE/config/motifs_shared_screen_v10_clust_public.txt"
NSHA=$(sha256sum "$CODE/config/motifs_shared_screen_v10_clust_public.txt" | cut -d' ' -f1)
mkcfg aml.fx.missingcb.env CTDB_BED_SHA256=$XSHA CTDB_MOTIFS_LIST_SHA256=$NSHA CTDB_EXPECT_MOTIFS=6
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfgdbv3 )
expect_nz aml_build_db_rejects_missing_cb "have no .cb" \
    bash -c "cd '$RD' && B2_ENV='$CODE/config/aml.fx.missingcb.env' bash '$CODE/slurm/aml_build_db.sbatch'"

if [[ -e "$RD/01_db_custom" ]]; then bad "aml_build_db_leaves_no_debris (01_db_custom created by a refusal)"
else ok "aml_build_db_leaves_no_debris"; fi

expect 0 b2_functions_all_defined bash "$SRC/tests/check_b2_functions_defined.sh"

echo "== A6: rankings resume ==" | tee -a "$LOG"
# the resume must refuse when the scores db it would consume is not there,
# and must not create its output directory on the way to refusing
rm -rf "$RD/01_db_custom"
expect_nz aml_db_rankings_rejects_missing_scores "scores db not found" \
    bash -c "cd '$RD' && bash '$CODE/slurm/aml_db_rankings.sbatch'"
if [[ -e "$RD/01_db_custom" ]]; then bad "aml_db_rankings_leaves_no_debris"
else ok "aml_db_rankings_leaves_no_debris"; fi

echo "== A7: the grid array's gates, run for real ==" | tee -a "$LOG"
# Grep cannot tell a live refusal from a comment that mentions one. These drive
# the real script. Every gate below fires BEFORE any python or MALLET, so they
# run here without an LDA environment.
cat >> "$CODE/config/aml.fixture.env" <<EOF
D_TOPICS=04_topics
EXPECT_ATAC_CELLS=1700
EXPECT_ATAC_PEAKS=150
TOPIC_PILOT_MATRIX="50:20:16 50:60:32"
TOPIC_GRID="4 6"
TOPIC_GRID_SIGNED_OFF=
TOPIC_MALLET_MEMORY=
TOPIC_PY_RESERVE_GB=1
TOPIC_SCRATCH_MIN_GB=0
TOPIC_N_ITER=5
TOPIC_ALPHA=50
TOPIC_ALPHA_BY_TOPIC=True
TOPIC_ETA=0.1
TOPIC_ETA_BY_TOPIC=False
TOPIC_SEED=555
CISTOPIC_OBJ_GUARD_REL=01_atac/cistopic_obj.pkl
EOF
( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm cfg_topics )
AR() { bash -c "cd '$RD' && SLURM_ARRAY_TASK_ID=${1:-0} bash '$CODE/slurm/aml_topics_array.sbatch'"; }
cfg_set_key() {   # cfg_set_key KEY VALUE -- rewrite one key in the fixture config
    python3 - "$CODE/config/aml.fixture.env" "$1" "$2" <<'PY'
import re, sys
p, k, v = sys.argv[1], sys.argv[2], sys.argv[3]
s = open(p).read()
new = re.sub(rf'(?m)^{re.escape(k)}=.*$', f'{k}={v}', s)
assert new != s or f'{k}={v}' in s, f'{k} not found in fixture config'
open(p, 'w').write(new)
PY
    ( cd "$CODE" && git add -A && git -c user.name=t -c user.email=t@t commit -qm "cfg $1" )
}

# gate 2: the pilot has not run
expect_nz array_refuses_without_pilot "has no summary" AR
# a pilot directory that exists but did not finish is not a pass
mkdir -p "$RD/04_topics/pilot/K50_i20_t16" "$RD/04_topics/pilot/K50_i60_t32"
printf 'TOPIC PILOT FAILED rc=1\n' > "$RD/04_topics/pilot/K50_i20_t16/pilot_summary.txt"
printf 'TOPIC PILOT DONE\n'       > "$RD/04_topics/pilot/K50_i60_t32/pilot_summary.txt"
expect_nz array_refuses_failed_pilot_task "did not finish" AR
printf 'TOPIC PILOT DONE\n' > "$RD/04_topics/pilot/K50_i20_t16/pilot_summary.txt"

# gate 3: the grid is not signed off
expect_nz array_refuses_unsigned_grid "TOPIC_GRID_SIGNED_OFF is empty" AR
# signed off, but for a DIFFERENT grid than the config now holds
cfg_set_key TOPIC_GRID_SIGNED_OFF '"4 6 8"'
expect_nz array_refuses_signoff_mismatch "grid changed after it was signed off" AR
cfg_set_key TOPIC_GRID_SIGNED_OFF '"4 6"'

# an index outside the signed-off grid is a refusal, not a silent no-op. This
# runs while the heap is still empty on purpose: the index check sits earlier,
# so a pass here proves the index gate fired and not the heap one.
expect_nz array_refuses_index_past_grid "outside TOPIC_GRID" AR 7
# gate: the measured heap is still empty, so the job must not guess one
expect_nz array_refuses_empty_heap "TOPIC_MALLET_MEMORY must look like" AR
# every run above was a refusal, so no output directory may exist yet. (Once the
# gates pass the job SHOULD create one, so this check belongs here and nowhere
# later.)
if [[ -e "$RD/04_topics/models" ]]; then bad "array_leaves_no_debris"
else ok "array_leaves_no_debris"; fi

echo "== result: $N_PASS passed, $N_FAIL failed" | tee -a "$LOG"
[[ "$N_FAIL" == 0 ]]
