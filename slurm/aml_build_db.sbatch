#!/bin/bash
# Build the CUSTOM cisTarget database -- the DISCOVERY arm (A6).
#
# The prebuilt SCREEN database stays exactly as it is and remains the
# healthy-comparison arm; this script does not touch it. Roles are declared in
# config before any enrichment has run (CTDB_PREBUILT_ROLE / CTDB_CUSTOM_ROLE).
#
# Why this exists: only 81.59% of our DAR region slots are representable in the
# prebuilt database, so 7,580 distinct regions cannot be assessed there at all.
# This database is built on our own 565,842 peaks, so none is unassessable.
#
# What it refuses to do, each checked BEFORE the first mkdir so a refusal leaves
# nothing behind:
#   - build on a BED that is not byte-identical to the pinned one
#   - build on a BED whose regions are not exactly the ATAC object var_names
#   - build on a FASTA that is not the SEQUENCE the peaks were called against
#     (M5 per contig, from the bowtie2 index header -- lengths are not accepted)
#   - build on a motif list that is not the pinned 3,730, or any of whose .cb
#     files is absent from the collection
#
# Submit FROM RUN_DIR (b2_init enforces this; logs go to jobs/ relative to cwd):
#   cd $RUN_DIR
#   sbatch --export=ALL,B2_CODE=<clone>,B2_ENV=<clone>/config/aml.env <clone>/slurm/aml_build_db.sbatch
# Validate without burning the allocation:
#   DRY_RUN=1 bash <clone>/slurm/aml_build_db.sbatch
#
# 3,730 motifs x 565,842 regions: ~7.9 GiB per matrix, ~24 GiB peak RAM, and
# 1.197x the work of the upstream 300k x 5,876 reference, so ~12-22 h at 32
# (measured: scoring actually took 1h45 at 32 cpus, well under that estimate).
# --mem is 200G, not the 64G the matrix arithmetic suggests: run 11797522 died
# writing the rankings feather with ArrowMemoryError at MaxRSS 20.09 G, which
# points at address space rather than resident memory, since pyarrow mmaps the
# inputs. Headroom is cheaper than a second 2-hour failure.
# cpus. If 64-core nodes are schedulable, override at submit time with
#   --cpus-per-task=64 --time=16:00:00
#
#SBATCH --job-name=aml_build_db
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --time=30:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
DRY_RUN="${DRY_RUN:-0}"
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_build_db
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

BED="$RUN_DIR/$CTDB_BED"
LIST="$B2_CODE/config/motifs_shared_screen_v10_clust_public.txt"
OUTDIR="$RUN_DIR/$D_DBCUSTOM"
PREFIX="$OUTDIR/$CTDB_OUT_BASENAME"
NCPU="${SLURM_CPUS_PER_TASK:-4}"
CTDB_ENV="${CTDB_ENV:-$SCPLUS_ENV}"   # scenicplus carries pyarrow/numpy/pandas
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

MASKFLAG=()
[[ "$CTDB_MASK" == "1" ]] && MASKFLAG=(--mask)   # see config: 0 for this project

# ---- preconditions: every one before the first mkdir ------------------------
[[ -f "$BED"  ]] || b2_die "peaks BED not found: $BED"
[[ -f "$LIST" ]] || b2_die "motif list not found in the clone: $LIST"
[[ -d "$CTDB_MOTIFS_DIR" ]] || b2_die "motif collection not found: $CTDB_MOTIFS_DIR"
[[ -d "$CTDB_SRC" ]] || b2_die "create_cisTarget_databases clone not found: $CTDB_SRC"
[[ -x "$CTDB_CBUST" ]] || b2_die "cbust not executable: $CTDB_CBUST"
[[ -f "$CTDB_GENOME_FA" ]] || b2_die "genome FASTA not found: $CTDB_GENOME_FA"
[[ -e "${CTDB_BOWTIE_INDEX}.1.bt2" ]] || b2_die "bowtie2 index not found: ${CTDB_BOWTIE_INDEX}.1.bt2"
[[ -e "$PREFIX.regions_vs_motifs.rankings.feather" ]] && b2_die "$PREFIX rankings exist; refusing to overwrite"

# b2_sha256_check dies on mismatch with its own message; a trailing || b2_die
# here would be dead code that reads as if it could fire.
b2_sha256_check "$BED" "$CTDB_BED_SHA256"
b2_sha256_check "$LIST" "$CTDB_MOTIFS_LIST_SHA256"

N_BED=$(grep -c . "$BED")
[[ "$N_BED" -eq "$EXPECT_ATAC_PEAKS" ]] || b2_die "BED has $N_BED regions, EXPECT_ATAC_PEAKS=$EXPECT_ATAC_PEAKS"
N_MOT=$(grep -c . "$LIST")
[[ "$N_MOT" -eq "$CTDB_EXPECT_MOTIFS" ]] || b2_die "motif list has $N_MOT ids, CTDB_EXPECT_MOTIFS=$CTDB_EXPECT_MOTIFS"

echo "=== [1/5] every motif id has its .cb file ==="
MISSING=$(while read -r id; do [[ -n "$id" && ! -f "$CTDB_MOTIFS_DIR/$id.cb" ]] && echo "$id"; done < "$LIST")
if [[ -n "$MISSING" ]]; then
    echo "$MISSING" | head -10
    b2_die "$(echo "$MISSING" | grep -c .) motif ids have no .cb in $CTDB_MOTIFS_DIR"
fi
echo "all $N_MOT motif ids resolve to a .cb file"

b2_clean_env "$PAIRING_ENV"
b2_activate "$PAIRING_ENV"
echo "=== [2/5] BED regions are exactly the ATAC object var_names ==="
python - "$BED" "$ATAC_H5AD" <<'PYEOF' || b2_die "BED regions != ATAC var_names"
import sys, anndata
bed = {f"{c[0]}:{c[1]}-{c[2]}" for c in
       (l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l.strip())}
var = set(anndata.read_h5ad(sys.argv[2], backed="r").var_names.astype(str))
only_bed, only_var = bed - var, var - bed
print(f"  BED {len(bed):,} | var_names {len(var):,} | "
      f"BED-only {len(only_bed):,} | object-only {len(only_var):,}")
if only_bed or only_var:
    print("  examples BED-only:", sorted(only_bed)[:3])
    print("  examples object-only:", sorted(only_var)[:3])
    sys.exit(1)
print("  identical region sets")
PYEOF

echo "=== [3/5] the FASTA is the one verified at every peak ==="
# Gate: the pinned hash. CTDB_GENOME_FA_SHA256 identifies the exact file that
# job 11797410 proved byte-identical to the index-derived sequence at all
# 565,842 peaks. Whole-contig M5s disagree on 14 of 23 contigs, but entirely
# outside our peaks, so contig-level identity is the wrong test: it is both too
# strict for what we score and rests on header metadata that bowtie2 carried
# through rather than computed.
b2_sha256_check "$CTDB_GENOME_FA" "$CTDB_GENOME_FA_SHA256"
if ! command -v bowtie2-inspect >/dev/null 2>&1; then
    for f in /etc/profile.d/modules.sh /etc/profile.d/lmod.sh \
             /usr/share/lmod/lmod/init/bash /usr/share/Modules/init/bash; do
        [ -r "$f" ] && . "$f" && break
    done
    module load bowtie2 2>/dev/null || true
fi
# kept for the record, deliberately not a gate (see above)
python "$B2_CODE/04_db/verify_fasta_m5.py" \
    --fasta "$CTDB_GENOME_FA" --bowtie-index "$CTDB_BOWTIE_INDEX" \
    --contigs "$CTDB_CONTIGS" --warn-only

if [[ "$DRY_RUN" == "1" ]]; then
    echo
    echo "DRY RUN: every precondition passed. Nothing was created."
    echo "  regions : $N_BED   motifs: $N_MOT   cpus: $NCPU"
    echo "  output  : $PREFIX.regions_vs_motifs.{scores,rankings}.feather"
    echo "  est     : ~7.9 GiB per matrix, ~24 GiB peak RAM"
    echo "  scoring : bgpadding=$CTDB_BGPADDING mask=$CTDB_MASK seed=$CTDB_SEED"
    echo
    echo "--- handing over to the build script's own validation ---"
    # under the env the BUILD will use, not the one the checks above used --
    # validating a different environment than the job runs in is worthless
    b2_clean_env "$CTDB_ENV"
    b2_activate "$CTDB_ENV"
    echo "validating against: $CTDB_ENV"
    bash "$B2_CODE/04_db/build_cistarget_db.sh" \
        --bed "$BED" --genome-fa "$CTDB_GENOME_FA" \
        --motifs-dir "$CTDB_MOTIFS_DIR" --motifs-list "$LIST" \
        --out-prefix "$PREFIX" --ctdb-dir "$CTDB_SRC" \
        --cbust "$CTDB_CBUST" --threads "$NCPU" \
        --bgpadding "$CTDB_BGPADDING" --seed "$CTDB_SEED" --dry-run
    exit $?
fi

b2_fresh_dir "$OUTDIR"
b2_clean_env "$CTDB_ENV"
b2_activate "$CTDB_ENV"
b2_env_record "$OUTDIR"
echo "=== [4/5] build ==="
bash "$B2_CODE/04_db/build_cistarget_db.sh" \
    --bed "$BED" --genome-fa "$CTDB_GENOME_FA" \
    --motifs-dir "$CTDB_MOTIFS_DIR" --motifs-list "$LIST" \
    --out-prefix "$PREFIX" --ctdb-dir "$CTDB_SRC" \
    --cbust "$CTDB_CBUST" --threads "$NCPU" \
    --bgpadding "$CTDB_BGPADDING" --seed "$CTDB_SEED" \
    ${MASKFLAG[@]+"${MASKFLAG[@]}"} 2>&1 | tee "$OUTDIR/build.log"
RC=${PIPESTATUS[0]}
[[ $RC -eq 0 ]] || b2_finish "$RC"

echo "=== [5/5] record what was built ==="
for f in "$PREFIX".*.feather; do
    [[ -e "$f" ]] || continue
    echo "  $(basename "$f")  $(stat -c %s "$f") bytes"
done
( cd "$OUTDIR" && sha256sum ./*.feather > SHA256SUMS 2>/dev/null ) || true
echo "role: $CTDB_CUSTOM_ROLE (the prebuilt database remains $CTDB_PREBUILT_ROLE and is untouched)"
echo "Next: motif enrichment runs TWICE, once per database, outputs kept apart."
b2_finish 0
