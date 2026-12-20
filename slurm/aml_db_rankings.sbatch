#!/bin/bash
# Resume a custom-database build at the RANKINGS step (A6).
#
# aml_build_db.sbatch scored all 3,730 motifs (6,094 s of cbust), wrote both
# score orientations, built the rankings in memory, and then died WRITING them:
#   pyarrow.lib.ArrowMemoryError: malloc of size 15104 failed
# -- a 15 kB allocation failing at MaxRSS 20.09 G against --mem=64G. That is not
# resident-memory exhaustion. pyarrow memory-maps the input feathers, which
# consumes address space without appearing in RSS, so an RLIMIT_AS derived from
# --mem is the likely ceiling. This job prints the limits it is actually running
# under, so the mechanism is recorded rather than guessed at a second time.
#
# The scores feather is an intermediate from a FAILED job, so it is not reused
# until checked: this verifies it opens, carries the expected motif and region
# counts, and matches the run that produced it, before converting anything.
#
# Submit FROM RUN_DIR:
#   sbatch --export=ALL,B2_CODE=<clone>,B2_ENV=<clone>/config/aml.env <clone>/slurm/aml_db_rankings.sbatch
#
#SBATCH --job-name=aml_db_rankings
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=200G
#SBATCH --time=06:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err

set -uo pipefail
B2_CODE="${B2_CODE:?set B2_CODE to the AML clone (this script has no healthy default)}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init aml_db_rankings
b2_require_gate "$RUN_DIR/$D_ENV/G1_RESULT.txt" "G1 PASS"

OUTDIR="$RUN_DIR/$D_DBCUSTOM"
PREFIX="$OUTDIR/$CTDB_OUT_BASENAME"
SCORES="$PREFIX.motifs_vs_regions.scores.feather"
RANKINGS="$PREFIX.regions_vs_motifs.rankings.feather"
CONV="$CTDB_SRC/convert_motifs_or_tracks_vs_regions_or_genes_scores_to_rankings_cistarget_dbs.py"

[[ -f "$SCORES" ]] || b2_die "scores db not found: $SCORES (run aml_build_db first)"
[[ -f "$CONV"   ]] || b2_die "converter not found: $CONV"
[[ -e "$RANKINGS" ]] && b2_die "$RANKINGS exists; refusing to overwrite"

b2_clean_env "$CTDB_ENV"
b2_activate "$CTDB_ENV"

echo "=== limits this job actually runs under ==="
echo "  --mem requested : ${SLURM_MEM_PER_NODE:-unset} MB"
echo "  ulimit -v       : $(ulimit -v)   (address space; 'unlimited' rules out RLIMIT_AS)"
echo "  ulimit -m       : $(ulimit -m)"
free -g | sed 's/^/  /'

echo "=== the scores db is an intermediate from a FAILED job: check before reuse ==="
python - "$SCORES" "$CTDB_EXPECT_MOTIFS" "$EXPECT_ATAC_PEAKS" <<'PYEOF' || b2_die "scores db did not verify"
import sys, pyarrow.ipc
# ORIENTATION. The toolkit names a file A_vs_B when the array is B ROWS by A
# COLUMNS, and the trailing name column is named after the ROWS. So
# <prefix>.motifs_vs_regions.scores.feather holds one row per REGION and one
# column per MOTIF, with a 'regions' name column -- the opposite of what the
# filename reads like. SCREEN's regions_vs_motifs.rankings.feather is the same
# rule the other way: 1,837,304 region columns and a 'motifs' name column.
p, want_motifs, want_regions = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
r = pyarrow.ipc.open_file(p)
names = r.schema.names
n_rows = sum(r.get_batch(i).num_rows for i in range(r.num_record_batches))
n_motif_cols = len(names) - 1
print(f"  rows (regions)  : {n_rows:,}   expected {want_regions:,}")
print(f"  columns         : {len(names):,} = {n_motif_cols:,} motifs + 1 name column")
print(f"  name column     : {names[-1]!r}   expected 'regions'")
ok = (n_rows == want_regions) and (n_motif_cols == want_motifs) and names[-1] == "regions"
print("  VERDICT         :", "intact" if ok else "DOES NOT MATCH THE RUN THAT SHOULD HAVE MADE IT")
sys.exit(0 if ok else 1)
PYEOF

echo "=== converting scores -> rankings (seed $CTDB_SEED) ==="
${TIMEV[@]+"${TIMEV[@]}"} python "$CONV" --db "$SCORES" --seed "$CTDB_SEED" 2>&1 \
    | tee "$OUTDIR/rankings.log"
RC=${PIPESTATUS[0]}
[[ $RC -eq 0 ]] || b2_finish "$RC"

[[ -f "$RANKINGS" ]] || b2_die "converter exited 0 but wrote no rankings db"
echo "=== result ==="
for f in "$PREFIX".*.feather; do echo "  $(basename "$f")  $(stat -c %s "$f") bytes"; done
( cd "$OUTDIR" && sha256sum ./*.feather > SHA256SUMS ) || true
echo "role: $CTDB_CUSTOM_ROLE (the prebuilt database remains $CTDB_PREBUILT_ROLE, untouched)"
b2_finish 0
