#!/usr/bin/env bash
#SBATCH --job-name=b2_db_regions
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err
# =============================================================================
# S5 step 1 (G2 inputs; change 8): region list of the precomputed SCREEN cisTarget DB
# that build 2 will use, read from the ARC rankings feather -- plus the 02 atac.h5ad
# var-name digest that the local audit compares against stage-27 (S5 step 2 premise).
# =============================================================================
#  1. assert feather size == CTX_RANKINGS_BYTES (before any read)
#  2. sha256-check ATAC_H5AD (pinned) before reading its var names
#  3. fetch_db_regions.py --local <feather>: seeks to the Arrow IPC footer and reads
#     only it (~121 MB for this DB, build-1 note), regex-parses chr:start-end field
#     names, asserts the known count for hg38_screen_v10_clust (1,837,304; the
#     script's built-in KNOWN_COUNTS), writes a parquet (pyarrow is in SCPLUS_ENV).
#  4. var-name digest of ATAC_H5AD (h5py, var index only; X is never touched)
#  5. RECORD-ONLY sha256 of the 35 GB feather (it has no pin; value offered for a later pin):
#     $RUN_DIR/$D_DB/rankings_feather.sha256 -- one line, sha256sum format '<sha256>  <feather path>'
# Output: $RUN_DIR/$D_DB/ (fresh) -> Ted rsyncs it back for the local audit
#         (scripts/10_local_db_audit.py in the session folder).
#
# Submit (Ted, from RUN_DIR):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2 && \
#   sbatch /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/b2_db_regions.sbatch
# =============================================================================
set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init db_regions

FEATHER="$CISTARGET_DB_DIR/$DB_PREFIX.regions_vs_motifs.rankings.feather"
[[ -f "$FEATHER" ]] || b2_die "missing DB feather: $FEATHER"
fsize="$(stat -c %s "$FEATHER" 2>/dev/null || stat -f %z "$FEATHER")"
[[ "$fsize" == "$CTX_RANKINGS_BYTES" ]] || \
    b2_die "feather size $fsize != CTX_RANKINGS_BYTES $CTX_RANKINGS_BYTES: $FEATHER"
echo "size OK   $fsize bytes  $FEATHER"
b2_sha256_check "$ATAC_H5AD" "$ATAC_H5AD_SHA256"

OUT="$RUN_DIR/$D_DB"
b2_fresh_dir "$OUT"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
cd "$OUT" || b2_die "cannot cd $OUT"

rc=0
# --- 3. region list -----------------------------------------------------------------
python "$B2_CODE/04_db/fetch_db_regions.py" --local "$FEATHER" \
    --out "$OUT/screen_db_regions_build2.parquet" 2>&1 | tee "$OUT/fetch_db_regions.log"
rc_fetch=${PIPESTATUS[0]}
(( rc_fetch == 0 )) || { echo "ERROR: fetch_db_regions.py exit $rc_fetch" >&2; rc=1; }

# --- 4. 02 var-name digest (same definition as scripts/10_local_db_audit.py) ----------
python - "$ATAC_H5AD" "$OUT/atac02_var_names.json" <<'PYEOF' 2>&1 | tee "$OUT/var_digest.log"
import hashlib, json, sys
import h5py
path, out = sys.argv[1], sys.argv[2]
with h5py.File(path, "r") as f:
    var = f["var"]
    k = var.attrs.get("_index", "_index")
    k = k.decode() if isinstance(k, bytes) else str(k)
    names = [v.decode() if isinstance(v, bytes) else str(v) for v in var[k][:]]
def digest(seq):
    return hashlib.sha256(("\n".join(seq) + "\n").encode("utf-8")).hexdigest()
rec = {"file": path, "n_var": len(names), "n_unique": len(set(names)),
       "sha256_ordered": digest(names), "sha256_sorted": digest(sorted(names)),
       "first": names[:3], "last": names[-3:],
       "definition": "sha256(utf8('\\n'.join(var_names) + '\\n')), var index via h5py"}
json.dump(rec, open(out, "w"), indent=2)
print(json.dumps(rec, indent=2))
PYEOF
rc_dig=${PIPESTATUS[0]}
(( rc_dig == 0 )) || { echo "ERROR: var-name digest exit $rc_dig" >&2; rc=1; }

# --- 5. record-only sha256 of the feather --------------------------------------------
if command -v sha256sum >/dev/null 2>&1; then fsha="$(sha256sum "$FEATHER" | cut -d' ' -f1)"
else fsha="$(shasum -a 256 "$FEATHER" | cut -d' ' -f1)"; fi
echo "$fsha  $FEATHER" > "$OUT/rankings_feather.sha256"        # sha256sum format, one line (B5)
{ echo "feather=$FEATHER"; echo "bytes=$fsize"; echo "sha256=$fsha"
  echo "note=record only; build2.env pins size (CTX_RANKINGS_BYTES), not sha256"; } > "$OUT/feather_info.txt"
cat "$OUT/rankings_feather.sha256" "$OUT/feather_info.txt"

( cd "$OUT" && if command -v sha256sum >/dev/null 2>&1; then H="sha256sum"; else H="shasum -a 256"; fi
  find . -type f ! -name SHA256SUMS | LC_ALL=C sort | while IFS= read -r f; do $H "$f"; done > SHA256SUMS )
echo "-------------------------------------------------------------"
echo "next: rsync $OUT back to the Mac and run scripts/10_local_db_audit.py (session folder)"
b2_finish "$rc"
