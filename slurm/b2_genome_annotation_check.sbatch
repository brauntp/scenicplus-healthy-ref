#!/usr/bin/env bash
#SBATCH --job-name=b2_genome_annotation_check
#SBATCH --partition=batch
#SBATCH --exclude=cnode-07-[5-29],cnode-08-[1-35]
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=jobs/%x-%j.out
#SBATCH --error=jobs/%x-%j.err
# =============================================================================
# G3 -- genome-annotation provenance check (S7 item 4; change 8)
# =============================================================================
#  1. sha256-check the pinned build-1 GENOME_ANNOTATION_TSV and CHROMSIZES_TSV
#  2. probe https://api.genome.ucsc.edu from this node (build_genome_annotation.py needs
#     outbound HTTPS: 1 call for chromsizes + 1 per chromosome (25) for knownGene).
#     No network -> 'G3 ERROR' (nothing built; Ted chooses how to proceed).
#  3. fresh build: 03_pipeline/build_genome_annotation.py --out-dir $OUT/fresh
#     (defaults = how build 1 was made per RUNBOOK: --genome hg38, --track knownGene)
#  4. compare fresh vs pinned, both files: identical bytes -> 'G3 PASS';
#     any difference -> 'G3 DIFFER' with row/gene-level differences listed for Ted.
# NOTE: build_genome_annotation.py's own --check-against is NOT a file comparison: it
# takes a PAIRED .h5mu and reports RNA var_name overlap with the Gene column. The
# build-2 ACC_GEX.h5mu does not exist at G3 time (step 3, before pairing), so it is not
# passed here; the fresh-vs-pinned comparison is done by this job (step 4).
# Output: $RUN_DIR/$D_ANNOT/ (fresh): G3_RESULT.txt (first line 'G3 PASS' | 'G3 DIFFER' |
#         'G3 ERROR'), ANNOT_CHECK_REPORT.txt, diff_*.tsv, fresh/, ucsc_probe.json.
#
# Submit (Ted, from RUN_DIR):
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2 && \
#   sbatch /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/b2_genome_annotation_check.sbatch
# =============================================================================
# MODES (decision B10, 2026-12-05): ARC compute nodes have no outbound HTTPS (first G3, job 11613868: G3 ERROR).
#   fetch     (default) steps 1-4 as above, in this job -- only on a node that can reach UCSC.
#   prebuilt  steps 2-3 were run on a LOGIN node by slurm/b2_g3_fetch_login.sh into
#             RUN_DIR/01_genome_annotation_check_fresh/; this job requires its FETCH_DONE marker, re-verifies
#             the sha256 of both fresh files, makes NO network call, and runs step 4 unchanged.
#   sbatch .../slurm/b2_genome_annotation_check.sbatch prebuilt
set -uo pipefail
MODE="${1:-fetch}"
case "$MODE" in fetch|prebuilt) ;; *) echo "usage: sbatch b2_genome_annotation_check.sbatch [fetch|prebuilt]" >&2; exit 2 ;; esac
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init "genome_annotation_check-$MODE"

b2_sha256_check "$GENOME_ANNOTATION_TSV" "$GENOME_ANNOTATION_SHA256"
b2_sha256_check "$CHROMSIZES_TSV"        "$CHROMSIZES_SHA256"

OUT="$RUN_DIR/$D_ANNOT"
if [[ "$MODE" == prebuilt ]]; then
    PRE="$RUN_DIR/${D_ANNOT}_fresh"
    b2_require_gate "$PRE/FETCH_DONE" "G3 FETCH DONE"
    for f in genome_annotation.tsv chromsizes.tsv; do
        want="$(awk -v f="$f" '$2==f {print $1}' "$PRE/FETCH_DONE")"
        b2_sha256_check "$PRE/fresh/$f" "$want"      # the fetched files are exactly what the login step recorded
    done
    FRESH="$PRE/fresh"; PROBE_JSON="$PRE/ucsc_probe.json"
    FETCH_NOTE="fresh build made on a login node by b2_g3_fetch_login.sh ($(grep -E '^(host|date):' "$PRE/FETCH_DONE" | tr '\n' ' '))"
else
    FRESH="$OUT/fresh"; PROBE_JSON="$OUT/ucsc_probe.json"
    FETCH_NOTE="fresh build made in this job"
fi
b2_fresh_dir "$OUT"
[[ "$MODE" == prebuilt ]] && cp -p "$PRE/FETCH_DONE" "$OUT/FETCH_DONE.from_login_node"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
cd "$OUT" || b2_die "cannot cd $OUT"
RESULT="$OUT/G3_RESULT.txt"

finish_sums() {
    ( cd "$OUT" && if command -v sha256sum >/dev/null 2>&1; then H="sha256sum"; else H="shasum -a 256"; fi
      find . -type f ! -name SHA256SUMS | LC_ALL=C sort | while IFS= read -r f; do $H "$f"; done > SHA256SUMS )
}
g3_error() {  # <reason...>
    { echo "G3 ERROR"; echo "$*"; echo "node: $(hostname)  job: ${SLURM_JOB_ID:-nojob}"; } > "$RESULT"
    cat "$RESULT"; finish_sums; b2_finish 2
}

if [[ "$MODE" == fetch ]]; then
    # --- 2. network probe (also records the knownGene track timestamp UCSC reports) --------
    python "$B2_CODE/03_pipeline/ucsc_probe.py" "$PROBE_JSON" 2>&1 | tee "$OUT/ucsc_probe.log"
    (( ${PIPESTATUS[0]} == 0 )) || g3_error "no usable HTTPS response from api.genome.ucsc.edu on $(hostname) (ucsc_probe.log). Nothing was built; build_genome_annotation.py needs outbound HTTPS. Ted chooses where to run the fresh build."

    # --- 3. fresh build ----------------------------------------------------------------------
    python "$B2_CODE/03_pipeline/build_genome_annotation.py" \
        --out-dir "$FRESH" --genome hg38 --track knownGene 2>&1 | tee "$OUT/build_genome_annotation.log"
    (( ${PIPESTATUS[0]} == 0 )) || g3_error "build_genome_annotation.py failed (build_genome_annotation.log)"
fi

# --- 4. compare ----------------------------------------------------------------------------
python - "$GENOME_ANNOTATION_TSV" "$FRESH/genome_annotation.tsv" \
         "$CHROMSIZES_TSV" "$FRESH/chromsizes.tsv" "$OUT" <<'PYEOF' 2>&1 | tee "$OUT/compare.log"
import collections, hashlib, os, sys
a_old, a_new, c_old, c_new, out = sys.argv[1:6]
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()
rep, identical = [], True
for label, old, new in (("genome_annotation", a_old, a_new), ("chromsizes", c_old, c_new)):
    so, sn = sha(old), sha(new)
    lo, ln = open(old).read().splitlines(), open(new).read().splitlines()
    rep.append(f"[{label}]")
    rep.append(f"  pinned build-1 : {old}  sha256 {so}  rows {len(lo) - 1:,} + header")
    rep.append(f"  fresh build-2  : {new}  sha256 {sn}  rows {len(ln) - 1:,} + header")
    if so == sn:
        rep.append("  IDENTICAL (byte-for-byte)")
        continue
    identical = False
    rep.append("  DIFFERENT")
    if lo[:1] != ln[:1]:
        rep.append(f"  header differs: {lo[:1]} vs {ln[:1]}")
    co, cn = collections.Counter(lo[1:]), collections.Counter(ln[1:])
    only_o, only_n = co - cn, cn - co
    rep.append(f"  rows only in build-1: {sum(only_o.values()):,}; only in fresh: {sum(only_n.values()):,}")
    if set(co) == set(cn) and not only_o and not only_n:
        rep.append("  same multiset of rows -> order-only difference")
    for tag, cnt in (("only_build1", only_o), ("only_fresh", only_n)):
        p = os.path.join(out, f"diff_{label}_{tag}.tsv")
        with open(p, "w") as fh:
            fh.write((lo[0] if lo else "") + "\n")
            for row, k in sorted(cnt.items()):
                fh.write((row + "\n") * k)
        rep.append(f"  -> {os.path.basename(p)}")
    if label == "genome_annotation" and lo and ln:
        hdr = lo[0].split("\t")
        if "Gene" in hdr and "Chromosome" in hdr:
            gi, ci = hdr.index("Gene"), hdr.index("Chromosome")
            go = {r.split("\t")[gi] for r in lo[1:]}
            gn = {r.split("\t")[gi] for r in ln[1:]}
            rep.append(f"  genes: build-1 {len(go):,}, fresh {len(gn):,}; only build-1 {len(go - gn):,}, only fresh {len(gn - go):,}")
            rep.append(f"    e.g. only build-1: {sorted(go - gn)[:10]}")
            rep.append(f"    e.g. only fresh  : {sorted(gn - go)[:10]}")
            pco = collections.Counter(r.split("\t")[ci] for r in lo[1:])
            pcn = collections.Counter(r.split("\t")[ci] for r in ln[1:])
            d = {c: pcn.get(c, 0) - pco.get(c, 0) for c in sorted(set(pco) | set(pcn)) if pcn.get(c, 0) != pco.get(c, 0)}
            rep.append(f"  per-chromosome row-count change (fresh - build-1): {d if d else 'none'}")
            with open(os.path.join(out, "diff_genes.tsv"), "w") as fh:
                fh.write("gene\twhere\n")
                for g in sorted(go - gn): fh.write(f"{g}\tonly_build1\n")
                for g in sorted(gn - go): fh.write(f"{g}\tonly_fresh\n")
open(os.path.join(out, "ANNOT_CHECK_REPORT.txt"), "w").write("\n".join(rep) + "\n")
print("\n".join(rep))
sys.exit(0 if identical else 3)
PYEOF
rc_cmp=${PIPESTATUS[0]}
probe_meta="$(python -c 'import json,sys;print(json.load(open(sys.argv[1]))["response_metadata"])' "$PROBE_JSON" 2>/dev/null || echo '?')"
case "$rc_cmp" in
    0) { echo "G3 PASS"; echo "fresh build identical to both pinned build-1 files (genome_annotation.tsv, chromsizes.tsv)"; } > "$RESULT" ;;
    3) { echo "G3 DIFFER"; echo "fresh build differs from pinned build-1 file(s): see ANNOT_CHECK_REPORT.txt and diff_*.tsv. Ted chooses build-1 file vs fresh (S7)."; } > "$RESULT" ;;
    *) g3_error "comparison step failed (compare.log, exit $rc_cmp)" ;;
esac
{ echo "UCSC knownGene response metadata: $probe_meta"; echo "$FETCH_NOTE"; echo "node: $(hostname)  job: ${SLURM_JOB_ID:-nojob}  mode: $MODE"; } >> "$RESULT"
cat "$RESULT"
finish_sums
[[ "$rc_cmp" == 0 ]] && b2_finish 0 || b2_finish 3
