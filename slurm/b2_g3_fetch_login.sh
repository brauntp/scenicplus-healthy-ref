#!/usr/bin/env bash
# =============================================================================
# G3, network half -- run by Ted on an ARC LOGIN node (decision B10)
# =============================================================================
# ARC compute nodes have no outbound HTTPS to api.genome.ucsc.edu (G3 job 11613868 on
# cnode-10-8: 'G3 ERROR'), so the fresh annotation build runs here: one probe request plus
# build_genome_annotation.py (~26 small HTTPS requests, < 20 MB written, about a minute; build 1
# measured 46 s). Nothing else runs here. The comparison against the pinned build-1 files then
# runs as a batch job:  sbatch .../slurm/b2_genome_annotation_check.sbatch prebuilt
#
#   cd /home/groups/MaxsonBraunScratch/braunt/scenicplus_build2 && \
#   bash /home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2/slurm/b2_g3_fetch_login.sh
#
# Writes RUN_DIR/01_genome_annotation_check_fresh/ (fresh; refuses if it exists): fresh/{genome_annotation,
# chromsizes}.tsv, ucsc_probe.json (UCSC response metadata = which knownGene release answered), logs, env
# provenance, and FETCH_DONE (first line 'G3 FETCH DONE', then the sha256 of both files, which the batch
# compare re-verifies). Same code and env (SCPLUS_ENV, by full path) as the batch job would use.
# =============================================================================
set -uo pipefail
B2_CODE="${B2_CODE:-/home/groups/MaxsonLab/braun/analysis/scenicplus-healthy-ref-build2}"
# shellcheck disable=SC1091
source "$B2_CODE/slurm/build2_lib.sh" || exit 1
b2_init g3_fetch_login

OUT="$RUN_DIR/${D_ANNOT}_fresh"
b2_fresh_dir "$OUT"
b2_activate "$SCPLUS_ENV"
b2_env_record "$OUT"
fail() { { echo "G3 FETCH FAILED"; echo "$*"; echo "host: $(hostname)"; } > "$OUT/FETCH_RESULT.txt"; cat "$OUT/FETCH_RESULT.txt"; b2_finish 2; }

python "$B2_CODE/03_pipeline/ucsc_probe.py" "$OUT/ucsc_probe.json" 2>&1 | tee "$OUT/ucsc_probe.log"
(( ${PIPESTATUS[0]} == 0 )) || fail "no usable HTTPS response from api.genome.ucsc.edu on $(hostname) (ucsc_probe.log)"

python "$B2_CODE/03_pipeline/build_genome_annotation.py" \
    --out-dir "$OUT/fresh" --genome hg38 --track knownGene 2>&1 | tee "$OUT/build_genome_annotation.log"
rc=${PIPESTATUS[0]}
(( rc == 0 )) || fail "build_genome_annotation.py exit $rc (build_genome_annotation.log)"

if command -v sha256sum >/dev/null 2>&1; then H=(sha256sum); else H=(shasum -a 256); fi
{
    echo "G3 FETCH DONE"
    ( cd "$OUT/fresh" && "${H[@]}" genome_annotation.tsv chromsizes.tsv )
    echo "host: $(hostname)"
    echo "date: $(date -Is 2>/dev/null || date)"
    echo "code: $B2_CODE ($B2_BRANCH @ $B2_COMMIT)"
} > "$OUT/FETCH_DONE"
cat "$OUT/FETCH_DONE"
echo "Next (batch): sbatch $B2_CODE/slurm/b2_genome_annotation_check.sbatch prebuilt"
b2_finish 0
