#!/usr/bin/env python3
"""
ucsc_probe.py <out.json> -- can this host reach the UCSC API that build_genome_annotation.py needs? (G3)

One small request (knownGene on chrM). On success writes <out.json> (url, seconds, the response's scalar metadata,
e.g. the track's dataTime -- knownGene is an unversioned alias, so this records which release answered) and exits 0;
on any failure prints the reason and exits 1. Used by slurm/b2_genome_annotation_check.sbatch (fetch mode) and
slurm/b2_g3_fetch_login.sh (login-node fetch, decision B10).
"""
import json
import sys
import time
import urllib.request

URL = "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=knownGene;chrom=chrM"


def main():
    if len(sys.argv) != 2 or sys.argv[1] in ("-h", "--help"):
        print(__doc__)
        sys.exit(0 if len(sys.argv) == 2 else 2)
    t0 = time.time()
    try:
        with urllib.request.urlopen(URL, timeout=60) as fh:
            d = json.loads(fh.read().decode())
    except Exception as e:                                    # noqa: BLE001
        print(f"PROBE FAILED: {type(e).__name__}: {e}")
        sys.exit(1)
    meta = {k: v for k, v in d.items() if not isinstance(v, (list, dict))}
    rec = {"url": URL, "seconds": round(time.time() - t0, 2), "response_metadata": meta}
    json.dump(rec, open(sys.argv[1], "w"), indent=2)
    print(json.dumps(rec, indent=2))
    sys.exit(0)


if __name__ == "__main__":
    main()
