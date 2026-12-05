#!/usr/bin/env python3
"""
Symbol-overlap check between the paired object's RNA genes and a genome annotation (build-2 decision B3).

This is the overlap report of `build_genome_annotation.py --check-against`, without the UCSC download
that script performs first: it reads the scRNA var_names of a paired .h5mu (h5py, names only) and the
Gene column of an EXISTING genome_annotation.tsv (the pinned file the SCENIC+ run uses), and prints the
same numbers. get_search_space intersects on the Gene column without erroring on an empty result, so a
low overlap means a silently tiny search space. Advisory, as in build 1: exit 0 unless the inputs cannot
be read; the < 50% warning is the original script's.

    python 03_pipeline/annotation_symbol_overlap.py --h5mu ACC_GEX.h5mu --annotation genome_annotation.tsv
"""
import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5mu", type=Path, required=True)
    ap.add_argument("--annotation", type=Path, required=True)
    a = ap.parse_args()
    import h5py
    import pandas as pd
    with h5py.File(a.h5mu, "r") as fh:
        idx = fh["mod/scRNA/var"].attrs.get("_index", "_index")
        idx = idx.decode() if isinstance(idx, bytes) else idx
        raw = fh[f"mod/scRNA/var/{idx}"][:]
    rna = {x.decode() if isinstance(x, bytes) else str(x) for x in raw}
    genes = set(pd.read_table(a.annotation, usecols=["Gene"])["Gene"].astype(str))
    hit = rna & genes
    frac = len(hit) / max(len(rna), 1)
    print(f"annotation           : {a.annotation}")
    print(f"RNA var_names        : {len(rna):,}")
    print(f"annotation genes     : {len(genes):,}")
    print(f"matched              : {len(hit):,}  ({frac:.1%} of RNA)")
    if frac < 0.5:
        print("WARNING: fewer than half the RNA genes are in the annotation -- get_search_space would build a "
              "silently tiny search space. Check the symbol namespace (Ensembl IDs vs HGNC symbols).")
    else:
        print(f"unmatched sample     : {sorted(rna - genes)[:8]}  (non-coding / deprecated symbols expected; "
              "the annotation is protein-coding only)")
    sys.exit(0)


if __name__ == "__main__":
    main()
