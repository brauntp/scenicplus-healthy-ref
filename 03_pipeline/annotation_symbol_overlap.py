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
    ap.add_argument("--h5mu", type=Path, default=None)
    ap.add_argument("--annotation", type=Path, required=True)
    # -- AML additions (A8, and the marker half of A10 B) --------------------
    ap.add_argument("--rna-h5ad", type=Path, default=None,
                    help="read gene names from an RNA .h5ad instead of a paired .h5mu, "
                         "so A8 can run BEFORE pairing (execution order step 3)")
    ap.add_argument("--expect-genes", type=int, default=None,
                    help="gate: the object must carry exactly this many genes (AML: 17434)")
    ap.add_argument("--unmatched-out", type=Path, default=None,
                    help="write the full unmatched gene list here (A8: 'unmatched list "
                         "to Ted if not negligible' -- a sample of 8 cannot support that)")
    ap.add_argument("--markers", type=Path, default=None,
                    help="marker TSV with a 'gene' column. Reports which markers are "
                         "ABSENT from the object BY NAME. A10 B keeps healthy's 32 "
                         "markers unchanged, and the AML RNA is a 17,434-gene Flex "
                         "panel against healthy's 34,112, so absence is a live "
                         "possibility that must be measured before the positive "
                         "control is read, not after it.")
    ap.add_argument("--markers-out", type=Path, default=None)
    ap.add_argument("--gene-name-column", default=None,
                    help="read gene names from this var COLUMN instead of the var "
                         "index (AML: gene_name_v44, because the var index is "
                         "Ensembl gene_ids). Refuses a self-named column -- one "
                         "whose every value is the literal column name, which is "
                         "how the AML 02 output carries the broken 'gene_name'.")
    a = ap.parse_args()
    if (a.h5mu is None) == (a.rna_h5ad is None):
        sys.exit("ERROR: pass exactly one of --h5mu or --rna-h5ad")
    import h5py
    import pandas as pd
    src = a.h5mu if a.h5mu is not None else a.rna_h5ad
    grp = "mod/scRNA/var" if a.h5mu is not None else "var"
    if a.gene_name_column is not None:
        import anndata
        if a.h5mu is not None:
            sys.exit("ERROR: --gene-name-column is for --rna-h5ad")
        v = anndata.read_h5ad(src, backed="r").var
        cols = [str(c) for c in v.columns]
        if a.gene_name_column not in cols:
            sys.exit(f"ERROR: --gene-name-column {a.gene_name_column!r} not in var "
                     f"(have: {cols[:14]})")
        col = v.iloc[:, cols.index(a.gene_name_column)].astype(str).str.strip()
        if len(col) and bool((col == a.gene_name_column).all()):
            sys.exit(f"ERROR: --gene-name-column {a.gene_name_column!r} is "
                     "SELF-NAMED: every value is the literal column name. That is "
                     "a header row broadcast into the data, not gene names. STOP.")
        raw = col.to_numpy()
        print(f"gene names from     : var column {a.gene_name_column!r} "
              f"({col.nunique():,} unique of {len(col):,})")
    else:
        with h5py.File(src, "r") as fh:
            if grp not in fh:
                sys.exit(f"ERROR: {src} has no '{grp}' group -- wrong file kind?")
            idx = fh[grp].attrs.get("_index", "_index")
            idx = idx.decode() if isinstance(idx, bytes) else idx
            raw = fh[f"{grp}/{idx}"][:]
    rna = {x.decode() if isinstance(x, bytes) else str(x) for x in raw}
    if a.expect_genes is not None and len(rna) != a.expect_genes:
        print(f"GATE genes FAIL: object carries {len(rna):,} genes, expected "
              f"{a.expect_genes:,}", flush=True)
        sys.exit(3)
    genes = set(pd.read_table(a.annotation, usecols=["Gene"])["Gene"].astype(str))
    hit = rna & genes
    frac = len(hit) / max(len(rna), 1)
    print(f"annotation           : {a.annotation}")
    print(f"RNA var_names        : {len(rna):,}")
    print(f"annotation genes     : {len(genes):,}")
    print(f"matched              : {len(hit):,}  ({frac:.1%} of RNA)")
    print(f"source               : {src}")
    if a.unmatched_out is not None:
        un = sorted(rna - genes)
        a.unmatched_out.parent.mkdir(parents=True, exist_ok=True)
        a.unmatched_out.write_text("\n".join(un) + ("\n" if un else ""))
        print(f"unmatched written    : {a.unmatched_out}  ({len(un):,} symbols)")
    if a.markers is not None:
        mk = pd.read_table(a.markers)
        if "gene" not in mk.columns:
            sys.exit(f"ERROR: --markers {a.markers} has no 'gene' column")
        listed = sorted(set(mk["gene"].astype(str)))
        absent = sorted(set(listed) - rna)
        print(f"markers listed       : {len(listed)}")
        print(f"markers present      : {len(listed) - len(absent)}")
        if absent:
            print(f"markers ABSENT       : {len(absent)} -> {absent}")
            print("  A10 B reports every missing marker by name and prints n/32 beside")
            print("  healthy's value; the positive control must be read against the")
            print("  markers this panel actually carries, not the full list.")
        else:
            print("markers ABSENT       : none")
        if a.markers_out is not None:
            a.markers_out.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame({"gene": listed,
                          "present": [g in rna for g in listed]}).to_csv(
                a.markers_out, sep="\t", index=False)
            print(f"marker table written : {a.markers_out}")
    if frac < 0.5:
        print("WARNING: fewer than half the RNA genes are in the annotation -- get_search_space would build a "
              "silently tiny search space. Check the symbol namespace (Ensembl IDs vs HGNC symbols).")
    else:
        print(f"unmatched sample     : {sorted(rna - genes)[:8]}  (non-coding / deprecated symbols expected; "
              "the annotation is protein-coding only)")
    sys.exit(0)


if __name__ == "__main__":
    main()
