#!/usr/bin/env python3
"""Compare two FASTAs at exactly the peak positions, and say HOW they differ.

Whole-contig MD5s told us 14 of 23 contigs differ between the standard GRCh38
analysis-set FASTA and the sequence inside the bowtie2 index the ATAC reads were
aligned to. That is the wrong question for building a motif database: what
matters is whether they differ AT OUR PEAKS, and if so whether the difference is
masking (one file has N where the other has bases) or genuinely different bases.

  masking only  -> the masked file simply cannot produce reads there, so peaks
                   in those positions should not exist; the unmasked file is
                   usable and is the better one to cite.
  real changes  -> the files describe different sequence at positions we score,
                   and only the sequence the reads were aligned to is correct.

Two streaming passes (one per FASTA) hashing each peak, then a third targeted
pass that re-reads only the peaks that differ. Memory stays in the tens of MB.

  compare_peak_sequences.py --fasta-a A.fa --fasta-b B.fa --bed peaks.bed \
      --name-a standard --name-b from_index --out report.tsv
"""
import argparse, collections, hashlib, sys


def load_bed(path):
    """{contig: [(start, end, id), ...]} with 0-based half-open BED coords."""
    by = collections.defaultdict(list)
    n = 0
    for line in open(path):
        if not line.strip() or line.startswith(("#", "track")):
            continue
        c = line.rstrip("\n").split("\t")
        by[c[0]].append((int(c[1]), int(c[2]), f"{c[0]}:{c[1]}-{c[2]}"))
        n += 1
    return by, n


def iter_contigs(path, wanted):
    """Yield (name, sequence_bytes_uppercased) for contigs in `wanted`."""
    name, buf = None, []
    with open(path, "rb") as fh:
        for raw in fh:
            if raw.startswith(b">"):
                if name in wanted:
                    yield name, b"".join(buf).upper()
                name = raw[1:].split()[0].decode()
                buf = []
            elif name in wanted:
                buf.append(raw.strip())
    if name in wanted:
        yield name, b"".join(buf).upper()


def hash_peaks(path, bed, label):
    out = {}
    seen = set()
    for contig, seq in iter_contigs(path, set(bed)):
        seen.add(contig)
        for s, e, pid in bed[contig]:
            out[pid] = hashlib.md5(seq[s:e]).digest()
        print(f"  [{label}] {contig}: {len(bed[contig]):,} peaks", file=sys.stderr)
    missing = set(bed) - seen
    if missing:
        sys.exit(f"ERROR: {path} has no contig(s) {sorted(missing)}")
    return out


def fetch(path, bed, wanted_ids):
    want_by_contig = collections.defaultdict(list)
    for contig, items in bed.items():
        for s, e, pid in items:
            if pid in wanted_ids:
                want_by_contig[contig].append((s, e, pid))
    got = {}
    for contig, seq in iter_contigs(path, set(want_by_contig)):
        for s, e, pid in want_by_contig[contig]:
            got[pid] = seq[s:e]
    return got


def classify(a, b):
    if len(a) != len(b):
        return "length"
    diffs = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
    all_a_n = all(a[i] == b"N"[0] for i in diffs)
    all_b_n = all(b[i] == b"N"[0] for i in diffs)
    if all_a_n and not all_b_n:
        return "a_masked"
    if all_b_n and not all_a_n:
        return "b_masked"
    if all_a_n and all_b_n:
        return "both_n"
    return "real_base_change"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta-a", required=True)
    ap.add_argument("--fasta-b", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--name-a", default="A")
    ap.add_argument("--name-b", default="B")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-report", type=int, default=50)
    a = ap.parse_args()

    bed, n = load_bed(a.bed)
    print(f"[bed] {n:,} peaks over {len(bed)} contigs", file=sys.stderr)
    ha = hash_peaks(a.fasta_a, bed, a.name_a)
    hb = hash_peaks(a.fasta_b, bed, a.name_b)
    diff = sorted(p for p in ha if ha[p] != hb[p])
    print(f"\npeaks compared : {len(ha):,}")
    print(f"identical      : {len(ha)-len(diff):,}")
    print(f"differing      : {len(diff):,}  ({len(diff)/len(ha):.4%})")

    if not diff:
        with open(a.out, "w") as fh:
            fh.write("peak\tclass\n")
        print("\nThe two FASTAs are IDENTICAL at every peak. Whole-contig MD5s "
              "differ elsewhere, but nothing we score is affected.")
        return 0

    seqs_a = fetch(a.fasta_a, bed, set(diff))
    seqs_b = fetch(a.fasta_b, bed, set(diff))
    kinds = collections.Counter()
    with open(a.out, "w") as fh:
        fh.write(f"peak\tclass\tn_mismatched_bases\tn_N_{a.name_a}\tn_N_{a.name_b}\n")
        for pid in diff:
            x, y = seqs_a[pid], seqs_b[pid]
            k = classify(x, y)
            kinds[k] += 1
            nd = sum(1 for p, q in zip(x, y) if p != q) if len(x) == len(y) else -1
            fh.write(f"{pid}\t{k}\t{nd}\t{x.count(b'N'[0])}\t{y.count(b'N'[0])}\n")
    print("\nhow they differ:")
    for k, v in kinds.most_common():
        print(f"  {k:<18} {v:,}")
    print(f"\n  a_masked = {a.name_a} has N where {a.name_b} has bases")
    print(f"  b_masked = {a.name_b} has N where {a.name_a} has bases")
    print("  real_base_change = neither is N; the sequences genuinely disagree")
    print(f"\nwrote {a.out}")
    if kinds["real_base_change"] or kinds["length"]:
        print("\nREAL SEQUENCE DISAGREEMENT at peaks we score. Only the sequence "
              "the reads were aligned to can be used.", file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
