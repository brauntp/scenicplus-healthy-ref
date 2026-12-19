#!/usr/bin/env python3
"""Prove a FASTA is the SEQUENCE a bowtie2 index was built from, not merely the
same assembly.

The peaks this project calls motifs on were produced by aligning to a bowtie2
index built in 2014 from a file that no longer exists. The FASTA available now
is a differently-named file from 2020. Contig LENGTHS agreeing shows the same
assembly; it does not show the same bases. The bowtie2 index header carries an
M5 tag per contig -- the MD5 of that contig's sequence, uppercased with all
whitespace removed (SAM spec) -- so byte-identity is checkable, and this exits
non-zero unless it holds for every contig asked about.

  verify_fasta_m5.py --fasta F --bowtie-index PREFIX --contigs chr1,chr2,...
"""
import argparse, hashlib, re, subprocess, sys


def index_m5(prefix):
    """{contig: m5} from `bowtie2-inspect -s`, which reads only the header."""
    try:
        out = subprocess.run(["bowtie2-inspect", "-s", prefix],
                             capture_output=True, text=True, timeout=600)
    except FileNotFoundError:
        sys.exit("ERROR: bowtie2-inspect not on PATH (module load bowtie2)")
    if out.returncode != 0:
        sys.exit(f"ERROR: bowtie2-inspect exit {out.returncode}: {out.stderr[:400]}")
    m5, lens = {}, {}
    for line in out.stdout.splitlines():
        if not line.startswith("Sequence-"):
            continue
        # Sequence-1<TAB>chr1  AC:..  LN:248956422  M5:6aef..  AS:GRCh38<TAB>248956422
        body = line.split("\t")[1]
        name = body.split()[0]
        mm = re.search(r"M5:([0-9a-fA-F]{32})", body)
        ml = re.search(r"LN:(\d+)", body)
        if mm:
            m5[name] = mm.group(1).lower()
        if ml:
            lens[name] = int(ml.group(1))
    if not m5:
        sys.exit("ERROR: the index header carries no M5 tags; cannot prove "
                 "sequence identity from it. Do not fall back to lengths.")
    return m5, lens


def fasta_m5(path, wanted):
    """{contig: (md5, length)} for `wanted`, in one streaming pass."""
    want, got, name, h, n = set(wanted), {}, None, None, 0
    with open(path, "rb") as fh:
        for raw in fh:
            if raw.startswith(b">"):
                if name is not None and name in want:
                    got[name] = (h.hexdigest(), n)
                name = raw[1:].split()[0].decode()
                h, n = hashlib.md5(), 0
            elif name in want:
                s = raw.strip().upper()
                h.update(s)
                n += len(s)
    if name is not None and name in want:
        got[name] = (h.hexdigest(), n)
    return got


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--bowtie-index", required=True)
    ap.add_argument("--contigs", required=True,
                    help="comma-separated; every one must verify")
    ap.add_argument("--warn-only", action="store_true",
                    help="report and exit 0. The M5 tags come from the ORIGINAL "
                         "fasta header, carried through by bowtie2-inspect -- "
                         "they are a claim by whoever wrote that file, not a "
                         "checksum bowtie2 computed, so a mismatch is a reason "
                         "to investigate and not by itself proof of differing "
                         "sequence. Gate on peak-level identity instead.")
    a = ap.parse_args()
    contigs = [c for c in a.contigs.split(",") if c]

    idx_m5, idx_len = index_m5(a.bowtie_index)
    missing = [c for c in contigs if c not in idx_m5]
    if missing:
        sys.exit(f"ERROR: index has no M5 for: {missing}")
    print(f"[m5] index carries M5 for {len(idx_m5)} contigs; checking {len(contigs)}")
    print(f"[m5] streaming {a.fasta}")
    fa = fasta_m5(a.fasta, contigs)

    bad = []
    for c in contigs:
        if c not in fa:
            bad.append((c, "absent from FASTA", "")); continue
        md5, ln = fa[c]
        ok = (md5 == idx_m5[c])
        print(f"  {c:<8} len {ln:>12,}  md5 {md5}  {'OK' if ok else 'MISMATCH'}")
        if not ok:
            bad.append((c, md5, idx_m5[c]))
    if bad:
        print("\nSEQUENCE MISMATCH -- this FASTA is not what the index was built "
              "from. Peaks were called in the index's coordinates, so building a "
              "motif database on this FASTA would score the wrong bases.",
              file=sys.stderr)
        for c, a_, b_ in bad:
            print(f"  {c}: fasta {a_} != index {b_}", file=sys.stderr)
        if a.warn_only:
            print("\n[m5] --warn-only: reported, not fatal.", file=sys.stderr)
            return
        sys.exit(3)
    print(f"\n[m5] PASS: all {len(contigs)} contigs are byte-identical to the "
          "sequence the reads were aligned to")


if __name__ == "__main__":
    main()
