#!/usr/bin/env python3
"""
06_link_calls/linkcalls_lib.py -- shared pieces of the SCENIC+ link-call stage.

Specification: SPEC_scenicplus_link_calls_2026-12-24.md (Ted's rulings 1-8 and the
calibration design of its section 7). Nothing in this module chooses a cutoff.

PROMOTER RULE (ruling 5a as amended; long-range record LR-7)
    A 500 bp peak [start, end) is in a TSS zone when it overlaps +/-2.5 kb of a
    GENCODE v47 transcript TSS. The arithmetic is that of
    2026-12-24-longrange-arm-rebuild/scripts/01_promoter_zone_counts.py:
        tss0 = start-1 of the transcript on '+', end-1 on '-'   (0-based)
        zone overlap  <=>  start - 2500 <= tss0 <= end + 2499
    'protein-coding' is the literal  gene_type "protein_coding"  on the transcript
    line. tests/check_link_calls_realdata.py reproduces that script's spine counts
    (61,594 any-TSS and 37,889 protein-coding of 159,351) with these functions.
"""
import bisect
import collections
import gzip
import hashlib
import re

import numpy as np

FLANK = 2500
_GID = re.compile(r'gene_id "([^"]+)"')
_GNAME = re.compile(r'gene_name "([^"]+)"')
_HGNC = re.compile(r'hgnc_id "([^"]+)"')
_REGION = re.compile(r"^(chr[^:]+):(\d+)-(\d+)$")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def read_tss(gtf_path):
    """Parse transcript lines of a GENCODE GTF.

    Returns a dict with
      any, pc : {chrom: sorted int64 array of distinct tss0}
      nc      : {chrom: (sorted tss0 array, gene_name array)}  non-protein-coding TSSs
      canonical : {gene_id: (chrom, tss0, gene_name, gene_type)} from the transcript
                  tagged Ensembl_canonical (exactly one per gene, asserted)
      hgnc      : {gene_id: hgnc_id on that transcript line, '' when it has none}
    """
    any_, pc = collections.defaultdict(set), collections.defaultdict(set)
    nc = collections.defaultdict(set)
    canonical = {}
    hgnc = {}
    opener = gzip.open if str(gtf_path).endswith(".gz") else open
    with opener(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[2] != "transcript":
                continue
            t = int(p[3]) - 1 if p[6] == "+" else int(p[4]) - 1
            any_[p[0]].add(t)
            is_pc = 'gene_type "protein_coding"' in p[8]
            if is_pc:
                pc[p[0]].add(t)
            else:
                nc[p[0]].add((t, _GNAME.search(p[8]).group(1)))
            if 'tag "Ensembl_canonical"' in p[8]:
                gid = _GID.search(p[8]).group(1)
                if gid in canonical:
                    raise SystemExit(f"ERROR: two Ensembl_canonical transcripts for {gid}")
                canonical[gid] = (p[0], t, _GNAME.search(p[8]).group(1),
                                  "protein_coding" if is_pc else "other")
                h = _HGNC.search(p[8])
                hgnc[gid] = h.group(1) if h else ""
    out = {"any": {c: np.array(sorted(v), dtype=np.int64) for c, v in any_.items()},
           "pc": {c: np.array(sorted(v), dtype=np.int64) for c, v in pc.items()},
           "nc": {}, "canonical": canonical, "hgnc": hgnc}
    for c, v in nc.items():
        s = sorted(v)
        out["nc"][c] = (np.array([x[0] for x in s], dtype=np.int64),
                        np.array([x[1] for x in s], dtype=object))
    return out


def in_zone(chrom, start, end, tss_by_chrom, flank=FLANK):
    """Boolean per interval: start-flank <= some tss0 <= end+flank-1."""
    chrom = np.asarray(chrom, dtype=object)
    start = np.asarray(start, dtype=np.int64)
    end = np.asarray(end, dtype=np.int64)
    out = np.zeros(len(start), dtype=bool)
    for c in set(chrom.tolist()):
        a = tss_by_chrom.get(c)
        if a is None or len(a) == 0:
            continue
        k = chrom == c
        i = np.searchsorted(a, start[k] - flank, side="left")
        ok = i < len(a)
        r = np.zeros(int(k.sum()), dtype=bool)
        r[ok] = a[i[ok]] <= end[k][ok] + flank - 1
        out[k] = r
    return out


def zone_gene_names(chrom, start, end, nc_by_chrom, flank=FLANK):
    """For each interval, the ';'-joined sorted names of the non-protein-coding
    genes with a TSS whose zone the interval overlaps ('' when none)."""
    names = []
    for c, s, e in zip(chrom, start, end):
        got = nc_by_chrom.get(c)
        if got is None:
            names.append("")
            continue
        a, nm = got
        lo = bisect.bisect_left(a, s - flank)
        hi = bisect.bisect_right(a, e + flank - 1)
        names.append(";".join(sorted(set(nm[lo:hi].tolist()))))
    return np.array(names, dtype=object)


def parse_regions(names):
    """'chr:start-end' -> (chrom object array, start, end). Anything else stops."""
    chrom = np.empty(len(names), dtype=object)
    start = np.empty(len(names), dtype=np.int64)
    end = np.empty(len(names), dtype=np.int64)
    for i, n in enumerate(names):
        m = _REGION.match(str(n))
        if m is None:
            raise SystemExit(f"ERROR: region name not of the form chr:start-end: {n!r}")
        chrom[i] = m.group(1)
        start[i] = int(m.group(2))
        end[i] = int(m.group(3))
    return chrom, start, end


def rank_z(X):
    """Column-wise average ranks, centred and scaled to unit (population) variance.
    The mean of the product of two such columns is their Spearman correlation.
    A constant column becomes NaN, so every correlation with it is NaN."""
    from scipy.stats import rankdata
    R = rankdata(np.asarray(X, dtype=np.float64), axis=0)
    R -= R.mean(axis=0, keepdims=True)
    sd = np.sqrt((R * R).mean(axis=0, keepdims=True))
    with np.errstate(invalid="ignore", divide="ignore"):
        R /= np.where(sd > 0, sd, np.nan)
    return R


def partial_r(r_xy, r_xc, r_yc):
    """First-order partial correlation of x and y given c (ranks in -> partial Spearman)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        d = np.sqrt((1.0 - r_xc ** 2) * (1.0 - r_yc ** 2))
        return np.where(d > 0, (r_xy - r_xc * r_yc) / d, np.nan)


def upper_tail_p(obs, null_sorted):
    """(1 + #null >= obs) / (1 + n) against a sorted 1-D null without NaN.
    NaN observations give NaN; an empty null gives NaN."""
    obs = np.asarray(obs, dtype=np.float64)
    n = len(null_sorted)
    if n == 0:
        return np.full(obs.shape, np.nan)
    ge = n - np.searchsorted(null_sorted, obs, side="left")
    p = (1.0 + ge) / (1.0 + n)
    return np.where(np.isnan(obs), np.nan, p)


def nanmedian_mean(X, axis):
    """(median, mean) along axis ignoring NaN; all-NaN slices give NaN.
    Sort-based, because numpy's nanmedian walks the slices one by one in Python
    and the null matrix has millions of them."""
    X = np.moveaxis(np.asarray(X), axis, 0)
    S = np.sort(X, axis=0)                                   # NaN sorts last
    n = np.isfinite(S).sum(0)
    lo = np.clip((n - 1) // 2, 0, None)[None]
    hi = np.clip(n // 2, 0, None)[None]
    med = 0.5 * (np.take_along_axis(S, lo, 0)[0].astype(np.float64)
                 + np.take_along_axis(S, hi, 0)[0].astype(np.float64))
    tot = np.where(np.isfinite(S), S, 0).sum(0, dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = tot / n
    return np.where(n > 0, med, np.nan), np.where(n > 0, mean, np.nan)


def strip_version(x):
    return str(x).split(".", 1)[0]


def unversioned_index(canonical):
    """{gene id without its version: the GTF's gene id}, the _PAR_Y records left out
    (the reading approved for run_arm.py --gene-list-ids, Ted 2026-12-29 12:21).
    Two records under one unversioned id stop."""
    idx = {}
    for gid in canonical:
        if str(gid).endswith("_PAR_Y"):
            continue
        s = strip_version(gid)
        if s in idx:
            raise SystemExit(f"ERROR: two GTF genes share the unversioned id {s}: {idx[s]} and {gid}")
        idx[s] = gid
    return idx
