#!/usr/bin/env python3
"""
Choose --min-log2fc from the measured effect-size distribution, then rewrite the
BEDs. No second pass over the accessibility matrix.

WHY THIS EXISTS
---------------
The first real run capped 20 of 21 groups at --max-regions 20,000 (409,796 BED
lines total, 1.04x the entire 393,832-peak set). When almost every group caps,
the cap is choosing the regions and the thresholds are not: each set is an
arbitrary top-N slice by effect size, and 20,000 has no biological meaning.

The FDR filter cannot bind at this scale. With 25,323 metacells a 2% shift in
probability-of-superiority gives p ~ 1e-2 and a 5% shift p ~ 4e-8; oversampling
at 8x makes the p-values anticonservative on top of that (docs/
oversample_null.csv). So --min-log2fc is the only filter doing work, and 0.25
was a guess made before any distribution was in hand.

This reads the .npz that region_sets_from_metacells.py --dump-stats writes and
answers, for a grid of thresholds: how many regions each group keeps, how many
still cap, and how much of the peak set the union covers. Then it writes the
BEDs at your chosen threshold directly from the dump.

Usage
-----
    # what would each threshold give?
    python 01_cistopic/choose_dar_threshold.py --stats 01_atac/dar_stats.npz

    # rewrite the BEDs at a chosen threshold
    python 01_cistopic/choose_dar_threshold.py --stats 01_atac/dar_stats.npz \\
        --min-log2fc 1.0 --out-dir 01_atac/region_sets --write

WHAT TO AIM FOR
---------------
No hard rule, but two anchors. cisTarget runtime scales with total BED lines, so
409,796 across 21 sets is the expensive end. And a region set that is 5% of all
peaks is not "differentially accessible in this cell type" in any useful sense --
it is most of the accessible genome. A few thousand regions per group, with no
group capped, is the regime the method was designed for.
"""
import argparse
import json
import re
import sys
from pathlib import Path

try:
    import numpy as np
except ImportError:                                              # pragma: no cover
    sys.exit("ERROR: needs numpy")


def refine(sig, eff, lo, hi, max_regions, min_usable, step=0.01):
    """Lowest threshold in [lo, hi] that caps no group and STARVES none.

    "Starves" is `< min_usable`, not `== 0`. An earlier version tested `> 0`,
    which reported 2.49 as a clean answer on the real data. The bracketing grid
    rows give min-per-group 473 at t=2.00 and 7 at t=3.00, and counts fall
    monotonically with t, so the smallest set at 2.49 held somewhere between 7
    and 473 regions -- far below the ~2,000 cisTarget needs to score one. The
    exactly-zero test cannot see that: a 7-region set passes `> 0`.
    (The tool printed "median 6,149 regions/group" at 2.49; that is the median
    across groups, not the minimum. The minimum at 2.49 was never printed.)

    The coarse grid overshoots: on a 0.5 step it reported 1.50 where 1.05 also
    worked, discarding regions for nothing. Both the grid path and the
    auto-extend path refine through here so the reported threshold is the real
    minimum, not the first grid point that happened to clear.
    """
    import numpy as _np
    for t in _np.arange(lo, hi + 1e-9, step):
        n = (sig & (eff >= t)).sum(1)
        if n.min() >= min_usable and n.max() <= max_regions:
            return float(t), n
    return None, None


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stats", type=Path, required=True,
                    help=".npz from region_sets_from_metacells.py --dump-stats")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--max-regions", type=int, default=20_000)
    ap.add_argument("--min-usable", type=int, default=2_000,
                    help="a region set smaller than this is reported as "
                         "STARVED, not merely small (default 2000). cisTarget's "
                         "AUC window is ctx_auc_threshold (0.005) of the "
                         "1,837,304-region database, so a set of N regions puts "
                         "N*0.005 regions in that window under the null: 7 "
                         "regions gives 0.04 expected and 473 gives 2.4, at "
                         "which point a NES of 3.0 is noise. ~2,000 is where "
                         "the recovery curve stabilises.")
    ap.add_argument("--top-n", type=int, nargs="+", default=None,
                    help="ignore --min-log2fc and take the top N regions per "
                         "group by effect size (FDR still applied). Use when no "
                         "single threshold serves every group -- which is the "
                         "usual outcome when effect-size distributions differ "
                         "by more than ~20x across groups.")
    ap.add_argument("--grid", type=float, nargs="+",
                    default=[0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0])
    ap.add_argument("--min-log2fc", type=float, default=None,
                    help="chosen threshold; required with --write")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="PARENT region-set directory (a --family subdirectory "
                         "is created inside it)")
    ap.add_argument("--family", default="DARs_cell_type")
    ap.add_argument("--write", action="store_true",
                    help="rewrite the BEDs at --min-log2fc")
    # -- build 2 (SPEC_scenicplus_build2 S6a) ----------------------------------
    ap.add_argument("--require-full", action="store_true",
                    help="with --top-n N --write: write NOTHING (exit 4) unless every "
                         "group has >= N FDR-passing regions (S6a conditional write)")
    ap.add_argument("--require-positive", action="store_true",
                    help="with --top-n N --write: write NOTHING (exit 4) if any region "
                         "that would be written has log2FC <= 0 (build-2 decision B4)")
    ap.add_argument("--expect-groups", type=int, default=None,
                    help="refuse to write (exit 4) unless the stats hold exactly this "
                         "many groups")
    ap.add_argument("--summary-out", type=Path, default=None,
                    help="where the summary JSON goes (default: <out-dir>/"
                         "<family>.summary.json). Build 2 keeps it OUT of "
                         "region_set_folder.")
    ap.add_argument("--independence-from", type=Path, default=None,
                    help="region_sets_from_metacells.py summary JSON; its per-group "
                         "n_independent is copied into this summary")
    ap.add_argument("--provisional-below", type=int, default=None,
                    help="label groups with fewer independent metacells than this "
                         "'provisional' (needs --independence-from)")
    args = ap.parse_args()

    if not args.stats.exists():
        sys.exit(f"ERROR: {args.stats} not found\n"
                 "       Re-run region_sets_from_metacells.py with "
                 "--dump-stats to produce it.")
    z = np.load(args.stats, allow_pickle=False)
    groups = [str(g) for g in z["groups"]]
    eff, q = z["eff"], z["q"]
    chrom, start, end = z["chrom"], z["start"], z["end"]
    n_grp, n_reg = eff.shape

    print("=" * 78)
    print("DAR threshold sweep")
    print("=" * 78)
    print(f"  stats     : {args.stats}")
    print(f"  groups    : {n_grp}   regions: {n_reg:,}")
    print(f"  FDR       : {args.fdr}   cap: {args.max_regions:,}")
    print()

    sig = q <= args.fdr

    if args.top_n is not None:
        print()
        print("  equal-sized sets: no shared threshold, so nothing caps and "
              "nothing starves.")
        print("  The cost is the implied cutoff SPAN -- the range of log2fc at "
              "which a region")
        print("  enters, across groups. A wide span means membership is decided "
              "by rank within")
        print("  a group, not by effect size.")
        print()
        n_avail = sig.sum(1)
        srt = [np.sort(eff[i][sig[i]])[::-1] for i in range(n_grp)]
        print(f"{'N':>8}{'short':>7}{'cutoff lo':>11}{'cutoff hi':>11}"
              f"{'as fold-change':>18}{'AUC-window E[n]':>17}{'BED lines':>12}")
        print("-" * 84)
        for N in sorted(args.top_n):
            short = [(groups[i], int(n_avail[i]))
                     for i in np.flatnonzero(n_avail < N)]
            cut = np.array([srt[i][min(N, int(n_avail[i])) - 1]
                            if n_avail[i] else np.nan for i in range(n_grp)])
            lo_c, hi_c = float(np.nanmin(cut)), float(np.nanmax(cut))
            print(f"{N:>8,}{len(short):>7}{lo_c:>11.2f}{hi_c:>11.2f}"
                  f"{2 ** lo_c:>9.1f}x -{2 ** hi_c:>6.1f}x"
                  f"{N * 0.005:>17.0f}{N * n_grp:>12,}")
        print()
        print(f"  AUC-window E[n] is N x ctx_auc_threshold (0.005): the expected "
              f"regions landing")
        print(f"  in cisTarget's integration window under the null. Below ~10 "
              f"the NES is noise.")
        if len(args.top_n) > 1:
            print()
            print("  Pick one and re-run with a single --top-n N --out-dir DIR "
                  "--write.")
            print("=" * 78)
            return
        short = [(groups[i], int(n_avail[i]))
                 for i in np.flatnonzero(n_avail < args.top_n[0])]
        for g, n in short[:8]:
            print(f"    SHORT {g:<26}{n:>8,} FDR-passing regions")
        # Report (not a gate): FDR-passing regions with log2FC > 0 per group, since a
        # two-sided test also passes depleted regions.
        npos = (sig & (eff > 0)).sum(1)
        print(f"  FDR-passing with log2FC > 0, per group (min {int(npos.min()):,}):")
        for i in np.argsort(npos)[:5]:
            print(f"    {groups[i]:<26}{int(npos[i]):>8,} of {int(n_avail[i]):,}")

        if not args.write:
            print()
            print("  (report only -- add --out-dir DIR --write to write the "
                  "BEDs)")
            print("=" * 78)
            return
        if args.out_dir is None:
            sys.exit("ERROR: --write needs --out-dir")
        if args.expect_groups is not None and n_grp != args.expect_groups:
            print(f"  NOT WRITTEN: {n_grp} groups in the stats, expected "
                  f"{args.expect_groups} -> back to Ted")
            sys.exit(4)
        if args.require_full and short:
            print(f"  NOT WRITTEN (--require-full): {len(short)} group(s) have fewer "
                  f"than {args.top_n[0]:,} FDR-passing regions:")
            for g, n in short:
                print(f"    SHORT {g:<26}{n:>8,}")
            print("  -> back to Ted with the sweep above (S6a).")
            sys.exit(4)
        if args.require_positive:
            # the exact selection _write_beds makes, checked before anything is written
            nonpos = []
            for i in range(n_grp):
                idx = np.flatnonzero(sig[i])
                if idx.size > args.top_n[0]:
                    idx = idx[np.argsort(-eff[i][idx])[:args.top_n[0]]]
                k = int((eff[i][idx] <= 0).sum())
                if k:
                    nonpos.append((groups[i], k))
            if nonpos:
                print(f"  NOT WRITTEN (--require-positive): {len(nonpos)} group(s) would "
                      f"include regions with log2FC <= 0:")
                for g, k in nonpos:
                    print(f"    NONPOS {g:<26}{k:>8,}")
                print("  -> back to Ted (decision B4).")
                sys.exit(4)
        _write_beds(args, groups, eff, sig, chrom, start, end)
        return

    print(f"{'min_log2fc':>11}{'median/grp':>12}{'min':>9}{'max':>9}"
          f"{'capped':>8}{'starved':>9}{'total BED':>12}{'union % peaks':>15}")
    print("-" * 78)
    table = []
    for t in args.grid:
        sel = sig & (eff >= t)
        n = sel.sum(1)
        kept = np.minimum(n, args.max_regions)
        union = sel.any(0).sum()
        row = dict(min_log2fc=float(t), median=int(np.median(n)),
                   min=int(n.min()), max=int(n.max()),
                   n_capped=int((n > args.max_regions).sum()),
                   n_zero=int((n < args.min_usable).sum()),
                   total=int(kept.sum()),
                   union_frac=float(union / n_reg))
        table.append(row)
        print(f"{t:>11.2f}{row['median']:>12,}{row['min']:>9,}{row['max']:>9,}"
              f"{row['n_capped']:>8}{row['n_zero']:>9}{row['total']:>12,}"
              f"{row['union_frac']:>14.1%}")

    print()
    # The first threshold that caps nothing and starves nothing.
    clean = [r for r in table if r["n_capped"] == 0 and r["n_zero"] == 0]
    if clean:
        rec = clean[0]
        # The grid point that cleared is an upper bound, not the answer: refine
        # down to the true minimum so no regions are discarded for nothing.
        below = [x for x in args.grid if x < rec["min_log2fc"]]
        lo = max(below) if below else min(args.grid)
        t_ref, n_ref = refine(sig, eff, lo, rec["min_log2fc"],
                              args.max_regions, args.min_usable)
        if t_ref is not None and t_ref < rec["min_log2fc"] - 1e-9:
            union = (sig & (eff >= t_ref)).any(0).sum()
            head = 1 - n_ref.max() / args.max_regions
            print(f"  FLOOR   {t_ref:.2f}  -- lowest that neither caps nor "
                  f"starves:")
            print(f"          min {int(n_ref.min()):,} / median "
                  f"{int(np.median(n_ref)):,} / max {int(n_ref.max()):,} per "
                  f"group, {int(n_ref.sum()):,} lines, union "
                  f"{union / n_reg:.1%}")
            if head < 0.10:
                print(f"          but the largest group is {head:.0%} from the "
                      f"cap, so this is the")
                print(f"          boundary, not a safe operating point.")
            print(f"  Pick from the table above by what the region sets should "
                  f"MEAN, not by")
            _r = next(r for r in table
                      if r["min_log2fc"] == rec["min_log2fc"])
            print(f"  the floor: {rec['min_log2fc']:.2f} gives min {_r['min']:,} "
                  f"/ median {_r['median']:,} per group, "
                  f"{1 - _r['max'] / args.max_regions:.0%} headroom.")
            rec = dict(min_log2fc=float(t_ref), min=int(n_ref.min()),
                       median=int(np.median(n_ref)), max=int(n_ref.max()),
                       total=int(n_ref.sum()),
                       union_frac=float(union / n_reg))
        else:
            print(f"  lowest threshold with NO capped and NO STARVED group: "
                  f"{rec['min_log2fc']:.2f}")
            print(f"    min {rec.get('min', '?'):,} / median "
                  f"{rec['median']:,} regions per group, "
                  f"{rec['total']:,} BED lines, "
                  f"union {rec['union_frac']:.1%} of peaks")
        print("  Lower keeps more marginal regions but lets the cap choose; "
              "higher is")
        print("  stricter but starves the thinner groups first.")
    else:
        # Auto-extend rather than telling the user to re-run with a wider grid:
        # the dump is already in memory and each extra point costs a boolean
        # reduction, so there is no reason to make this a second invocation.
        print("  No grid point both clears the cap and keeps every group "
              "above --min-usable -- extending automatically:")
        t = max(args.grid)
        rec = None
        for _ in range(24):
            t += 0.5
            sel = sig & (eff >= t)
            n = sel.sum(1)
            n_cap = int((n > args.max_regions).sum())
            # STARVED, not empty: `== 0` let 5.50 be reported as clean while
            # the smallest group held 22 regions -- unscoreable by cisTarget.
            n_zero = int((n < args.min_usable).sum())
            union = sel.any(0).sum()
            print(f"{t:>11.2f}{int(np.median(n)):>12,}{int(n.min()):>9,}"
                  f"{int(n.max()):>9,}{n_cap:>8}{n_zero:>6}"
                  f"{int(np.minimum(n, args.max_regions).sum()):>12,}"
                  f"{union / n_reg:>14.1%}")
            if n_cap == 0 and n_zero == 0:
                t_ref, n_ref = refine(sig, eff, t - 0.5, t, args.max_regions, args.min_usable)
                if t_ref is None:
                    t_ref, n_ref = float(t), n
                un = (sig & (eff >= t_ref)).any(0).sum()
                rec = dict(min_log2fc=float(t_ref),
                           median=int(np.median(n_ref)),
                           min=int(n_ref.min()),
                           total=int(np.minimum(n_ref, args.max_regions).sum()),
                           union_frac=float(un / n_reg))
                break
            if n_zero > 0:
                # Groups start emptying before the cap clears: the two
                # conditions cannot both be met, which is a finding about the
                # thin groups rather than a parameter to keep tuning.
                empt = [groups[i] for i in np.flatnonzero(n < args.min_usable)]
                print()
                if n_cap == 0:
                    # Caps cleared at the same coarse step the thin group
                    # emptied. Do NOT tell the user to retry at a finer step
                    # without checking one exists -- refine here and report
                    # whichever way it comes out.
                    # Search from the LOWEST grid point upward, not just the
                    # last coarse step: the starving group can empty below the
                    # window where caps clear, and a satisfying threshold, if
                    # one exists, may sit under it.
                    lo, hi = min(args.grid), t
                    hit, nf = refine(sig, eff, lo, hi, args.max_regions, args.min_usable)
                    if hit is not None:
                        print(f"  refined between {lo:.2f} and {hi:.2f} at 0.01:")
                        print(f"  lowest threshold with NO capped and NO "
                              f"STARVED group: {hit:.2f}")
                        print(f"    min {int(nf.min()):,} / median "
                              f"{int(np.median(nf)):,} / max {int(nf.max()):,} "
                              f"regions per group, {int(nf.sum()):,} BED lines")
                        # Full dict: the caller prints rec['median'] and
                        # rec['total'], and a bare {min_log2fc} crashed with
                        # KeyError on the real data.
                        rec = dict(min_log2fc=hit, median=int(np.median(nf)),
                                   min=int(nf.min()),
                                   total=int(nf.sum()),
                                   union_frac=float(
                                       (sig & (eff >= hit)).any(0).sum() / n_reg))
                    else:
                        print(f"  NO threshold exists that satisfies both. "
                              f"Refined {lo:.2f}-{hi:.2f} at 0.01 resolution:")
                        print(f"        {', '.join(empt[:5])} starve"
                              f"{'s' if len(empt) == 1 else ''} before the broad "
                              f"groups stop capping.")
                        print("        The two conditions are incompatible on "
                              "this data -- that is a")
                        print("        finding about the thin groups, not a "
                              "parameter to keep tuning.")
                        print("        Options: accept the cap for the broad "
                              "groups (their sets are")
                        print("        top-N slices), drop the starving groups "
                          "via --min-independent, or")
                        print("        use per-group thresholds and record that "
                              "sizes are not comparable.")
                    break
                else:
                    print(f"  STOP: {n_zero} group(s) fall below "
                          f"--min-usable={args.min_usable:,} at {t:.2f} while "
                          f"{n_cap} group(s) still cap.")
                    print(f"        starved: {', '.join(empt[:5])}"
                          + (f" (+{len(empt) - 5} more)" if len(empt) > 5 else ""))
                    print("        No single threshold serves every group: the "
                          "thin groups run out")
                    print("        before the broad ones stop capping.")
                    print()
                    print("  RECOMMENDED: --top-n N, which sidesteps the shared "
                          "threshold entirely.")
                    print("    Every group gets N regions: none caps, none "
                          "starves, and NES values")
                    print("    become comparable across groups (a 20,000-region "
                          "set and a 500-region")
                    print("    set have very different null distributions). The "
                          "binding constraint is")
                    print(f"    the smallest FDR-passing count, "
                          f"{int(sig.sum(1).min()):,} here.")
                    print("    Cost: membership becomes rank-based, so a region "
                          "admitted in one group")
                    print("    would be rejected in another. Run --top-n N to "
                          "see that span.")
                break
        if rec:
            print()
            print(f"  lowest threshold with NO capped and NO STARVED group: "
                  f"{rec['min_log2fc']:.2f}")
            print(f"    min {rec.get('min', '?'):,} / median "
                  f"{rec['median']:,} regions per group, "
                  f"{rec['total']:,} BED lines, "
                  f"union {rec['union_frac']:.1%} of peaks")
        elif rec is None and t >= max(args.grid) + 12:
            print()
            print("  Extended to +12 log2fc without clearing the cap. Something "
                  "is wrong with")
            print("  the effect-size distribution -- inspect the dump directly "
                  "before proceeding.")

    if not args.write:
        print()
        print("  (sweep only -- pass --min-log2fc T --out-dir DIR --write to "
              "rewrite the BEDs)")
        print("=" * 78)
        return

    if args.out_dir is None:
        sys.exit("ERROR: --write needs --out-dir")
    if args.min_log2fc is None and args.top_n is None:
        sys.exit("ERROR: --write needs either --min-log2fc T or --top-n N")

    _write_beds(args, groups, eff, sig, chrom, start, end)


def _write_beds(args, groups, eff, sig, chrom, start, end):
    """Write one BED per group, by --top-n or by --min-log2fc.

    Extracted so the --top-n path can reach it without first running the
    threshold sweep: with --top-n given, every row of that sweep is about
    a shared threshold that is not being used.
    """
    import numpy as np
    outdir = args.out_dir / args.family
    outdir.mkdir(parents=True, exist_ok=True)
    # Remove BEDs from the previous threshold: SCENIC+ globs the directory, so a
    # leftover file becomes a silent extra enrichment run at the old setting.
    stale = sorted(outdir.glob("*.bed"))
    for f in stale:
        f.unlink()
    if stale:
        print(f"\n  removed {len(stale)} BED(s) from the previous threshold")

    print()
    indep = {}
    if args.independence_from is not None:
        _src = json.loads(args.independence_from.read_text())
        indep = {x["group"]: int(x["n_independent"]) for x in _src.get("sets", [])
                 if "n_independent" in x}
        missing = [g for g in groups if g not in indep]
        if missing:
            sys.exit(f"ERROR: --independence-from lacks groups {missing}")
    summary = []
    for i, g in enumerate(groups):
        if args.top_n is not None:
            idx = np.flatnonzero(sig[i])
            capped = False
            _n = args.top_n[0]
            if idx.size > _n:
                idx = idx[np.argsort(-eff[i][idx])[:_n]]
        else:
            sel = sig[i] & (eff[i] >= args.min_log2fc)
            idx = np.flatnonzero(sel)
            capped = idx.size > args.max_regions
            if capped:
                idx = idx[np.argsort(-eff[i][idx])[:args.max_regions]]
        idx = idx[np.lexsort((start[idx], chrom[idx]))]
        safe = re.sub(r"[^0-9A-Za-z_.-]+", "_", g)
        path = outdir / f"{safe}.bed"
        with open(path, "w") as fh:
            for j in idx:
                fh.write(f"{chrom[j]}\t{start[j]}\t{end[j]}\t"
                         f"{safe}_{j}\t{eff[i][j]:.4f}\t.\n")
        rec = dict(group=g, file=path.name, n_regions=int(idx.size),
                   capped=bool(capped),
                   n_fdr_passing=int(sig[i].sum()),
                   n_nonpositive_log2fc=int((eff[i][idx] <= 0).sum()))
        if indep:
            rec["n_independent"] = indep[g]
            if args.provisional_below is not None:
                rec["provisional"] = bool(indep[g] < args.provisional_below)
        summary.append(rec)
        print(f"  {g:<26} {idx.size:>7,} regions"
              + ("  (capped)" if capped else "")
              + (f"  [{rec['n_nonpositive_log2fc']} with log2FC<=0]"
                 if rec["n_nonpositive_log2fc"] else "")
              + ("  provisional" if rec.get("provisional") else ""))

    summary_path = args.summary_out or (args.out_dir / f"{args.family}.summary.json")
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(dict(source=str(args.stats), min_log2fc=args.min_log2fc,
                        provisional_below=args.provisional_below,
                        top_n=args.top_n[0] if args.top_n else None,
                        min_usable=args.min_usable,
                        fdr=args.fdr, max_regions=args.max_regions,
                        rewritten_by="01_cistopic/choose_dar_threshold.py",
                        sets=summary), indent=2))
    tot = sum(s["n_regions"] for s in summary)
    print()
    print(f"  wrote {len(summary)} BEDs, {tot:,} lines total, to {outdir}")
    n_cap = sum(1 for s in summary if s["capped"])
    if n_cap:
        print(f"  WARNING: {n_cap} group(s) still capped at "
              f"{args.max_regions:,} -- raise --min-log2fc further")
    print("=" * 78)


if __name__ == "__main__":
    main()
