#!/usr/bin/env python3
"""Per-region healthy-arm coverage for a region-set folder.

WHY THIS EXISTS
---------------
The AML build uses two cisTarget databases with roles fixed before any
enrichment exists: the PREBUILT SCREEN database for comparison against the
healthy reference, and a CUSTOM database on our own peaks for discovery.
The two do not cover the same regions. A region that is testable in the
discovery arm but not in the comparison arm is UNMEASURABLE IN HEALTHY. It
is NOT absent from healthy, and nothing downstream may say that it is.

Without a per-region column saying which, the natural misreading of any
enrichment table is "AML-specific element" for something we simply could
not score on the other side. This script writes that column.

It also exists because the figures that were being quoted for this -- a
distinct-region count, an overall percentage, a worst per-set percentage --
were produced by no committed code. A staged per-set CSV could reproduce
the slot-level numbers but NOT the distinct-region count, which needs
region-level data that was never written down. Numbers in this project
trace to code or they are not used.

JOIN KEY
--------
On COORDINATES, never on the BED name column. The name in a DAR bed is a
within-set rank id (NK_187, Baso_Eo_Mast_740), not a region identifier: the
same genomic region carries a different name in every set it appears in,
and joining on it silently matches nothing. This has bitten this project
once already.

A region not found in the audit at all is its own state, `not_in_audit`,
and is fatal by default. Every region set is drawn from the peak set the
audit covers, so a miss means the inputs disagree -- and a miss that
silently defaulted to `measurable` is exactly the failure the healthy_arm
column is here to prevent.

INPUTS
------
  --audit        peak_overlap_audit.per_peak.csv, which carries chrom/start/
                 end and a `representable` flag against the PREBUILT db
  --region-sets  a folder of BED files, one per set (DARs now, topic
                 region sets later -- the script does not care which)

OUTPUTS
-------
  <out>.per_region.csv  one row per DISTINCT region, its sets, its arm
  <out>.by_set.csv      per-set totals
  <out>.summary.json    counts, each labelled slots or distinct regions
"""
import argparse, csv, hashlib, json, sys
from pathlib import Path

ARM_OK = "measurable"
ARM_NO = "unmeasurable_in_prebuilt_db"   # NOT "absent": see the docstring
ARM_MISSING = "not_in_audit"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_audit(path):
    """(chrom, start, end) -> bool representable."""
    need = {"chrom", "start", "end", "representable"}
    out = {}
    with open(path, newline="") as fh:
        r = csv.DictReader(fh)
        missing = need - set(r.fieldnames or [])
        if missing:
            sys.exit(f"ERROR: {path} lacks column(s) {sorted(missing)}. "
                     f"Has: {r.fieldnames}. This script joins on coordinates, "
                     "so chrom/start/end must be present as their own columns.")
        for row in r:
            key = (row["chrom"], int(row["start"]), int(row["end"]))
            val = str(row["representable"]).strip().lower()
            if val in ("1", "true", "t", "yes"):
                rep = True
            elif val in ("0", "false", "f", "no"):
                rep = False
            else:
                sys.exit(f"ERROR: representable={row['representable']!r} in "
                         f"{path} is neither true nor false.")
            if key in out and out[key] != rep:
                sys.exit(f"ERROR: {path} gives two different representable "
                         f"values for {key}.")
            out[key] = rep
    if not out:
        sys.exit(f"ERROR: {path} held no rows.")
    return out


def read_bed(path):
    """[(chrom, start, end, name)] -- name kept for reporting, never joined on."""
    rows = []
    with open(path) as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                sys.exit(f"ERROR: {path}:{ln} has fewer than 3 tab-separated "
                         f"fields: {line!r}")
            rows.append((f[0], int(f[1]), int(f[2]),
                         f[3] if len(f) > 3 else ""))
    if not rows:
        sys.exit(f"ERROR: {path} held no regions.")
    return rows


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--audit", required=True, type=Path,
                    help="peak_overlap_audit.per_peak.csv")
    ap.add_argument("--audit-sha256", default=None,
                    help="pin the audit file; refuse if it does not match")
    ap.add_argument("--region-sets", required=True, type=Path,
                    help="folder of BED files, one per set")
    ap.add_argument("--bed-glob", default="*.bed")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--allow-not-in-audit", action="store_true",
                    help="downgrade a region missing from the audit from fatal "
                         "to a reported count. Off by default on purpose.")
    ap.add_argument("--expect-sets", type=int, default=None)
    a = ap.parse_args()

    if not a.audit.exists():
        sys.exit(f"ERROR: --audit {a.audit} does not exist.")
    if not a.region_sets.is_dir():
        sys.exit(f"ERROR: --region-sets {a.region_sets} is not a directory.")

    got = sha256(a.audit)
    print(f"[audit] {a.audit}")
    print(f"[audit] sha256 {got}")
    if a.audit_sha256 and got != a.audit_sha256:
        sys.exit(f"ERROR: audit sha256 {got} != expected {a.audit_sha256}. "
                 "Provenance is not established; refusing to proceed.")
    if a.audit_sha256:
        print("[audit] sha256 matches the pin")

    beds = sorted(a.region_sets.glob(a.bed_glob))
    if not beds:
        sys.exit(f"ERROR: no files matching {a.bed_glob} in {a.region_sets}.")
    if a.expect_sets is not None and len(beds) != a.expect_sets:
        sys.exit(f"ERROR: found {len(beds)} region sets, expected "
                 f"{a.expect_sets}: {[b.name for b in beds]}")
    print(f"[sets]  {len(beds)} region sets: {', '.join(b.stem for b in beds)}")

    rep_by_key = read_audit(a.audit)
    print(f"[audit] {len(rep_by_key):,} distinct regions, "
          f"{sum(rep_by_key.values()):,} representable in the prebuilt db")

    # region -> {sets: [...], names: [...], arm: str}
    region = {}
    by_set = []
    for bed in beds:
        name = bed.stem
        rows = read_bed(bed)
        n_rep = n_unrep = n_missing = 0
        for chrom, start, end, rank_id in rows:
            key = (chrom, start, end)
            rep = rep_by_key.get(key)
            if rep is None:
                arm, n_missing = ARM_MISSING, n_missing + 1
            elif rep:
                arm, n_rep = ARM_OK, n_rep + 1
            else:
                arm, n_unrep = ARM_NO, n_unrep + 1
            e = region.setdefault(key, {"sets": [], "names": [], "arm": arm})
            if e["arm"] != arm:
                sys.exit(f"ERROR: {key} resolved to {e['arm']} and {arm}. "
                         "The audit is not self-consistent.")
            e["sets"].append(name)
            e["names"].append(rank_id)
        n = len(rows)
        by_set.append(dict(region_set=name, n_region_slots=n,
                           n_representable=n_rep, n_unusable=n_unrep,
                           n_not_in_audit=n_missing,
                           frac_representable=(n_rep / n) if n else 0.0))
        print(f"  {name:<22}{n:>8,} slots{n_rep:>9,} representable"
              f"{n_rep / n:>9.4f}"
              + (f"   {n_missing:,} NOT IN AUDIT" if n_missing else ""))

    tot_slots = sum(s["n_region_slots"] for s in by_set)
    tot_rep = sum(s["n_representable"] for s in by_set)
    tot_missing = sum(s["n_not_in_audit"] for s in by_set)
    unusable_slots = tot_slots - tot_rep - tot_missing
    distinct = len(region)
    distinct_unusable = sum(1 for v in region.values() if v["arm"] == ARM_NO)
    distinct_missing = sum(1 for v in region.values() if v["arm"] == ARM_MISSING)

    # ---- write ------------------------------------------------------------
    pr = Path(f"{a.out}.per_region.csv")
    with open(pr, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chrom", "start", "end", "region_id", "healthy_arm",
                    "n_sets", "region_sets", "rank_ids"])
        for (chrom, start, end), v in sorted(region.items()):
            w.writerow([chrom, start, end, f"{chrom}:{start}-{end}", v["arm"],
                        len(v["sets"]), ";".join(v["sets"]),
                        ";".join(v["names"])])
    bs = Path(f"{a.out}.by_set.csv")
    with open(bs, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(by_set[0]))
        w.writeheader()
        w.writerows(by_set)

    worst = min(by_set, key=lambda s: s["frac_representable"])
    summary = {
        "audit": str(a.audit), "audit_sha256": got,
        "region_sets_dir": str(a.region_sets),
        "n_region_sets": len(beds),
        "set_names": [b.stem for b in beds],
        # SLOT-level: a region counted once per set it appears in
        "n_region_slots": tot_slots,
        "n_representable_slots": tot_rep,
        "n_unusable_slots": unusable_slots,
        "frac_representable_slots": tot_rep / tot_slots if tot_slots else 0.0,
        # REGION-level: each genomic region counted ONCE across all sets
        "n_distinct_regions": distinct,
        "n_distinct_unusable_regions": distinct_unusable,
        "n_distinct_not_in_audit": distinct_missing,
        "worst_set": worst["region_set"],
        "worst_set_frac_representable": worst["frac_representable"],
        "arm_values": {
            ARM_OK: "testable in BOTH arms",
            ARM_NO: ("testable in the custom discovery db only. UNMEASURABLE "
                     "in the healthy-comparison arm -- NOT absent from healthy"),
            ARM_MISSING: "not present in the audit at all; inputs disagree"},
    }
    Path(f"{a.out}.summary.json").write_text(json.dumps(summary, indent=2))

    print("-" * 74)
    print("SLOT-LEVEL (a region counted once per set it appears in)")
    print(f"  region slots            {tot_slots:>10,}")
    print(f"  representable slots     {tot_rep:>10,}")
    print(f"  unusable slots          {unusable_slots:>10,}")
    print(f"  fraction representable  {tot_rep / tot_slots:>10.4f}")
    print("REGION-LEVEL (each genomic region counted once across all sets)")
    print(f"  distinct regions        {distinct:>10,}")
    print(f"  distinct unusable       {distinct_unusable:>10,}")
    print("  These two are NOT the same number and must never be quoted as")
    print("  one. A region unusable in several sets is several slots and one")
    print("  region. Conflating them is how an unsourced count got loose.")
    print(f"worst set: {worst['region_set']} at "
          f"{worst['frac_representable']:.4f} representable")
    print("-" * 74)
    print(f"  per-region: {pr}")
    print(f"  by-set    : {bs}")
    print(f"  summary   : {a.out}.summary.json")

    if tot_missing and not a.allow_not_in_audit:
        sys.exit(f"ERROR: {tot_missing:,} region slots ({distinct_missing:,} "
                 "distinct) are not in the audit at all. Every region set "
                 "should be drawn from the audited peak set, so this means "
                 "the inputs disagree. Refusing rather than letting them "
                 "default to measurable. Pass --allow-not-in-audit only once "
                 "you know why they are missing.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
