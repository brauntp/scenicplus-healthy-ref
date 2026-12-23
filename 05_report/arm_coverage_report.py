#!/usr/bin/env python3
"""
Which eRegulons could the COMPARISON arm even have seen?

WHY THIS EXISTS
---------------
The two arms differ only in the motif database (region_to_gene_adj.tsv is
byte-identical between them, verified 2026-12-23). The prebuilt database the
comparison arm uses represents 411,805 of our 565,842 peaks, so an eRegulon that
appears in the discovery arm and NOT in the comparison arm has two possible
readings:

    the regulation is absent in healthy          <- a finding
    the comparison arm could not test it         <- an artifact of coverage

Nothing in the pipeline's own output tells them apart. This script does, by
joining each eRegulon's regions to the measured per-region coverage
(01_db_region_arm, A12) and reporting, for every eRegulon, how much of it the
prebuilt database can represent at all.

There is a SECOND way the comparison arm can be structurally blind, and it is
not about regions: the TF may not be in that database's motif collection at all.
Measured 2026-12-23: of the 98 TFs behind the discovery-only eRegulons, 9 are
absent from the comparison arm's TF universe, so no coverage would let them be
called there. --comparison-tf-names is therefore REQUIRED, and the column it
produces is the difference between "not called" and "could not be called".

NO THRESHOLD IS APPLIED. The fraction is reported per eRegulon and the sets are
sorted by it; where to draw a line is Ted's decision, not this script's.

Matching across arms is by eRegulon_name (e.g. SPI1_direct_+/+), which encodes
TF, direct/extended and the two signs. The signature names are NOT used: they
carry per-arm region and gene counts, so they can never match across arms.

LOGIN-NODE SAFE: reads the two eRegulon TSVs (~100s of MB) and the coverage
CSVs. It never opens scplusmdata.h5mu.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

MEASURABLE = "measurable"
NOT_IN_AUDIT = "not_in_audit"
NEEDED = ("Region", "TF", "eRegulon_name")


def read_eregulons(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", usecols=lambda c: c in NEEDED, dtype=str)
    missing = [c for c in NEEDED if c not in df.columns]
    if missing:
        sys.exit(f"ERROR: {path} lacks column(s) {missing}. Has: {list(df.columns)}. "
                 "These names come from scenicplus v1.0a2 _format_egrns; if they have "
                 "changed, fix this script rather than guessing a column position.")
    return df


def read_coverage(paths) -> pd.Series:
    frames = []
    for p in paths:
        d = pd.read_csv(p, usecols=["region_id", "healthy_arm"], dtype=str)
        frames.append(d)
    cov = pd.concat(frames, ignore_index=True)
    dup = cov[cov.duplicated("region_id", keep=False)]
    if len(dup):
        conflicting = dup.groupby("region_id")["healthy_arm"].nunique()
        bad = conflicting[conflicting > 1]
        if len(bad):
            sys.exit(f"ERROR: {len(bad)} region(s) carry two different healthy_arm "
                     f"values across the coverage tables, e.g. {list(bad.index[:3])}. "
                     "The coverage run must be from ONE job; mixing runs is how a "
                     "stale flag gets read as current.")
        cov = cov.drop_duplicates("region_id")
    return cov.set_index("region_id")["healthy_arm"]


def per_eregulon(df: pd.DataFrame, cov: pd.Series) -> pd.DataFrame:
    flag = df["Region"].map(cov)
    out = pd.DataFrame({
        "eRegulon_name": df["eRegulon_name"],
        "TF": df["TF"],
        "measurable": (flag == MEASURABLE).astype(int),
        "unknown": flag.isna().astype(int),
        "not_in_audit": (flag == NOT_IN_AUDIT).astype(int),
    })
    g = out.groupby(["eRegulon_name", "TF"], as_index=False).agg(
        n_region_rows=("measurable", "size"),
        n_measurable=("measurable", "sum"),
        n_not_in_audit=("not_in_audit", "sum"),
        n_not_in_coverage_tables=("unknown", "sum"),
    )
    g["frac_measurable"] = g["n_measurable"] / g["n_region_rows"]
    return g.sort_values("frac_measurable")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--discovery", type=Path, required=True,
                    help="the discovery arm's eRegulon_direct.tsv")
    ap.add_argument("--comparison", type=Path, required=True,
                    help="the comparison arm's eRegulon_direct.tsv")
    ap.add_argument("--coverage", type=Path, nargs="+", required=True,
                    help="per_region.csv file(s) written by aml_region_arm_coverage")
    ap.add_argument("--comparison-tf-names", type=Path, required=True,
                    help="the comparison arm's tf_names.txt: its whole TF universe, "
                         "not just the TFs it called. A discovery-only eRegulon whose "
                         "TF is absent here could never have been called in that arm.")
    ap.add_argument("--out-dir", type=Path, required=True)
    a = ap.parse_args(argv)

    cov = read_coverage(a.coverage)
    univ = {ln.strip() for ln in a.comparison_tf_names.read_text().splitlines() if ln.strip()}
    if not univ:
        sys.exit(f"ERROR: {a.comparison_tf_names} is empty. That file is the comparison "
                 "arm's TF universe; an empty one would mark every eRegulon untestable.")
    disc, comp = read_eregulons(a.discovery), read_eregulons(a.comparison)
    disc_e = per_eregulon(disc, cov)
    comp_names = set(comp["eRegulon_name"])
    disc_e["in_comparison_arm"] = disc_e["eRegulon_name"].isin(comp_names)
    disc_e["tf_in_comparison_universe"] = disc_e["TF"].isin(univ)

    a.out_dir.mkdir(parents=True, exist_ok=True)
    disc_e.to_csv(a.out_dir / "discovery_eregulon_coverage.tsv", sep="\t", index=False)
    absent = disc_e[~disc_e["in_comparison_arm"]].copy()
    absent.to_csv(a.out_dir / "absent_from_comparison.tsv", sep="\t", index=False)
    only_comp = sorted(comp_names - set(disc_e["eRegulon_name"]))
    pd.Series(only_comp, name="eRegulon_name").to_csv(
        a.out_dir / "comparison_only_eregulons.tsv", sep="\t", index=False)

    untestable = absent[~absent["tf_in_comparison_universe"]]
    testable = absent[absent["tf_in_comparison_universe"]]
    n_cov_rows = int(disc_e["n_region_rows"].sum())
    lines = [
        "ARM COVERAGE REPORTED",
        "",
        f"discovery eRegulons         : {len(disc_e):,}",
        f"comparison eRegulons        : {len(comp_names):,}",
        f"in BOTH arms                : {int(disc_e['in_comparison_arm'].sum()):,}",
        f"discovery only              : {len(absent):,}",
        f"  TF not in comparison db   : {len(untestable):,} "
        f"({untestable['TF'].nunique()} TF(s): {', '.join(sorted(untestable['TF'].unique())) or '-'})",
        f"  TF present, not called    : {len(testable):,} "
        f"({testable['TF'].nunique()} TF(s))",
        f"comparison only             : {len(only_comp):,}",
        "",
        f"region rows scored          : {n_cov_rows:,}",
        f"  measurable in prebuilt db : {int(disc_e['n_measurable'].sum()):,}",
        f"  not in the audit          : {int(disc_e['n_not_in_audit'].sum()):,}",
        f"  not in coverage tables    : {int(disc_e['n_not_in_coverage_tables'].sum()):,}",
        "",
        "HOW TO READ absent_from_comparison.tsv",
        "  Sorted by frac_measurable, LEAST measurable first. A low fraction means",
        "  the prebuilt database cannot represent most of that eRegulon's regions,",
        "  so its absence from the comparison arm says nothing about healthy. A",
        "  fraction near 1 means the comparison arm could see the regions and did",
        "  not call the eRegulon -- that absence is a result worth following.",
        "  NO CUTOFF IS APPLIED HERE. Where the line falls is Ted's decision.",
        "",
        "  Read tf_in_comparison_universe FIRST. Where it is False the comparison",
        "  arm has no motif for that TF, so it could not have called the eRegulon at",
        "  any coverage, and frac_measurable says nothing. Only rows where it is",
        "  True are absences the comparison arm actually had the means to test.",
        "",
        "  'not in coverage tables' counts regions absent from the per_region files",
        "  given to --coverage. It should be 0 when every region family measured by",
        "  aml_region_arm_coverage is passed in; a non-zero count means a family was",
        "  left out, and those rows are excluded from frac_measurable.",
    ]
    (a.out_dir / "ARM_COVERAGE_REPORT.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
