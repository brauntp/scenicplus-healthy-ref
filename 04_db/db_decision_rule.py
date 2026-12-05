#!/usr/bin/env python3
"""
G2 -- evaluate the S5 cisTarget-database decision rule (build 2; change 8). Local, stdlib only.

The rule was fixed BEFORE the measurement (DECISIONS_scenicplus_build2.md, S5 item 4):
    keep the precomputed SCREEN database iff
      (a) representable fraction >= ~80%           (build 1: 81.2% of 393,832 peaks)
      (b) prevalence-matched effect <= 0           (build 1: -0.0195)
    otherwise return to Ted before any custom build.

This script decides NOTHING else. It reads
    --audit-summary    <prefix>.summary.json from 04_db/peak_overlap_audit.py
                       (verdict.n_representable / peak_set.n_peaks)
    --matched-summary  dropped_stratified.summary.json from 04_db/reanalyze_dropped.py
                       (matched.effect = rank-biserial of specificity, dropped vs
                       retained, at 1:1 matched prevalence -- the statistic that gave
                       build 1's -0.0195)
and prints KEEP or BACK-TO-TED.

'~80%' is not a sharp line: any representable fraction inside the closed band
[--borderline-lo, --borderline-hi] (default 0.79-0.81) is reported as
'borderline -> Ted' and the outcome is BACK-TO-TED, whatever side of 0.80 it falls.
Thresholds default to DB_RULE_MIN_REPRESENTABLE / DB_RULE_MAX_MATCHED_EFFECT read from
--env (config/build2.env); explicit flags override.

Exit: 0 KEEP | 1 BACK-TO-TED | 2 input error.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

BUILD1 = {"representable": 0.812, "n_peaks": 393_832, "n_representable": 319_802,
          "matched_effect": -0.0195, "matched_p": 7e-07, "matched_pairs": 43_332}


def read_env(path: Path) -> dict:
    """KEY=value lines of build2.env (comments and quotes stripped; nothing executed)."""
    out = {}
    for raw in path.read_text().splitlines():
        s = raw.strip()
        if not s or s.startswith("#") or "=" not in s:
            continue
        k, v = s.split("=", 1)
        v = v.split("#", 1)[0].strip().strip('"').strip("'")
        out[k.strip()] = v
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--audit-summary", type=Path, required=True)
    ap.add_argument("--matched-summary", type=Path, required=True)
    ap.add_argument("--env", type=Path, default=None,
                    help="config/build2.env (source of the two thresholds)")
    ap.add_argument("--min-representable", type=float, default=None)
    ap.add_argument("--max-matched-effect", type=float, default=None)
    ap.add_argument("--borderline-lo", type=float, default=0.79)
    ap.add_argument("--borderline-hi", type=float, default=0.81)
    ap.add_argument("--out", type=Path, default=None,
                    help="optional: also write the decision record as JSON here "
                         "(refuses to overwrite)")
    a = ap.parse_args(argv)

    env = read_env(a.env) if a.env else {}
    try:
        tmin = a.min_representable if a.min_representable is not None \
            else float(env["DB_RULE_MIN_REPRESENTABLE"])
        tmax = a.max_matched_effect if a.max_matched_effect is not None \
            else float(env["DB_RULE_MAX_MATCHED_EFFECT"])
    except KeyError as e:
        print(f"ERROR: threshold {e} not given and not in --env", file=sys.stderr)
        return 2
    if not a.borderline_lo <= tmin <= a.borderline_hi:
        print(f"ERROR: threshold {tmin} lies outside the borderline band "
              f"[{a.borderline_lo}, {a.borderline_hi}]", file=sys.stderr)
        return 2
    if a.out is not None and a.out.exists():
        print(f"ERROR: {a.out} exists; refusing to overwrite", file=sys.stderr)
        return 2

    try:
        au = json.loads(a.audit_summary.read_text())
        mt = json.loads(a.matched_summary.read_text())
        n_peaks = int(au["peak_set"]["n_peaks"])
        n_rep = int(au["verdict"]["n_representable"])
        frac_ov = au["inputs"]["fraction_overlap"]
    except (OSError, KeyError, ValueError, TypeError) as e:
        print(f"ERROR: cannot read inputs: {type(e).__name__}: {e}", file=sys.stderr)
        return 2
    frac = n_rep / n_peaks if n_peaks else float("nan")
    m = mt.get("matched")
    n_mt = mt.get("n_peaks")

    reasons, outcome = [], "KEEP"
    # consistency guards (inputs, not a decision): same peak set, approved overlap rule
    if n_mt is not None and int(n_mt) != n_peaks:
        reasons.append(f"INPUT MISMATCH: audit has {n_peaks:,} peaks, matched test "
                       f"{int(n_mt):,}")
    if float(frac_ov) != 0.4:
        reasons.append(f"INPUT MISMATCH: audit fraction_overlap {frac_ov}, approved 0.4")

    # rule (a)
    if a.borderline_lo <= frac <= a.borderline_hi:
        ra = "BORDERLINE -> Ted"
        reasons.append(f"(a) representable {frac:.6f} inside borderline band "
                       f"[{a.borderline_lo}, {a.borderline_hi}]")
    elif frac >= tmin:
        ra = "PASS"
    else:
        ra = "FAIL"
        reasons.append(f"(a) representable {frac:.6f} < {tmin}")
    # rule (b)
    if not m or m.get("effect") is None:
        rb, eff = "NOT AVAILABLE", None
        reasons.append("(b) matched test absent (reanalyze_dropped.py found < 200 "
                       "matched pairs and fell back to stratification); the approved "
                       "statistic does not exist")
    else:
        eff = float(m["effect"])
        if eff != eff:                                       # NaN
            rb = "NOT AVAILABLE"
            reasons.append("(b) matched effect is NaN")
        elif eff <= tmax:
            rb = "PASS"
        else:
            rb = "FAIL"
            reasons.append(f"(b) matched effect {eff:+.4f} > {tmax}")
    if reasons:
        outcome = "BACK-TO-TED"

    L = []
    L.append("=" * 78)
    L.append("G2  S5 cisTarget database decision rule (fixed before measurement)")
    L.append("=" * 78)
    L.append(f"audit summary   : {a.audit_summary}")
    L.append(f"matched summary : {a.matched_summary}")
    L.append(f"thresholds      : (a) representable >= {tmin} (borderline band "
             f"[{a.borderline_lo}, {a.borderline_hi}] -> Ted);  (b) matched effect <= {tmax}")
    L.append("")
    L.append(f"{'':<34}{'build 2':>22}{'build 1':>22}")
    L.append(f"{'peaks audited':<34}{n_peaks:>22,}{BUILD1['n_peaks']:>22,}")
    L.append(f"{'representable':<34}{n_rep:>22,}{BUILD1['n_representable']:>22,}")
    L.append(f"{'(a) representable fraction':<34}{frac:>22.6f}{BUILD1['representable']:>22.4f}")
    if m:
        L.append(f"{'(b) prevalence-matched effect':<34}"
                 f"{(f'{eff:+.4f}' if eff is not None else 'n/a'):>22}{BUILD1['matched_effect']:>+22.4f}")
        L.append(f"{'    matched pairs':<34}{int(m.get('n_pairs', 0)):>22,}{BUILD1['matched_pairs']:>22,}")
        L.append(f"{'    p':<34}{float(m.get('p', float('nan'))):>22.2e}{BUILD1['matched_p']:>22.2e}")
        L.append(f"{'    prevalence ratio drop/ret':<34}{float(m.get('prevalence_ratio', float('nan'))):>22.4f}{'1.0000':>22}")
    else:
        L.append(f"{'(b) prevalence-matched effect':<34}{'NOT AVAILABLE':>22}{BUILD1['matched_effect']:>+22.4f}")
    L.append(f"{'reanalyze verdict (context only)':<34}{str(mt.get('verdict', '?'))[:40]:>22}")
    L.append("")
    L.append(f"rule (a): {ra}")
    L.append(f"rule (b): {rb}")
    for r in reasons:
        L.append(f"  - {r}")
    L.append("-" * 78)
    L.append(f"OUTCOME: {outcome}" + ("  (keep precomputed SCREEN)" if outcome == "KEEP"
                                      else "  (no custom build without Ted's decision)"))
    L.append("=" * 78)
    print("\n".join(L))

    if a.out is not None:
        a.out.write_text(json.dumps(dict(
            outcome=outcome, rule_a=ra, rule_b=rb, representable_fraction=frac,
            n_representable=n_rep, n_peaks=n_peaks, matched_effect=eff,
            thresholds=dict(min_representable=tmin, max_matched_effect=tmax,
                            borderline=[a.borderline_lo, a.borderline_hi]),
            reasons=reasons, build1=BUILD1,
            inputs=dict(audit_summary=str(a.audit_summary),
                        matched_summary=str(a.matched_summary))), indent=2))
    return 0 if outcome == "KEEP" else 1


if __name__ == "__main__":
    sys.exit(main())
