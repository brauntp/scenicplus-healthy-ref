# CORRECTION — the verdict in `characterize_dropped.log` is off the wrong statistic

Place this file beside `characterize_dropped.log` in any output folder of
`04_db/characterize_dropped.py` produced before repo commit `6080655`.

## What the log says, and why it is wrong

`characterize_dropped.log` prints:

    VERDICT: CUSTOM DATABASE JUSTIFIED

That verdict was taken from the **unmatched** cell-type specificity effect of
**+0.152**. Every comparison in that log is unmatched: representable and
dropped peaks are compared as they fall, and dropped peaks are systematically
the less prevalent of the two. Prevalence and specificity are coupled, so an
unmatched specificity effect largely measures that confound rather than the
question A6 asks.

The **prevalence-matched** test, in the same output folder, reports the
opposite:

    VERDICT: PRECOMPUTED DATABASE IS ADEQUATE

from a matched effect of **-0.0265** (p = 4.4e-23, 93,281 pairs) by cell type,
and **-0.0459** (p = 3.3e-66) by patient, against the healthy reference's own
comparator of **-0.0195**.

**The matched reading is the one the A6 decision rests on.** The unmatched
verdict should never have been printed and carries no weight.

## Which folder is authoritative

`01_db_characterize_fixed`, not `01_db_characterize`.

The `_fixed` run carries the by-patient specificity through to the per-peak
table, so the matched test could run on both readings; the original run wrote
that reading only to the summary, where the matched test could not reach it.

Note that `characterize_dropped.log` is **byte-identical in both folders**
(sha256 `112c006b...`): the fix changed the data and the per-peak table, not
the log. So the log under-reports its own folder, and an identical log in
`_fixed` is not evidence that nothing changed. Compare
`dropped_characterization.per_peak.csv`, which differs between them.

In `_fixed` the matched verdicts are in two files, one per reading:
`reanalyze_dropped_celltype.log` and `reanalyze_dropped_patient_id.log`.

## Why the log was not edited

`characterize_dropped.log` is itself hash-pinned in `SHA256SUMS` in both
folders. Editing it would invalidate the checksums over the whole output
folder. This note is a new file, not listed in `SHA256SUMS`, so those
checksums remain valid and verifiable.

## The fix

From commit `6080655` onward, `characterize_dropped.py` prints no verdict at
all, labels its table as the unmatched comparison it is, and names
`reanalyze_dropped.py` as where the verdict comes from. Its `summary.json`
carries `verdict: null` and a `verdict_source` field.
`tests/check_aml_chardropped.py` fails if a verdict line ever returns.
