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

## Which folder am I in, and is it authoritative?

**Go by CONTENTS, not by the directory name.** The same two runs are named
differently in the ARC run directory and in the SSD working copy, and in
opposite senses -- the first version of this note named them the SSD way and
was therefore wrong on ARC, where it sat in the authoritative folder telling
the reader that folder was superseded.

**AUTHORITATIVE** -- the folder carries BOTH readings:

    dropped_stratified_celltype.summary.json
    dropped_stratified_patient_id.summary.json
    reanalyze_dropped_celltype.log
    reanalyze_dropped_patient_id.log

and `dropped_characterization.per_peak.csv` has a `specificity_by_patient_id`
column.

**SUPERSEDED** -- the folder carries only:

    dropped_stratified.summary.json
    reanalyze_dropped.log

In that run the by-patient specificity reached the summary but not the
per-peak table, so the prevalence-matched test could never run on it.

As of 2026-12-20, under the ARC run directory
`/home/groups/MaxsonBraunScratch/braunt/scenicplus_aml`:

| path | status |
|---|---|
| `01_db_characterize` | AUTHORITATIVE |
| `01_db_characterize_celltype_only` | superseded |
| `01_db_characterize_celltype_only/01_db_characterize` | authoritative CONTENT, but a stray nested duplicate of the folder above it -- do not cite this path |

On the SSD working copy the same two runs are `01_db_characterize_fixed`
(authoritative) and `01_db_characterize` (superseded): the names are reversed
relative to ARC, which is why this note keys off contents.

`characterize_dropped.log` is **byte-identical in every one of these copies**
(sha256 `112c006b...`). The fix changed the data and the per-peak table, not
the log, so the log under-reports its own folder and an identical log is no
evidence that two folders hold the same run. Compare
`dropped_characterization.per_peak.csv` and the file list instead.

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
