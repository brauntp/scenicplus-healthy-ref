# Stage 06_link_calls: decision log

Rulings by Ted Braun on the SCENIC+ arm's link calls. An entry is added only with wording he has approved.
The run of a list is described by the commit and config named in its entry; nothing here changes code.

The first list (self-renewal, calls of record 2026-12-25, tag `aml-link-calls-v1`) was ruled on 2026-12-24
(eight design rulings, the calibration design, the six cutoff settings, the five control intervals). Those
rulings are recorded in the comments of `config/aml.env` and in the lab's project records, not in this file.

## Second list: the pinned GO list (2026-12-30)

List: `config/go_list_GOrelease-2026-08-05_v1.tsv`, 4,074 GENCODE v47 gene ids, sha256
6977921d3414c3a112ae3ff337cd84fefa36902ccad1a08b402dd1a9f8631cf3. Config `config/aml_link_calls_go_pinned.env`,
which sources `config/aml.env` and changes only the list keys, the expected counts and the output folder
(`07_link_calls_go_pinned/`). The entry numbers LC-G1 to LC-G5 are this log's; the lab's session record
numbers the same rulings 17 to 21.

**LC-G1. Design of the second-list run (2026-12-30 07:02, "approve All, 3B").**
1. The list is committed to `config/` as a byte copy; its sha256 is checked at commit and by each job.
   `config/aml.env` is not edited.
2. Genes are matched by Ensembl gene id: a list id is matched to the v47 record with the same id once the
   version is removed (`_PAR_Y` records left out). Everything is keyed by id; symbols are annotation, so a
   symbol may repeat. A list id absent from the RNA object is reported and not tested. The first list's
   invocation must stay byte-identical on the fixture.
3. The null pool is not redrawn for this list: the first run's 20,000-peak pool is read as a pinned input.
   A gene on both lists must then reproduce the first run's statistics (calibration job) and calls (calling
   job); both are gates.
4. The calibration job runs on this list and calls nothing. Its held-out null rates and its observed and
   expected counts under the set rules, for the whole list, the genes on this list only and the genes on
   both lists, go to Ted before any call is used.
5. Compute: SLURM `batch`, environment `scplus-pairing`; requests are set at submission.

**LC-G2. Ties, expected candidate counts (2026-12-30 07:31, "Approve plan").**
A null position can rest on a tie between a candidate value and a reference-null value. The shared-gene
gates accept a row whose reference value lies inside this run's tie band (nulls within 1e-6 of the observed
value counted as below or as at-or-above); such rows are counted, and every pair whose call rests on a tie
is listed in `tie_dependent_calls.tsv`. No statistic and no call is changed, and ties are not broken by a
fixed rule. Expected candidate counts for this list: 4,074 list ids; 418,076 list pairs; 3,755 genes used;
250,673 candidate pairs; 167,496 candidate peaks (commit 1aef71e).

**LC-G3. The cutoffs stand for this list (2026-12-30 08:25, "approve").**
Seen first: calibration job 11860112 at 1aef71e. Under the six cutoffs of 2026-12-24, expected by chance
(held-out null rate x candidate pairs) against observed: Route W 80.5 against 304; Route B 1,190.9 against
6,095. On the genes on this list only, about 28% of Route W pairs and 21% of Route B pairs are what the null
predicts. Ruling: the six cutoffs are unchanged for this list, and the calling job may run. The eight
expected call counts are tied to the calibration job's own per-gene counts, not to its printed table, which
prints positions to five decimals and overcounts Route B by two pairs (commit 8d188b7).

**LC-G4. A candidate pair with no SCENIC+ rho is annotated, not a stop (2026-12-30 09:06, "go").**
Calling job 11860117 (8d188b7) stopped before any table: 31 candidate pairs, all of one gene (PAX1), are in
`region_to_gene_adj.tsv` without a rho. Commit c29aac1: a pair absent from that table still stops the job; a
pair present without a rho is annotated as missing and listed in `pairs_without_scenicplus_rho.tsv`.
Annotation only: no statistic, call or gate changes.

**LC-G5. Calls of record for this list (2026-12-30 09:55, "approve and update").**
ARC job 11860121 at commit c29aac1, tag `aml-link-calls-go-pinned-v1`. Route W 304 pairs over 236 genes;
Route B 6,095 pairs over 1,670 genes; both 104; either route 6,295 pairs, 1,730 genes, 5,983 peaks. All
gates passed: candidate set 6 of 6; this list's calibration table reproduced, 13 of 13 columns; the 381
genes used in both runs reproduce the first run's calls, 31,930 pairs, 0 rows differing, none needing the
tie band; call counts 8 of 8. No call rests on a tie (28 uncalled Route B pairs sit inside a tie band).
The first list's calls of record are unchanged.

Limits that travel with these calls: the chance shares of LC-G3; the arm is mostly blind to pairs on in 3 to
5 of the 37 patients; of the five control intervals ERG and CEBPA are recovered and GATA2, RUNX1 and SPI1 are
not; 299 list ids are not in the RNA object; PAX1 is untestable. Counts are not comparable with the first
list's run (different gene universe).

Not ruled here: the H3K27ac gate on these calls and the join of the two lists, which belong to the
nomination join (repo `BeatAML-Epi-cRE-calling`).

Record: notebook entry `2026-12-30-scenicplus-link-calls-go-pinned`, dropped 2026-12-30 on a verified
reproduction bundle (scope confirmed by Ted 10:27 and 10:52).
