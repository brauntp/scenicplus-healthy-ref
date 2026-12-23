#!/usr/bin/env bash
# =============================================================================
# tests/test_arm_coverage_report.sh -- 05_report/arm_coverage_report.py
# =============================================================================
#   tests/test_arm_coverage_report.sh <new run dir> <PYTHON BINARY>
#
# The script exists to stop one specific misreading: an eRegulon missing from the
# comparison arm being called absent in healthy when the prebuilt database simply
# could not represent its regions. So the fixtures are built around that case --
# an eRegulon absent from the comparison arm whose regions are mostly
# unmeasurable, and one absent whose regions are fully measurable. The two must
# come out at opposite ends of the same file.
# Refuses if <run dir> exists.
# =============================================================================
set -uo pipefail
RUN="${1:?usage: test_arm_coverage_report.sh <new run dir> <PYTHON BINARY>}"
PY="${2:?PYTHON BINARY}"
[[ -e "$RUN" ]] && { echo "refusing: $RUN exists"; exit 2; }
[[ -x "$PY" ]] || { echo "refusing: python '$PY' not executable"; exit 2; }
SRC="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$RUN"; RUN="$(cd "$RUN" && pwd)"
S="$SRC/05_report/arm_coverage_report.py"
N_PASS=0; N_FAIL=0
ok()  { echo "PASS  $*"; N_PASS=$((N_PASS+1)); }
bad() { echo "FAIL  $*"; N_FAIL=$((N_FAIL+1)); }

# --- fixtures -------------------------------------------------------------- #
# BLIND: absent from comparison, 1 of 4 regions measurable  -> cannot be read
# SEEN : absent from comparison, 4 of 4 measurable          -> a real absence
# BOTH : present in both arms
hdr=$'Region\tGene\tTF\tis_extended\teRegulon_name'
{ echo "$hdr"
  for i in 1 2 3 4; do echo -e "chr1:${i}000-${i}500\tG$i\tBLIND\tFalse\tBLIND_direct_+/+"; done
  for i in 5 6 7 8; do echo -e "chr1:${i}000-${i}500\tG$i\tSEEN\tFalse\tSEEN_direct_+/+"; done
  for i in 9 10;     do echo -e "chr1:${i}000-${i}500\tG$i\tBOTH\tFalse\tBOTH_direct_+/+"; done
} > "$RUN/disc.tsv"
{ echo "$hdr"
  for i in 9 10; do echo -e "chr1:${i}000-${i}500\tG$i\tBOTH\tFalse\tBOTH_direct_+/+"; done
  echo -e "chr1:11000-11500\tG11\tCONLY\tFalse\tCONLY_direct_+/+"
  # SAME TF as the discovery-only SEEN eRegulon, OPPOSITE sign. Matching arms by
  # TF would call SEEN_direct_+/+ present here; it is not. An activator in one
  # arm and a repressor in the other is not the same finding.
  echo -e "chr1:5000-5500\tG5\tSEEN\tFalse\tSEEN_direct_-/+"
} > "$RUN/comp.tsv"
{ echo "chrom,start,end,region_id,healthy_arm,sets"
  echo "chr1,1000,1500,chr1:1000-1500,measurable,x"
  for i in 2 3; do echo "chr1,${i}000,${i}500,chr1:${i}000-${i}500,unmeasurable_in_prebuilt_db,x"; done
  # a region the audit never scored: NOT measurable, and counted separately
  echo "chr1,4000,4500,chr1:4000-4500,not_in_audit,x"
  for i in 5 6 7 8 9 10; do echo "chr1,${i}000,${i}500,chr1:${i}000-${i}500,measurable,x"; done
} > "$RUN/cov.csv"

# The comparison arm's TF universe: every fixture TF EXCEPT BLIND. So BLIND is
# absent from that arm because it COULD NOT be called there, while SEEN is absent
# having been testable -- the distinction the column exists for.
printf 'BOTH\nSEEN\nCONLY\n' > "$RUN/tf_univ.txt"
run() { "$PY" "$S" --discovery "$RUN/disc.tsv" --comparison "$RUN/comp.tsv" \
        --comparison-tf-names "$RUN/tf_univ.txt" \
        --coverage "$@" --out-dir "$RUN/out" > "$RUN/log.txt" 2>&1; }

echo "== the report =="
rm -rf "$RUN/out"
if run "$RUN/cov.csv"; then ok "exit 0"; else bad "exit 0"; tail -5 "$RUN/log.txt"; fi
A="$RUN/out/absent_from_comparison.tsv"
grep -q "^ARM COVERAGE REPORTED" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "marker line" || bad "marker line"
[[ "$(awk 'NR==2{print $1}' "$A")" == "BLIND_direct_+/+" ]] && ok "least measurable eRegulon is listed FIRST" || { bad "ordering"; head -3 "$A"; }
[[ "$(awk 'NR==3{print $1}' "$A")" == "SEEN_direct_+/+" ]] && ok "fully measurable absence listed last" || { bad "ordering 2"; head -3 "$A"; }
[[ "$(wc -l < "$A")" == "3" ]] && ok "exactly the 2 discovery-only eRegulons (BOTH excluded)" || { bad "absent count"; cat "$A"; }
awk -F'\t' 'NR==2{exit !($7=="0.25")}' "$A" && ok "BLIND frac_measurable = 0.25" || { bad "BLIND fraction"; head -2 "$A"; }
awk -F'\t' 'NR==3{exit !($7=="1.0")}' "$A" && ok "SEEN frac_measurable = 1.0" || { bad "SEEN fraction"; sed -n 3p "$A"; }
awk -F'\t' 'NR==2{exit !($5=="1")}' "$A" && ok "BLIND counts its not_in_audit region separately" || { bad "not_in_audit count"; head -2 "$A"; }
grep -qE "not in the audit +: 1" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "report states the not_in_audit total" || { bad "not_in_audit total"; grep audit "$RUN/out/ARM_COVERAGE_REPORT.txt"; }
grep -q "CONLY_direct" "$RUN/out/comparison_only_eregulons.tsv" && ok "comparison-only eRegulon reported" || bad "comparison-only"
grep -q "SEEN_direct_-/+" "$RUN/out/comparison_only_eregulons.tsv" && ok "same TF, opposite sign counts as a DIFFERENT eRegulon" || { bad "sign matching"; cat "$RUN/out/comparison_only_eregulons.tsv"; }
grep -q "NO CUTOFF IS APPLIED" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "states that no threshold was applied" || bad "no-cutoff statement"
awk -F'\t' '$1=="BLIND_direct_+/+"{exit !($9=="False")}' "$A" && ok "BLIND: TF absent from the comparison universe -> False" || { bad "universe column BLIND"; head -2 "$A"; }
awk -F'\t' '$1=="SEEN_direct_+/+"{exit !($9=="True")}' "$A" && ok "SEEN: TF present in the comparison universe -> True" || { bad "universe column SEEN"; sed -n 3p "$A"; }
grep -qE "TF not in comparison db +: 1 \(1 TF\(s\): BLIND\)" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "report names the untestable TF" || { bad "untestable count"; grep "comparison db" "$RUN/out/ARM_COVERAGE_REPORT.txt"; }
grep -qE "TF present, not called +: 1" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "report counts the testable absence" || { bad "testable count"; grep "not called" "$RUN/out/ARM_COVERAGE_REPORT.txt"; }
grep -q "Read tf_in_comparison_universe FIRST" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "report says to read the universe column first" || bad "reading order guidance"
grep -qE "in BOTH arms +: 1" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "counts the shared eRegulon" || { bad "shared count"; grep BOTH "$RUN/out/ARM_COVERAGE_REPORT.txt"; }

echo "== refusals and edge cases =="
rm -rf "$RUN/out"
sed 's/^Region/RegionX/' "$RUN/disc.tsv" > "$RUN/bad_cols.tsv"
"$PY" "$S" --discovery "$RUN/bad_cols.tsv" --comparison "$RUN/comp.tsv" --comparison-tf-names "$RUN/tf_univ.txt" --coverage "$RUN/cov.csv" --out-dir "$RUN/out" > "$RUN/c1.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "lacks column" "$RUN/c1.txt" && ok "refuses a renamed column instead of guessing" || { bad "column refusal"; tail -3 "$RUN/c1.txt"; }
{ cat "$RUN/cov.csv"; echo "chr1,1000,1500,chr1:1000-1500,unmeasurable_in_prebuilt_db,x"; } > "$RUN/cov_conflict.csv"
rm -rf "$RUN/out"
"$PY" "$S" --discovery "$RUN/disc.tsv" --comparison "$RUN/comp.tsv" --comparison-tf-names "$RUN/tf_univ.txt" --coverage "$RUN/cov_conflict.csv" --out-dir "$RUN/out" > "$RUN/c2.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "two different healthy_arm" "$RUN/c2.txt" && ok "refuses coverage tables that disagree" || { bad "conflict refusal"; tail -3 "$RUN/c2.txt"; }
: > "$RUN/tf_empty.txt"
rm -rf "$RUN/out"
"$PY" "$S" --discovery "$RUN/disc.tsv" --comparison "$RUN/comp.tsv" --comparison-tf-names "$RUN/tf_empty.txt" --coverage "$RUN/cov.csv" --out-dir "$RUN/out" > "$RUN/c3.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "is empty" "$RUN/c3.txt" && ok "refuses an empty TF universe" || { bad "empty universe refusal"; tail -3 "$RUN/c3.txt"; }
head -8 "$RUN/cov.csv" > "$RUN/cov_short.csv"
rm -rf "$RUN/out"; run "$RUN/cov_short.csv"
grep -qE "not in coverage tables +: [1-9]" "$RUN/out/ARM_COVERAGE_REPORT.txt" && ok "counts regions missing from the coverage tables" || { bad "missing-region count"; grep "coverage tables" "$RUN/out/ARM_COVERAGE_REPORT.txt"; }
# SEEN has 4 regions, 3 of them in the short table and measurable. An unscored
# region is NOT evidence of measurability, so the denominator keeps it: 0.75.
awk -F'\t' '$1=="SEEN_direct_+/+"{exit !($7=="0.75")}' "$RUN/out/absent_from_comparison.tsv" && ok "an unscored region stays in the denominator (0.75, not 1.0)" || { bad "short-coverage fraction"; grep SEEN "$RUN/out/absent_from_comparison.tsv"; }
rm -rf "$RUN/out"; run "$RUN/cov.csv" "$RUN/cov.csv"
[[ $? -eq 0 ]] && ok "the same coverage file twice is not a conflict" || { bad "duplicate file"; tail -3 "$RUN/log.txt"; }

echo "== the sbatch, its gates and its refusals =="
# Same scaffolding as tests/test_aml_scenicplus.sh: a fixture RUN_DIR and a code
# copy whose config points at it. Only the inputs THIS job reads are added.
CODE="$RUN/code"; mkdir -p "$CODE"
( cd "$SRC" && tar --exclude=.git --exclude=__pycache__ -cf - . ) | ( cd "$CODE" && tar -xf - )
"$PY" "$SRC/tests/fixtures_aml_scenicplus.py" make --root "$RUN/fxs" --code "$CODE" >/dev/null 2>&1     || { echo "sbatch fixture failed -- skipping this section"; echo "== result: $N_PASS passed, $N_FAIL failed"; [[ "$N_FAIL" == 0 ]]; exit; }
( cd "$CODE" && git init -q 2>/dev/null; git add -A; git -c user.name=t -c user.email=t@t commit -qm fx --allow-empty >/dev/null )
RD="$RUN/fxs/run"
eval "$(grep -E '^(D_REPORT|D_REGION_ARM|SCPLUS_(DISCOVERY|COMPARISON)_DIR|REGION_ARM_FAMILIES)=' "$CODE/config/aml.sci.env")"
mkdir -p "$RD/$SCPLUS_DISCOVERY_DIR" "$RD/$SCPLUS_COMPARISON_DIR" "$RD/$D_REGION_ARM"
cp "$RUN/disc.tsv" "$RD/$SCPLUS_DISCOVERY_DIR/eRegulon_direct.tsv"
cp "$RUN/comp.tsv" "$RD/$SCPLUS_COMPARISON_DIR/eRegulon_direct.tsv"
cp "$RUN/tf_univ.txt" "$RD/$SCPLUS_COMPARISON_DIR/tf_names.txt"
for F in $REGION_ARM_FAMILIES; do cp "$RUN/cov.csv" "$RD/$D_REGION_ARM/$F.per_region.csv"; done
printf 'REGION ARM COVERAGE REPORTED\nfixture\n' > "$RD/$D_REGION_ARM/REGION_ARM_RESULT.txt"
SB="$CODE/slurm/aml_arm_coverage_report.sbatch"
export B2_CODE="$CODE" B2_ENV="$CODE/config/aml.sci.env"
sb() { ( cd "$RD" && bash "$SB" ); }

mv "$RD/$D_REGION_ARM/REGION_ARM_RESULT.txt" "$RUN/marker.saved"
sb > "$RUN/sb_nomarker.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "gate marker missing" "$RUN/sb_nomarker.txt" && ok "sbatch refuses without the coverage marker" || { bad "coverage gate"; tail -3 "$RUN/sb_nomarker.txt"; }
mv "$RUN/marker.saved" "$RD/$D_REGION_ARM/REGION_ARM_RESULT.txt"

mv "$RD/$SCPLUS_COMPARISON_DIR/eRegulon_direct.tsv" "$RUN/comp.saved"
sb > "$RUN/sb_noereg.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "eRegulon table missing" "$RUN/sb_noereg.txt" && ok "sbatch refuses when an arm has no eRegulon table" || { bad "eRegulon gate"; tail -3 "$RUN/sb_noereg.txt"; }
mv "$RUN/comp.saved" "$RD/$SCPLUS_COMPARISON_DIR/eRegulon_direct.tsv"

EXTRA="$RD/$D_REGION_ARM/NotAFamily.per_region.csv"; cp "$RUN/cov.csv" "$EXTRA"
sb > "$RUN/sb_extrafam.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "per_region.csv files exist but" "$RUN/sb_extrafam.txt" && ok "sbatch refuses a coverage family not named in the config" || { bad "family count gate"; tail -3 "$RUN/sb_extrafam.txt"; }
mv "$EXTRA" "$RUN/extra.saved"

mv "$RD/$SCPLUS_COMPARISON_DIR/tf_names.txt" "$RUN/tfn.saved"
sb > "$RUN/sb_notf.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "tf_names.txt" "$RUN/sb_notf.txt" && ok "sbatch refuses without the comparison arm's TF universe" || { bad "tf_names gate"; tail -3 "$RUN/sb_notf.txt"; }
mv "$RUN/tfn.saved" "$RD/$SCPLUS_COMPARISON_DIR/tf_names.txt"

sb > "$RUN/sb_run.txt" 2>&1 && ok "sbatch exit 0" || { bad "sbatch exit 0"; tail -8 "$RUN/sb_run.txt"; }
O="$RD/$D_REPORT/arm_coverage"
for F in ARM_COVERAGE_REPORT.txt discovery_eregulon_coverage.tsv absent_from_comparison.tsv comparison_only_eregulons.tsv SHA256SUMS; do
    [[ -s "$O/$F" ]] && ok "sbatch wrote $F" || bad "sbatch output $F"
done
( cd "$O" && sha256sum -c SHA256SUMS >/dev/null 2>&1 ) && ok "SHA256SUMS verifies" || bad "SHA256SUMS verifies"
sb > "$RUN/sb_again.txt" 2>&1
[[ $? -ne 0 ]] && grep -q "refusing to overwrite" "$RUN/sb_again.txt" && ok "sbatch refuses to overwrite an existing report" || { bad "overwrite guard"; tail -3 "$RUN/sb_again.txt"; }

echo "== result: $N_PASS passed, $N_FAIL failed"
[[ "$N_FAIL" == 0 ]]
