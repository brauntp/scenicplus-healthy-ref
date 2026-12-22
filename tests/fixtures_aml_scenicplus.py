#!/usr/bin/env python3
"""
tests/fixtures_aml_scenicplus.py -- fixtures and checks for the AML SCENIC+ arms.
Driven by tests/test_aml_scenicplus.sh, always inside a FRESH run directory.

  make  --root R --code C   a RUN_DIR carrying everything the config stage reads
                            (paired object, the two region-set families, both
                            databases, the shared motif annotation, the pinned
                            annotation + chromsizes, G1 and G3), a fake scenicplus
                            env, and C/config/aml.sci.env = the REAL config/aml.env
                            with only paths, pins and sizes replaced. A key the job
                            needs but aml.env lacks therefore fails here.
  check-config --root R --arm A   the rendered config names THAT arm's database
                            and nothing of the other's
  check-coverage --root R   the region-arm coverage outputs, recomputed

The databases are small files with known hashes: nothing here opens a feather, and
the stages that do (ctx onward) are not run -- their GATES are, which is where the
AML build differs from healthy.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fixtures_topics as ft  # noqa: E402

DAR_SETS = ["B_lymphoid", "Baso_Eo_Mast", "Erythroid_MegE", "Granulocyte_Monocyte",
            "HSPC", "NK", "T", "cDC", "pDC"]            # 9, as EXPECT_DAR_GROUPS
N_TOPICS = 6
N_REGIONS_PER_SET = 40
ARMS = {"discovery": "hg38_aml565k_v10nr_clust_shared",
        "comparison": "hg38_screen_v10_clust"}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def regions(n, start=0):
    return [f"chr1:{(start + i) * 1000}-{(start + i) * 1000 + 500}" for i in range(n)]


def write_bed(path, regs):
    path.write_text("".join(f"{r.split(':')[0]}\t{r.split(':')[1].split('-')[0]}\t"
                            f"{r.split('-')[1]}\n" for r in regs))


def make(root: Path, code: Path) -> None:
    root, code = root.resolve(), code.resolve()
    run = root / "run"
    (run / "jobs").mkdir(parents=True)
    (run / "00_env_check").mkdir()
    (run / "00_env_check" / "G1_RESULT.txt").write_text("G1 PASS\nfixture\n")
    (run / "01_genome_annotation_check").mkdir()
    (run / "01_genome_annotation_check" / "G3_RESULT.txt").write_text("G3 PASS\nfixture\n")
    (run / "02_pairing").mkdir()
    (run / "02_pairing" / "ACC_GEX.h5mu").write_text("fixture paired object\n")

    # region sets: the two approved families, and the audit that scores them
    rs = run / "01_atac" / "region_sets"
    all_regions, dar_files = [], []
    for i, s in enumerate(DAR_SETS):
        (rs / "DARs_lineage").mkdir(parents=True, exist_ok=True)
        regs = regions(N_REGIONS_PER_SET, start=i * N_REGIONS_PER_SET)
        write_bed(rs / "DARs_lineage" / f"{s}.bed", regs)
        all_regions += regs
        dar_files.append(f"{s}.bed")
    for t in range(1, N_TOPICS + 1):
        (rs / "Topics_ntop_5000").mkdir(parents=True, exist_ok=True)
        regs = regions(N_REGIONS_PER_SET, start=(len(DAR_SETS) + t) * N_REGIONS_PER_SET)
        write_bed(rs / "Topics_ntop_5000" / f"Topic{t}.bed", regs)
        all_regions += regs
    (run / "03_dar").mkdir()
    (run / "03_dar" / "DARs_lineage.summary.json").write_text(json.dumps(
        {"family": "DARs_lineage", "sets": [{"group": s, "file": f} for s, f in
                                            zip(DAR_SETS, dar_files)]}, indent=1))
    (run / "04_topics" / "binarize").mkdir(parents=True)
    (run / "04_topics" / "binarize" / "expected_beds.txt").write_text(
        "".join(f"Topic{t}.bed\n" for t in range(1, N_TOPICS + 1)))

    # the audit: every region of every set, two thirds representable
    aud = run / "01_db_audit_local"
    aud.mkdir()
    uniq = sorted(set(all_regions))
    # the real audit's own schema: coordinates as their own columns, which is
    # what region_arm_coverage.py joins on (a 'region' string column is NOT it)
    (aud / "peak_overlap_audit.per_peak.csv").write_text(
        "chrom,start,end,representable\n" + "".join(
            "{},{},{},{}\n".format(r.split(":")[0], r.split(":")[1].split("-")[0],
                                   r.split("-")[1], str(i % 3 != 0))
            for i, r in enumerate(uniq)))

    # the two databases and the annotation they share
    dbs = {}
    for arm, prefix in ARMS.items():
        d = root / f"db_{arm}"
        d.mkdir()
        (d / f"{prefix}.regions_vs_motifs.rankings.feather").write_text(
            f"fixture rankings for {arm}\n")
        (d / f"{prefix}.regions_vs_motifs.scores.feather").write_text(
            f"fixture scores for {arm}\n")
        dbs[arm] = d
    tbl = root / "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
    tbl.write_text("#motif_id\tmotif_name\tgene_name\nm1\tm1\tSPI1\n")
    ann = root / "genome_annotation.tsv"
    ann.write_text("Chromosome\tStart\tEnd\tStrand\tGene\tTranscription_Start_Site\n"
                   "chr1\t1000\t2000\t+\tSYM1\t1000\n")
    chrom = root / "chromsizes.tsv"
    chrom.write_text("Chromosome\tEnd\nchr1\t248956422\n")

    # fake scenicplus env: python with the stubs, plus a `scenicplus` on PATH
    env = root / "fake_conda" / "envs" / "scenicplus"
    (env / "bin").mkdir(parents=True)
    (env / "lib").mkdir()
    (env / "bin" / "python").write_text(
        f'#!/bin/bash\nexport PYTHONPATH="{root / "stubs"}${{PYTHONPATH:+:$PYTHONPATH}}"\n'
        f'export PYTHONDONTWRITEBYTECODE=1\nexec "{sys.executable}" "$@"\n')
    (env / "bin" / "scenicplus").write_text('#!/bin/bash\necho "fixture scenicplus"\n')
    for f in ("python", "scenicplus"):
        os.chmod(env / "bin" / f, 0o755)
    (root / "stubs").mkdir()
    hook = root / "fake_conda" / "etc" / "profile.d"
    hook.mkdir(parents=True)
    (hook / "conda.sh").write_text(ft.FAKE_CONDA_SH)

    repl = {
        "B2_CODE_EXPECTED": code, "RUN_DIR": run,
        "CONDA_BASE": root / "fake_conda", "SCPLUS_ENV": env, "PAIRING_ENV": env,
        "GENOME_ANNOTATION_TSV": ann, "GENOME_ANNOTATION_SHA256": sha(ann),
        "CHROMSIZES_TSV": chrom, "CHROMSIZES_SHA256": sha(chrom),
        "MOTIF_ANNOTATIONS_TBL": tbl, "MOTIF_ANNOTATIONS_SHA256": sha(tbl),
        "REGION_ARM_AUDIT_SHA256": sha(aud / "peak_overlap_audit.per_peak.csv"),
        "CISTARGET_DB_DIR": dbs["comparison"],
    }
    for arm, prefix in ARMS.items():
        u = arm.upper()
        f = dbs[arm] / f"{prefix}.regions_vs_motifs.rankings.feather"
        repl[f"SCPLUS_{u}_DB_DIR"] = dbs[arm]
        repl[f"SCPLUS_{u}_RANKINGS_SHA256"] = sha(f)
        repl[f"SCPLUS_{u}_RANKINGS_BYTES"] = f.stat().st_size
    out, seen = [], set()
    for line in (code / "config" / "aml.env").read_text().splitlines():
        m = re.match(r"^([A-Z0-9_]+)=", line)
        if m and m.group(1) in repl:
            line = f"{m.group(1)}={repl[m.group(1)]}"
            seen.add(m.group(1))
        out.append(line)
    missing = set(repl) - seen
    if missing:
        sys.exit(f"aml.env lacks keys the fixture replaces: {sorted(missing)}")
    (code / "config" / "aml.sci.env").write_text("\n".join(out) + "\n")
    print(f"fixture: {len(DAR_SETS)} DAR sets + {N_TOPICS} topics, "
          f"{len(uniq)} distinct regions, both databases")


def check_config(root: Path, arm: str) -> None:
    C = ft.Checks()
    root = root.resolve()
    import yaml
    wd = root / "run" / (f"05_scenicplus_{arm}")
    cfg = yaml.safe_load((wd / "config.yaml").read_text())
    inp = cfg["input_data"]
    mine, theirs = ARMS[arm], ARMS["comparison" if arm == "discovery" else "discovery"]
    C.ok(mine in inp["ctx_db_fname"] and inp["ctx_db_fname"].endswith(".rankings.feather"),
         f"{arm}: ctx_db_fname is this arm's rankings database")
    C.ok(mine in inp["dem_db_fname"] and inp["dem_db_fname"].endswith(".scores.feather"),
         f"{arm}: dem_db_fname is this arm's SCORES database (not the rankings one)")
    C.ok(f"db_{arm}" in inp["ctx_db_fname"], f"{arm}: the database directory is this arm's")
    blob = (wd / "config.yaml").read_text()
    C.ok(theirs not in blob, f"{arm}: the other arm's database is named nowhere in the config")
    C.ok(Path(inp["path_to_motif_annotations"]).name.startswith("motifs-v10nr_clust-nr"),
         f"{arm}: the shared motif annotation is named")
    C.ok(os.path.exists(inp["path_to_motif_annotations"]), f"{arm}: that annotation exists")
    C.ok(str(root / "run" / "01_atac" / "region_sets") == inp["region_set_folder"].rstrip("/"),
         f"{arm}: region_set_folder is the one approved folder")
    C.ok(cfg["params_data_preparation"]["is_multiome"] is True, f"{arm}: is_multiome stays True")
    C.ok((wd / "genome_annotation.tsv").exists() and (wd / "chromsizes.tsv").exists(),
         f"{arm}: the pinned annotation and chromsizes are staged in the workdir")
    C.done()


def check_coverage(root: Path) -> None:
    import csv
    C = ft.Checks()
    root = root.resolve()
    out = root / "run" / "01_db_region_arm"
    aud = {}
    with open(root / "run" / "01_db_audit_local" / "peak_overlap_audit.per_peak.csv") as fh:
        for row in csv.DictReader(fh):
            aud[(row["chrom"], row["start"], row["end"])] = row["representable"] == "True"
    C.ok((out / "REGION_ARM_RESULT.txt").read_text().startswith("REGION ARM COVERAGE REPORTED"),
         "coverage: the marker the comparison arm's ctx stage gates on")
    for fam, n in (("DARs_lineage", len(DAR_SETS)), ("Topics_ntop_5000", N_TOPICS)):
        per = list(csv.DictReader(open(out / f"{fam}.per_region.csv")))
        C.ok(len(per) > 0, f"{fam}: per-region rows written")
        col = "healthy_arm"
        C.ok(col in per[0], f"{fam}: the per-region flag is called healthy_arm")
        bad = [r for r in per if r[col] == "not_in_audit"]
        C.ok(not bad, f"{fam}: every region was scored by the audit (none not_in_audit)")
        wrong = [r for r in per
                 if (r[col] == "measurable") != aud.get((r["chrom"], r["start"], r["end"]))]
        C.ok(not wrong, f"{fam}: measurable/unmeasurable recomputed from the audit")
        by = list(csv.DictReader(open(out / f"{fam}.by_set.csv")))
        C.ok(len(by) == n, f"{fam}: one row per set ({n})")
    C.ok((out / "SHA256SUMS").exists(), "coverage: outputs are checksummed")
    C.done()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make", "check-config", "check-coverage"])
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--code", type=Path)
    ap.add_argument("--arm")
    a_ = ap.parse_args()
    {"make": lambda: make(a_.root, a_.code),
     "check-config": lambda: check_config(a_.root, a_.arm),
     "check-coverage": lambda: check_coverage(a_.root)}[a_.cmd]()
