#!/usr/bin/env python3
"""
tests/fixtures_link_calls.py -- fixtures and checks for stage 06_link_calls.
Driven by tests/test_link_calls.sh, always inside a FRESH run directory.

  unit                       the promoter-zone arithmetic at its boundaries, the
                             null position and the rank correlation, against values
                             worked out by hand or by scipy
  make  --root R --code C    a RUN_DIR with a small paired object, composition table,
                             search space, GTF and gene list, a fake pairing env, and
                             C/config/aml.lc.env = the REAL config/aml.env with only
                             paths, pins, sizes and expected counts replaced
  check --root R             the calibration outputs, against the fixture's design

FIXTURE DESIGN (seeded; 12 patients, K = 5 cells per metacell)
  4 chromosomes of 2 Mb, a 500 bp peak every 2 kb (4,000 peaks). 16 list genes, 14 with
  search-space rows (+/-100 kb) under the list's own symbol, one more whose list symbol
  is not the object's name (matched by Ensembl id all the same), and one whose id is
  not in the object. Protein-coding and lncRNA TSSs give all three peak classes.
  Planted pairs, all distal and outside every TSS zone:
    W   LG01 x its peak  -- co-vary WITHIN every patient, no patient-level shift
    B   LG02 x its peak  -- share a patient-level factor, flat within each patient
    ONE LG03 x its peak  -- co-vary within ONE patient only
  Route W must find W in every patient and ONE in one; Route B must find B; and the
  W pair's per-patient values must equal scipy's spearmanr on the scaled matrices.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "06_link_calls"))
import fixtures_topics as ft  # noqa: E402
import linkcalls_lib as L  # noqa: E402

KCELLS = 5
PATIENTS = {f"PT90{i + 1:02d}": n for i, n in enumerate([40, 45, 60, 30, 50, 35, 55, 40, 30, 45, 50, 40])}
CHROMS = ["chr1", "chr2", "chr3", "chr4"]
CHR_LEN, STEP = 2_000_000, 2_000
FLANK_SS = 100_000
CN_MIN, CN_MAX = 300_000, 1_200_000
NULL_POOL, NULL_BINS = 400, 10
N_OTHER_GENES = 44
ONE_PATIENT = "PT9002"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def design():
    """Genes, TSSs and peaks. Deterministic; no random numbers."""
    peaks = [(c, s, s + 500) for c in CHROMS for s in range(1_000, CHR_LEN - 1_000, STEP)]
    # list genes: (v47 id, list name, object name, chrom, tss0, strand)
    lg = []
    for i in range(14):
        c = CHROMS[i % 3]                                   # chr1-chr3; chr4 has no list gene
        lg.append((f"ENSG{9000 + i:011d}.{i % 4 + 1}", f"LG{i + 1:02d}", f"LG{i + 1:02d}", c,
                   300_250 + 110_000 * (i // 3), "+" if i % 2 == 0 else "-"))
    lg.append(("ENSG00000009014.2", "LG15", "LG15", "chr4", -1, "+"))          # id not in the object
    lg.append(("ENSG00000009015.1", "LGALIAS", "LG16", "chr2", 1_500_250, "+"))  # list name != object name
    # other protein-coding genes and lncRNAs (each one TSS), placed off the list genes' TSSs
    other = []
    for i in range(N_OTHER_GENES):
        c = CHROMS[i % 4]
        other.append((f"ENSG{5000 + i:011d}.1", f"OG{i + 1:02d}", c, 140_250 + 41_000 * (i // 4), "+",
                      "protein_coding" if i % 3 else "lncRNA"))
    return peaks, lg, other


def write_gtf(path, lg, other):
    lines = ["##fixture GTF\n"]

    def tx(c, tss0, strand, gid, name, gtype, tid, canonical=True, length=5_000):
        a, b = (tss0 + 1, tss0 + length) if strand == "+" else (tss0 + 2 - length, tss0 + 1)
        tag = ' tag "Ensembl_canonical";' if canonical else ""
        lines.append(f'{c}\tFIX\tgene\t{a}\t{b}\t.\t{strand}\t.\tgene_id "{gid}"; gene_type "{gtype}"; gene_name "{name}";\n')
        lines.append(f'{c}\tFIX\ttranscript\t{a}\t{b}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}"; '
                     f'gene_type "{gtype}"; gene_name "{name}";{tag}\n')
    for gid, lname, oname, c, t, s in lg:
        if t < 0:
            tx("chr4", 1_900_250, "+", gid, lname, "protein_coding", gid + "T1")
            continue
        # the GTF carries the OBJECT name for the alias gene, as GENCODE does for a renamed symbol
        tx(c, t, s, gid, oname, "protein_coding", gid + "T1")
    # a second, non-canonical transcript 30 kb away for LG04: a protein-coding TSS inside a search space
    gid, _, oname, c, t, s = lg[3]
    tx(c, t + 30_000, s, gid, oname, "protein_coding", gid + "T2", canonical=False)
    for gid, name, c, t, s, gtype in other:
        tx(c, t, s, gid, name, gtype, gid + "T1")
    with gzip.open(path, "wt") as f:
        f.writelines(lines)


def classify(peaks, tss_pc, tss_any):
    """Peak class by a direct double loop (independent of linkcalls_lib.in_zone)."""
    pc, anyz = [], []
    for c, s, e in peaks:
        pc.append(any(cc == c and s - 2500 <= t <= e + 2499 for cc, t in tss_pc))
        anyz.append(any(cc == c and s - 2500 <= t <= e + 2499 for cc, t in tss_any))
    return np.array(pc), np.array(anyz)


def make(root: Path, code: Path) -> None:
    import anndata as ad
    import mudata
    import pandas as pd
    root, code = root.resolve(), code.resolve()
    run = root / "run"
    (run / "jobs").mkdir(parents=True)
    (run / "00_env_check").mkdir()
    (run / "00_env_check" / "G1_RESULT.txt").write_text("G1 PASS\nfixture\n")
    (run / "02_pairing").mkdir()
    (run / "05_scenicplus_discovery").mkdir()
    rng = np.random.default_rng(20261224)
    peaks, lg, other = design()
    pname = np.array([f"{c}:{s}-{e}" for c, s, e in peaks])
    gtf = root / "fixture.gtf.gz"
    write_gtf(gtf, lg, other)

    # --- expected classes and counts, by the direct loop -------------------------
    tss_pc = [(c, t) for _, _, _, c, t, _ in lg if t >= 0] + [("chr4", 1_900_250)]
    g3 = lg[3]
    tss_pc.append((g3[3], g3[4] + 30_000))
    tss_pc += [(c, t) for _, _, c, t, _, gt in other if gt == "protein_coding"]
    tss_any = tss_pc + [(c, t) for _, _, c, t, _, gt in other if gt != "protein_coding"]
    pc, anyz = classify(peaks, tss_pc, tss_any)

    # --- search space: every peak within +/-100 kb of a gene with rows; object names ---
    ss_rows = []
    for gid, lname, oname, c, t, s in lg:
        if t < 0:
            continue
        for i, (pc_, ps_, pe_) in enumerate(peaks):
            if pc_ == c and abs((ps_ + pe_) // 2 - t) <= FLANK_SS:
                ss_rows.append((pname[i], oname, f"[{(ps_ + pe_) // 2 - t}]"))
    for _, name, c, t, _, gt in other[:10]:                     # other genes have rows too
        for i, (pc_, ps_, pe_) in enumerate(peaks):
            if pc_ == c and abs((ps_ + pe_) // 2 - t) <= 20_000:
                ss_rows.append((pname[i], name, f"[{(ps_ + pe_) // 2 - t}]"))
    ss = pd.DataFrame(ss_rows, columns=["Name", "Gene", "Distance"])
    ssp = run / "05_scenicplus_discovery" / "search_space.tsv"
    ss.to_csv(ssp, sep="\t", index=False)
    glp = root / "gene_list.tsv"
    pd.DataFrame({"gene_id": [x[0] for x in lg], "gene_name": [x[1] for x in lg],
                  "other_column": "x"}).to_csv(glp, sep="\t", index=False)
    list_names = {x[2] for x in lg if x[4] >= 0}                # OBJECT names of the ids in the object
    d = ss[ss.Gene.isin(list_names)]
    pidx = {n: i for i, n in enumerate(pname)}
    d_pc = pc[[pidx[n] for n in d.Name]]
    cand = d[~d_pc]
    exp = {"list_genes": len(lg), "search_space_rows": len(ss), "list_pairs": len(d),
           "list_genes_with_rows": d.Gene.nunique(), "candidate_pairs": len(cand),
           "candidate_peaks": cand.Name.nunique(),
           "flagged": int(anyz[[pidx[n] for n in cand.Name]].sum())}

    # --- planted peaks: distal (40-60 kb), outside every zone, in the gene's search space ---
    def planted(gi, k=0):
        gid, lname, oname, c, t, s = lg[gi]
        ok = [i for i, (pc_, ps_, pe_) in enumerate(peaks)
              if pc_ == c and 40_000 <= abs((ps_ + pe_) // 2 - t) <= 60_000 and not anyz[i]]
        return ok[k]
    pW, pB, pONE = planted(0), planted(1), planted(2)

    # --- the paired object ------------------------------------------------------
    pat = np.concatenate([[p] * n for p, n in PATIENTS.items()])
    n_mc = len(pat)
    names = np.concatenate([[f"{p}_mc{i}" for i in range(n)] for p, n in PATIENTS.items()])
    inobj = [x for x in lg if x[4] >= 0]
    gnames = [x[2] for x in inobj] + [x[1] for x in other]
    gids = [x[0].split(".")[0] for x in inobj] + [x[0] for x in other]   # the object's ids carry no version
    NGn, NPk = len(gnames), len(peaks)
    lam_g = rng.uniform(4, 30, NGn)[None, :] * rng.uniform(0.7, 1.4, (n_mc, 1))
    lam_p = rng.uniform(0.6, 6, NPk)[None, :] * rng.uniform(0.7, 1.4, (n_mc, 1))
    u = rng.normal(0, 1, n_mc)                                  # within-patient factor
    lam_g[:, 0] = 20 * np.exp(0.6 * u)
    lam_p[:, pW] = 5 * np.exp(0.6 * u)
    level = dict(zip(PATIENTS, np.exp(rng.permutation(np.linspace(-1.0, 1.0, len(PATIENTS))))))
    v = np.array([level[p] for p in pat])                       # between-patient factor, flat within
    lam_g[:, 1] = 20.0 * v
    lam_p[:, pB] = 4.0 * v
    u1 = rng.normal(0, 1, n_mc) * (pat == ONE_PATIENT)
    lam_g[:, 2] = 20 * np.exp(0.7 * u1)
    lam_p[:, pONE] = 5 * np.exp(0.7 * u1)
    Xr = (rng.poisson(lam_g * KCELLS) / KCELLS).astype(np.float32)   # a mean of integer counts over K cells
    Xa = (rng.poisson(lam_p * KCELLS) / KCELLS).astype(np.float32)
    obs = pd.DataFrame({"patient_id": pat}, index=names)
    R = ad.AnnData(Xr, obs=obs.copy(), var=pd.DataFrame({"gene_id": gids}, index=gnames))
    A = ad.AnnData(Xa, obs=obs.copy(), var=pd.DataFrame(index=pname))
    md = mudata.MuData({"scRNA": R, "scATAC": A})
    md.uns["glue_pairing"] = {"cells_per_metacell_rna": KCELLS, "cells_per_metacell_atac": KCELLS}
    h5 = run / "02_pairing" / "ACC_GEX.h5mu"
    md.write_h5mu(str(h5))
    comp = run / "02_pairing" / "metacell_donor_composition_rna.tsv"
    pd.DataFrame({"metacell": names, "group": pat, "n_cells": KCELLS, "n_donors": 1,
                  "top_donor": [f"99-{p[-3:]}" for p in pat], "top_fraction": 1.0}).to_csv(comp, sep="\t", index=False)
    (run / "02_pairing" / "SHA256SUMS").write_text(
        f"{sha(comp)}  metacell_donor_composition_rna.tsv\n{'0' * 64}  purity.tsv\n")

    # --- annotation inputs of the calling job -------------------------------------
    gW, gB = lg[0][2], lg[1][2]
    r2g = ss.rename(columns={"Name": "region", "Gene": "target"})[["target", "region"]].copy()
    r2g["importance"] = np.round(np.linspace(0.001, 0.9, len(r2g)), 6)
    r2g["rho"] = np.round(np.linspace(-0.4, 0.8, len(r2g)), 6)
    r2g["Distance"] = ss.Distance.to_numpy()
    r2g.to_csv(run / "05_scenicplus_discovery" / "region_to_gene_adj.tsv", sep="\t", index=False)
    ecols = ["Region", "Gene", "TF", "is_extended", "eRegulon_name"]
    pd.DataFrame([(pname[pW], gW, "TFB", False, "TFB_direct_+/+"), (pname[pW], gW, "TFA", False, "TFA_direct_+/+"),
                  (pname[pW], "OG01", "TFZ", False, "TFZ_direct_+/+")], columns=ecols).to_csv(
        run / "05_scenicplus_discovery" / "eRegulon_direct.tsv", sep="\t", index=False)
    (run / "05_scenicplus_comparison").mkdir()
    pd.DataFrame([(pname[pW], gW, "TFC", False, "TFC_direct_+/+"), (pname[pB], gB, "TFA", False, "TFA_direct_+/+")],
                 columns=ecols).to_csv(run / "05_scenicplus_comparison" / "eRegulon_direct.tsv", sep="\t", index=False)
    # spine: one element holds pW's centre; one ENDS at pB's centre (end is exclusive, so it does not hold it);
    # one holds pONE's centre; one sits on a protein-coding TSS. `sources` carries specimen ids that must never surface.
    cW, cB, cONE = ((peaks[i][1] + peaks[i][2]) // 2 for i in (pW, pB, pONE))
    tssc, tsst = lg[4][3], lg[4][4]
    spine_rows = [(peaks[pW][0], cW - 600, cW + 400, 7), (peaks[pB][0], cB - 900, cB, 3),
                  (peaks[pONE][0], cONE, cONE + 1, 1), (tssc, tsst - 100, tsst + 900, 12)]
    sp = pd.DataFrame(spine_rows, columns=["chrom", "start", "end", "n_patients"])
    sp.insert(0, "element_id", [f"{c}:{a_}-{b_}" for c, a_, b_, _ in spine_rows])
    sp["blacklist_flag"] = 0
    sp["sources"] = "SPECIMEN-77-00001,SPECIMEN-77-00002"
    spine = root / "spine.tsv"
    sp.to_csv(spine, sep="\t", index=False)
    panel = root / "panel.bed"
    panel.write_text(f"# fixture control intervals\n{peaks[pW][0]}\t{peaks[pW][1] + 100}\t{peaks[pW][2] + 300}\t{gW}\tfixture source\n"
                     f"{peaks[pB][0]}\t{peaks[pB][2] + 900}\t{peaks[pB][2] + 1000}\t{gB}\tno peak here\n")

    # --- fake pairing env + config ---------------------------------------------------
    env = root / "fake_conda" / "envs" / "scplus-pairing"
    (env / "bin").mkdir(parents=True)
    (env / "lib").mkdir()
    (env / "bin" / "python").write_text(
        f'#!/bin/bash\nexport PYTHONDONTWRITEBYTECODE=1\nexec "{sys.executable}" "$@"\n')
    os.chmod(env / "bin" / "python", 0o755)
    hook = root / "fake_conda" / "etc" / "profile.d"
    hook.mkdir(parents=True)
    (hook / "conda.sh").write_text(ft.FAKE_CONDA_SH)
    repl = {
        "B2_CODE_EXPECTED": code, "RUN_DIR": run, "CONDA_BASE": root / "fake_conda",
        "SCPLUS_ENV": env, "PAIRING_ENV": env, "K": KCELLS,
        "EXPECT_METACELLS": n_mc, "EXPECT_PATIENTS": len(PATIENTS), "EXPECT_ATAC_PEAKS": NPk,
        "LC_H5MU_BYTES": h5.stat().st_size, "LC_H5MU_SHA256": sha(h5),
        "LC_SEARCH_SPACE_SHA256": sha(ssp), "LC_GENE_LIST": glp, "LC_GENE_LIST_SHA256": sha(glp),
        "LC_GTF": gtf, "LC_GTF_SHA256": sha(gtf),
        "LC_EXPECT_LIST_GENES": exp["list_genes"], "LC_EXPECT_SEARCH_SPACE_ROWS": exp["search_space_rows"],
        "LC_EXPECT_LIST_PAIRS": exp["list_pairs"], "LC_EXPECT_LIST_GENES_WITH_ROWS": exp["list_genes_with_rows"],
        "LC_EXPECT_CANDIDATE_PAIRS": exp["candidate_pairs"], "LC_EXPECT_CANDIDATE_PEAKS": exp["candidate_peaks"],
        "LC_NULL_POOL_SIZE": NULL_POOL, "LC_NULL_BINS": NULL_BINS,
        "LC_CN_MIN_BP": CN_MIN, "LC_CN_MAX_BP": CN_MAX, "LC_SYN_PAIRS": 40,
        "LC_SYN_K": '"3 5"', "LC_NULL_SAMPLE_PER_GENE": 20, "LC_BLOCK_ROWS": 64,
        "LC_PANEL_GENES": '"LG01 LG02 NOSUCHGENE"',
        "LC_PANEL_BED": "none",          # the calibration fixture runs without a panel; calls.env.lines sets the fixture's
    }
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
    (code / "config" / "aml.lc.env").write_text("\n".join(out) + "\n")
    # config lines for the calling job (appended by the test after the calibration run, whose
    # table they pin). Rule values fit a 12-patient, 400-peak-null fixture; the real ones are in aml.env.
    (root / "calls.env.lines").write_text("\n".join([
        "LC_RULE_W_SUPPORT_QUANTILE=0.99", "LC_RULE_W_MIN_PATIENTS=5", "LC_RULE_W_ALPHA=0.02", "LC_RULE_MIN_METACELLS=25",
        "LC_RULE_B_ALPHA=0.02", "LC_RULE_B_LOO_ALPHA=0.05", "LC_RULE_B_CN_ALPHA=0.05",
        "LC_PATIENT_SHARE_DEFINITION=positive_rho_share",
        f"LC_R2G_SHA256={sha(run / '05_scenicplus_discovery' / 'region_to_gene_adj.tsv')}",
        "LC_EREGULON_TABLES=\"discovery=05_scenicplus_discovery/eRegulon_direct.tsv="
        f"{sha(run / '05_scenicplus_discovery' / 'eRegulon_direct.tsv')} "
        f"comparison=05_scenicplus_comparison/eRegulon_direct.tsv={sha(run / '05_scenicplus_comparison' / 'eRegulon_direct.tsv')}\"",
        f"LC_SPINE={spine}", f"LC_SPINE_SHA256={sha(spine)}", f"LC_EXPECT_SPINE_ELEMENTS={len(sp)}",
        f"LC_PANEL_BED={panel}", f"LC_PANEL_BED_SHA256={sha(panel)}"]) + "\n")
    (root / "design.json").write_text(json.dumps(
        {"expect": exp, "W": [lg[0][2], pname[pW]], "B": [lg[1][2], pname[pB]], "ONE": [lg[2][2], pname[pONE]],
         "spine": {"W": sp.element_id[0], "ONE": sp.element_id[2], "n": len(sp)},
         "patients": list(PATIENTS), "n_per_patient": list(PATIENTS.values())}, indent=1))
    print(f"fixture: {n_mc} metacells, {NPk} peaks, {exp['candidate_pairs']} candidate pairs over "
          f"{exp['candidate_peaks']} peaks ({exp['flagged']} flagged), {exp['list_genes_with_rows']} genes with rows")


def unit() -> None:
    C = ft.Checks()
    t = {"chrT": np.array([10_000], dtype=np.int64)}

    def z(s, e):
        return bool(L.in_zone(["chrT"], [s], [e], t)[0])
    # zone overlap <=> start-2500 <= tss0 <= end+2499
    C.ok(z(12_500, 13_000), "zone: start-2500 == tss0 is IN")
    C.ok(not z(12_501, 13_001), "zone: start-2500 == tss0+1 is OUT")
    C.ok(z(7_001, 7_501), "zone: end+2499 == tss0 is IN")
    C.ok(not z(7_000, 7_500), "zone: end+2499 == tss0-1 is OUT")
    C.ok(not bool(L.in_zone(["chrU"], [9_900], [10_400], t)[0]), "zone: another chromosome is OUT")
    nc = {"chrT": (np.array([10_000, 11_000], dtype=np.int64), np.array(["LNC_B", "LNC_A"], dtype=object))}
    C.ok(L.zone_gene_names(["chrT"], [13_400], [13_900], nc)[0] == "LNC_A", "flag names: only the TSS in reach")
    C.ok(L.zone_gene_names(["chrT"], [9_000], [9_500], nc)[0] == "LNC_A;LNC_B", "flag names: sorted, joined")
    null = np.sort(np.array([0.1, 0.2, 0.3, 0.4]))
    p = L.upper_tail_p(np.array([0.35, 0.05, 0.5, np.nan, 0.3]), null)
    C.ok(np.allclose(p[[0, 1, 2, 4]], [2 / 5, 5 / 5, 1 / 5, 3 / 5]) and np.isnan(p[3]),
         "null position: (1 + #null >= obs) / (1 + n), ties counted, NaN kept")
    from scipy.stats import spearmanr
    rng = np.random.default_rng(1)
    x = np.round(rng.normal(size=200), 1)                         # ties
    y = np.round(x + rng.normal(size=200), 1)
    c = np.round(rng.normal(size=200) + 0.5 * x, 1)
    Z = L.rank_z(np.stack([x, y, c, np.ones(200)], 1))
    r = lambda i, j: float((Z[:, i] * Z[:, j]).mean())            # noqa: E731
    C.ok(abs(r(0, 1) - spearmanr(x, y)[0]) < 1e-12, "rank_z product mean == scipy spearmanr, with ties")
    C.ok(np.isnan(r(0, 3)), "a constant column gives NaN, not 0")
    rxy, rxc, ryc = spearmanr(x, y)[0], spearmanr(x, c)[0], spearmanr(y, c)[0]
    want = (rxy - rxc * ryc) / np.sqrt((1 - rxc ** 2) * (1 - ryc ** 2))
    C.ok(abs(float(L.partial_r(r(0, 1), r(0, 2), r(1, 2))) - want) < 1e-12, "partial correlation formula")
    M = rng.normal(size=(9, 40)).astype(np.float32)
    M[rng.random(M.shape) < 0.3] = np.nan
    M[:, 0] = np.nan
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        wm, wa = np.nanmedian(M, axis=0), np.nanmean(M.astype(np.float64), axis=0)
    gm_, ga_ = L.nanmedian_mean(M, 0)
    C.ok(np.allclose(gm_, wm, equal_nan=True) and np.allclose(ga_, wa, equal_nan=True) and np.isnan(gm_[0]),
         "sort-based nanmedian and nanmean equal numpy's, all-NaN slice stays NaN")
    try:
        L.parse_regions(["chr1-5-10"])
        C.ok(False, "a malformed region name stops")
    except SystemExit:
        C.ok(True, "a malformed region name stops")
    C.done()


def check(root: Path) -> None:
    import pandas as pd
    from scipy.stats import spearmanr
    import mudata
    C = ft.Checks()
    root = root.resolve()
    D = json.loads((root / "design.json").read_text())
    out = root / "run" / "07_link_calls" / "calibration"
    NP = len(D["patients"])

    C.ok((out / "CALIBRATION_RESULT.txt").read_text().startswith("LINK CALL CALIBRATION REPORTED"), "marker line")
    res = json.loads((out / "CALIBRATION_RESULT.txt").read_text().split("\n", 1)[1])
    C.ok(res["calls_made"] == 0 and res["cutoffs_applied"] == 0, "result records no call and no cutoff")
    cc = pd.read_csv(out / "candidate_counts.tsv", sep="\t").set_index("quantity")
    C.ok((cc.status[cc.status != "reported"] == "PASS").all(), "every expected count PASS")
    C.ok(int(cc.value["kept_flagged_noncoding_only"]) == D["expect"]["flagged"] > 0,
         "non-coding-TSS flag count equals the direct-loop count, and is not zero")
    C.ok(int(cc.value["excluded_protein_coding_zone"]) > 0, "fixture exercises the protein-coding exclusion")

    T = pd.read_csv(out / "candidates_calibration.tsv.gz", sep="\t")
    C.ok(len(T) == D["expect"]["candidate_pairs"], "one row per candidate pair")
    C.ok((T.noncoding_tss_genes[T.noncoding_tss_flag].fillna("") != "").all()
         and T.noncoding_tss_genes[~T.noncoding_tss_flag].isna().all(), "flagged rows name the gene; others are blank")
    C.ok(T.noncoding_tss_genes.dropna().str.startswith("OG").all(), "flag names are lncRNA fixture genes")

    def row(key):
        g, p = D[key]
        r = T[(T.gene == g) & (T.peak == p)]
        assert len(r) == 1, (key, len(r))
        return r.iloc[0]
    W, B, ONE = row("W"), row("B"), row("ONE")
    kcol = "routeW_patients_above_own_null_q0.95"
    C.ok(W.routeW_median_rho > 0.3 and W[kcol] == NP and W.routeW_patients_positive == NP,
         f"W pair: within every patient (median rho {W.routeW_median_rho:.2f}, {int(W[kcol])} of {NP} patients)")
    nref = pd.read_csv(out / "genes.tsv", sep="\t").set_index("object_name").routeW_median_n_reference
    C.ok(abs(W.routeW_median_null_position - 1 / (1 + nref[D["W"][0]])) < 1e-5,
         "W pair: above every reference null pair of its gene (position 1 / (1 + n))")
    C.ok(B.routeB_rho > 0.9 and B.routeB_null_position == T.routeB_null_position.min(),
         f"B pair: Route B finds it (rho {B.routeB_rho:.2f}, position {B.routeB_null_position:.4f})")
    C.ok(abs(B.routeW_median_rho) < 0.15 and B["routeW_patients_above_own_null_q0.99"] <= 2,
         "B pair: flat within patients, Route W does not find it")
    k99 = "routeW_patients_above_own_null_q0.99"
    C.ok(1 <= ONE[k99] <= 2 and abs(ONE.routeW_median_rho) < 0.15 and ONE.routeW_patients_evaluable == NP,
         f"ONE pair: a one-patient link has {int(ONE[k99])} supporting patient(s) at 0.99 and no median")

    # --- independent recomputation from the object ------------------------------
    md = mudata.read(str(root / "run" / "02_pairing" / "ACC_GEX.h5mu"))
    Rm, Am = md["scRNA"], md["scATAC"]
    Xr = np.asarray(Rm.X, dtype=np.float64)
    Xa = np.asarray(Am.X, dtype=np.float64)
    Xr = Xr / Xr.sum(1, keepdims=True) * 1e4
    Xa = Xa / Xa.sum(1, keepdims=True) * 1e4
    pat = Rm.obs.patient_id.to_numpy()
    key = pd.read_csv(out / "patient_key.DO_NOT_EXPORT.tsv", sep="\t")
    C.ok(sorted(key.patient_id) == sorted(D["patients"]) and list(key.patient_id) != sorted(D["patients"]),
         "patient key holds every patient, not in id order")
    z = np.load(out / "candidates_routeW_per_patient.npz", allow_pickle=False)
    i = int(np.flatnonzero((z["gene"] == D["W"][0]) & (z["peak"] == D["W"][1]))[0])
    g = Xr[:, list(Rm.var_names).index(D["W"][0])]
    p = Xa[:, list(Am.var_names).index(D["W"][1])]
    mine = np.array([spearmanr(g[pat == pid], p[pat == pid])[0] for pid in key.patient_id])
    C.ok(np.allclose(z["rho"][i], mine, atol=2e-5), "W pair: every patient's rho equals scipy on the scaled matrices")
    C.ok(abs(np.median(mine) - W.routeW_median_rho) < 2e-5 and abs(mine.mean() - W.routeW_mean_rho) < 2e-5,
         "W pair: median and mean are over patients, each counted once")
    gb = Xr[:, list(Rm.var_names).index(D["B"][0])]
    pb = Xa[:, list(Am.var_names).index(D["B"][1])]
    mg = np.array([gb[pat == pid].mean() for pid in key.patient_id])
    mp = np.array([pb[pat == pid].mean() for pid in key.patient_id])
    C.ok(abs(spearmanr(mg, mp)[0] - B.routeB_rho) < 2e-5, "B pair: Route B rho equals scipy over the patient means")
    loo = min(spearmanr(np.delete(mg, j), np.delete(mp, j))[0] for j in range(NP))
    C.ok(abs(loo - B.routeB_weakest_leave_one_out_rho) < 2e-5, "B pair: weakest leave-one-out equals scipy")
    # promoter-controlled correlation, recomputed for the W pair in one patient
    gm = pd.read_csv(out / "gene_mapping.tsv", sep="\t").set_index("list_symbol")
    t0, ch = int(gm.canonical_tss0[D["W"][0]]), gm.canonical_tss_chrom[D["W"][0]]
    pc_, ps_, pe_ = L.parse_regions(Am.var_names.to_numpy())
    cov = Xa[:, (pc_ == ch) & (ps_ - 2500 <= t0) & (t0 <= pe_ + 2499)].sum(1)
    k0 = pat == key.patient_id[0]
    rxy, rxc, ryc = spearmanr(g[k0], p[k0])[0], spearmanr(g[k0], cov[k0])[0], spearmanr(p[k0], cov[k0])[0]
    C.ok(abs((rxy - rxc * ryc) / np.sqrt((1 - rxc ** 2) * (1 - ryc ** 2)) - z["partial_rho"][i, 0]) < 2e-5,
         "W pair: promoter-controlled rho equals the partial Spearman by hand")

    # --- gene mapping -------------------------------------------------------------
    C.ok(gm.object_name["LGALIAS"] == "LG16" and gm.used["LGALIAS"] and str(gm.symbol_agrees["LGALIAS"]) == "False"
         and gm.candidate_pairs["LGALIAS"] > 0,
         "a list symbol that is not the object's name is matched by Ensembl id and used")
    al = T[T.gene == "LG16"]
    C.ok(len(al) == gm.candidate_pairs["LGALIAS"] and (al.list_symbol == "LGALIAS").all() and "LGALIAS" not in set(T.gene),
         "its rows carry the object's name and the list's symbol side by side")
    C.ok(not gm.id_in_object["LG15"] and not gm.used["LG15"] and gm.search_space_rows["LG15"] == 0,
         "a list gene whose id is not in the object is reported, not used")
    C.ok(int(gm.used.sum()) == 15 and (gm.symbol_agrees[gm.used].astype(str) == "True").sum() == 14, "15 genes used, 14 under the list's own symbol")

    # --- null pool, grids, synthetic ---------------------------------------------
    npool = pd.read_csv(out / "null_pool.tsv.gz", sep="\t")
    C.ok(len(npool) == NULL_POOL and npool.peak.is_unique and (npool.half.value_counts() == NULL_POOL // 2).all()
         and (npool.groupby("accessibility_bin").size() == NULL_POOL // NULL_BINS).all(),
         "null pool: size, distinct peaks, equal bins, two equal halves")
    C.ok(not set(npool.peak) & set(T.peak), "null pool holds no candidate peak")
    tss = L.read_tss(root / "fixture.gtf.gz")
    nc_, ns_, ne_ = L.parse_regions(npool.peak.to_numpy())
    C.ok(not L.in_zone(nc_, ns_, ne_, tss["pc"]).any(), "null pool holds no protein-coding-zone peak")
    gW = pd.read_csv(out / "grid_routeW.tsv", sep="\t")
    k0r = gW[(gW.min_supporting_patients == 0) & (gW.alpha_summary_vs_gene_null == "none")]
    C.ok((k0r.held_out_null_call_rate == 1.0).all() and (k0r.candidate_pairs_meeting == len(T)).all(),
         "Route W grid: with no condition every pair meets it")
    one = gW[(gW.summary == "median") & (gW.alpha_summary_vs_gene_null == "none") & (gW.support_quantile == 0.95)]
    C.ok(one.held_out_null_call_rate.is_monotonic_decreasing and one.candidate_pairs_meeting.is_monotonic_decreasing,
         "Route W grid: call rate and candidate count fall as k rises")
    C.ok(set(gW.min_supporting_patients) == set(range(NP + 1)), "Route W grid: k runs 0 to the patient count")
    a05 = gW[(gW.summary == "median") & (gW.alpha_summary_vs_gene_null == "0.05") & (gW.min_supporting_patients == 0)]
    C.ok(0.0 < a05.held_out_null_call_rate.iloc[0] < 0.15,
         f"Route W grid: held-out pairs pass alpha 0.05 at about the nominal rate ({a05.held_out_null_call_rate.iloc[0]:.3f})")
    gB = pd.read_csv(out / "grid_routeB.tsv", sep="\t")
    b = gB[(gB.alpha_vs_gene_null == 0.05)].set_index(["leave_one_out_also_at_alpha", "alpha_vs_copy_number_window"])
    C.ok(b.held_out_null_call_rate[(True, "none")] <= b.held_out_null_call_rate[(False, "none")]
         and b.held_out_null_call_rate[(False, "0.05")] <= b.held_out_null_call_rate[(False, "none")],
         "Route B grid: leave-one-out and the copy-number window can only remove pairs")
    syn = pd.read_csv(out / "synthetic_recovery.tsv", sep="\t")
    s = syn[syn.alpha == 0.05].set_index(["shift_sd", "k_patients_on"])
    C.ok(s.routeB_recovered[(2.0, 5)] > 0.5 and s.routeB_recovered[(2.0, 5)] >= s.routeB_recovered[(1.0, 5)],
         f"synthetic: Route B recovers a 2 SD shift in 5 of {NP} patients ({s.routeB_recovered[(2.0, 5)]:.2f})")
    C.ok((syn.groupby("alpha").routeW_median_recovered.nunique() == 1).all() and s.routeW_median_recovered.max() < 0.2,
         "synthetic: Route W is the same for every shift and k, and stays near the nominal rate")
    sp = pd.read_csv(out / "synthetic_pairs.tsv.gz", sep="\t")
    C.ok((sp.groupby("pair").routeB_rho_unshifted.nunique() == 1).all() and len(sp) == 40 * 2 * 2 and set(sp.k_patients_on) == {3, 5},
         "synthetic: one row per pair, shift and k")
    genes = pd.read_csv(out / "genes.tsv", sep="\t")
    C.ok((genes.n_copy_number_null_peaks > 0).all() and (genes.n_promoter_peaks > 0).all(),
         "every used gene has promoter peaks and a copy-number window in the fixture")
    q = pd.read_csv(out / "routeW_per_patient_null_quantiles.tsv.gz", sep="\t")
    C.ok(len(q) == len(genes) * NP and (q["q0.5"].abs() < 0.2).all() and (q["q0.99"] > q["q0.5"]).all(),
         "per-patient null quantiles: one row per gene and patient, centred near zero")
    C.ok(q.n_reference_null.max() <= NULL_POOL // 2 and (q.n_reference_null < NULL_POOL // 2).any(),
         "each gene's null leaves out the peaks on its own chromosome")
    panel = pd.read_csv(out / "panel_gene_pairs.tsv", sep="\t")
    C.ok(set(panel.gene) == {"LG01", "LG02"} and res["panel_genes_missing"] == ["NOSUCHGENE"],
         "panel: the genes' candidate pairs, and a missing gene is named")
    split = pd.read_csv(out / "route_split.tsv", sep="\t")
    C.ok((split.routeW_only + split.routeB_only + split.both + split.neither == len(T)).all(), "route split sums to the candidate pairs")
    oc = pd.read_csv(out / "object_check.tsv", sep="\t")
    C.ok((oc.frac_noninteger_times_k == 0).all() and len(oc) >= 2, "object check: values are multiples of 1/K")

    # --- no patient id leaves through an exported file ---------------------------------
    leak = []
    for f in sorted(out.iterdir()):
        if f.name in ("patient_key.DO_NOT_EXPORT.tsv", "SHA256SUMS", "provenance.txt", "inputs_sha256.tsv",
                      "conda_list_explicit.txt", "pip_freeze.txt"):
            continue
        if f.suffix == ".npz":
            zz = np.load(f, allow_pickle=False)
            blob = " ".join(str(x) for k in zz.files if zz[k].dtype.kind in "US" for x in zz[k].ravel())
        elif f.suffix == ".gz":
            blob = gzip.open(f, "rt").read()
        else:
            blob = f.read_text()
        if any(pid in blob for pid in D["patients"]) or "99-" in blob:
            leak.append(f.name)
    C.ok(not leak, f"no patient or specimen id in any exported table {leak or ''}")
    sums = (out / "SHA256SUMS").read_text().splitlines()
    C.ok(all(sha(out / ln.split("  ", 1)[1]) == ln.split("  ", 1)[0] for ln in sums) and len(sums) >= 20,
         "SHA256SUMS verifies")
    inp = pd.read_csv(out / "inputs_sha256.tsv", sep="\t")
    C.ok(len(inp) == 6 and all(sha(p) == h for p, h in zip(inp.input, inp.sha256)), "inputs_sha256.tsv: every input, correct hash")
    prov = (out / "provenance.txt").read_text()
    C.ok("commit=" in prov and "commit=unknown" not in prov and "step=aml_link_calls_calibrate" in prov, "provenance names the step and commit")
    C.done()


def expect_lines(counts_tsv: Path) -> None:
    """Print LC_EXPECT_CALLS_* lines holding the counts a (diverged) run wrote down."""
    import pandas as pd
    cc = pd.read_csv(counts_tsv, sep="\t")
    for q, v in zip(cc.quantity[cc.status != "reported"], cc.value[cc.status != "reported"]):
        print(f"LC_EXPECT_CALLS_{q.upper()}={int(v)}")


def check_calls(root: Path) -> None:
    """The calling job against the fixture's design and against rules re-applied here, independently,
    to the CALIBRATION table's own columns."""
    import pandas as pd
    C = ft.Checks()
    root = root.resolve()
    D = json.loads((root / "design.json").read_text())
    out = root / "run" / "07_link_calls" / "calls"
    cal = pd.read_csv(root / "run" / "07_link_calls" / "calibration" / "candidates_calibration.tsv.gz", sep="\t")
    rules = dict(l.split("=", 1) for l in (root / "calls.env.lines").read_text().splitlines() if l.startswith("LC_RULE"))
    q, kmin = rules["LC_RULE_W_SUPPORT_QUANTILE"], int(rules["LC_RULE_W_MIN_PATIENTS"])
    aw, ab, al, ac = (float(rules[k]) for k in ("LC_RULE_W_ALPHA", "LC_RULE_B_ALPHA", "LC_RULE_B_LOO_ALPHA", "LC_RULE_B_CN_ALPHA"))

    C.ok((out / "CALLS_RESULT.txt").read_text().startswith("LINK CALLS WRITTEN"), "marker line")
    res = json.loads((out / "CALLS_RESULT.txt").read_text().split("\n", 1)[1])
    C.ok(res["calls_recomputed_from_the_object"] is True and res["rules"]["routeW"]["min_supporting_patients"] == kmin
         and res["rules"]["routeB"]["alpha_copy_number_window"] == ac, "result records the rules it applied")
    C.ok(not (out / "DIVERGED_candidates_calls.tsv.gz").exists(), "no DIVERGED table beside a passing run")
    T = pd.read_csv(out / "candidates_calls.tsv.gz", sep="\t", keep_default_na=False, na_values=[""])
    C.ok(len(T) == D["expect"]["candidate_pairs"] and not T.duplicated(["gene", "peak"]).any(), "one row per candidate pair, no merging")
    rp = pd.read_csv(out / "calibration_reproduced.tsv", sep="\t")
    C.ok(len(rp) == 13 and (rp.status == "PASS").all() and (rp.rows_differing == 0).all(), "all 13 calibration columns reproduced")

    # the rules, re-applied to the calibration table (the way scripts/11_rule_counts.py read the real one)
    w = (cal[f"routeW_patients_above_own_null_q{q}"] >= kmin) & (cal.routeW_median_rho > 0) & (cal.routeW_median_null_position <= aw)
    b = ((cal.routeB_rho > 0) & (cal.routeB_null_position <= ab) & (cal.routeB_leave_one_out_null_position <= al)
         & (cal.routeB_copy_number_window_position <= ac))
    lab = np.where(w & b, "both", np.where(w, "W", np.where(b, "B", "none")))
    C.ok((T.routeW_call.to_numpy() == w.to_numpy()).all() and (T.routeB_call.to_numpy() == b.to_numpy()).all()
         and (T.route.to_numpy() == lab).all(), "calls equal the rules applied independently to the calibration table")
    C.ok(w.sum() > 0 and b.sum() > 0 and (~w & ~b).sum() > 0, "fixture has Route W calls, Route B calls and uncalled pairs")
    cc = pd.read_csv(out / "call_counts.tsv", sep="\t").set_index("quantity")
    C.ok((cc.status[cc.status != "reported"] == "PASS").all() and int(cc.value["w_pairs"]) == int(w.sum())
         and int(cc.value["b_pairs"]) == int(b.sum()) and int(cc.value["either_pairs"]) == int((w | b).sum())
         and int(cc.value["either_peaks"]) == cal.peak[w | b].nunique(), "call counts PASS and equal the independent counts")
    neg = (T.routeW_median_rho <= 0) | T.routeW_median_rho.isna()
    C.ok(not T.routeW_call[neg].any() and not T.routeB_call[(T.routeB_rho <= 0) | T.routeB_rho.isna()].any()
         and (T.routeB_rho < 0).any(), "no negative pair is called; negative pairs are stored")

    def row(key):
        g, p = D[key]
        r = T[(T.gene == g) & (T.peak == p)]
        assert len(r) == 1, (key, len(r))
        return r.iloc[0]
    rW, rB, rONE = row("W"), row("B"), row("ONE")
    NP = len(D["patients"])
    C.ok(bool(rW.routeW_call) and rW.route in ("W", "both") and rW.routeW_patients_supporting >= kmin, "planted within-patient pair is a Route W call")
    C.ok(bool(rB.routeB_call) and not bool(rB.routeW_call) and rB.route == "B", "planted between-patient pair is a Route B call only")
    C.ok(not bool(rONE.routeW_call) and rONE.routeW_patients_supporting <= 2, "pair carried by one patient is not a Route W call")
    C.ok(rONE.routeW_largest_single_patient_share > 3 * rW.routeW_largest_single_patient_share
         and 1 / NP <= rW.routeW_largest_single_patient_share < 2 / NP,
         "largest single-patient share (positive_rho_share): near 1/n for the shared pair, several times that for the one-patient pair",
         f"{rONE.routeW_largest_single_patient_share} {rW.routeW_largest_single_patient_share}")
    sys.path.insert(0, str(HERE.parent / "06_link_calls"))
    import call_links as CL
    Wt = np.array([[0.5, 0.5, -0.2, np.nan], [0.9, 0.0, 0.0, 0.0], [-0.1, -0.2, np.nan, 0.0]], dtype=np.float32)
    st = np.array([[1, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0]], dtype=bool)
    C.ok(np.allclose(CL.patient_share(Wt, st, [10, 30, 5, 5], "positive_rho_share"), [0.5, 1.0, np.nan], equal_nan=True)
         and np.allclose(CL.patient_share(Wt, st, [10, 30, 5, 5], "supporting_metacell_share"), [0.75, 1.0, np.nan], equal_nan=True),
         "both share definitions on a hand-worked case")
    C.ok(T.routeW_largest_single_patient_share.dropna().between(1 / NP - 1e-9, 1).all(), "share lies between 1/n and 1")

    # annotation
    r2g = pd.read_csv(root / "run" / "05_scenicplus_discovery" / "region_to_gene_adj.tsv", sep="\t").set_index(["region", "target"])
    m = r2g.reindex(pd.MultiIndex.from_frame(T[["peak", "gene"]]))
    C.ok(np.allclose(T.scenicplus_rho, m.rho.to_numpy(), atol=6e-6) and np.allclose(T.scenicplus_importance, m.importance.to_numpy(), atol=6e-6)
         and T.scenicplus_rho.notna().all(), "SCENIC+ rho and importance joined on (region, gene) for every pair")
    C.ok(rW.eregulon_tfs == "TFA;TFB;TFC" and rW.eregulon_arms == "comparison;discovery" and rB.eregulon_tfs == "TFA"
         and rB.eregulon_arms == "comparison" and pd.isna(rONE.eregulon_tfs), "eRegulon TFs and arms per pair; another gene's row on the same peak is not used")
    C.ok(int((T.eregulon_tfs.notna()).sum()) == 2, "only the two annotated pairs carry eRegulon TFs")
    C.ok(rW.spine_element_id == D["spine"]["W"] and rW.spine_n_patients == 7 and rONE.spine_element_id == D["spine"]["ONE"]
         and pd.isna(rB.spine_element_id) and pd.isna(rB.spine_n_patients), "spine element holds the peak CENTRE; an element ending at the centre does not")
    C.ok(str(rW.spine_element_reaches_protein_coding_tss_zone) == "False" and int(T.spine_element_id.notna().sum()) >= 2, "spine TSS-zone flags present")
    called = T[T.routeW_call | T.routeB_call]
    ok_near = True
    for g, d in called.groupby("gene"):
        c = ((d.start + d.end) // 2).to_numpy()
        for i, (_, r) in enumerate(d.iterrows()):
            want = np.nan if len(d) == 1 else np.abs(np.delete(c, i) - c[i]).min()
            ok_near &= (pd.isna(r.nearest_other_called_peak_same_gene_bp) and np.isnan(want)) or r.nearest_other_called_peak_same_gene_bp == want
    C.ok(ok_near and T.nearest_other_called_peak_same_gene_bp[~(T.routeW_call | T.routeB_call)].isna().all()
         and called.nearest_other_called_peak_same_gene_bp.notna().any(), "distance to the nearest other called peak of the same gene (brute force)")

    # BED files and the panel
    for name, mask in (("routeW", T.routeW_call), ("routeB", T.routeB_call), ("either", T.routeW_call | T.routeB_call)):
        bed = pd.read_csv(out / f"called_peaks_{name}.bed", sep="\t", header=None, names=["chrom", "start", "end", "genes"])
        want = set(zip(T.chrom[mask], T.start[mask], T.end[mask]))
        C.ok(set(zip(bed.chrom, bed.start, bed.end)) == want and len(bed) == len(want) and bed.genes.str.len().gt(0).all(), f"BED {name}: one line per called peak")
    pr = pd.read_csv(out / "panel_report.tsv", sep="\t")
    C.ok(len(pr) == 2 and bool(pr.recovered[0]) and pr.candidate_pairs_overlapping[0] == 1 and pr.peaks[0] == D["W"][1]
         and not bool(pr.recovered[1]) and pr.candidate_pairs_overlapping[1] == 0, "panel: an interval on a called peak is recovered; an interval with no peak is reported as not")

    # identifiers and records
    key = pd.read_csv(out / "patient_key.DO_NOT_EXPORT.tsv", sep="\t")
    calkey = pd.read_csv(root / "run" / "07_link_calls" / "calibration" / "patient_key.DO_NOT_EXPORT.tsv", sep="\t")
    C.ok(key.equals(calkey), "same seed: the patient index is the calibration's")
    leak = []
    for f in out.iterdir():
        if f.name in ("patient_key.DO_NOT_EXPORT.tsv", "SHA256SUMS", "run.log", "provenance.txt", "inputs_sha256.tsv") or f.suffix == ".txt" and f.name != "CALLS_RESULT.txt":
            continue
        txt = gzip.open(f, "rt").read() if f.suffix == ".gz" else f.read_text()
        if any(pid in txt for pid in D["patients"]) or "SPECIMEN-77" in txt:
            leak.append(f.name)
    C.ok(not leak, "no patient id and no spine specimen id in any exported file", str(leak))
    inp = pd.read_csv(out / "inputs_sha256.tsv", sep="\t")
    C.ok(len(inp) == 12 and all(sha(p) == h for p, h in zip(inp.input, inp.sha256)), "inputs_sha256.tsv: all 12 inputs, correct hashes")
    prov = (out / "provenance.txt").read_text()
    C.ok("commit=" in prov and "commit=unknown" not in prov and "step=aml_link_calls_call" in prov, "provenance names the step and commit")
    C.done()


# =============================================================================
# a SECOND list on the first list's outputs (ruling 17, Ted 2026-12-30)
# =============================================================================
def make_second(root: Path) -> None:
    """A gene-id list that shares ten genes with the first list, leaves four out, adds six
    genes of its own, and repeats one symbol under two ids. Written after the first list's
    calibration and calls exist, because its config pins them."""
    import pandas as pd
    root = root.resolve()
    run = root / "run"
    peaks, lg, other = design()
    pname = np.array([f"{c}:{s}-{e}" for c, s, e in peaks])
    tss_pc = [(c, t) for _, _, _, c, t, _ in lg if t >= 0] + [("chr4", 1_900_250)]
    tss_pc.append((lg[3][3], lg[3][4] + 30_000))
    tss_pc += [(c, t) for _, _, c, t, _, gt in other if gt == "protein_coding"]
    pc, _ = classify(peaks, tss_pc, tss_pc)
    keep_lg = lg[:10] + lg[14:16]                 # LG01..LG10; LG15 (id not in the object); LGALIAS
    og = [o for o in other[:10] if o[5] == "protein_coding"]     # genes of this list only, with rows
    rows = [(x[0].split(".")[0], x[1]) for x in keep_lg] + [(o[0].split(".")[0], o[1]) for o in og]
    dup_at = len(keep_lg)
    rows[dup_at] = (rows[dup_at][0], "LG01")      # a second id under the symbol LG01 (the PINX1 case)
    glp = root / "gene_list_ids.tsv"
    good = pd.DataFrame({"gene_id": [r[0] for r in rows], "gene_name": [r[1] for r in rows], "hgnc_id": "", "route": 1})
    good.to_csv(glp, sep="\t", index=False)
    bad = {}
    b = good.copy(); b.loc[0, "gene_id"] = lg[0][0]
    bad["versioned"] = b
    b = good.copy(); b.loc[0, "gene_id"] = "ENSG00000777777"
    bad["unknown"] = b
    lnc = [o for o in other if o[5] != "protein_coding"][0]
    b = good.copy(); b.loc[0, "gene_id"] = lnc[0].split(".")[0]
    bad["lncrna"] = b
    b = good.copy(); b.loc[1, "gene_id"] = b.gene_id[0]
    bad["repeated"] = b
    for k, v in bad.items():
        v.to_csv(root / f"gene_list_ids_{k}.tsv", sep="\t", index=False)

    names = [x[2] for x in keep_lg if x[4] >= 0] + [o[1] for o in og]
    ss = pd.read_csv(run / "05_scenicplus_discovery" / "search_space.tsv", sep="\t", dtype=str)
    d = ss[ss.Gene.isin(names)]
    pidx = {n: i for i, n in enumerate(pname)}
    cand = d[~pc[[pidx[n] for n in d.Name]]]
    exp = {"list_genes": len(rows), "search_space_rows": len(ss), "list_pairs": len(d),
           "list_genes_with_rows": int(d.Gene.nunique()), "candidate_pairs": len(cand),
           "candidate_peaks": int(cand.Name.nunique())}
    cal, calls = run / "07_link_calls" / "calibration", run / "07_link_calls" / "calls"
    pool = pd.read_csv(cal / "null_pool.tsv.gz", sep="\t")
    # a reference table with one value of a shared gene changed: the gate must stop on it
    ref = pd.read_csv(cal / "candidates_calibration.tsv.gz", sep="\t")
    i = int(np.flatnonzero((ref.gene == lg[4][2]).to_numpy() & ref.routeB_rho.notna().to_numpy())[0])
    ref.loc[i, "routeB_rho"] = ref.routeB_rho[i] + 0.01
    tam = run / "07_link_calls" / "reference_tampered.tsv.gz"
    ref.to_csv(tam, sep="\t", index=False, float_format="%.5f")
    lines = [
        "D_LINK_CALLS=07_link_calls_second",
        f"LC_GENE_LIST={glp}", f"LC_GENE_LIST_SHA256={sha(glp)}", "LC_GENE_LIST_MODE=v47_ids_unversioned",
        f"LC_EXPECT_LIST_GENES={exp['list_genes']}", f"LC_EXPECT_LIST_PAIRS={exp['list_pairs']}",
        f"LC_EXPECT_LIST_GENES_WITH_ROWS={exp['list_genes_with_rows']}",
        f"LC_EXPECT_CANDIDATE_PAIRS={exp['candidate_pairs']}", f"LC_EXPECT_CANDIDATE_PEAKS={exp['candidate_peaks']}",
        "LC_NULL_POOL_FROM_REL=07_link_calls/calibration/null_pool.tsv.gz",
        f"LC_NULL_POOL_FROM_SHA256={sha(cal / 'null_pool.tsv.gz')}",
        "LC_NULL_POOL_BINS_FROM_REL=07_link_calls/calibration/null_pool_bins.tsv",
        f"LC_NULL_POOL_BINS_FROM_SHA256={sha(cal / 'null_pool_bins.tsv')}",
        "LC_REFERENCE_CALIBRATION_TABLE_REL=07_link_calls/calibration/candidates_calibration.tsv.gz",
        f"LC_REFERENCE_CALIBRATION_TABLE_SHA256={sha(cal / 'candidates_calibration.tsv.gz')}",
        "LC_PER_GENE_GRID_MAX_K=3",
        "LC_CALIBRATION_TABLE_REL=07_link_calls_second/calibration/candidates_calibration.tsv.gz",
        "LC_REFERENCE_CALLS_TABLE_REL=07_link_calls/calls/candidates_calls.tsv.gz",
        f"LC_REFERENCE_CALLS_TABLE_SHA256={sha(calls / 'candidates_calls.tsv.gz')}"]
    (root / "second.env.lines").write_text("\n".join(lines) + "\n")
    (root / "second_design.json").write_text(json.dumps({
        "expect": exp, "shared": [x[2] for x in keep_lg if x[4] >= 0], "only_second": [o[1] for o in og],
        "only_first": [x[2] for x in lg[10:14]], "dup_symbol": "LG01", "dup_object_name": og[0][1],
        "not_in_object_id": lg[14][0].split(".")[0], "tampered_sha": sha(tam),
        "pool_peaks_candidate_here": int(pool.peak.isin(set(cand.Name)).sum()),
        "bad_lists": {k: [str(root / f"gene_list_ids_{k}.tsv"), sha(root / f"gene_list_ids_{k}.tsv")] for k in bad}}, indent=1))
    print(f"second list: {exp['list_genes']} ids, {exp['candidate_pairs']} candidate pairs over {exp['candidate_peaks']} peaks")


def bad_list_lines(root: Path, kind: str) -> None:
    D = json.loads((root.resolve() / "second_design.json").read_text())
    p, s = D["bad_lists"][kind]
    print(f"LC_GENE_LIST={p}\nLC_GENE_LIST_SHA256={s}")


def check_second(root: Path) -> None:
    import pandas as pd
    C = ft.Checks()
    root = root.resolve()
    D = json.loads((root / "second_design.json").read_text())
    ref = root / "run" / "07_link_calls" / "calibration"
    out = root / "run" / "07_link_calls_second" / "calibration"
    res = json.loads((out / "CALIBRATION_RESULT.txt").read_text().split("\n", 1)[1])
    C.ok(res["calls_made"] == 0 and res["gene_list_mode"] == "v47_ids_unversioned"
         and res["null_pool_source"].startswith("pinned") and res["per_gene_grid_max_k"] == 3,
         "result records the id mode, the pinned pool and no call")
    cc = pd.read_csv(out / "candidate_counts.tsv", sep="\t").set_index("quantity")
    C.ok((cc.status[cc.status != "reported"] == "PASS").all() and int(cc.value["candidate_pairs"]) == D["expect"]["candidate_pairs"],
         "candidate counts equal the direct-loop counts")
    gm = pd.read_csv(out / "gene_mapping.tsv", sep="\t", dtype=str)
    C.ok("list_gene_id" in gm.columns and not gm.list_gene_id.str.contains(".", regex=False).any()
         and gm.gene_id_v47.str.contains(".", regex=False).all(), "gene mapping carries the list id and the GTF's versioned id")
    dup = gm[gm.list_symbol == D["dup_symbol"]]
    C.ok(len(dup) == 2 and set(dup.object_name) == {D["dup_symbol"], D["dup_object_name"]} and (dup.used == "True").all(),
         "two ids under one symbol are both carried, each under its own object gene")
    nio = gm[gm.list_gene_id == D["not_in_object_id"]]
    C.ok(len(nio) == 1 and nio.id_in_object.iloc[0] == "False" and nio.used.iloc[0] == "False", "an id absent from the object is reported, not tested")

    T, R = pd.read_csv(out / "candidates_calibration.tsv.gz", sep="\t"), pd.read_csv(ref / "candidates_calibration.tsv.gz", sep="\t")
    C.ok(set(T.gene) == set(D["shared"]) | set(D["only_second"]), "the table holds the shared genes and this list's own genes")
    C.ok(not set(T.gene) & set(D["only_first"]) and set(D["only_first"]) <= set(R.gene), "genes of the first list only are not here")
    m = T[T.gene.isin(D["shared"])].merge(R[R.gene.isin(D["shared"])], on=["gene", "peak"], suffixes=("", "__r"), how="outer", indicator=True)
    C.ok((m._merge == "both").all() and len(m) == int(R.gene.isin(D["shared"]).sum()) > 0, "shared genes have the same pairs in both runs")
    num = [c for c in R.columns if c in T.columns and c not in ("gene", "peak", "list_symbol", "chrom", "noncoding_tss_genes",
                                                                 "search_space_distance")]
    pos = [c for c in num if c.endswith("null_position") or c.endswith("window_position")]
    worst = max(float(np.nanmax(np.abs(m[c].astype(float) - m[c + "__r"].astype(float)))) for c in num if c not in pos)
    same_nan = all((m[c].isna() == m[c + "__r"].isna()).all() for c in num)
    C.ok(len(num) >= 20 and worst <= 1e-5 and same_nan,
         f"every statistic of a shared gene that is not a null position equals the first run's ({len(num) - len(pos)} columns)", f"worst {worst}")
    # a null position may differ by whole nulls where the observed value ties with the null
    sgr = pd.read_csv(out / "shared_genes_vs_reference.tsv", sep="\t").set_index("column")
    n_moved = {c: int((np.abs(m[c].astype(float) - m[c + "__r"].astype(float)) > 1e-5).sum()) for c in pos}
    C.ok(len(pos) == 5 and all(n_moved[c] == (int(sgr.rows_agreeing_only_within_the_tie_band[c]) if c in sgr.index else 0) for c in pos)
         and sum(n_moved.values()) <= 5,
         "null positions of shared genes equal the first run's, but for the rows the job reports as ties", str(n_moved))
    own = T[T.gene.isin(D["only_second"])]
    C.ok(len(own) > 0 and own.routeB_rho.notna().any() and own.routeW_median_null_position.notna().any(),
         "genes of this list only are scored against the pinned pool")
    C.ok((T.list_symbol[T.gene == D["dup_object_name"]] == D["dup_symbol"]).all(), "the repeated symbol is annotation on the other id's rows")

    za, zb = np.load(out / "candidates_routeW_per_patient.npz"), np.load(ref / "candidates_routeW_per_patient.npz")
    ka = {(g, p): i for i, (g, p) in enumerate(zip(za["gene"], za["peak"]))}
    ia = np.array([ka[(g, p)] for g, p in zip(zb["gene"], zb["peak"]) if g in set(D["shared"])])
    ib = np.array([i for i, g in enumerate(zb["gene"]) if g in set(D["shared"])])
    C.ok(np.allclose(za["rho"][ia], zb["rho"][ib], atol=1e-6, equal_nan=True), "per-patient correlations of shared pairs are equal")
    ga, gb = list(za["genes"]), list(zb["genes"])
    sh = [g for g in gb if g in set(D["shared"])]
    C.ok(np.allclose(za["support_threshold"][:, :, [ga.index(g) for g in sh]], zb["support_threshold"][:, :, [gb.index(g) for g in sh]],
                     atol=1e-6, equal_nan=True), "per-patient null thresholds of shared genes are equal")

    C.ok(gzip.open(out / "null_pool.tsv.gz").read() == gzip.open(ref / "null_pool.tsv.gz").read(), "the pool written is the pool pinned")
    for f in ("patients.tsv", "patient_key.DO_NOT_EXPORT.tsv"):
        C.ok((out / f).read_bytes() == (ref / f).read_bytes(), f"{f} equals the first run's (same seed, same patient index)")
    nb = pd.read_csv(out / "null_pool_bins.tsv", sep="\t")
    C.ok(list(nb.bin.astype(str))[-2:] == ["below_the_pool_range", "above_the_pool_range"]
         and int(nb.candidate_peaks.sum()) == D["expect"]["candidate_peaks"], "every candidate peak is placed in a pool bin or outside the range")
    C.ok(int(nb.pool_peaks_that_are_candidate_peaks_of_this_list.sum()) == D["pool_peaks_candidate_here"] > 0
         and int(nb.pool_peaks.sum()) == NULL_POOL, "pool peaks that are candidates of this list are counted, and there are some")
    sg = pd.read_csv(out / "shared_genes_vs_reference.tsv", sep="\t")
    C.ok((sg.status == "PASS").all() and int(sg.rows_compared[sg.column == "(genes in both tables)"].iloc[0]) == len(D["shared"])
         and len(sg) == 2 + 12 + 4, "the shared-gene report: every row PASS, 12 statistics and 4 support counts")

    # the per-gene grids add up to the pooled grids
    gw, gwg = pd.read_csv(out / "grid_routeW.tsv", sep="\t", dtype=str), pd.read_csv(out / "grid_routeW_per_gene.tsv.gz", sep="\t")
    gw = gw[(gw.summary == "median") & (gw.alpha_summary_vs_gene_null != "none")].astype(
        {"alpha_summary_vs_gene_null": float, "support_quantile": float, "min_supporting_patients": int,
         "held_out_null_pairs": int, "held_out_null_call_rate": float, "candidate_pairs_meeting": int,
         "candidate_pairs_meeting_positive": int})
    key = ["alpha_summary_vs_gene_null", "support_quantile", "min_supporting_patients"]
    s = gwg.groupby(key)[["held_out_null_pairs", "held_out_null_pairs_meeting", "candidate_pairs", "candidate_pairs_meeting",
                          "candidate_pairs_meeting_positive"]].sum().reset_index().merge(gw, on=key, suffixes=("", "__pooled"))
    C.ok(len(s) == gwg[key].drop_duplicates().shape[0] == 4 * 4 * 3 and gwg.gene.nunique() == T.gene.nunique()
         and (s.held_out_null_pairs == s.held_out_null_pairs__pooled).all()
         and np.allclose(s.held_out_null_pairs_meeting / s.held_out_null_pairs, s.held_out_null_call_rate, rtol=0, atol=1e-12)
         and (s.candidate_pairs_meeting == s.candidate_pairs_meeting__pooled).all()
         and (s.candidate_pairs_meeting_positive == s.candidate_pairs_meeting_positive__pooled).all()
         and (s.candidate_pairs == len(T)).all(), "per-gene Route W grid sums to the pooled grid (48 cells)")
    gb_, gbg = pd.read_csv(out / "grid_routeB.tsv", sep="\t", dtype=str), pd.read_csv(out / "grid_routeB_per_gene.tsv.gz", sep="\t", dtype={"alpha_vs_copy_number_window": str})
    keyb = ["alpha_vs_gene_null", "leave_one_out_also_at_alpha", "alpha_vs_copy_number_window"]
    gb_ = gb_.astype({"alpha_vs_gene_null": float, "held_out_null_pairs": int, "held_out_null_call_rate": float,
                      "candidate_pairs_meeting": int, "candidate_pairs_meeting_positive": int})
    gb_["leave_one_out_also_at_alpha"] = gb_.leave_one_out_also_at_alpha == "True"
    sb = gbg.groupby(keyb)[["held_out_null_pairs", "held_out_null_pairs_meeting", "candidate_pairs_meeting",
                            "candidate_pairs_meeting_positive"]].sum().reset_index().merge(gb_, on=keyb, suffixes=("", "__pooled"))
    C.ok(len(sb) == len(gb_) == 4 * 2 * 5 and (sb.held_out_null_pairs == sb.held_out_null_pairs__pooled).all()
         and np.allclose(sb.held_out_null_pairs_meeting / sb.held_out_null_pairs, sb.held_out_null_call_rate, rtol=0, atol=1e-12)
         and (sb.candidate_pairs_meeting == sb.candidate_pairs_meeting__pooled).all()
         and (sb.candidate_pairs_meeting_positive == sb.candidate_pairs_meeting_positive__pooled).all(),
         "per-gene Route B grid sums to the pooled grid (40 cells)")
    inp = (out / "inputs_sha256.tsv").read_text()
    C.ok(all(k in inp for k in ("LC_NULL_POOL_FROM_SHA256", "LC_NULL_POOL_BINS_FROM_SHA256", "LC_REFERENCE_CALIBRATION_TABLE_SHA256")),
         "the pinned pool and the reference table are in inputs_sha256.tsv")
    sums = (out / "SHA256SUMS").read_text()
    C.ok(all(f in sums for f in ("grid_routeW_per_gene.tsv.gz", "grid_routeB_per_gene.tsv.gz", "shared_genes_vs_reference.tsv")),
         "the new outputs are in SHA256SUMS")
    C.done()


def check_second_calls(root: Path) -> None:
    import pandas as pd
    C = ft.Checks()
    root = root.resolve()
    D = json.loads((root / "second_design.json").read_text())
    ref = root / "run" / "07_link_calls" / "calls"
    out = root / "run" / "07_link_calls_second" / "calls"
    C.ok((out / "CALLS_RESULT.txt").read_text().startswith("LINK CALLS WRITTEN"), "marker line")
    res = json.loads((out / "CALLS_RESULT.txt").read_text().split("\n", 1)[1])
    C.ok(res["gene_list_mode"] == "v47_ids_unversioned" and res["null_pool_source"].startswith("pinned")
         and res["reference_calls_table"].endswith("07_link_calls/calls/candidates_calls.tsv.gz"), "result records mode, pool and reference")
    T, R = pd.read_csv(out / "candidates_calls.tsv.gz", sep="\t"), pd.read_csv(ref / "candidates_calls.tsv.gz", sep="\t")
    m = T[T.gene.isin(D["shared"])].merge(R[R.gene.isin(D["shared"])], on=["gene", "peak"], suffixes=("", "__r"), how="outer", indicator=True)
    C.ok((m._merge == "both").all() and (m.route == m.route__r).all() and (m.routeW_patients_supporting == m.routeW_patients_supporting__r).all(),
         "every shared pair has the route label and supporting-patient count of the first run")
    C.ok(int((m.route != "none").sum()) >= 2 and {"W", "both"} & set(m.route) and {"B", "both"} & set(m.route),
         "the shared genes hold calls of both routes (the planted pairs)")
    C.ok(T.gene.isin(D["only_second"]).sum() > 0, "this list's own genes are in the calls table")
    sg = pd.read_csv(out / "shared_genes_vs_reference.tsv", sep="\t")
    C.ok((sg.status == "PASS").all() and {"routeW_call", "routeB_call", "routeW_patients_supporting"} <= set(sg.column),
         "the shared-gene report covers the two call columns and passes")
    cr = pd.read_csv(out / "calibration_reproduced.tsv", sep="\t")
    C.ok((cr.status == "PASS").all(), "this list's own calibration is reproduced")
    C.ok("LC_REFERENCE_CALLS_TABLE_SHA256" in (out / "inputs_sha256.tsv").read_text(), "the reference calls table is in inputs_sha256.tsv")
    C.done()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("unit")
    m = sub.add_parser("make")
    m.add_argument("--root", type=Path, required=True)
    m.add_argument("--code", type=Path, required=True)
    c = sub.add_parser("check")
    c.add_argument("--root", type=Path, required=True)
    c2 = sub.add_parser("check_calls")
    c2.add_argument("--root", type=Path, required=True)
    e = sub.add_parser("expect_lines")
    e.add_argument("--counts", type=Path, required=True)
    for name_ in ("make_second", "check_second", "check_second_calls"):
        sub.add_parser(name_).add_argument("--root", type=Path, required=True)
    bl = sub.add_parser("bad_list_lines")
    bl.add_argument("--root", type=Path, required=True)
    bl.add_argument("--kind", required=True)
    a = ap.parse_args()
    if a.cmd == "unit":
        unit()
    elif a.cmd == "make_second":
        make_second(a.root)
    elif a.cmd == "check_second":
        check_second(a.root)
    elif a.cmd == "check_second_calls":
        check_second_calls(a.root)
    elif a.cmd == "bad_list_lines":
        bad_list_lines(a.root, a.kind)
    elif a.cmd == "make":
        make(a.root, a.code)
    elif a.cmd == "check_calls":
        check_calls(a.root)
    elif a.cmd == "expect_lines":
        expect_lines(a.counts)
    else:
        check(a.root)
