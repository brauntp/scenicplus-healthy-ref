#!/usr/bin/env python3
"""
check_aml_outputs.py <run dir>

Assertions on the pairing outputs written by tests/test_aml.sh. Every expected
number is derived in the fixtures_aml.py docstring, not read back from the run.
"""
import gzip, json, sys
from pathlib import Path
import pandas as pd

RUN = Path(sys.argv[1])
fails = []
def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    if not cond:
        fails.append(name)

mem = {v: {m: pd.read_csv(RUN / v / f"membership_{m}.tsv.gz", sep="\t",
                          dtype=str, compression="gzip")
           for m in ("rna", "atac")} for v in ("uncapped", "capped")}
diag = {v: json.load(open(RUN / v / "diag.json")) for v in ("uncapped", "capped")}
pur = {v: pd.read_csv(RUN / v / "purity.tsv", sep="\t") for v in ("uncapped", "capped")}

# -- A3: the excluded specimens must appear nowhere -------------------------
for v in ("uncapped", "capped"):
    for m in ("rna", "atac"):
        got = set(mem[v][m]["specimen"])
        check(f"{v}/{m}: no excluded specimen in membership", not ({"S3b", "S3c"} & got),
              f"specimens present: {sorted(got)}")
        check(f"{v}/{m}: membership carries patient_id and specimen",
              {"patient_id", "specimen"}.issubset(mem[v][m].columns),
              f"columns: {list(mem[v][m].columns)}")
        check(f"{v}/{m}: group column equals patient_id",
              (mem[v][m]["group"] == mem[v][m]["patient_id"]).all())

# -- A4: the cap record -----------------------------------------------------
cu, cc = diag["uncapped"]["cap"], diag["capped"]["cap"]
check("uncapped: rule none, no cap", cu["rule"] == "none" and cu["cap"] is None)
check("uncapped: total 320", cu["n_capped_total"] == 320, str(cu["n_capped_total"]))
check("capped: cap == 60 (median)", cc["cap"] == 60, str(cc["cap"]))
check("capped: uncapped total 320", cc["n_uncapped_total"] == 320, str(cc["n_uncapped_total"]))
check("capped: capped total 260", cc["n_capped_total"] == 260, str(cc["n_capped_total"]))
check("capped: 1 group strictly reduced", cc["n_groups_reduced"] == 1, str(cc["n_groups_reduced"]))
check("capped: 3 groups at the cap", cc["n_groups_at_cap"] == 3, str(cc["n_groups_at_cap"]))
per = diag["capped"]["per_group"]
check("capped: only P4 was reduced",
      [g for g, d in per.items() if d["was_capped"]] == ["P4"],
      str([g for g, d in per.items() if d["was_capped"]]))
check("capped: every group <= 60", all(d["n_metacells"] <= 60 for d in per.values()))
check("uncapped diagnostics carry NO cap columns",
      all("was_capped" not in d for d in diag["uncapped"]["per_group"].values()))

# -- A4: the maximin PREFIX property ----------------------------------------
# A capped group must keep the FIRST <cap> anchors of the uncapped order, so each
# metacell's membership must be identical between the two runs for i < cap.
for m in ("rna", "atac"):
    u = mem["uncapped"][m].groupby("metacell")["cell"].apply(frozenset)
    c = mem["capped"][m].groupby("metacell")["cell"].apply(frozenset)
    shared = sorted(set(c.index) & set(u.index))
    same = [k for k in shared if u[k] == c[k]]
    check(f"{m}: capped metacells are a prefix of the uncapped run",
          len(same) == len(shared) and len(shared) > 0,
          f"{len(same)}/{len(shared)} identical")
    p4u = sorted(k for k in u.index if k.startswith("P4_mc"))
    p4c = sorted(k for k in c.index if k.startswith("P4_mc"))
    check(f"{m}: P4 really was truncated (120 -> 60)",
          len(p4u) == 120 and len(p4c) == 60, f"{len(p4u)} -> {len(p4c)}")

# -- A2: purity --------------------------------------------------------------
for v in ("uncapped", "capped"):
    p = pur[v].set_index("metacell")
    p1 = p[p["group"] == "P1"]
    check(f"{v}: P1 RNA purity is exactly 1.0 (Fail cells paired but not counted)",
          bool((p1["rna_label_purity"] == 1.0).all()),
          f"min {p1['rna_label_purity'].min()}")
    # Not every P1 metacell contains a Fail cell, so the right assertion is that
    # SOME metacell counts fewer members than it pairs -- and that purity is 1.0
    # regardless, which is what proves the Fail cells were excluded rather than
    # merely outvoted.
    check(f"{v}: QC restriction active on P1 (some metacells count fewer than they pair)",
          bool((p1["n_rna_counted"] < p1["n_rna_members"]).any())
          and bool((p1["n_rna_counted"] <= p1["n_rna_members"]).all()),
          f"counted {p1['n_rna_counted'].min()}-{p1['n_rna_counted'].max()} "
          f"of {p1['n_rna_members'].iloc[0]} paired")
    check(f"{v}: P1 counts strictly fewer RNA cells in total than it pairs",
          int(p1["n_rna_counted"].sum()) < int(p1["n_rna_members"].sum()),
          f"{int(p1['n_rna_counted'].sum())} counted vs {int(p1['n_rna_members'].sum())} paired")
    check(f"{v}: P1 top label is HSC MPP, not the Fail label",
          bool((p1["rna_top_label"] == "HSC MPP").all()))
    p5 = p[p["group"] == "P5"]
    check(f"{v}: P5's off-crosswalk label maps to 'unmapped', not dropped",
          bool((p5["rna_top_lineage"] == "unmapped").all()
               and (p5["atac_top_lineage"] == "unmapped").all()))
    p3 = p[p["group"] == "P3"]
    check(f"{v}: P3 lineage agrees across modalities (Granulocyte_Monocyte)",
          bool((p3["rna_top_lineage"] == "Granulocyte_Monocyte").all()
               and (p3["atac_top_lineage"] == "Granulocyte_Monocyte").all()))
    check(f"{v}: purity rows == metacells", len(p) == diag[v]["n_metacells_total"],
          f"{len(p)} vs {diag[v]['n_metacells_total']}")
    check(f"{v}: every purity value in [0,1]",
          bool(((p[[c for c in p.columns if c.endswith('_purity')]] >= 0)
                & (p[[c for c in p.columns if c.endswith('_purity')]] <= 1)).all().all()))

# -- the in-job self-check ---------------------------------------------------
for v in ("uncapped", "capped"):
    check(f"{v}: membership self-check passed",
          diag[v]["membership"]["selfcheck"]["pass"],
          f"{diag[v]['membership']['selfcheck']['metacell_rows_checked']} rows re-aggregated")

# -- gene naming: the paired object must carry symbols, not Ensembl IDs -------
import anndata as _ad
for v in ("uncapped", "capped"):
    rv = _ad.read_h5ad(RUN / v / "ACC_GEX.h5mu", backed="r").var if False else None
import h5py as _h5
for v in ("uncapped", "capped"):
    with _h5.File(RUN / v / "ACC_GEX.h5mu", "r") as f:
        g = f["mod/scRNA/var"]
        idx = g.attrs.get("_index", "_index")
        idx = idx.decode() if isinstance(idx, bytes) else idx
        names = [x.decode() if isinstance(x, bytes) else str(x) for x in g[idx][:]]
        cols = [x.decode() if isinstance(x, bytes) else str(x)
                for x in g.attrs.get("column-order", [])]
    check(f"{v}: RNA gene names are v44 symbols, not Ensembl IDs",
          all(n.startswith("SYM") for n in names[:5]), str(names[:3]))
    check(f"{v}: the Ensembl ID is kept as var 'gene_id'", "gene_id" in cols, str(cols))
    check(f"{v}: the corrupt self-named 'gene_name' column is gone",
          "gene_name" not in cols, str(cols))
    check(f"{v}: no duplicate var column names remain",
          len(cols) == len(set(cols)), str(cols))
    check(f"{v}: the intact v44 column is retained", "gene_name_v44" in cols, str(cols))
    vh = json.load(open(RUN / v / "diag.json"))["var_handling"]
    check(f"{v}: the rename and the drops are recorded in provenance",
          vh["rna_var_names_from"] == "gene_name_v44"
          and "gene_name" in vh["rna_cleaned"]["dropped_self_named"],
          str(vh))

# -- qc_paired: per-patient report and the zero-marker guard -----------------
pp = pd.read_csv(RUN / "qc_per_patient.tsv", sep="\t").set_index("patient")
check("qc: per-patient row for all 5 patients", len(pp) == 5, str(len(pp)))
check("qc: P4 is marked capped, 120 -> 60",
      bool(pp.loc["P4", "was_capped"]) and int(pp.loc["P4", "n_metacells_uncapped"]) == 120
      and int(pp.loc["P4", "n_metacells"]) == 60)
check("qc: no other patient is marked capped",
      int(pp["was_capped"].astype(str).str.lower().eq("true").sum()) == 1,
      str(pp["was_capped"].tolist()))
check("qc: per-patient cross-modal gap present and finite",
      bool(pp["median_crossmodal_gap"].notna().all()))
check("qc: P5's merged group became the explicit unclassified group",
      pp.loc["P5", "top_lineage"] == "unclassified_by_healthy_ref",
      str(pp.loc["P5", "top_lineage"]))
qc = json.load(open(RUN / "qc.json"))
check("qc: the merge is recorded with its source values",
      qc["group_source"]["merged"]["unclassified_by_healthy_ref"]["from"]
      == ["unmapped", "not_comparable"])
msp = qc["checks"].get("marker_specificity", {})
check("qc: absent markers are listed BY NAME, not silently dropped (A10 B)",
      msp.get("n_markers_present") == 0 and len(msp.get("markers_absent") or []) == 66,
      f"{msp.get('n_markers_present')} of {msp.get('n_markers_listed')} present")
check("qc: purity quantiles reported",
      "purity" in qc["checks"] and "rna_label_purity" in qc["checks"]["purity"]["quantiles"])

# -- DARs: lineage groups, per-patient independence, composition --------------
comp = pd.read_csv(RUN / "dar" / "composition.tsv", sep="\t", index_col=0)
dgc = pd.read_csv(RUN / "capped" / "diag.csv")
ovs = dgc.set_index(dgc.columns[0])["effective_oversample"].astype(float)
pat_cols = [c for c in comp.columns if c in set(ovs.index)]
check("dar: the merged unclassified group is a real DAR group",
      "unclassified_by_healthy_ref" in comp.index, str(list(comp.index)))
for g in comp.index:
    by_hand = int(max(1, sum(comp.loc[g, p] / ovs[p] for p in pat_cols)))
    check(f"dar: independence for {g} is the per-patient sum",
          int(comp.loc[g, "independent_equiv"]) == by_hand,
          f"script {comp.loc[g,'independent_equiv']} vs by hand {by_hand}")
check("dar: composition reports the top patient's share",
      bool(((comp["top_patient_share"] >= 0) & (comp["top_patient_share"] <= 1)).all()))
check("dar: per-patient columns sum to n_metacells",
      bool((comp[pat_cols].sum(axis=1) == comp["n_metacells"]).all()))
beds = sorted((RUN / "dar" / "DARs_lineage").glob("*.bed"))
check("dar: one BED per kept group", len(beds) == len(comp), f"{len(beds)} beds")
check("dar: every BED is non-empty",
      all(b.stat().st_size > 0 for b in beds),
      str({b.name: b.stat().st_size for b in beds}))

print(f"\n{len(fails)} assertion(s) failed" if fails else "\nall assertions passed")
sys.exit(1 if fails else 0)
