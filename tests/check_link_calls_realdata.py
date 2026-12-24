#!/usr/bin/env python3
"""
tests/check_link_calls_realdata.py -- the promoter rule of 06_link_calls against the
REAL inputs. Run where the files are (the SSD copy; not part of the fixture suite).

    check_link_calls_realdata.py --gtf GTF --spine SPINE_TSV --search-space TSV --gene-list TSV --rna-var TSV

It must reproduce, with 06_link_calls/linkcalls_lib.py and nothing else:
  * the long-range session's spine counts (01_promoter_zone_counts.py):
        159,351 elements; 61,594 in an any-TSS zone; 37,889 in a protein-coding zone
  * the link-rule session's candidate set (05_promoter_protein_coding.py), which matched
    list genes to the search space BY SYMBOL:
        81,157 search-space pairs over 627 self-renewal genes;
        50,589 candidate pairs over 46,391 distinct peaks under the protein-coding rule
  * the set the stage uses, list genes matched to the object BY ENSEMBL GENE ID (--rna-var is
    the object's RNA var: name, gene_id; pulled from ARC 2026-12-24):
        81,279 pairs over 628 genes; 50,684 candidate pairs over 46,423 peaks.
    The whole difference is ENSG00000115602 (list IL33R, object IL1RL1).
Exit 0 only if every figure matches. The pins are checked first.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "06_link_calls"))
import linkcalls_lib as L  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--gtf", required=True)
ap.add_argument("--spine", required=True)
ap.add_argument("--search-space", required=True)
ap.add_argument("--gene-list", required=True)
ap.add_argument("--rna-var", required=True)
a = ap.parse_args()

PINS = {a.gtf: "f02ee3e1c8e7fd9be264be6d0b974feb225a1e9d6c81915ee271804b060bd8c0",
        a.search_space: "8e429af75ca5dbaa299245bf76aa438fd138fab7b51bb4b57cde2f856ae9154b",
        a.gene_list: "ac2cf10b82f4dac0591cc03561ac298ffb43ad0b5b1bf1beb0c27be4f3f3db2c",
        a.rna_var: "4b5bf6fc640a61d1b4e1c876b6a86fdc961bff8a2773a408e50e68c5306bf8c8"}
bad = 0
for p, want in PINS.items():
    got = L.sha256_file(p)
    print(("sha256 OK   " if got == want else "sha256 FAIL ") + got[:16] + "  " + p)
    bad += got != want
print("spine sha256 " + L.sha256_file(a.spine)[:16] + "  (recorded, not pinned here)")

tss = L.read_tss(a.gtf)
sp = pd.read_csv(a.spine, sep="\t", usecols=["chrom", "start", "end"])
got = {"spine_elements": len(sp),
       "spine_any_zone": int(L.in_zone(sp.chrom, sp.start, sp.end, tss["any"]).sum()),
       "spine_protein_coding_zone": int(L.in_zone(sp.chrom, sp.start, sp.end, tss["pc"]).sum())}
ss = pd.read_csv(a.search_space, sep="\t", usecols=["Name", "Gene"])
gl = pd.read_csv(a.gene_list, sep="\t", usecols=["gene_id", "gene_name"])
d = ss[ss.Gene.isin(set(gl.gene_name))]
c, s, e = L.parse_regions(d.Name.to_numpy())
zpc = L.in_zone(c, s, e, tss["pc"])
got.update({"list_genes": gl.gene_name.nunique(), "search_space_rows": len(ss),
            "selfrenewal_pairs": len(d), "selfrenewal_genes": d.Gene.nunique(),
            "candidate_pairs": int((~zpc).sum()),
            "candidate_genes": d.Gene[~zpc].nunique(),
            "candidate_peaks": d.Name[~zpc].nunique()})
rv = pd.read_csv(a.rna_var, sep="\t", dtype=str)
id2name = dict(zip(rv.gene_id.map(L.strip_version), rv.name))
onames = {id2name[i] for i in gl.gene_id.map(L.strip_version) if i in id2name}
d2 = ss[ss.Gene.isin(onames)]
c2, s2, e2 = L.parse_regions(d2.Name.to_numpy())
z2 = L.in_zone(c2, s2, e2, tss["pc"])
got.update({"object_genes": len(rv), "list_ids_in_object": len(onames), "by_id_pairs": len(d2),
            "by_id_genes": d2.Gene.nunique(), "by_id_candidate_pairs": int((~z2).sum()),
            "by_id_candidate_peaks": d2.Name[~z2].nunique(),
            "by_id_only_genes": len(set(d2.Gene) - set(d.Gene)), "by_symbol_only_genes": len(set(d.Gene) - set(d2.Gene))})
WANT = {"spine_elements": 159351, "spine_any_zone": 61594, "spine_protein_coding_zone": 37889,
        "list_genes": 641, "search_space_rows": 1877602, "selfrenewal_pairs": 81157,
        "selfrenewal_genes": 627, "candidate_pairs": 50589, "candidate_genes": 627,
        "candidate_peaks": 46391,
        "object_genes": 17434, "list_ids_in_object": 628, "by_id_pairs": 81279, "by_id_genes": 628,
        "by_id_candidate_pairs": 50684, "by_id_candidate_peaks": 46423,
        "by_id_only_genes": 1, "by_symbol_only_genes": 0}
for k, w in WANT.items():
    okk = got[k] == w
    bad += not okk
    print(f"{'PASS' if okk else 'FAIL'}  {k}: {got[k]:,} (expected {w:,})")
sys.exit(1 if bad else 0)
