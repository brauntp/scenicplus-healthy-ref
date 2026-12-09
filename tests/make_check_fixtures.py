#!/usr/bin/env python3
"""
Fixture generator for tests/test_checks.sh (build-2 change 8: G1, S5/G2 inputs, G3).

Writes ONLY under --root (the test run dir). Needs numpy, pandas, scipy, h5py, pyarrow, pyyaml
(the local 'python' env). Creates:
  data/      synthetic ATAC h5ad (anndata on-disk layout via h5py), stage-27 twin, labels
             TSV.gz (+ a bad-name variant), cisTarget-like feather, migrated-parquet twin,
             canned UCSC responses
  fixbase/   fake CONDA_BASE: etc/profile.d/conda.sh (conda activate/list --explicit),
             condabin/conda, envs/<fake envs> whose bin/python wraps a real local python
  repo_patch/environment.yml  fixture pip pins = versions present in the wrapped env
             (+ stub dist-infos for packages absent locally); copied over the fixture
             repo's 03_pipeline/environment.yml by the runner BEFORE the repo snapshot
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shutil
import stat
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def wfile(p: Path, text: str, exe: bool = False):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)
    if exe:
        p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


# ------------------------------------------------------------------ data -----------------
def write_h5ad(path: Path, X, obs_names, var_names, obs_cols=None):
    from scipy import sparse
    X = sparse.csr_matrix(X)
    str_dt = h5py.string_dtype("utf-8")
    with h5py.File(path, "w") as f:
        f.attrs["encoding-type"] = "anndata"
        f.attrs["encoding-version"] = "0.1.0"
        g = f.create_group("X")
        g.attrs["encoding-type"] = "csr_matrix"
        g.attrs["encoding-version"] = "0.1.0"
        g.attrs["shape"] = np.array(X.shape, dtype=np.int64)
        g["data"] = X.data.astype(np.int32)
        g["indices"] = X.indices.astype(np.int32)
        g["indptr"] = X.indptr.astype(np.int64)
        for name, idx, cols in (("obs", obs_names, obs_cols or {}), ("var", var_names, {})):
            d = f.create_group(name)
            d.attrs["_index"] = "_index"
            d.attrs["encoding-type"] = "dataframe"
            d.attrs["encoding-version"] = "0.2.0"
            d.attrs["column-order"] = np.array(list(cols), dtype=object).astype(str_dt) if cols else np.array([], dtype="S1")
            ds = d.create_dataset("_index", data=np.array(idx, dtype=object), dtype=str_dt)
            ds.attrs["encoding-type"] = "string-array"
            ds.attrs["encoding-version"] = "0.2.0"
            for c, v in cols.items():
                ds = d.create_dataset(c, data=np.array(v, dtype=object), dtype=str_dt)
                ds.attrs["encoding-type"] = "string-array"
                ds.attrs["encoding-version"] = "0.2.0"


def make_data(root: Path, n_cells=600, n_peaks=3000, seed=7):
    import pyarrow as pa
    import pyarrow.feather as feather
    rng = np.random.default_rng(seed)
    d = root / "data"
    d.mkdir(parents=True)
    groups = np.array([f"Group{g}" for g in rng.integers(0, 6, n_cells)])
    groups[:6] = [f"Group{i}" for i in range(6)]
    cells = [f"AAAC{i:05d}-1#S{i % 3}" for i in range(n_cells)]
    chroms = np.array(["chr1", "chr2", "chr3"])[np.arange(n_peaks) % 3]
    starts = 10_000 + (np.arange(n_peaks) // 3) * 1_000
    peaks = [f"{c}:{s}-{s + 500}" for c, s in zip(chroms, starts)]
    # accessibility: base prevalence per peak, some peaks group-restricted
    base = rng.uniform(0.005, 0.12, n_peaks)
    pref = rng.integers(0, 6, n_peaks)
    restricted = rng.random(n_peaks) < 0.3
    gid = np.array([int(g[-1]) for g in groups])
    P = np.tile(base, (n_cells, 1))
    P[:, restricted] *= np.where(gid[:, None] == pref[None, restricted], 4.0, 0.3)
    X = (rng.random((n_cells, n_peaks)) < np.clip(P, 0, 0.9)).astype(np.int32)
    X[X > 0] = rng.integers(1, 4, int((X > 0).sum()))
    write_h5ad(d / "atac.h5ad", X, cells, peaks)
    write_h5ad(d / "stage27.h5ad", X, cells, peaks,
               obs_cols={"Sample": [c.split("#")[1] for c in cells]})
    # a stage-27 twin whose var order differs (negative fixture for the premise check)
    perm = rng.permutation(n_peaks)
    write_h5ad(d / "stage27_reordered.h5ad", X[:, perm], cells, [peaks[i] for i in perm])
    # labels keyed by 'cell', shuffled row order (exact NAME join required)
    order = rng.permutation(n_cells)
    lab = pd.DataFrame({"cell": [cells[i] for i in order],
                        "glue_predicted_CellType_Broad": groups[order],
                        "glue_confidence": rng.random(n_cells).round(3)})
    with gzip.open(d / "labels.tsv.gz", "wt") as fh:
        lab.to_csv(fh, sep="\t", index=False)
    bad = lab.copy()
    bad.loc[bad.index[5], "cell"] = bad.loc[bad.index[5], "cell"] + "_renamed"
    with gzip.open(d / "labels_badname.tsv.gz", "wt") as fh:
        bad.to_csv(fh, sep="\t", index=False)
    # DB regions: ~70% of peaks contain a 250 bp DB region (representable); the rest have
    # none nearby; plus unrelated DB regions far away. Dropped peaks lean group-restricted? no:
    # random, so the matched effect should be near 0.
    rep = rng.random(n_peaks) < 0.70
    regs = []
    for c, s, r in zip(chroms, starts, rep):
        if r:
            regs.append(f"{c}:{s + 120}-{s + 370}")
    for k in range(500):
        regs.append(f"chr3:{50_000_000 + k * 400}-{50_000_000 + k * 400 + 272}")
    tbl = pa.table({**{r: pa.array(np.arange(4, dtype=np.int16)) for r in regs},
                    "motifs": pa.array([f"m{i}" for i in range(4)])})
    feather.write_feather(tbl, d / "fixture_screen.regions_vs_motifs.rankings.feather",
                          compression="uncompressed")
    rdf = pd.DataFrame([(r.split(":")[0], int(r.split(":")[1].split("-")[0]),
                         int(r.split("-")[1])) for r in regs], columns=["chrom", "start", "end"])
    rdf["width"] = rdf.end - rdf.start
    rdf.to_parquet(d / "migrated_screen_db_regions.parquet", index=False)
    rdf.iloc[:-1].to_parquet(d / "migrated_screen_db_regions_short.parquet", index=False)
    return {"n_cells": n_cells, "n_peaks": n_peaks, "n_db_regions": len(regs),
            "n_peaks_with_db_region": int(rep.sum())}


# ------------------------------------------------------------ canned UCSC ----------------
SITECUSTOMIZE = r'''
# fixture only: serve canned UCSC API responses when UCSC_FIXTURE_MODE is set
import io, json, os, urllib.error, urllib.request
_mode = os.environ.get("UCSC_FIXTURE_MODE")
if _mode:
    _dir = os.environ["UCSC_FIXTURE_DIR"]
    class _Resp(io.BytesIO):
        status = 200
        def __enter__(self): return self
        def __exit__(self, *a): self.close()
    def _urlopen(req, *a, **k):
        url = req if isinstance(req, str) else req.get_full_url()
        if _mode == "nonet":
            raise urllib.error.URLError("fixture: no route to host")
        if "/list/chromosomes" in url:
            body = open(os.path.join(_dir, "chromsizes.json")).read()
        elif "/getData/track" in url:
            chrom = url.split("chrom=")[1].split(";")[0].split("&")[0]
            d = json.load(open(os.path.join(_dir, f"track_{_mode}.json")))
            body = json.dumps({"knownGene": d["tracks"].get(chrom, []), "dataTime": d["dataTime"],
                               "genome": "hg38", "track": "knownGene", "chrom": chrom})
        else:
            raise urllib.error.URLError(f"fixture: unexpected url {url}")
        return _Resp(body.encode())
    urllib.request.urlopen = _urlopen
'''


def make_ucsc(root: Path):
    u = root / "data" / "ucsc"
    chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
    sizes = {c: 1_000_000 + 1000 * i for i, c in enumerate(chroms)}
    sizes["chrUn_KI270302v1"] = 2274
    wfile(u / "chromsizes.json", json.dumps({"genome": "hg38", "chromosomes": sizes}))
    tracks = {}
    for i, c in enumerate(chroms):
        tracks[c] = [
            {"chromStart": 1000 + i, "chromEnd": 5000 + i, "strand": "+",
             "geneName": f"GENE{i}A", "transcriptType": "protein_coding"},
            {"chromStart": 9000, "chromEnd": 12000, "strand": "-",
             "geneName": f"GENE{i}B", "transcriptType": "protein_coding"},
            {"chromStart": 20000, "chromEnd": 21000, "strand": "+",
             "geneName": f"LNC{i}", "transcriptType": "lncRNA"}]
    wfile(u / "track_pass.json", json.dumps({"dataTime": "2026-08-01T00:00:00", "tracks": tracks}))
    t2 = json.loads(json.dumps(tracks))
    t2["chr21"].append({"chromStart": 30000, "chromEnd": 31000, "strand": "+",
                        "geneName": "NEWGENE1", "transcriptType": "protein_coding"})
    t2["chr7"] = t2["chr7"][1:]
    wfile(u / "track_differ.json", json.dumps({"dataTime": "2026-11-15T00:00:00", "tracks": t2}))
    wfile(root / "data" / "ucsc_site" / "sitecustomize.py", SITECUSTOMIZE)


# ------------------------------------------------------------ fake conda -----------------
CONDA_SH = r'''# fixture conda hook: 'conda activate <full path>' and 'conda list --explicit'
_FIXBASE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
conda() {
    case "${1:-}" in
        activate)
            local p="${2:?}"
            [[ -d "$p" ]] || { echo "conda (fixture): no env $p" >&2; return 1; }
            export PATH="$p/bin:$_FIXBASE/condabin:$PATH" CONDA_PREFIX="$p" CONDA_DEFAULT_ENV="$p"
            hash -r ;;
        list)
            [[ "${2:-}" == "--explicit" ]] || return 1
            cat "$CONDA_PREFIX/conda-meta/explicit.txt" ;;
        *) echo "conda (fixture): unsupported $*" >&2; return 1 ;;
    esac
}
'''

STUB_MODULES = {
    "pycistarget/__init__.py": "",
    "pycistarget/motif_enrichment_cistarget.py": "",
    "pycistarget/motif_enrichment_dem.py": "",
    "pycistarget/input_output.py": "",
    "pycistarget/motif_enrichment_result.py": "",
    "scenicplus/__init__.py": "",
    "scenicplus/grn_builder/__init__.py": "",
    "scenicplus/grn_builder/gsea_approach.py": "",
    "scenicplus/grn_builder/modules.py": "",
    "scenicplus/eregulon_enrichment.py": "",
    "scenicplus/cli/__init__.py": "",
    "scenicplus/cli/scenicplus.py": "",
    "scenicplus/data_wrangling/__init__.py": "",
    "scenicplus/data_wrangling/adata_cistopic_wrangling.py": "",
    "arboreto/__init__.py": "",
    "arboreto/algo.py": "",
    "arboreto/core.py": "SGBM_KWARGS = {'learning_rate': 0.01, 'n_estimators': 5000}\n",
    "snakemake/__init__.py": "__version__ = '8.5.5'\n",
    "snakemake/__main__.py": "print('8.5.5')\n",
    "sklearn/__init__.py": "__version__ = '1.3.2'\n",
    "sklearn/ensemble.py": ("class GradientBoostingRegressor:\n"
                            "    def __init__(self, **k): self.k = k\n"
                            "    def fit(self, X, y): return self\n"),
    # module version kept below 1.0.1 so the real pandas in the wrapped env treats the stub
    # as too old and does not import pyarrow.compute (run01 failure); the _check_pins
    # dist-info still carries the pinned 15.0.0
    "pyarrow/__init__.py": ("__version__ = '0.0.1'\n"
                            "class Table:\n"
                            "    def __init__(self, df): self._df = df\n"
                            "    @classmethod\n"
                            "    def from_pandas(cls, df): return cls(df.copy())\n"
                            "    def to_pandas(self): return self._df\n"),
    "pyarrow/feather.py": ("import pickle\n"
                           "def write_feather(t, buf): pickle.dump(t._df, buf)\n"
                           "def read_table(buf):\n"
                           "    from pyarrow import Table\n"
                           "    return Table(pickle.load(buf))\n"),
    "ray/__init__.py": "__version__ = '2.9.3'\n",
}

SCENICPLUS_CLI = '''#!/usr/bin/env bash
cat <<'EOF'
usage: scenicplus [-h] {init_snakemake,prepare_data,grn_inference} ...

positional arguments:
  {init_snakemake,prepare_data,grn_inference}
EOF
'''


def py_wrapper(real_python: str, pythonpath: str | None) -> str:
    pp = f'export PYTHONPATH="{pythonpath}${{PYTHONPATH:+:$PYTHONPATH}}"\n' if pythonpath else ""
    return f"#!/usr/bin/env bash\n{pp}exec \"{real_python}\" \"$@\"\n"


def explicit(lines):
    return "# platform: linux-64 (fixture)\n@EXPLICIT\n" + "".join(
        f"https://conda.anaconda.org/conda-forge/linux-64/{x}\n" for x in lines)


def make_envs(root: Path, py_main: str, py_pair: str, py_io: str, java: str,
              mallet_pkg: Path, real_env_yml: Path):
    fb = root / "fixbase"
    wfile(fb / "etc" / "profile.d" / "conda.sh", CONDA_SH)
    wfile(fb / "condabin" / "conda", "#!/usr/bin/env bash\necho 'conda (fixture stub)'\n", exe=True)
    envs = fb / "envs"

    # pins: which environment.yml pip pins are installed in the wrapped main python?
    import yaml
    y = yaml.safe_load(real_env_yml.read_text())
    pins = [p for x in y["dependencies"] if isinstance(x, dict) for p in x.get("pip", []) if "==" in p]
    names = [p.split("==")[0].strip() for p in pins]
    q = subprocess.run([py_main, "-c",
                        "import json,sys,importlib.metadata as m\n"
                        "out={}\n"
                        "for n in json.loads(sys.argv[1]):\n"
                        "    try: out[n]=m.version(n)\n"
                        "    except Exception: out[n]=None\n"
                        "print(json.dumps(out))", json.dumps(names)],
                       capture_output=True, text=True, check=True)
    have = json.loads(q.stdout)
    text = real_env_yml.read_text()
    stub_dists = {}
    for p in pins:
        n, v = [s.strip() for s in p.split("==", 1)]
        if have.get(n):
            text = re.sub(rf"(^\s*-\s*){re.escape(n)}=={re.escape(v)}\s*$",
                          rf"\g<1>{n}=={have[n]}", text, flags=re.M)
        else:
            stub_dists[n] = v
    wfile(root / "repo_patch" / "environment.yml", text)

    def stubsite(dest: Path, drop=(), wrong=None):
        for rel, body in STUB_MODULES.items():
            if rel.split("/")[0] in drop:
                continue
            wfile(dest / rel, body)
        for n, v in stub_dists.items():
            if wrong and n in wrong:
                v = wrong[n]
            di = dest / f"{n.replace('-', '_')}-{v}.dist-info"
            wfile(di / "METADATA", f"Metadata-Version: 2.1\nName: {n}\nVersion: {v}\n")
            wfile(di / "RECORD", "")

    conda_lines = ["python-3.11.8-hab00c5b_0_cpython.conda", "numpy-1.26.4-py311h64a7726_0.conda",
                   "cython-0.29.37-py311hb755f60_0.conda", "openjdk-17.0.11-h24d6bf4_0.conda",
                   "mallet-2.0.8-ha770c72_0.tar.bz2", "bedtools-2.31.1-hf5e1c6e_2.tar.bz2",
                   "snakemake-minimal-8.5.5-pyhdfd78af_0.conda"]

    def scplus_env(name, mallet="real", java_ok=True, drop=(), wrong=None):
        e = envs / name
        stubsite(e / "stubsite", drop=drop, wrong=wrong)
        wfile(e / "bin" / "python", py_wrapper(py_main, str(e / "stubsite")), exe=True)
        wfile(e / "bin" / "python3", py_wrapper(py_main, str(e / "stubsite")), exe=True)
        wfile(e / "bin" / "scenicplus", SCENICPLUS_CLI, exe=True)
        wfile(e / "bin" / "java",
              f"#!/usr/bin/env bash\nexec \"{java}\" \"$@\"\n" if java_ok else
              "#!/usr/bin/env bash\necho 'Error occurred during initialization of VM (fixture)' >&2\nexit 1\n",
              exe=True)
        if mallet == "real":
            shutil.copy2(mallet_pkg / "bin" / "mallet", e / "bin" / "mallet")
            (e / "class").symlink_to(mallet_pkg / "class")
            (e / "lib").mkdir(exist_ok=True)
            (e / "lib" / "mallet-deps.jar").symlink_to(mallet_pkg / "lib" / "mallet-deps.jar")
        else:
            wfile(e / "bin" / "mallet", "#!/bin/bash\nMEMORY=1g\n"
                  "echo 'Error: Could not find or load main class (fixture)' >&2\nexit 1\n", exe=True)
        wfile(e / "conda-meta" / "explicit.txt", explicit(conda_lines))
        return e

    out = {
        "scplus_ok": scplus_env("fx_scplus"),
        "scplus_badmallet": scplus_env("fx_scplus_badmallet", mallet="stub_fail"),
        "scplus_multibad": scplus_env("fx_scplus_multibad", java_ok=False, drop=("ray",),
                                      wrong={next(iter(stub_dists)): "0.0.0"} if stub_dists else None),
    }
    e = envs / "fx_pairing"
    wfile(e / "bin" / "python", py_wrapper(py_pair, None), exe=True)
    wfile(e / "bin" / "python3", py_wrapper(py_pair, None), exe=True)
    wfile(e / "conda-meta" / "explicit.txt", explicit(
        ["python-3.11.16-h9e4cc4f_0_cpython.conda", "numpy-1.26.4-py311h64a7726_0.conda",
         "scipy-1.14.1-py311he9a78e4_2.conda", "pandas-2.2.3-py311h7db5c69_3.conda",
         "h5py-3.12.1-nompi_py311h5ed33ec_103.conda", "pyyaml-6.0.2-py311h9ecbd09_2.conda"]))
    out["pairing"] = e
    e = envs / "fx_io"   # pyarrow + h5py interpreter, with the canned-UCSC sitecustomize
    wfile(e / "bin" / "python", py_wrapper(py_io, str(root / "data" / "ucsc_site")), exe=True)
    wfile(e / "bin" / "python3", py_wrapper(py_io, str(root / "data" / "ucsc_site")), exe=True)
    wfile(e / "conda-meta" / "explicit.txt", explicit(["python-3.11.15-fixture.conda"]))
    out["io"] = e
    out["stub_dists"] = stub_dists
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--py-main", required=True)
    ap.add_argument("--py-pairing", required=True)
    ap.add_argument("--py-io", required=True)
    ap.add_argument("--java", required=True)
    ap.add_argument("--mallet-pkg", type=Path, required=True)
    ap.add_argument("--env-yml", type=Path, required=True)
    a = ap.parse_args()
    info = make_data(a.root)
    make_ucsc(a.root)
    envs = make_envs(a.root, a.py_main, a.py_pairing, a.py_io, a.java, a.mallet_pkg, a.env_yml)
    info["stub_dists"] = envs.pop("stub_dists")
    info["envs"] = {k: str(v) for k, v in envs.items()}
    (a.root / "fixture_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps(info, indent=2))
    assert os.path.isdir(a.root / "fixbase")


if __name__ == "__main__":
    main()
