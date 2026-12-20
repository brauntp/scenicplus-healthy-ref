#!/usr/bin/env python3
"""Fixture test for the A3 cell exclusion in 01_cistopic/run_cistopic.py.

WHY THIS EXISTS
---------------
A7 says the topic model runs on the A3 set. Before this path existed,
run_cistopic.py had no way to drop a cell: --exclude-topics is about TOPICS.
The AML pilot would have trained on all 313,016 cells, including the two
post-treatment specimens A3 excludes, and nothing would have failed -- the
only visible sign would have been a cell count nobody was checking.

So the tests below are mostly about things NOT failing silently:
  * the exclusion happens BEFORE any statistic, so nnz describes what is modelled
  * --expect-cells counts IN-SCOPE cells, --expect-cells-in-file counts the file,
    and they fail with different messages
  * a value that matches no cell is an error, not a no-op (a typo in a specimen
    id would otherwise excluded nothing and read as success)
  * a peak that loses ALL its support to the exclusion is reported as such,
    because that is an A7 decision for Ted and not something to filter away

Usage:  python tests/check_cell_exclusion.py [tmpdir]
"""
import importlib.util
import pathlib
import sys
import tempfile

import numpy as np
import h5py
import scipy.sparse as sp

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE.parent / "01_cistopic" / "run_cistopic.py"

spec = importlib.util.spec_from_file_location("run_cistopic", SRC)
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)                      # safe: pycisTopic is imported in main()

N_PASS = 0
N_FAIL = 0


def ok(msg):
    global N_PASS
    N_PASS += 1
    print(f"PASS  {msg}")


def bad(msg):
    global N_FAIL
    N_FAIL += 1
    print(f"FAIL  {msg}")


def check(cond, msg):
    ok(msg) if cond else bad(msg)


def expect_exit(fn, needle, msg):
    """fn() must die() -- SystemExit -- with `needle` in what it printed."""
    import io
    import contextlib
    buf = io.StringIO()
    try:
        with contextlib.redirect_stderr(buf):
            fn()
    except SystemExit:
        text = buf.getvalue()
        if needle in text:
            ok(f"{msg} ('{needle}')")
        else:
            bad(f"{msg}: died but without '{needle}'; said: {text.strip()[:200]}")
        return
    bad(f"{msg}: did NOT die")


def expect_ok(fn, msg):
    """fn() must NOT die. A positive path that starts dying is a regression, and
    an uncaught SystemExit here would abort the suite instead of reporting it."""
    import io
    import contextlib
    buf = io.StringIO()
    try:
        with contextlib.redirect_stderr(buf):
            return fn()
    except SystemExit:
        bad(f"{msg}: died unexpectedly: {buf.getvalue().strip()[:200]}")
        return None


def write_h5ad(path, M, cells, regions, specimens, categorical=True):
    """Minimal cells x peaks h5ad with one obs column, written with h5py."""
    M = sp.csr_matrix(M)
    with h5py.File(path, "w") as f:
        X = f.create_group("X")
        X.attrs["encoding-type"] = "csr_matrix"
        X.attrs["shape"] = np.array(M.shape, dtype="int64")
        X.create_dataset("data", data=M.data.astype(np.int32))
        X.create_dataset("indices", data=M.indices.astype(np.int32))
        X.create_dataset("indptr", data=M.indptr.astype(np.int32))
        obs = f.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index", data=np.array(cells, dtype="S"))
        if categorical:
            cats = sorted(set(specimens))
            codes = np.array([cats.index(s) for s in specimens], dtype="int8")
            g = obs.create_group("specimen")
            g.attrs["encoding-type"] = "categorical"
            g.create_dataset("categories", data=np.array(cats, dtype="S"))
            g.create_dataset("codes", data=codes)
        else:
            obs.create_dataset("specimen", data=np.array(specimens, dtype="S"))
        var = f.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array(regions, dtype="S"))


def build(tmp, exclusive_peak=False, categorical=True):
    """10 cells over 3 specimens, 6 peaks. S_DROP holds cells 8 and 9."""
    n_c, n_r = 10, 6
    rng = np.random.default_rng(0)
    dense = (rng.random((n_c, n_r)) < 0.6).astype(np.int32)
    dense[dense.sum(1) == 0, 0] = 1              # no empty cell
    dense[:, dense.sum(0) == 0] = 1              # no empty peak
    if exclusive_peak:
        dense[:, 5] = 0
        dense[8, 5] = 1                          # peak 5 lives only in a dropped cell
        dense[dense.sum(1) == 0, 0] = 1
    cells = [f"cell{i}" for i in range(n_c)]
    regions = [f"chr1:{1000 * i}-{1000 * i + 500}" for i in range(n_r)]
    specimens = ["S_KEEP"] * 8 + ["S_DROP"] * 2
    path = str(tmp / ("excl.h5ad" if exclusive_peak else "plain.h5ad"))
    write_h5ad(path, dense, cells, regions, specimens, categorical=categorical)
    return path, dense


def main():
    tmp = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(
        tempfile.mkdtemp(prefix="cellexcl."))
    tmp.mkdir(parents=True, exist_ok=True)
    print(f"tmpdir: {tmp}")

    # -- parse_exclude_specs --------------------------------------------------
    check(rc.parse_exclude_specs([]) == [], "parse: empty -> []")
    check(rc.parse_exclude_specs(None) == [], "parse: None -> []")
    check(rc.parse_exclude_specs(["specimen=A,B"]) == [("specimen", ["A", "B"])],
          "parse: KEY=V1,V2")
    check(rc.parse_exclude_specs(["k= A , B "]) == [("k", ["A", "B"])],
          "parse: whitespace stripped")
    expect_exit(lambda: rc.parse_exclude_specs(["nokey"]), "KEY=V1,V2",
                "parse: missing '=' is an error")
    expect_exit(lambda: rc.parse_exclude_specs(["k="]), "lists no value",
                "parse: empty value list is an error")

    path, dense = build(tmp)
    full_nnz = int(dense.sum())
    scope_nnz = int(dense[:8].sum())

    # -- no exclusion: behaviour is exactly as before --------------------------
    res = expect_ok(lambda: rc.load_h5ad_binary(path), "no exclusion: loads")
    if res is None:
        print("\nno-exclusion load failed; later checks would be meaningless")
        print(f"\n{N_PASS} passed, {N_FAIL + 1} failed")
        return 1
    _, cells, regions, st = res
    check(len(cells) == 10 and len(regions) == 6, "no exclusion: 10 cells x 6 peaks")
    check(st["nnz_binary"] == full_nnz, "no exclusion: nnz is the file's nnz")
    check(st["n_cells_in_file"] == 10 and st["n_cells_excluded"] == 0,
          "no exclusion: n_cells_excluded == 0")
    check(st["exclusions"] == [], "no exclusion: exclusions list empty")

    # -- exclusion ------------------------------------------------------------
    EX = [("specimen", ["S_DROP"])]
    res = expect_ok(lambda: rc.load_h5ad_binary(path, exclude_specs=EX),
                    "exclusion: loads")
    if res is None:
        print(f"\n{N_PASS} passed, {N_FAIL + 1} failed")
        return 1
    _, cells, regions, st = res
    check(len(cells) == 8, "exclusion: 8 cells in scope")
    check(cells == [f"cell{i}" for i in range(8)], "exclusion: the RIGHT cells remain")
    check(len(regions) == 6, "exclusion: peak set untouched (A7: all peaks)")
    check(st["n_cells_in_file"] == 10 and st["n_cells_excluded"] == 2,
          "exclusion: in-file and excluded counts recorded")
    check(st["exclusions"][0]["per_value"] == {"S_DROP": 2},
          "exclusion: per-value count recorded")
    check(st["nnz_binary"] == scope_nnz,
          "exclusion: nnz describes the IN-SCOPE matrix, not the file")

    # -- the two expect gates fail differently --------------------------------
    if expect_ok(lambda: rc.load_h5ad_binary(
            path, expect_cells=8, exclude_specs=EX, expect_cells_in_file=10),
            "gates: expect_cells=8 (in scope) + expect_cells_in_file=10") is not None:
        ok("gates: expect_cells=8 (in scope) and expect_cells_in_file=10 both pass")
    expect_exit(lambda: rc.load_h5ad_binary(path, expect_cells=10, exclude_specs=EX),
                "IN SCOPE", "gates: in-scope mismatch names IN SCOPE")
    expect_exit(lambda: rc.load_h5ad_binary(path, exclude_specs=EX,
                                            expect_cells_in_file=8),
                "cells in the file", "gates: in-file mismatch names the file")

    # -- a typo excludes nothing: must be an error ----------------------------
    expect_exit(lambda: rc.load_h5ad_binary(
        path, exclude_specs=[("specimen", ["S_TYPO"])]),
        "matched no cell", "typo: a value matching no cell is an error")
    expect_exit(lambda: rc.load_h5ad_binary(
        path, exclude_specs=[("specimen", ["S_DROP", "S_TYPO"])]),
        "matched no cell", "typo: one bad value among good ones still errors")
    expect_exit(lambda: rc.load_h5ad_binary(
        path, exclude_specs=[("nosuchcol", ["x"])]),
        "not found", "typo: unknown obs column is an error")
    expect_exit(lambda: rc.load_h5ad_binary(
        path, exclude_specs=[("specimen", ["S_KEEP", "S_DROP"])]),
        "removed every cell", "excluding everything is an error")

    # -- a peak that loses all support to the exclusion -----------------------
    p2, _ = build(tmp, exclusive_peak=True)
    if expect_ok(lambda: rc.load_h5ad_binary(p2),
                 "exclusive peak: file loads") is not None:
        ok("exclusive peak: the file itself has no empty peak")
    expect_exit(lambda: rc.load_h5ad_binary(p2, exclude_specs=EX),
                "lost all support to the exclusion",
                "exclusive peak: emptied BY the exclusion is said so")

    # -- a plain (non-categorical) obs column works too ------------------------
    d = tmp / "plain2"
    d.mkdir(exist_ok=True)
    p3, _ = build(d, categorical=False)
    res = expect_ok(lambda: rc.load_h5ad_binary(p3, exclude_specs=EX),
                    "plain-string obs column loads")
    check(res is not None and len(res[1]) == 8,
          "obs column stored as plain strings also works")

    print(f"\n{N_PASS} passed, {N_FAIL} failed")
    return 1 if N_FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
