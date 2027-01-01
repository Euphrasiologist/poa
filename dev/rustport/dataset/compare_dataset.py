#!/usr/bin/env python3
"""compare_dataset.py PY.tar.gz RS.tar.gz [NOSIMD_DIR] : compare the Python and Rust dataset goldens file for file.

Every file under root/analysis/ and qcref/, and steps/results_before_merge/ and steps/species_list.txt, is compared
byte for byte, read straight from the two tarballs (nothing extracted). Prints one line per differing or missing file
(with its first differing line) and a summary; exit 0 only when nothing differs.

Normalised, and only this:
  - the data root's path: each run's root is its own node-local temp dir (/tmp/rpd_py.XXXXXX/root,
    /tmp/rpd_rs.XXXXXX/root), so paths written into tables (resolve_targets.tsv's gfa column) read ROOT in both.
Not compared: steps/*.err and steps/times.tsv (log text and wall times), steps/cpu.txt, steps/version.txt.

One named exception: core_genes_{mito,pltd}.tsv (04_core_gene_list.py's sort_values("pct_present"), pandas' unstable
quicksort). The order of genes with equal pct_present is numpy's argsort's, and numpy 2.x sorts with x86-simd-sort
where the CPU has AVX2 (X86_V3) or AVX-512, so the Python's order depends on the CPU it ran on. poa ports numpy's
scalar quicksort, the same on every CPU. So a core_genes table that differs from the Python's counts as identical
when it is byte-identical to the Python's table computed with numpy's SIMD dispatch off
(NPY_DISABLE_CPU_FEATURES="X86_V3 X86_V4 ..."): py_golden.sh's steps/core_genes_nosimd_ORG.tsv, or
NOSIMD_DIR/core_genes_nosimd_ORG.tsv when given (py1's own were written with numpy's pre-2.4 feature names, which
left AVX2 on). Reported as NOSIMD lines.
"""
import re
import sys
import tarfile

ROOT_RE = re.compile(rb"/tmp/rpd_(?:py|rs)\.[A-Za-z0-9]{6}/root")

KEEP_PREFIXES = ("root/analysis/", "qcref/", "steps/results_before_merge/")
KEEP_FILES = ("steps/species_list.txt",)


def load(path):
    files, extra = {}, {}
    with tarfile.open(path) as t:
        for m in t:
            if not m.isfile():
                continue
            name = m.name.removeprefix("./")
            data = t.extractfile(m).read()
            if name.startswith(KEEP_PREFIXES) or name in KEEP_FILES:
                files[name] = ROOT_RE.sub(b"ROOT", data)
            elif name.startswith("steps/core_genes_nosimd_"):
                extra[name] = data
    return files, extra


def first_diff(a: bytes, b: bytes) -> str:
    la, lb = a.split(b"\n"), b.split(b"\n")
    for i, (x, y) in enumerate(zip(la, lb), 1):
        if x != y:
            return f"line {i}: py {x[:160]!r} | rs {y[:160]!r}"
    return f"line {min(len(la), len(lb)) + 1}: py has {len(la)} lines, rs {len(lb)}"


def nosimd_table(py_extra: dict, org: str) -> bytes | None:
    if len(sys.argv) > 3:
        p = f"{sys.argv[3]}/core_genes_nosimd_{org}.tsv"
        return open(p, "rb").read()
    return py_extra.get(f"steps/core_genes_nosimd_{org}.tsv")


def main():
    py, py_extra = load(sys.argv[1])
    rs, _ = load(sys.argv[2])
    same = differ = nosimd = 0
    for name in sorted(set(py) | set(rs)):
        if name not in rs:
            print(f"ONLY_PY\t{name}")
            differ += 1
        elif name not in py:
            print(f"ONLY_RS\t{name}")
            differ += 1
        elif py[name] == rs[name]:
            same += 1
        elif (m := re.search(r"/core_genes_(mito|pltd)\.tsv$", name)) and rs[name] == nosimd_table(py_extra, m[1]):
            print(f"NOSIMD\t{name}\tthe Python's tie order with SIMD on; identical to its table with SIMD off")
            nosimd += 1
        else:
            print(f"DIFF\t{name}\t{first_diff(py[name], rs[name])}")
            differ += 1
    print(f"{same + nosimd + differ} files compared, {same} identical, {nosimd} identical to the Python with numpy's SIMD sort off, {differ} differ")
    sys.exit(0 if differ == 0 else 1)


if __name__ == "__main__":
    main()
