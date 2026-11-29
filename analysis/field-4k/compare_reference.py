#!/usr/bin/env python3
"""Compare a re-run of eval4k_stats.py (analysis/field-4k/out/) with the published run (reference-output/).

Run from the repository root, after eval4k_stats.py:
    python -I analysis/field-4k/compare_reference.py            # exact
    python -I analysis/field-4k/compare_reference.py --rtol 1e-9  # numbers equal to a relative tolerance

What is compared:
  CSV files and headline.json   byte for byte; if the bytes differ, cell by cell (numbers within --rtol)
  stats_full.json               value for value, except its 'provenance' block (run time, paths, hashes)
  STATS-RESULTS.md              line by line, except line 3 (the provenance sentence)
  PROVENANCE.json               the same list of output files (the hashes of the run itself differ)
Exit status 0 when everything agrees, 1 otherwise.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def same_value(a, b, rtol: float) -> bool:
    if a == b:
        return True
    if rtol <= 0:
        return False
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        return False
    if math.isnan(x) and math.isnan(y):
        return True
    return math.isclose(x, y, rel_tol=rtol, abs_tol=0.0)


def json_diffs(a, b, rtol: float, path: str = ""):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            p = f"{path}.{k}" if path else k
            if k not in a or k not in b:
                yield f"{p}: only in {'the re-run' if k not in a else 'the reference'}"
            else:
                yield from json_diffs(a[k], b[k], rtol, p)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            yield f"{path}: {len(a)} items in the reference, {len(b)} in the re-run"
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                yield from json_diffs(x, y, rtol, f"{path}[{i}]")
    elif isinstance(a, (bool, str)) or a is None or isinstance(b, (bool, str)) or b is None:
        if a != b:
            yield f"{path}: {a!r} != {b!r}"
    elif not same_value(a, b, rtol):
        yield f"{path}: {a!r} != {b!r}"


def csv_diffs(a: Path, b: Path, rtol: float):
    with open(a, encoding="utf-8", newline="") as fa, open(b, encoding="utf-8", newline="") as fb:
        ra, rb = list(csv.reader(fa)), list(csv.reader(fb))
    if len(ra) != len(rb):
        yield f"{len(ra)} rows in the reference, {len(rb)} in the re-run"
        return
    for i, (x, y) in enumerate(zip(ra, rb)):
        if len(x) != len(y):
            yield f"row {i}: {len(x)} != {len(y)} columns"
            continue
        for j, (u, v) in enumerate(zip(x, y)):
            if not same_value(u, v, rtol):
                yield f"row {i}, column {ra[0][j] if j < len(ra[0]) else j}: {u!r} != {v!r}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", type=Path, default=HERE / "reference-output")
    ap.add_argument("--out", type=Path, default=HERE / "out")
    ap.add_argument("--rtol", type=float, default=0.0, help="relative tolerance for numbers (default 0: exact)")
    args = ap.parse_args()
    names = sorted(p.relative_to(args.ref).as_posix() for p in args.ref.rglob("*") if p.is_file())
    assert names, f"no reference files in {args.ref}"
    bad = 0
    for name in names:
        a, b = args.ref / name, args.out / name
        if not b.exists():
            print(f"MISSING    {name}")
            bad += 1
            continue
        if a.read_bytes() == b.read_bytes():
            print(f"identical  {name}")
            continue
        if name == "PROVENANCE.json":
            oa = json.loads(a.read_text(encoding="utf-8"))["outputs"]
            ob = json.loads(b.read_text(encoding="utf-8"))["outputs"]
            if sorted(oa) != sorted(ob):
                print(f"DIFFERENT  {name}: output lists differ")
                bad += 1
            else:
                print(f"same files {name} (run time, code and input hashes are expected to differ)")
            continue
        if name.endswith(".json"):
            ja, jb = json.loads(a.read_text(encoding="utf-8")), json.loads(b.read_text(encoding="utf-8"))
            if name == "stats_full.json":
                ja.pop("provenance", None)
                jb.pop("provenance", None)
            d = list(json_diffs(ja, jb, args.rtol))
        elif name.endswith(".csv"):
            d = list(csv_diffs(a, b, args.rtol))
        elif name.endswith(".md"):
            la = a.read_text(encoding="utf-8").splitlines()
            lb = b.read_text(encoding="utf-8").splitlines()
            if len(la) != len(lb):
                d = [f"{len(la)} lines in the reference, {len(lb)} in the re-run"]
            else:
                d = [f"line {i + 1}" for i, (x, y) in enumerate(zip(la, lb)) if x != y and i != 2]
        else:
            d = ["bytes differ"]
        if d:
            print(f"DIFFERENT  {name}: {len(d)} difference(s); first: {d[:3]}")
            bad += 1
        else:
            print(f"equal      {name} (equal values; bytes differ only in provenance"
                  f"{' or within --rtol' if args.rtol > 0 else ''})")
    print(f"{len(names)} reference files, {bad} with differences")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
